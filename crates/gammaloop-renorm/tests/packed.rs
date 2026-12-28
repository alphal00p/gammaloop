//! The packed run over the stand-in engine, driver and workers as real processes: failures planted in single graphs,
//! deaths, flags, a second driver, a wrong setting, the control sample.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Output, Stdio};
use std::time::{Duration, Instant};

use gammaloop_renorm::packed::account::Account;
use gammaloop_renorm::packed::closing::{Answer, Checker, answer_path};
use gammaloop_renorm::packed::container::{GraphState, Pack, PackedGraph};
use gammaloop_renorm::packed::cut::cut;
use gammaloop_renorm::packed::flags::{Count, State};
use gammaloop_renorm::packed::gate::{Found, Verdict};
use gammaloop_renorm::packed::seal::SealInput;
use gammaloop_renorm::packed::reconcile::Reconciliation;
use gammaloop_renorm::packed::second::verdicts_path;
use gammaloop_renorm::packed::second_value;
use gammaloop_renorm::packed::session::{Event, Why};
use gammaloop_renorm::packed::source::{INDEX_FILE, Index, build_index, control_key};
use gammaloop_renorm::packed::standin::{MadeClass, StandinRoute, answer_for, held_of, make_inputs, write_answer, write_sealed_graphs};
use gammaloop_renorm::packed::supplement::{SUPPLEMENT_SCHEMA, SWITCHES};
use gammaloop_renorm::packed::take::{Attempts, Where};
use gammaloop_renorm::packed::unit::{COMPARE_TOOL, ENVIRONMENT, Route};
use gammaloop_renorm::fsutil::{node_name, sha256_file, sha256_hex, sha256_parts};
use serde_json::{Value, json};

const BIN: &str = env!("CARGO_BIN_EXE_gammaloop-renorm-standin");

struct World {
    /// Removed at the end of a test; none in the dry run, whose folder stays.
    _dir: Option<tempfile::TempDir>,
    root: PathBuf,
    run: PathBuf,
    index: Index,
}

fn checker(program: &str) -> Checker {
    Checker { program_sha256: program.to_owned(), accepted_sha256: Some("t".into()) }
}

fn classes(c: &[(&str, u64, usize)]) -> Vec<MadeClass> {
    c.iter().map(|(n, g, u)| MadeClass { class: (*n).to_owned(), ghost_number: *g, units: *u }).collect()
}

fn planted(p: &[(&str, &str)]) -> BTreeMap<String, String> {
    p.iter().map(|(k, w)| ((*k).to_owned(), (*w).to_owned())).collect()
}

fn world(c: &[(&str, u64, usize)], per_unit: usize, plant: &[(&str, &str)], operations: &str) -> World {
    let dir = tempfile::tempdir().unwrap();
    let w = world_in(dir.path(), &classes(c), per_unit, &planted(plant), operations, 4);
    World { _dir: Some(dir), ..w }
}

fn world_in(dir: &Path, c: &[MadeClass], per_unit: usize, plant: &BTreeMap<String, String>, operations: &str, workers: usize) -> World {
    let root = dir.join("root");
    let index = make_inputs(&root, c, per_unit, plant, workers).unwrap();
    let settings = root.join("settings.toml");
    run_over(dir, "run", root.clone(), index, &root.join("model.json"), &settings, operations, workers)
}

/// The run `dir/<name>` over the index in `root`.
#[allow(clippy::too_many_arguments)]
fn run_over(dir: &Path, name: &str, root: PathBuf, index: Index, model: &Path, settings: &Path, operations: &str, workers: usize) -> World {
    let run = dir.join(name);
    std::fs::create_dir(&run).unwrap();
    let (r, model, settings) = (root.display(), model.display(), settings.display());
    let text = format!(
        "[run]\nname = \"t\"\ntarget_chunk_s = 1.0\nmax_units_per_chunk = 1\n\
         [inputs]\npacked_index = \"{r}/{INDEX_FILE}\"\nmodel_file = \"{model}\"\nsettings = \"{settings}\"\n\
         [workers]\nper_node = {workers}\nnuma = \"off\"\nmemory = \"none\"\n\
         [stop_rule]\noff = \"a test\"\n\
         [backend]\nname = \"packed-standin\"\norder = 3\ngraphs_per_process = 256\n{operations}"
    );
    std::fs::write(run.join("config.toml"), text).unwrap();
    World { _dir: None, root, run, index }
}

/// The operations of most tests: short limits, a guard of 300 MB. `holds` goes into its own table.
fn operations(wall: f64, second: f64, holds: &str) -> String {
    format!(
        "[limits]\nnode_mem_mb = 100000.0\nheartbeat_s = 0.5\nstale_min_s = 5.0\nstatus_interval_s = 0.5\nrss_sample_s = 0.2\n\
         watchdog_floor_s = 600.0\nengine_wall_limit_s = {wall:?}\nengine_second_wall_limit_s = {second:?}\nengine_rss_guard_mb = 300.0\n\
         [admission]\nunknown_rss_mb = 500.0\nreserve = \"mean\"\n[holds]\nevery_s = 0.2\n{holds}"
    )
}

impl World {
    /// The same run, not begun, that computes every graph once more, alone: no value made here passes without that.
    fn twice(self) -> World {
        let of = |(class, units): (&String, &Vec<_>)| -> String {
            (0..units.len()).flat_map(|k| self.index.graphs(class, k).unwrap()).map(|g| g.id + "\n").collect()
        };
        let list = self.run.with_extension("again");
        std::fs::write(&list, self.index.units.iter().map(|(c, u)| of((c, u))).collect::<String>()).unwrap();
        with_input(&self.run, "compute_again", &list);
        self
    }

    fn command(&self) -> Command {
        let mut c = Command::new(BIN);
        c.args(["drive", "--run"]).arg(&self.run).stdin(Stdio::null());
        c
    }

    fn drive(&self) -> Output {
        self.command().output().unwrap()
    }

    fn spawn(&self) -> Child {
        self.command().stdout(Stdio::piped()).stderr(Stdio::piped()).spawn().unwrap()
    }

    fn pack(&self, class: &str, stem: &str) -> Pack {
        Pack::read(&self.run.join("packs").join(class).join(format!("{stem}.pack.zst"))).unwrap()
    }

    fn events(&self, kind: &str) -> Vec<Value> {
        let path = self.run.join("events").join("node0.jsonl");
        let path = if path.exists() { path } else { first_file(&self.run.join("events")) };
        let (lines, _) = gammaloop_renorm::fsutil::read_checked_lines(&path).unwrap();
        lines.iter().map(|l| serde_json::from_str::<Value>(l).unwrap()).filter(|v| v["kind"] == kind).collect()
    }

    fn account(&self) -> Account {
        serde_json::from_slice(&std::fs::read(self.run.join("merged/standin/outputs/account.json")).unwrap()).unwrap()
    }

    /// Judges the run with `cuts` into the folder `name` beside it; `checker`: the program whose answers count.
    fn gate(&self, name: &str, cuts: &[&World], checker: Option<&str>) -> Closed {
        self.gate_by(name, cuts, checker, true, None)
    }

    /// [`World::gate`] with the supplement `list`.
    fn gate_with(&self, name: &str, cuts: &[&World], checker: Option<&str>, list: &Path) -> Closed {
        self.gate_by(name, cuts, checker, true, Some(list))
    }

    /// The list of `graphs`, each with its switches, in the new file `name`.
    fn confirm(&self, name: &str, graphs: &[&str], switches: &[(&str, &str)]) -> PathBuf {
        let one = |id: &&str| {
            let class = id.rsplit_once('-').unwrap().0;
            let units = self.index.units[class].iter().flat_map(|u| self.index.graphs(class, u.unit).unwrap());
            let dot = units.into_iter().find(|g| g.id == **id).map(|g| sha256_hex(&g.dot)).unwrap();
            json!({"class": class, "graph": id, "dot_sha256": dot, "switches": BTreeMap::<&str, &str>::from_iter(switches.iter().copied()), "reason": "it does not end"})
        };
        let doc = json!({"schema": SUPPLEMENT_SCHEMA, "seal_sha256": self.index.seal_sha256, "chunk_table_sha256": self.index.chunk_table_sha256,
            "inputs": {"settings": sha256_file(&self.root.join("settings.toml")).unwrap()}, "graphs": graphs.iter().map(one).collect::<Vec<_>>(), "evidence": []});
        let path = self.run.parent().unwrap().join(name);
        std::fs::write(&path, doc.to_string()).unwrap();
        path
    }

    /// `sealed`: with the check of the sealed graphs.
    fn gate_by(&self, name: &str, cuts: &[&World], checker: Option<&str>, sealed: bool, list: Option<&Path>) -> Closed {
        let out = self.run.parent().unwrap().join(name);
        let mut c = Command::new(BIN);
        c.args(["gate", "--threads", "3", "--run"]).arg(&self.run).arg("--out").arg(&out);
        for w in cuts {
            c.arg("--with").arg(&w.run);
        }
        if let Some(p) = checker {
            c.arg("--checker").arg(format!("graph={p},t"));
        }
        c.args(["--second-decider", DECIDER]);
        if sealed {
            let (path, sha256) = write_sealed_graphs(&self.root.join("sealed_graphs"), &self.index, 3).unwrap();
            c.arg("--vertex-check").arg(path).args(["--vertex-check-sha256", &sha256]);
        }
        if let Some(list) = list {
            c.arg("--supplement").arg(list).args(["--supplement-sha256", &sha256_file(list).unwrap()]);
        }
        let o = c.output().unwrap();
        let read = |f: &str| std::fs::read_to_string(out.join(f)).unwrap_or_else(|e| panic!("{f}: {e}\n{}", text(&o)));
        let verdict: Verdict = serde_json::from_str(&read("verdict.json")).unwrap();
        assert_eq!(o.status.code(), Some(if verdict.accepted { 0 } else { 2 }));
        let rows = |f: &str| -> Vec<String> { read(f).lines().skip(1).map(str::to_owned).collect() };
        let packs = if verdict.trial.is_some() { "passed_packs_of_a_trial.tsv" } else { "passed_packs.tsv" };
        assert_eq!(out.join("passed_packs.tsv").exists(), verdict.trial.is_none(), "one of the two names");
        Closed { why: rows("not_passed.tsv"), packs: rows(packs), units: rows("run0/units.tsv"), second: rows("second_values.tsv"), from_cuts: rows("supplement_graphs.tsv"), verdict }
    }

    /// Has the stand-in's checker `program` answer for every main pack that is there.
    fn answer(&self, program: &str) {
        let checker = checker(program);
        for (class, units) in &self.index.units {
            for u in units.iter().filter(|u| self.run.join(format!("packs/{class}/c{}.pack.zst", u.unit)).exists()) {
                write_answer(&self.run, "graph", &answer_for(&self.run, &self.index, class, u.unit, &checker).unwrap()).unwrap();
            }
        }
    }

    fn incomplete(&self) -> BTreeMap<String, Vec<String>> {
        let v: Value = serde_json::from_slice(&std::fs::read(self.run.join("merged/standin/barrier.json")).unwrap()).unwrap();
        serde_json::from_value(v["incomplete"].clone()).unwrap()
    }
}

/// What a gate wrote: the reasons of the classes that do not pass, the packs of the others, the run's own units, the graphs
/// that need a second value, those that a cut closes.
struct Closed {
    verdict: Verdict,
    why: Vec<String>,
    packs: Vec<String>,
    units: Vec<String>,
    second: Vec<String>,
    from_cuts: Vec<String>,
}

/// The parts of a pack, to write it again with a change.
fn parts_of(p: &Pack) -> gammaloop_renorm::packed::container::PackParts {
    let i = &p.index;
    gammaloop_renorm::packed::container::PackParts {
        unit: i.unit.clone(),
        class: i.class.clone(),
        chunk: i.chunk,
        repair: i.repair,
        identity: i.identity.clone(),
        members: i.members.iter().map(|m| (m.name.clone(), p.member(&m.name).to_vec())).collect(),
        graphs: i.graphs.clone(),
    }
}

/// The bytes of a pack with another index, whole for every digest, as nobody who writes packs can leave them.
fn with_index(pack: &[u8], change: impl FnOnce(&mut Value)) -> Vec<u8> {
    use gammaloop_renorm::packed::container::{LEVEL, PACK_FORMAT, compress, decompress_all};
    let at = pack.len() - (PACK_FORMAT.len() + 3 + 16 + 16 + 64);
    let trailer = std::str::from_utf8(&pack[at..]).unwrap();
    let from = usize::from_str_radix(trailer.split(' ').nth(1).unwrap(), 16).unwrap();
    let mut index: Value = serde_json::from_slice(&decompress_all(&pack[from..at - 8]).unwrap()).unwrap();
    change(&mut index);
    let frame = compress(format!("{index}\n").as_bytes(), LEVEL).unwrap();
    let trailer = format!("{PACK_FORMAT} {from:016x} {:016x} {}", frame.len(), sha256_hex(&frame));
    [&pack[..from], &frame, &pack[at - 8..at], trailer.as_bytes()].concat()
}

fn first_file(dir: &Path) -> PathBuf {
    std::fs::read_dir(dir).unwrap().map(|e| e.unwrap().path()).find(|p| p.is_file()).unwrap()
}

fn text(o: &Output) -> String {
    format!("{:?}\n{}\n{}", o.status, String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr))
}

fn wait_for(what: &str, seconds: u64, mut f: impl FnMut() -> bool) {
    let t0 = Instant::now();
    while !f() {
        assert!(t0.elapsed() < Duration::from_secs(seconds), "waited {seconds} s for {what}");
        std::thread::sleep(Duration::from_millis(20));
    }
}

fn session(p: &Pack) -> Vec<Event> {
    std::str::from_utf8(p.member("session")).unwrap().lines().map(|l| serde_json::from_str(l).unwrap()).collect()
}

/// The seals of a session by graph.
fn seals(p: &Pack) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    for e in session(p) {
        if let Event::Sealed { graph, .. } = e {
            *out.entry(graph).or_default() += 1;
        }
    }
    out
}

fn graph<'a>(p: &'a Pack, place: usize) -> &'a PackedGraph {
    &p.index.graphs[place]
}

#[test]
fn planted_failures_leave_their_graphs_open_and_every_other_graph_done() {
    let w = world(
        &[("B_B", 0, 3), ("B_gh_B", 1, 2)],
        8,
        &[
            ("B_B#0:1", "needs 2.5"),
            ("B_B#0:3", "needs 60"),
            ("B_B#0:5", "kill"),
            ("B_B#0:6", "kill_in_company"),
            ("B_B#1:0", "refuse"),
            ("B_B#1:2", "fail"),
            ("B_B#1:4", "import"),
            ("B_gh_B#1:2", "memory 600"),
            ("B_gh_B#1:4", "memory_in_company 600"),
        ],
        &operations(1.0, 4.0, ""),
    );
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let a = w.pack("B_B", "c0");
    let states: Vec<GraphState> = a.index.graphs.iter().map(|g| g.state).collect();
    use GraphState::*;
    assert_eq!(states, [Ok, Ok, Ok, TimedOut, Ok, Crashed, Ok, Ok]);
    assert_eq!((graph(&a, 1).pass, graph(&a, 1).attempts), (2, 2), "cured by the second limit");
    assert_eq!((graph(&a, 3).pass, graph(&a, 3).attempts), (2, 2), "cut in both passes");
    assert!(graph(&a, 3).detail.contains("wall limit of 4"), "{}", graph(&a, 3).detail);
    assert_eq!(graph(&a, 6).place, 0, "it ran again as the first of its process");
    assert!(seals(&a).values().all(|n| *n == 1) && seals(&a).len() == 6, "no graph is computed twice: {:?}", seals(&a));
    let void = String::from_utf8(a.member("void").to_vec()).unwrap();
    // two time-outs, one time-out cured, three or two deaths of the killed one, one in company
    assert!(void.lines().count() >= 6 && void.contains("engine_log"), "{void}");
    let b = w.pack("B_B", "c1");
    let states: Vec<GraphState> = b.index.graphs.iter().map(|g| g.state).collect();
    assert_eq!(states, [Refused, Ok, Failed, Ok, NotStarted, Ok, Ok, Ok]);
    assert_eq!(graph(&b, 0).detail, "ordered");
    assert!(graph(&b, 0).records.is_some() && graph(&b, 4).records.is_none());
    assert_eq!(b.member("records").iter().filter(|c| **c == b'\n').count(), 7);
    let c = w.pack("B_gh_B", "c1");
    let states: Vec<GraphState> = c.index.graphs.iter().map(|g| g.state).collect();
    assert_eq!(states, [Ok, Ok, Memory, Ok, Ok, Ok, Ok, Ok]);
    assert!(session(&c).iter().any(|e| matches!(e, Event::Cut { why: Why::Memory, .. })));
    // the classes are open, and the reasons name the units
    let i = w.incomplete();
    assert_eq!(i.keys().collect::<Vec<_>>(), ["B_B", "B_gh_B"]);
    // a control unit is open with its graph: the control sample of eight graphs is one of these
    let main = |r: &&String| r.contains("every_graph_of_the_chunk_ok") && !r.contains("#control");
    assert_eq!(i["B_B"].iter().filter(main).count(), 2, "{i:?}");
    // nothing is left on the disk but the packs
    assert!(!w.run.join("work/B_B").read_dir().unwrap().any(|_| true));
    // both stages were checked, each before its second unit started
    let checks = w.events("start_check");
    assert_eq!(checks.len(), 2, "{checks:?}");
    assert!(checks.iter().all(|c| c["equal"] == true));
    // a second drive has nothing to do
    let starts = w.events("item_start").len();
    assert_eq!(w.drive().status.code(), Some(0));
    assert_eq!(w.events("item_start").len(), starts);
}

/// The engine ends its process at a graph without a value. The graphs behind it get their values in the next processes, no
/// graph is evaluated twice or charged with the end of another one, and the verdict names the reason. A run whose last
/// line is missing, cut, or not of its graph and record is a crash.
#[test]
fn a_packet_goes_on_behind_a_graph_without_a_value() {
    use GraphState::*;
    const CRASHED: &[&[usize]] = &[&[0, 1, 2, 3, 4], &[2, 3, 4], &[2, 3, 4], &[3, 4]];
    type Planted = (usize, &'static str, GraphState);
    let rows: [(&[Planted], &[&[usize]]); 10] = [
        (&[(0, "refuse", Refused)], &[&[0, 1, 2, 3, 4], &[1, 2, 3, 4]]),
        (&[(2, "refuse", Refused)], &[&[0, 1, 2, 3, 4], &[3, 4]]),
        (&[(4, "refuse", Refused)], &[&[0, 1, 2, 3, 4]]),
        (&[(1, "refuse", Refused), (3, "refuse", Refused)], &[&[0, 1, 2, 3, 4], &[2, 3, 4], &[4]]),
        (&[(1, "refuse", Refused), (2, "fail", Failed)], &[&[0, 1, 2, 3, 4], &[2, 3, 4], &[3, 4]]),
        (
            &[(0, "refuse", Refused), (1, "refuse", Refused), (2, "refuse", Refused), (3, "refuse", Refused), (4, "refuse", Refused)],
            &[&[0, 1, 2, 3, 4], &[1, 2, 3, 4], &[2, 3, 4], &[3, 4], &[4]],
        ),
        (&[(2, "refuse killed", Crashed)], CRASHED),
        (&[(2, "refuse cut", Crashed)], CRASHED),
        (&[(2, "refuse digest", Crashed)], CRASHED),
        (&[(2, "refuse graph", Crashed)], CRASHED),
    ];
    let plant: Vec<(String, &str)> =
        rows.iter().enumerate().flat_map(|(chunk, (graphs, _))| graphs.iter().map(move |(g, order, _)| (format!("B_B#{chunk}:{g}"), *order))).collect();
    let plant: Vec<(&str, &str)> = plant.iter().map(|(at, order)| (at.as_str(), *order)).collect();
    let w = world(&[("B_B", 0, rows.len())], 5, &plant, &operations(5.0, 0.0, ""));
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let mut open = Vec::new();
    for (chunk, (graphs, processes)) in rows.iter().enumerate() {
        let p = w.pack("B_B", &format!("c{chunk}"));
        let place = |id: &String| p.index.graphs.iter().position(|g| g.id == *id).unwrap();
        let (mut told, mut sealed, mut cuts) = (Vec::new(), Vec::new(), 0);
        for e in session(&p) {
            match e {
                Event::Process { graphs, .. } => told.push(graphs.iter().map(place).collect::<Vec<_>>()),
                Event::Sealed { graph, .. } => sealed.push(place(&graph)),
                Event::Cut { graph, .. } => {
                    assert_eq!(place(&graph), 2, "chunk {chunk}: the graph behind is not charged");
                    cuts += 1;
                }
                _ => {}
            }
        }
        assert_eq!(told, *processes, "chunk {chunk}");
        let state = |at: usize| graphs.iter().find(|(g, ..)| *g == at).map_or(Ok, |(.., state)| *state);
        let crashed = (0..5).any(|g| state(g) == Crashed);
        assert_eq!(cuts, if crashed { 3 } else { 0 }, "chunk {chunk}");
        assert_eq!(sealed, (0..5).filter(|g| state(*g) != Crashed).collect::<Vec<_>>(), "chunk {chunk}: every other graph once, in order");
        for (at, g) in p.index.graphs.iter().enumerate() {
            assert_eq!((g.state, g.attempts), (state(at), if state(at) == Crashed { 3 } else { 1 }), "chunk {chunk}, graph {at}");
            let (word, reason) = match g.state {
                Refused => ("refused", " (ordered)"),
                Failed => ("failed", " (ordered)"),
                Crashed => ("crashed", ""),
                _ => continue,
            };
            open.push(format!("B_B\tB_B#{chunk}: {} is {word}{reason}, and no cut closes it", g.id));
        }
    }
    let c = w.gate("gate", &[], None);
    let mut why: Vec<String> = c.why.into_iter().filter(|r| r.ends_with("no cut closes it")).collect();
    why.sort();
    open.sort();
    assert_eq!((c.verdict.accepted, open.len(), why), (false, 16, open));
}

#[test]
fn a_graph_slow_only_behind_others_runs_again_alone_and_a_class_can_have_a_process_per_graph() {
    let plant = [("B_B#0:2", "slow_in_company 60"), ("H_H#0:2", "slow_in_company 60"), ("H_H#0:3", "needs 60")];
    let w = world(&[("B_B", 0, 1), ("H_H", 0, 1)], 5, &plant, &operations(1.0, 0.0, "[backend.graphs_per_process_of]\nH_H = 1\n"));
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let p = w.pack("B_B", "c0");
    assert!(p.index.graphs.iter().all(|g| g.state == GraphState::Ok));
    let processes = |p: &Pack| -> Vec<Vec<usize>> {
        let at = |id: &String| p.index.graphs.iter().position(|g| g.id == *id).unwrap();
        session(p).iter().filter_map(|e| match e { Event::Process { graphs, .. } => Some(graphs.iter().map(at).collect()), _ => None }).collect()
    };
    // the rest goes on in a new process, then the slow one alone
    assert_eq!(processes(&p), [vec![0, 1, 2, 3, 4], vec![3, 4], vec![2]]);
    let again = gammaloop_renorm::packed::unit::run_again(&p).unwrap();
    assert_eq!(again.len(), 1);
    let runs = &again[&p.index.graphs[2].id];
    assert_eq!((runs[0]["end"].as_str(), runs[1]["end"].as_str()), (Some("timed_out"), Some("ok")));
    assert!(runs[0]["seconds"].as_f64().unwrap() >= 0.8 && runs[1]["seconds"].as_f64().unwrap() < 0.5, "both times are kept: {runs:?}");
    // a process per graph: nothing is behind another graph; at an equal limit a graph cut alone is open at once
    let p = w.pack("H_H", "c0");
    assert_eq!(processes(&p), [vec![0], vec![1], vec![2], vec![3], vec![4]]);
    assert_eq!((graph(&p, 2).state, graph(&p, 3).state, graph(&p, 3).attempts), (GraphState::Ok, GraphState::TimedOut, 1));
}

#[test]
fn a_killed_driver_loses_only_the_graph_in_flight() {
    let plant: Vec<(String, String)> = (0..12).map(|g| (format!("B_B#0:{g}"), "needs 0.3".to_owned())).collect();
    let plant: Vec<(&str, &str)> = plant.iter().map(|(a, b)| (a.as_str(), b.as_str())).collect();
    let w = world(&[("B_B", 0, 1)], 12, &plant, &operations(5.0, 0.0, ""));
    let mut d = w.spawn();
    let runs = || std::fs::read_dir(w.run.join("work/B_B")).ok().and_then(|mut r| r.next()).map(|e| e.unwrap().path().join("session/runs"));
    let sealed = || {
        let Some(dir) = runs() else { return 0 };
        let Ok(rd) = std::fs::read_dir(dir) else { return 0 };
        rd.filter(|e| std::fs::read_to_string(e.as_ref().unwrap().path().join("records.jsonl.journal")).is_ok_and(|t| t.contains("finished"))).count()
    };
    wait_for("four sealed graphs", 20, || sealed() >= 4);
    d.kill().unwrap();
    d.wait().unwrap();
    std::thread::sleep(Duration::from_millis(500));
    let before = sealed();
    assert!((4..12).contains(&before));
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let p = w.pack("B_B", "c0");
    assert!(p.index.graphs.iter().all(|g| g.state == GraphState::Ok));
    assert_eq!(seals(&p).len(), 12);
    assert!(seals(&p).values().all(|n| *n == 1));
    let e = session(&p);
    assert_eq!(e.iter().filter(|e| matches!(e, Event::Open { .. })).count(), 2);
    // at most the one graph in flight was begun twice
    assert!(p.index.graphs.iter().filter(|g| g.attempts > 1).count() <= 1);
    let second: Vec<usize> = e.iter().filter_map(|e| match e { Event::Process { graphs, .. } => Some(graphs.len()), _ => None }).collect();
    assert_eq!(second, [12, 12 - before]);
}

#[test]
fn a_stop_flag_drains_the_workers_and_the_next_drive_goes_on() {
    let plant: Vec<(String, String)> = (0..20).map(|g| (format!("B_B#{}:{}", g / 10, g % 10), "needs 0.4".to_owned())).collect();
    let plant: Vec<(&str, &str)> = plant.iter().map(|(a, b)| (a.as_str(), b.as_str())).collect();
    let flags = tempfile::tempdir().unwrap();
    let flag = flags.path().join("PAUSE");
    let w = world(&[("B_B", 0, 2)], 10, &plant, &operations(5.0, 0.0, &format!("stop_flags = [\"{}\"]\n", flag.display())));
    let d = w.spawn();
    wait_for("the check of the first unit", 20, || w.run.join("start_checks").exists());
    std::thread::sleep(Duration::from_millis(900));
    std::fs::write(&flag, "").unwrap();
    let t0 = Instant::now();
    let o = d.wait_with_output().unwrap();
    assert_eq!(o.status.code(), Some(6), "{}", text(&o));
    assert!(t0.elapsed() < Duration::from_secs(8) && String::from_utf8_lossy(&o.stdout).contains("PAUSE"));
    // with the flag still there a drive starts nothing
    let starts = w.events("item_start").len();
    assert_eq!(w.drive().status.code(), Some(6));
    assert_eq!(w.events("item_start").len(), starts);
    std::fs::remove_file(&flag).unwrap();
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    for k in 0..2 {
        let p = w.pack("B_B", &format!("c{k}"));
        assert!(p.index.graphs.iter().all(|g| g.state == GraphState::Ok && g.attempts == 1), "a drain is no attempt");
        assert!(seals(&p).len() == 10 && seals(&p).values().all(|n| *n == 1));
    }
    let drained = |p: &Pack| session(p).iter().any(|e| matches!(e, Event::End { killed_for: Some(k), .. } if k.starts_with("drain")));
    assert!(drained(&w.pack("B_B", "c0")) || drained(&w.pack("B_B", "c1")));
}

#[test]
fn a_wait_flag_and_a_full_disk_hold_the_drive_without_a_failure() {
    let flags = tempfile::tempdir().unwrap();
    let flag = flags.path().join("DISK_HOLD");
    std::fs::write(&flag, "").unwrap();
    let w = world(&[("B_B", 0, 2)], 2, &[], &operations(5.0, 0.0, &format!("wait_flags = [\"{}\"]\n", flag.display())));
    let mut d = w.spawn();
    wait_for("the hold", 20, || w.run.join("events").exists() && !w.events("held").is_empty());
    std::thread::sleep(Duration::from_secs(1));
    assert!(w.events("item_start").is_empty() && d.try_wait().unwrap().is_none());
    std::fs::remove_file(&flag).unwrap();
    assert_eq!(d.wait_with_output().unwrap().status.code(), Some(0));
    assert_eq!((w.events("held").len(), w.events("released").len(), w.events("worker_failure").len()), (1, 1, 0));
    // no disk has this much space
    let w = world(&[("B_B", 0, 1)], 2, &[], &operations(5.0, 0.0, "min_free_gb = 1.0e12\n"));
    let d = w.spawn();
    wait_for("the hold", 20, || w.run.join("events").exists() && !w.events("held").is_empty());
    assert!(w.events("held")[0]["reason"].as_str().unwrap().contains("GB free"));
    std::fs::write(w.run.join("STOP"), "").unwrap();
    assert_eq!(d.wait_with_output().unwrap().status.code(), Some(6));
    assert!(w.events("item_start").is_empty());
}

#[test]
fn a_second_driver_is_refused_and_does_not_disturb_the_first() {
    let plant: Vec<(String, String)> = (0..8).map(|g| (format!("B_B#0:{g}"), "needs 0.3".to_owned())).collect();
    let plant: Vec<(&str, &str)> = plant.iter().map(|(a, b)| (a.as_str(), b.as_str())).collect();
    let w = world(&[("B_B", 0, 1)], 8, &plant, &operations(5.0, 0.0, ""));
    let d = w.spawn();
    wait_for("the check of the first unit", 20, || w.run.join("start_checks").exists());
    let second = w.drive();
    assert_eq!(second.status.code(), Some(1));
    assert!(text(&second).contains("another driver runs node 0"), "{}", text(&second));
    assert_eq!(d.wait_with_output().unwrap().status.code(), Some(0));
    let p = w.pack("B_B", "c0");
    assert_eq!(session(&p).iter().filter(|e| matches!(e, Event::Process { .. })).count(), 1, "one process, undisturbed");
    assert_eq!(w.events("drive_start").len(), 1);
}

#[test]
fn a_wrong_external_space_stops_the_drive_before_a_second_unit_of_the_stage() {
    let w = world(&[("B_gh_B", 1, 6)], 3, &[("B_gh_B#0:0", "space")], &operations(5.0, 0.0, ""));
    let o = w.drive();
    assert_eq!(o.status.code(), Some(4), "{}", text(&o));
    assert!(text(&o).contains("start check gh1") || text(&o).contains("WrongSetting"), "{}", text(&o));
    assert_eq!(w.events("item_start").len(), 1, "one unit of the stage was started");
    let dir = first_dir(&w.run.join("start_checks"));
    let v: Value = serde_json::from_slice(&std::fs::read(first_file(&dir)).unwrap()).unwrap();
    assert_eq!((v["equal"].as_bool(), v["planned"]["external_space"].as_str(), v["used"]["external_space"].as_str()), (Some(false), Some("four_dimensional"), Some("d_dimensional")));
    assert!(!w.run.join("packs").exists(), "no pack of a wrong setting");
}

#[test]
fn a_flagged_record_stops_its_class_at_once_and_the_others_go_on() {
    let mut plant = vec![("B_B#1:2".to_owned(), "flag".to_owned()), ("H_H#0:1".to_owned(), "flagged".to_owned())];
    plant.extend((0..40).filter(|i| *i != 12).map(|i| (format!("B_B#{}:{}", i / 10, i % 10), "needs 0.3".to_owned())));
    let plant: Vec<(&str, &str)> = plant.iter().map(|(a, b)| (a.as_str(), b.as_str())).collect();
    let w = world(&[("B_B", 0, 40), ("H_H", 0, 2)], 10, &plant, &operations(5.0, 0.0, ""));
    let o = w.drive();
    assert_eq!(o.status.code(), Some(5), "{}", text(&o));
    let stop = w.run.join("class_stops/B_B.json");
    let v: Value = serde_json::from_slice(&std::fs::read(&stop).unwrap()).unwrap();
    assert_eq!((v["unit"].as_str(), v["graph"].as_str()), (Some("B_B#1"), Some("B_B-00001002")));
    assert_eq!(w.events("class_stopped").len(), 1);
    // at most the units that ran beside it were begun; the other class is computed, with the graph that needs a proof named
    let begun = w.events("item_start").iter().filter(|e| e["item"].as_str().unwrap().contains("B_B")).count();
    assert!(begun <= 6, "{begun} units of the stopped class");
    assert!(!w.run.join("packs/B_B/c1.pack.zst").exists() && w.run.join("packs/H_H/c1.pack.zst").is_file());
    assert_eq!(w.events("worker_failure").len(), 0);
    let account = w.account();
    let stage = &account.stages["standin"];
    assert_eq!((stage.sealed_classes, stage.sealed_graphs, stage.complete, stage.graphs_flagged, stage.incomplete), (2, 420, 1, 1, 1));
    assert_eq!(account.flagged["H_H"].keys().collect::<Vec<_>>(), ["H_H-00000001"]);
    assert!(account.open["B_B"].iter().all(|r| r.contains("class stopped by graph")), "{account:?}");
    // another drive starts nothing of the class
    let starts = |w: &World| w.events("item_start").len();
    let before = starts(&w);
    assert_eq!(w.drive().status.code(), Some(5));
    assert_eq!(starts(&w), before);
}

fn first_dir(dir: &Path) -> PathBuf {
    std::fs::read_dir(dir).unwrap().map(|e| e.unwrap().path()).find(|p| p.is_dir()).unwrap()
}

/// A class whose control graph is not the first of its unit: its id decides, so a name is looked for.
fn class_with_control() -> (String, usize, usize) {
    for c in ["A", "B", "C", "D", "E", "F", "G", "H"] {
        let name = format!("{c}_{c}");
        let w = world(&[(&name, 0, 2)], 6, &[], &operations(5.0, 0.0, ""));
        let at: Vec<(usize, usize)> = w.index.units[&name].iter().flat_map(|u| u.control.iter().map(|g| (u.unit, *g))).collect();
        if at.len() == 1 && at[0].1 > 0 {
            return (name, at[0].0, at[0].1);
        }
    }
    panic!("no such class");
}

#[test]
fn a_control_graph_is_computed_alone_and_compared_by_bytes_then_by_value() {
    let (class, unit, place) = class_with_control();
    let key = format!("{class}#{unit}:{place}");
    for (words, result) in [("", "equal"), ("spelling", "equal_by_value")] {
        let plant: Vec<(&str, &str)> = if words.is_empty() { vec![] } else { vec![(key.as_str(), words)] };
        let w = world(&[(&class, 0, 2)], 6, &plant, &operations(5.0, 0.0, ""));
        let o = w.drive();
        assert_eq!(o.status.code(), Some(0), "{}", text(&o));
        assert!(w.incomplete().is_empty(), "{:?}", w.incomplete());
        let p = w.pack(&class, "control0");
        let usage: Value = serde_json::from_slice(p.member("usage")).unwrap();
        assert_eq!(usage["control"].as_array().unwrap().len(), 1);
        assert_eq!(usage["control"][0]["compared"]["result"], result);
        assert_eq!(usage["control"][0]["pack_sha256"], w.pack(&class, &format!("c{unit}")).sha256);
        assert_eq!((graph(&p, 0).place, w.pack(&class, &format!("c{unit}")).index.graphs[place].place), (0, place));
        // the control ran after the unit it compares with
        let ends: BTreeSet<String> = w.events("item_start").iter().map(|e| e["item"].as_str().unwrap().to_owned()).collect();
        assert_eq!(ends.len(), 3);
    }
    // the same value with another count beside it: no stop, and no pass either
    let w = world(&[(&class, 0, 2), ("X_X", 0, 1)], 6, &[(&key, "account")], &operations(5.0, 0.0, "")).twice();
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    assert_eq!(w.incomplete().keys().collect::<Vec<_>>(), [&class]);
    let c = w.gate("other_account", &[], None);
    let id = format!("{class}-{unit:05}{place:03}");
    assert_eq!((c.verdict.accepted, c.verdict.passed), (false, 1), "{:?}", c.why);
    let named = format!("{class}#control0: [NotEqual] {id}: two runs of it are no other value, another account (account: ");
    assert!(c.why.iter().any(|w| w.contains(&named)) && c.packs.iter().all(|p| p.starts_with("X_X\t")), "{:?}", c.why);
    let w = world(&[(&class, 0, 2)], 6, &[(&key, "differ")], &operations(5.0, 0.0, ""));
    let o = w.drive();
    assert_eq!(o.status.code(), Some(4), "{}", text(&o));
    assert!(text(&o).contains("ControlDiffers"), "{}", text(&o));
    assert!(w.run.join(format!("packs/{class}/control0.pack.zst")).is_file(), "the evidence stays");
}

#[test]
fn a_lost_result_takes_the_pack_over_and_a_damaged_pack_is_computed_again() {
    let w = world(&[("B_B", 0, 1)], 3, &[], &operations(5.0, 0.0, ""));
    assert_eq!(w.drive().status.code(), Some(0));
    let pack = w.run.join("packs/B_B/c0.pack.zst");
    let bytes = std::fs::read(&pack).unwrap();
    let result = || {
        let mut found = Vec::new();
        let mut stack = vec![w.run.join("results")];
        while let Some(d) = stack.pop() {
            for e in std::fs::read_dir(d).unwrap() {
                let p = e.unwrap().path();
                if p.is_dir() { stack.push(p) } else { found.push(p) }
            }
        }
        found
    };
    for p in result() {
        std::fs::remove_file(p).unwrap();
    }
    let _ = std::fs::remove_dir_all(w.run.join("merged"));
    assert_eq!(w.drive().status.code(), Some(0));
    assert_eq!(std::fs::read(&pack).unwrap(), bytes, "taken over, not computed again");
    for p in result() {
        std::fs::remove_file(p).unwrap();
    }
    let _ = std::fs::remove_dir_all(w.run.join("merged"));
    let mut bad = bytes.clone();
    bad[40] ^= 1;
    std::fs::write(&pack, &bad).unwrap();
    assert_eq!(w.drive().status.code(), Some(0));
    assert!(Pack::read(&pack).is_ok());
    let aside = std::fs::read_dir(w.run.join("packs/B_B")).unwrap().filter(|e| e.as_ref().unwrap().file_name().to_string_lossy().contains("aside")).count();
    assert_eq!(aside, 1, "the damaged pack is kept");
}

#[test]
fn the_gate_judges_the_packs_and_nothing_else() {
    use gammaloop_renorm::packed::container::{PackParts, write_proven};
    let w = world(&[("B_B", 0, 3), ("B_gh_B", 1, 2), ("gh_E", 0, 0)], 4, &[], &operations(5.0, 0.0, "")).twice();
    let gate = |name: &str| w.gate(name, &[], None);
    let bad_units = |c: &Closed| -> Vec<String> { c.units.iter().filter(|l| !l.contains("\tgood\t")).cloned().collect() };
    assert_eq!(w.drive().status.code(), Some(0));
    let c = gate("clean");
    let v = &c.verdict;
    assert!(v.accepted, "{v:?}");
    // what it was judged by, and from which files
    let r = &v.runs[0];
    assert_eq!(r.inputs["packed_index"], sha256_file(&w.root.join(INDEX_FILE)).unwrap());
    assert!(r.judged_by.keys().eq(["checkers", COMPARE_TOOL]) && r.same_host.len() == 2, "{r:?}");
    assert_eq!(v.sealed_graphs.as_ref().map(|s| (s.chunks, s.seal_sha256.as_str())), Some((5, w.index.seal_sha256.as_str())));
    // without the check of the sealed graphs nothing is accepted
    let trial = w.gate_by("no_check", &[], None, false, None).verdict;
    assert_eq!((trial.accepted, trial.passed, trial.sealed_graphs), (false, 2, None));
    assert!(trial.trial.unwrap().contains("no check of the sealed graphs"));
    let planned = v.runs[0].units[&Found::Good];
    assert!(planned >= 7 && v.runs[0].units.values().sum::<usize>() == planned, "five chunks and a control unit of each class");
    assert_eq!((v.passed, v.empty, v.runs[0].seal_sha256.as_str(), c.packs.len()), (2, 1, w.index.seal_sha256.as_str(), 5));
    // without the run's result files, marks and account: the same verdict
    for d in ["results", "merged", "claims"] {
        let _ = std::fs::rename(w.run.join(d), w.root.join(d));
    }
    let v = gate("packs_alone").verdict;
    assert_eq!((v.accepted, v.runs[0].units[&Found::Good]), (true, planned), "{v:?}");
    assert_eq!(v.clean, BTreeMap::from([("B_B".to_owned(), 12), ("B_gh_B".to_owned(), 8)]));
    // a class without any pack is named, with no clean graph
    std::fs::rename(w.run.join("packs/B_gh_B"), w.root.join("B_gh_B")).unwrap();
    let v = gate("no_pack").verdict;
    assert_eq!((v.passed, &v.clean), (1, &BTreeMap::from([("B_B".to_owned(), 12), ("B_gh_B".to_owned(), 0)])));
    std::fs::rename(w.root.join("B_gh_B"), w.run.join("packs/B_gh_B")).unwrap();
    let pack = |c: &str| w.run.join("packs").join(c);
    let keep = |c: &str| std::fs::read(pack(c)).unwrap();
    // a byte changed
    let good = keep("B_B/c1.pack.zst");
    let mut bad = good.clone();
    bad[50] ^= 1;
    std::fs::write(pack("B_B/c1.pack.zst"), &bad).unwrap();
    let c = gate("byte");
    let v = &c.verdict;
    assert_eq!((v.accepted, v.passed, v.runs[0].units[&Found::Refused]), (false, 1, 1), "{v:?}");
    assert!(bad_units(&c)[0].starts_with("B_B#1\trefused") && c.why[0].starts_with("B_B\tB_B#1: "), "{:?}", c.why);
    assert!(c.packs.len() == 2 && c.packs.iter().all(|p| p.starts_with("B_gh_B\t")), "{:?}", c.packs);
    // the whole pack of another unit
    std::fs::write(pack("B_B/c1.pack.zst"), keep("B_B/c2.pack.zst")).unwrap();
    let c = gate("exchanged");
    assert!(bad_units(&c)[0].contains("PackNotTheUnit") && c.why[0].contains("PackNotTheUnit"), "{:?}", c.why);
    // no pack
    std::fs::remove_file(pack("B_B/c1.pack.zst")).unwrap();
    let c = gate("absent");
    assert_eq!((c.verdict.accepted, c.verdict.runs[0].units[&Found::Absent]), (false, 1));
    assert_eq!(c.why[0], "B_B\tB_B#1: no pack");
    assert!(c.packs.iter().all(|p| p.starts_with("B_gh_B\t")) && c.packs.len() == 2, "{:?}", c.packs);
    std::fs::write(pack("B_B/c1.pack.zst"), &good).unwrap();
    // a pack no unit has
    std::fs::write(pack("B_B/c9.pack.zst"), &good).unwrap();
    let v = gate("foreign").verdict;
    assert_eq!((v.accepted, &v.runs[0].foreign_packs), (false, &vec!["packs/B_B/c9.pack.zst".to_owned()]));
    // a check of the whole run that fails lets no class pass
    assert_eq!((v.passed, v.not_passed.keys().map(String::as_str).collect::<Vec<_>>()), (0, vec!["B_B", "B_gh_B"]));
    std::fs::remove_file(pack("B_B/c9.pack.zst")).unwrap();
    // a whole and consistent pack in which a record of another graph stands
    let p = Pack::read(&pack("B_B/c1.pack.zst")).unwrap();
    let i = &p.index;
    let mut members: BTreeMap<String, Vec<u8>> = i.members.iter().map(|m| (m.name.clone(), p.member(&m.name).to_vec())).collect();
    let records = String::from_utf8(members["records"].clone()).unwrap();
    members.insert("records".into(), records.replace("B_B-00001001", "B_B-00001002").into_bytes());
    let parts = PackParts {
        unit: i.unit.clone(),
        class: i.class.clone(),
        chunk: i.chunk,
        repair: i.repair,
        identity: i.identity.clone(),
        members,
        graphs: i.graphs.clone(),
    };
    std::fs::remove_file(pack("B_B/c1.pack.zst")).unwrap();
    write_proven(&pack("B_B/c1.pack.zst"), &parts).unwrap();
    let c = gate("records");
    assert_eq!((c.verdict.accepted, c.verdict.runs[0].units[&Found::Open]), (false, 1));
    assert_eq!(c.why[0], "B_B\tB_B#1: failed: every_record_is_its_graph_s");
    std::fs::write(pack("B_B/c1.pack.zst"), &good).unwrap();
    // a plan with a unit less
    let manifest = gammaloop_renorm::config::Layout::new(&w.run).manifest("standin");
    let was = std::fs::read_to_string(&manifest).unwrap();
    std::fs::write(&manifest, was.lines().filter(|l| !l.contains("B_B#2")).map(|l| format!("{l}\n")).collect::<String>()).unwrap();
    let v = gate("plan").verdict;
    let r = &v.runs[0];
    assert_eq!((v.accepted, r.units[&Found::Good], r.checks["the_plan_made_again_is_the_run_s"]), (false, planned, false));
    std::fs::write(&manifest, was).unwrap();
    assert!(gate("again").verdict.accepted);
    // the folder gets its name when all is in it: no other gate writes the same one, and a second decider that was withdrawn
    // ends the gate before there is one, though no graph here is held
    let refused = |name: &str, decider: &str, why: &str| {
        let out = w.run.parent().unwrap().join(name);
        let o = Command::new(BIN).args(["gate", "--second-decider", decider, "--run"]).arg(&w.run).arg("--out").arg(&out).output().unwrap();
        assert!(o.status.code() == Some(1) && text(&o).contains(why), "{name}: {}", text(&o));
        out
    };
    assert!(refused("again", DECIDER, "/again exists").join("verdict.json").exists());
    assert!(!w.run.parent().unwrap().join("again.part").exists());
    std::fs::create_dir(w.run.parent().unwrap().join("begun.part")).unwrap();
    assert!(!refused("begun", DECIDER, "begun.part").exists());
    let out = refused("withdrawn", "25ef4dda90e43ec2be5128ed7c2844005b0f4edcec1cf834fe5584b9cb1547a1", "[Withdrawn]");
    assert!(!out.exists() && !out.with_extension("part").exists());
}

#[test]
fn the_gate_binds_a_control_comparison_to_two_runs() {
    use gammaloop_renorm::packed::container::{PackParts, Span, write_proven};
    const STANDS: usize = 14;
    // of a class with one graph it is the control sample
    let (class, unit, place) = ("B_B", 0, 0);
    let w = world(&[(class, 0, 1)], 1, &[], &operations(5.0, 0.0, ""));
    assert_eq!(w.drive().status.code(), Some(0));
    let (control, main) = (w.pack(class, "control0"), w.pack(class, "c0"));
    let id = &main.index.graphs[place].id;
    // both runs by unit, pack, journal, node and time
    let rows = |name: &str| -> Vec<Vec<String>> {
        let table = std::fs::read_to_string(w.run.parent().unwrap().join(name).join("run0/control_pairs.tsv")).unwrap();
        table.lines().skip(1).map(|l| l.split('\t').map(str::to_owned).collect()).collect()
    };
    assert!(w.gate("two_runs", &[], None).verdict.accepted);
    let table = rows("two_runs");
    let [row] = &table[..] else { panic!("{table:?}") };
    assert_eq!((&row[1], &row[2], &row[3]), (id, &format!("{class}#{unit}"), &main.sha256));
    assert_eq!((&row[7], &row[8], row[STANDS].as_str()), (&format!("{class}#control0"), &control.sha256, "yes"));
    // by the gate itself; both ran here
    assert_eq!((row[12].as_str(), row[13].as_str()), ("equal", "yes"));
    assert!(row[4] != row[9] && row.iter().all(|c| !c.is_empty()), "{row:?}");

    let path = w.run.join(format!("packs/{class}/control0.pack.zst"));
    let good = std::fs::read(&path).unwrap();
    let rewritten = |name: &str, change: &dyn Fn(&mut PackParts)| -> Vec<String> {
        let mut parts = parts_of(&control);
        change(&mut parts);
        std::fs::remove_file(&path).unwrap();
        write_proven(&path, &parts).unwrap();
        let c = w.gate(name, &[], None);
        assert!(!c.verdict.accepted && c.packs.is_empty(), "{name}: {:?}", c.why);
        c.why
    };
    // the run of the main pack in the place of the control's own
    let why = rewritten("one_run", &|p| {
        let g = &main.index.graphs[place];
        for (member, span) in [("records", g.records.unwrap()), ("journals", g.journal.unwrap())] {
            p.members.insert(member.into(), main.span(member, span).unwrap().to_vec());
        }
        (p.graphs[0].records, p.graphs[0].journal) = (g.records.map(|s| Span(0, s.1)), g.journal.map(|s| Span(0, s.1)));
    });
    assert!(why.len() == 2 && why[0].contains(&format!("{class}#control0: the control graph {id}: one run on both sides")), "{why:?}");
    assert!(why[1].contains(&format!("[ComputeAgain] {id}: computed here")), "{why:?}");
    assert!(rows("one_run")[0][STANDS].starts_with("one run on both sides"));
    // another text of the one record, as long as it was, with the digest of it in the journal
    fn other_record(p: &mut PackParts, change: impl FnOnce(&str) -> String) {
        let text = |p: &PackParts, m: &str| String::from_utf8(p.members[m].clone()).unwrap();
        let (was, journal) = (text(p, "records"), text(p, "journals"));
        let now = change(&was);
        assert!(now != was && now.len() == was.len());
        p.members.insert("journals".into(), journal.replace(&sha256_hex(was.as_bytes()), &sha256_hex(now.as_bytes())).into_bytes());
        p.members.insert("records".into(), now.into_bytes());
    }
    // the worker called them equal, and the records in the two packs are not
    let why = rewritten("other_value", &|p| {
        other_record(p, |text| {
            let at = text.find("\"(0,1)\":").unwrap() + "\"(0,1)\":".len();
            let end = at + text[at..].find(',').unwrap();
            let other: String = text[at..end].chars().map(|c| if c == '1' { '2' } else if c.is_ascii_digit() { '1' } else { c }).collect();
            [&text[..at], &other, &text[end..]].concat()
        });
    });
    assert!(why.len() == 2 && why[0].contains(&format!("the control graph {id}: [NotEqual] for the gate its two records are different")), "{why:?}");
    // every line of the session and of the journal is needed, once and as it was
    let member = |p: &mut PackParts, name: &str, change: &dyn Fn(&str) -> String| {
        let was = String::from_utf8(p.members[name].clone()).unwrap();
        let now: String = was.lines().map(change).collect();
        assert_ne!(now, was, "{name}");
        p.members.insert(name.into(), now.into_bytes());
    };
    let of = |l: &str, event: &str| l.contains(&format!("\"event\":\"{event}\""));
    let without = |events: &'static [&'static str]| move |l: &str| if events.iter().any(|e| of(l, e)) { String::new() } else { format!("{l}\n") };
    let twice = |event: &'static str| move |l: &str| format!("{l}\n").repeat(1 + usize::from(of(l, event)));
    let instead = |was: &'static str, now: &'static str| move |l: &str| format!("{}\n", l.replace(was, now));
    let doubtful: [(&str, &str, &dyn Fn(&str) -> String, &str); 8] = [
        ("no_end", "session", &without(&["end"]), "0 ends are told, not one"),
        ("no_seal_and_no_end", "session", &without(&["sealed", "end"]), "does not tell of the run of its value"),
        ("no_start", "session", &without(&["process"]), "0 starts are told"),
        ("two_starts", "session", &twice("process"), "2 starts are told"),
        ("two_ends", "session", &twice("end"), "2 ends are told, not one"),
        ("bad_exit", "session", &instead("\"rc\":0", "\"rc\":3"), "did not end by itself with 0 (code 3, signal none)"),
        ("killed", "session", &instead("\"killed_for\":null", "\"killed_for\":\"stop\""), "ended for stop"),
        ("inner_retry", "journals", &instead("\"attempts\":1", "\"attempts\":2"), "done with attempts 2, not 1"),
    ];
    for (name, file, change, says) in doubtful {
        let why = rewritten(name, &|p| member(p, file, change));
        assert!(why.iter().any(|w| w.contains("#control0: ") && w.contains("[DoubtfulControl]") && w.contains(says)), "{name}: {why:?}");
    }
    // no pack of the unit: the next drive makes it again
    for d in ["results", "merged", "claims"] {
        let _ = std::fs::remove_dir_all(w.run.join(d));
    }
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let aside = || std::fs::read_dir(path.parent().unwrap()).unwrap().filter(|e| e.as_ref().unwrap().file_name().to_string_lossy().contains(".aside.")).count();
    assert!(aside() == 1 && w.gate("made_again", &[], None).verdict.accepted);
    // the control's record is another graph's
    let why = rewritten("another_graph", &|p| other_record(p, |text| text.replace(id.as_str(), &"x".repeat(id.len()))));
    assert_eq!(why.iter().filter(|w| w.contains("#control0: failed: every_record_is_its_graph_s")).count(), 1, "{why:?}");
    let usage = |change: &dyn Fn(&mut Value)| {
        let mut u: Value = serde_json::from_slice(control.member("usage")).unwrap();
        change(&mut u);
        format!("{u}\n").into_bytes()
    };
    // a line of the session that was thrown away, or nothing about any
    for (name, change) in [("a_line_lost", &(|u: &mut Value| u["rejected_lines"] = json!(1)) as &dyn Fn(&mut Value)), ("lines_not_counted", &|u| drop(u.as_object_mut().unwrap().remove("rejected_lines")))] {
        let why = rewritten(name, &|p| drop(p.members.insert("usage".into(), usage(change))));
        assert!(why.iter().any(|w| w.contains("#control0: ") && w.contains("[SessionNotWhole]")), "{name}: {why:?}");
    }
    type Change<'a> = &'a dyn Fn(&mut Value);
    let plants: [(&str, Change, &str); 5] = [
        ("another_pack", &|c| c[0]["pack_sha256"] = json!("0".repeat(64)), "it was compared with the pack 000"),
        ("another_chunk", &|c| c[0]["unit"] = json!(1 - unit), "ComparisonNotTheUnits"),
        ("no_pack", &|c| drop(c[0].as_object_mut().unwrap().remove("pack_sha256")), "is called equal without two runs"),
        ("twice", &|c| *c = json!([c[0], c[0]]), "ComparisonNotTheUnits"),
        ("no_line", &|c| *c = json!([]), "was not compared"),
    ];
    for (name, change, wanted) in plants {
        let why = rewritten(name, &|p| drop(p.members.insert("usage".into(), usage(&|u| change(&mut u["control"])))));
        assert!(why.iter().any(|w| w.contains(wanted)), "{name}: {why:?}");
    }
    std::fs::write(&path, &good).unwrap();
    assert!(w.gate("restored", &[], None).verdict.accepted);
}

/// A run over some of the units is for looking: the gate says so and gives no verdict.
#[test]
fn a_part_of_the_units_gets_no_verdict() {
    let w = world(&[("B_B", 0, 2)], 4, &[], &operations(5.0, 0.0, ""));
    let (part, config) = (w.root.join("units.txt"), w.run.join("config.toml"));
    std::fs::write(&part, "B_B#1\n").unwrap();
    let given = std::fs::read_to_string(&config).unwrap();
    std::fs::write(&config, given.replace("[inputs]\n", &format!("[inputs]\nunits = \"{}\"\n", part.display()))).unwrap();
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    assert_eq!(w.pack("B_B", "c1").index.graphs.len(), 4);
    let out = w.root.join("no_verdict");
    let o = Command::new(BIN).args(["gate", "--run"]).arg(&w.run).arg("--out").arg(&out).output().unwrap();
    assert!(o.status.code() == Some(1) && text(&o).contains("[PartOfTheUnits]") && !out.join("verdict.json").exists(), "{}", text(&o));
}

/// The run input `name` = `path`, written into the run's configuration.
fn with_input(run: &Path, name: &str, path: &Path) {
    let config = run.join("config.toml");
    let text = std::fs::read_to_string(&config).unwrap();
    std::fs::write(&config, text.replace("[inputs]\n", &format!("[inputs]\n{name} = \"{}\"\n", path.display()))).unwrap();
}

/// A graph that the route does not compute, though it is in the sealed input: its unit has no pack and no engine process.
#[test]
fn a_graph_without_a_place_in_the_run_is_refused_before_it_is_computed() {
    let w = world(&[("B_B", 0, 3)], 4, &[("B_B#1:2", "foreign")], &operations(5.0, 0.0, ""));
    let o = w.drive();
    assert_eq!(o.status.code(), Some(5), "{}", text(&o));
    let events: String = std::fs::read_dir(w.run.join("events")).unwrap().map(|e| std::fs::read_to_string(e.unwrap().path()).unwrap()).collect();
    assert!(events.lines().any(|l| l.contains("B_B#1") && l.contains("[ForeignGraph] B_B-00001002")), "{events}");
    assert_eq!(w.incomplete().keys().collect::<Vec<_>>(), ["B_B"]);
    assert!(!w.run.join("packs/B_B/c1.pack.zst").exists() && w.run.join("packs/B_B/c2.pack.zst").is_file());
    let begun = |stem: &str| w.run.join("work/B_B").read_dir().unwrap().any(|e| e.unwrap().file_name().to_str().unwrap().starts_with(stem));
    assert!(!begun("c1-"), "nothing of the unit is staged");
}

/// One item that can never be kept, beside others that go on well: it ends the drive by its name after the number of tries
/// that bounds the workers' failures.
#[test]
fn an_item_that_is_never_kept_ends_the_drive_by_name() {
    // of another ghost number: the start check of a stage holds its other units back
    let slow: Vec<(String, String)> = (0..400).map(|i| (format!("C_gh_C#{i}:0"), "needs 0.2".to_owned())).collect();
    let slow: Vec<(&str, &str)> = slow.iter().map(|(a, b)| (a.as_str(), b.as_str())).collect();
    let w = world(&[("B_B", 0, 1), ("C_gh_C", 1, 400)], 1, &slow, &operations(5.0, 0.0, ""));
    // no folder of the class's packs can be made: the host's fault, not the unit's
    std::fs::create_dir(w.run.join("packs")).unwrap();
    std::fs::write(w.run.join("packs/B_B"), "").unwrap();
    let o = w.drive();
    assert!(o.status.code() != Some(0), "{}", text(&o));
    assert!(text(&o).contains("5 tries without a result that could be kept"), "{}", text(&o));
    let done = w.events("item_done").len();
    assert!((1..400).contains(&done), "{done} items beside it");
}

/// The diagnosis of a unit with a failed check that is still owed when its class is stopped: it is ended by name.
#[test]
fn a_stopped_class_waits_for_no_diagnosis() {
    let w = world(&[("B_B", 0, 2), ("H_H", 0, 1)], 4, &[("B_B#1:0", "refuse")], &operations(5.0, 0.0, ""));
    assert_eq!(w.drive().status.code(), Some(0));
    let diagnosis = gammaloop_renorm::config::Layout::new(&w.run).mark("standin", "diagnosis", "B_B#1");
    std::fs::remove_file(&diagnosis).unwrap();
    std::fs::remove_dir_all(w.run.join("merged/standin")).unwrap();
    std::fs::create_dir_all(w.run.join("class_stops")).unwrap();
    std::fs::write(w.run.join("class_stops/B_B.json"), json!({"unit": "B_B#1", "graph": "g", "why": "planted"}).to_string()).unwrap();
    let mut child = w.spawn();
    wait_for("the end of the drive", 50, || child.try_wait().unwrap().is_some());
    let v: Value = serde_json::from_slice(&std::fs::read(&diagnosis).unwrap()).unwrap();
    assert!(v["agree"] == false && v["diagnosis"].as_str().unwrap().starts_with("not made: "), "{v}");
}

/// The key that asks for the checker `graph`; it stands before the tables of [`operations`].
const ASKS: &str = "checkers = [\"graph\"]\n";

#[test]
fn a_class_passes_only_with_the_answer_of_the_checker_to_every_pack() {
    let plant = [("B_gh_B#1:2", "flagged"), ("H_H#0:1", "refuse")];
    let w = world(&[("B_B", 0, 2), ("B_gh_B", 1, 2), ("H_H", 0, 1)], 4, &plant, &format!("{ASKS}{}", operations(5.0, 0.0, ""))).twice();
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    // the program must be named
    let o = Command::new(BIN).args(["gate", "--run"]).arg(&w.run).arg("--out").arg(w.root.join("x")).output().unwrap();
    assert!(o.status.code() == Some(1) && text(&o).contains("[Checkers]") && !w.root.join("x").exists(), "{}", text(&o));
    // nothing was answered
    let c = w.gate("none", &[], Some("p"));
    assert_eq!((c.verdict.passed, c.verdict.not_passed.len(), c.packs.len()), (0, 3, 0));
    assert_eq!(c.why.iter().filter(|r| r.ends_with("checker graph: no answer")).count(), 5, "{:?}", c.why);
    // all answered: the graph without a value keeps its class back
    w.answer("p");
    let c = w.gate("answered", &[], Some("p"));
    assert_eq!((c.verdict.accepted, c.verdict.passed), (false, 2), "{:?}", c.why);
    assert_eq!(c.why, ["H_H\tH_H#0: H_H-00000001 is refused (ordered), and no cut closes it"]);
    // the flagged graph passes by its proof and is not clean, the refused one has no record to be clean
    assert_eq!(c.verdict.clean, BTreeMap::from([("B_B".to_owned(), 8), ("B_gh_B".to_owned(), 7), ("H_H".to_owned(), 3)]));
    assert_eq!(c.verdict.checkers["graph"], checker("p"));
    assert_eq!(c.verdict.program_sha256, sha256_file(Path::new(BIN)).unwrap());
    // another program's answers, and answers with another table
    assert_eq!(w.gate("other_program", &[], Some("q")).verdict.passed, 0);
    for (name, given, code) in [("other_table", "graph=p,u", 2), ("no_table", "graph=p,none", 2), ("table_not_said", "graph=p", 1)] {
        let out = w.root.join(name);
        let o = Command::new(BIN).args(["gate", "--checker", given, "--run"]).arg(&w.run).arg("--out").arg(&out).output().unwrap();
        assert_eq!((o.status.code(), out.exists()), (Some(code), code == 2), "{name}: {}", text(&o));
        if code == 2 {
            let why = std::fs::read_to_string(out.join("not_passed.tsv")).unwrap();
            assert_eq!(why.lines().filter(|l| l.contains("an answer with another table of accepted runs: t, not ")).count(), 5, "{why}");
        }
    }
    // one bad answer: its class and no other
    let path = answer_path(&w.run, "graph", "B_gh_B", 1);
    let good: Answer = serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
    assert_eq!((good.checked, good.proofs.len()), (4, 1));
    let mut unproved = good.clone();
    unproved.proofs[0].proven = false;
    for (name, answer, why) in [
        ("missing", None, "no answer"),
        ("negative", Some(Answer { clean: false, clean_beside_held: false, ..good.clone() }), "a negative answer"),
        ("unproved", Some(unproved), "not proved to be empty"),
        ("of_nothing", Some(Answer { checked: 0, ..good.clone() }), "0 graphs checked"),
    ] {
        match &answer {
            Some(a) => write_answer(&w.run, "graph", a).unwrap(),
            None => std::fs::remove_file(&path).unwrap(),
        }
        let c = w.gate(name, &[], Some("p"));
        assert_eq!(c.verdict.passed, 1, "{name}: {:?}", c.why);
        let of_class: Vec<&String> = c.why.iter().filter(|r| r.starts_with("B_gh_B\t")).collect();
        assert!(of_class.len() == 1 && of_class[0].starts_with("B_gh_B\tB_gh_B#1: checker graph: ") && of_class[0].contains(why), "{name}: {:?}", c.why);
        assert!(c.packs.iter().all(|p| p.starts_with("B_B\t")), "{:?}", c.packs);
    }
    write_answer(&w.run, "graph", &good).unwrap();
    assert_eq!(w.gate("restored", &[], Some("p")).verdict.passed, 2);
}

/// The second decider the gates of these tests are told.
const DECIDER: &str = "decider";

#[test]
fn a_held_graph_is_computed_and_its_class_waits_for_the_second_decider() {
    let plant = [("B_gh_B#1:2", "held")];
    let w = world(&[("B_B", 0, 2), ("B_gh_B", 1, 2)], 4, &plant, &format!("{ASKS}{}", operations(5.0, 0.0, ""))).twice();
    assert_eq!(w.drive().status.code(), Some(0));
    w.answer("p");
    assert!(!w.run.join("class_stops").exists());
    assert_eq!(w.account().flagged["B_gh_B"].keys().collect::<Vec<_>>(), ["B_gh_B-00001002"]);
    let c = w.gate("none", &[], Some("p"));
    // the verdict stands for the files beside it, and so for every pack named there, and for the run's configuration
    let (dir, sha) = (w.run.parent().unwrap().join("none"), |p: PathBuf| gammaloop_renorm::fsutil::sha256_file(&p).unwrap());
    for f in ["passed_packs.tsv", "held_graphs.tsv", "held_groups.tsv", "run0/units.tsv"] {
        assert_eq!(c.verdict.files[f], sha(dir.join(f)), "{f}");
    }
    assert_eq!(c.verdict.runs[0].files["config.toml"], sha(w.run.join("config.toml")));
    assert!(!c.verdict.files.contains_key("verdict.json"));
    assert_eq!((c.verdict.passed, &c.why[..]), (1, &["B_gh_B\tB_gh_B#1: B_gh_B-00001002: [Held] no verdicts of the second decider".to_owned()][..]));
    let path = verdicts_path(&w.run, "B_gh_B");
    std::fs::create_dir_all(path.parent().unwrap()).unwrap();
    let head = json!({"decider": "second_decider", "decider_sha256": DECIDER, "header": true, "inputs": [], "schema": "zside/1", "tool": "zside", "tool_version": "0"});
    let group = held_of("B_gh_B-00001002", b"").groups.pop_first().unwrap();
    let mut line = serde_json::to_value(&group).unwrap();
    for (k, v) in [("schema", "zside/1"), ("graph", "B_gh_B-00001002"), ("decider", "second_decider"), ("decider_sha256", DECIDER), ("detail", "")] {
        line[k] = json!(v);
    }
    for (outcome, passed) in [("refused", 1), ("nonzero", 1), ("zero", 2)] {
        line["outcome"] = json!(outcome);
        std::fs::write(&path, format!("{head}\n{line}\n")).unwrap();
        let c = w.gate(outcome, &[], Some("p"));
        assert_eq!((c.verdict.passed, c.verdict.second_decider.as_deref()), (passed, Some(DECIDER)), "{:?}", c.why);
        assert_eq!(c.verdict.held, BTreeMap::from([("B_gh_B".to_owned(), BTreeMap::from([(State::OwnConstant, 1)]))]));
        assert_eq!(c.verdict.clean, BTreeMap::from([("B_B".to_owned(), 8), ("B_gh_B".to_owned(), 7)]));
        let table = std::fs::read_to_string(w.run.parent().unwrap().join(outcome).join("held_groups.tsv")).unwrap();
        let lines: Vec<&str> = table.lines().collect();
        assert!(lines.len() == 2 && lines[1].starts_with("B_gh_B\tB_gh_B-00001002\trecord\t"), "{table}");
        assert!(lines[1].contains(&format!("\t{}\t", group.terms_sha256)) && lines[1].contains(&format!("\town_constant\t{outcome}\t-\t")), "{table}");
    }
}

/// A run over the cut of `ids` out of the root of `w`, in the folder `dir`, not begun.
fn cut_of(w: &World, dir: &Path, ids: &[&str], settings: &Path, operations: &str) -> World {
    std::fs::create_dir(dir).unwrap();
    let seal = SealInput {
        path: w.root.join("SEAL.tsv"),
        sha256: w.index.seal_sha256.clone(),
        chunks: w.root.join("CHUNKS.tsv"),
        chunks_sha256: w.index.chunk_table_sha256.clone(),
    };
    let root = dir.join("root");
    std::fs::create_dir(&root).unwrap();
    let ids = ids.iter().map(|i| (*i).to_owned()).collect();
    let own = cut(&w.root.join("graphs"), &seal, &ids, 256, &root).unwrap();
    let index = build_index(&root, &own, None, 1).unwrap();
    run_over(dir, "run", root, index, &w.root.join("model.json"), settings, operations, 2)
}

/// [`cut_of`] in the folder `name`, with other limits, and driven.
fn repair(w: &World, name: &str, ids: &[&str], settings: &Path, operations: &str) -> World {
    let r = cut_of(w, &w.run.parent().unwrap().join(name), ids, settings, operations);
    let o = r.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    r
}

#[test]
fn an_open_graph_is_closed_by_a_cut_that_was_checked_itself() {
    // the open graph is the one of the control sample: neither has a value in the run, both have one in the cut
    let (class, unit, place) = class_with_control();
    let slow = format!("{class}-{unit:05}{place:03}");
    let key = format!("{class}#{unit}:{place}");
    // both passes of the run end at their limit
    let asks = |wall: f64| format!("{ASKS}{}", operations(wall, if wall < 3.0 { wall + 0.5 } else { 0.0 }, ""));
    let w = world(&[(&class, 0, 2), ("X_X", 0, 1)], 6, &[(&key, "needs 3"), ("X_X#0:1", "needs 0.6")], &asks(1.0)).twice();
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    w.answer("p");
    let c = w.gate("alone", &[], Some("p"));
    assert_eq!((c.verdict.accepted, c.verdict.passed), (false, 1));
    // what is clean and what is held are the graphs of the seal, but for the open one
    assert_eq!((&c.verdict.clean, c.verdict.held.len()), (&BTreeMap::from([(class.clone(), 11), ("X_X".to_owned(), 6)]), 0));
    assert_eq!(c.why, [format!("{class}\t{class}#{unit}: {slow} is timed_out, and no cut closes it")]);
    // the repair, with a chunk number of its own and a higher limit
    let settings = w.root.join("settings.toml");
    // a run and its cuts are judged by the same
    let unasked = repair(&w, "unasked", &[&slow], &settings, &operations(20.0, 0.0, ""));
    let out = w.root.join("judged_otherwise");
    let o = Command::new(BIN).args(["gate", "--checker", "graph=p,t", "--run"]).arg(&w.run).arg("--with").arg(&unasked.run).arg("--out").arg(&out).output().unwrap();
    assert!(o.status.code() == Some(1) && text(&o).contains("[JudgedOtherwise]") && text(&o).contains("checkers") && !out.exists(), "{}", text(&o));
    let r = repair(&w, "repair", &[&slow], &settings, &asks(20.0));
    assert_eq!((r.pack(&class, "c0").index.graphs.len(), r.pack(&class, "c0").index.graphs[0].state), (1, GraphState::Ok));
    let list = w.confirm("list.json", &[&slow], &[]);
    let c = w.gate_with("unchecked", &[&r], Some("p"), &list);
    assert_eq!((c.verdict.accepted, c.why.len()), (false, 1), "{:?}", c.why);
    assert!(c.why[0].ends_with("#0: checker graph: no answer") && c.why[0].contains("/repair/run: "), "{:?}", c.why);
    // the answer to the run's pack is none to the cut's
    let mut wrong = answer_for(&w.run, &w.index, &class, unit, &checker("p")).unwrap();
    wrong.chunk = 0;
    write_answer(&r.run, "graph", &wrong).unwrap();
    assert!(w.gate_with("wrong_answer", &[&r], Some("p"), &list).why.iter().any(|x| x.contains("another pack")));
    r.answer("p");
    // nobody confirmed the graph
    let c = w.gate("not_confirmed", &[&r], Some("p"));
    assert_eq!(c.why, [format!("{class}\t{slow} in {}: [NotConfirmed] no supplement names it", r.run.display())]);
    let c = w.gate_with("closed", &[&r], Some("p"), &list);
    assert_eq!((c.verdict.accepted, c.verdict.passed, c.verdict.runs.len()), (true, 2, 2), "{:?}", c.why);
    assert_eq!(c.verdict.clean[&class], 12);
    // the run and the cut both list the graph; its value and the comparison are the cut's
    let row = format!("{class}\t{slow}\t{}\tyes\t{}\t", r.run.display(), w.run.display());
    let of_it: Vec<&String> = c.second.iter().filter(|l| l.contains(&slow)).collect();
    assert!(of_it.len() == 2 && of_it[0].starts_with(&row) && c.second.len() == 19, "{:?}", c.second);
    // the cut as a run of its own: its class passes there, and nothing is accepted
    let alone = r.gate("the_cut_alone", &[], Some("p"));
    assert_eq!((alone.verdict.accepted, alone.verdict.passed, alone.packs.len()), (false, 1, 1), "{:?}", alone.why);
    assert!(alone.verdict.trial.as_ref().unwrap().contains(&w.index.seal_sha256), "{:?}", alone.verdict.trial);
    // the class's packs: its two chunks and the cut's one, beside the one of the other class
    assert_eq!((c.packs.len(), c.packs.iter().filter(|p| p.contains("/repair/run\t")).count()), (4, 1), "{:?}", c.packs);
    // a negative answer to the cut
    let good = answer_for(&r.run, &r.index, &class, 0, &checker("p")).unwrap();
    write_answer(&r.run, "graph", &Answer { clean: false, clean_beside_held: false, ..good.clone() }).unwrap();
    let c = w.gate_with("negative", &[&r], Some("p"), &list);
    assert!(!c.verdict.accepted && c.why.len() == 1 && c.why[0].ends_with("a negative answer"), "{:?}", c.why);
    write_answer(&r.run, "graph", &good).unwrap();
    // a value in two runs, equal as they are: of a graph that was not open, and of the open one by two cuts
    let done = format!("{class}-{:05}{place:03}", 1 - unit);
    let more = repair(&w, "more", &[&done], &settings, &asks(20.0));
    more.answer("p");
    let c = w.gate_with("twice", &[&r, &more], Some("p"), &list);
    assert!(c.why.len() == 1 && c.why[0].contains("[TwoValues]") && c.why[0].contains("in the run and in"), "{:?}", c.why);
    // the class would count one graph twice, and it does not pass
    assert_eq!((c.verdict.clean[&class], c.verdict.not_passed.contains_key(&class)), (13, true));
    // a graph that has its value in the run and none in the cut
    let none = repair(&w, "none", &["X_X-00000001"], &settings, &format!("{ASKS}{}", operations(0.3, 0.0, "")));
    let c = w.gate_with("not_open", &[&r, &none], Some("p"), &list);
    let named = format!("X_X\t[NotOpen] {} has the graph X_X-00000001, which is not open in the run", none.run.display());
    assert!(!c.verdict.accepted && c.why.contains(&named), "{:?}", c.why);
    // made with other settings; and by two cuts at once
    let others = w.root.join("other_settings.toml");
    std::fs::write(&others, "standin = false\n").unwrap();
    let other = repair(&w, "other", &[&slow], &others, &asks(20.0));
    other.answer("p");
    let c = w.gate_with("otherwise", &[&other], Some("p"), &list);
    assert!(c.why.len() == 1 && c.why[0].contains("[MadeOtherwise]") && c.why[0].contains("settings"), "{:?}", c.why);
    let c = w.gate_with("by_two", &[&r, &other], Some("p"), &list);
    assert!(c.why.len() == 1 && c.why[0].contains("[TwoValues]"), "{:?}", c.why);
    // a run that is no cut of this one
    let out = w.root.join("foreign");
    let o = Command::new(BIN).args(["gate", "--checker", "graph=p,t", "--run"]).arg(&r.run).arg("--with").arg(&w.run).arg("--out").arg(&out).output().unwrap();
    assert!(o.status.code() == Some(1) && text(&o).contains("NotACutOfTheRun") && !out.join("verdict.json").exists(), "{}", text(&o));
}

#[test]
fn the_index_of_the_inputs_reads_back() {
    let w = world(&[("B_B", 0, 2), ("B_gh_B", 1, 1)], 2, &[], &operations(5.0, 0.0, ""));
    assert_eq!(Index::read(&w.root.join(INDEX_FILE)).unwrap(), w.index);
}

/// A kit and a store as the jobs of a cluster have them.
struct Cluster {
    dir: tempfile::TempDir,
    kit: PathBuf,
    store: PathBuf,
    sha: String,
}

/// The tasks of [`cluster`]: a task holds two units, but for the last.
const TASKS: &str = "# task\tunit\n0\tB_B#0\n0\tB_B#1\n1\tB_B#2\n1\tB_gh_B#0\n2\tB_gh_B#1\n";

fn cluster(per_unit: usize, plant: &[(&str, &str)], operations: &str) -> Cluster {
    let dir = tempfile::tempdir().unwrap();
    let (kit, store) = (dir.path().join("kit"), dir.path().join("store"));
    make_inputs(&kit.join("root"), &classes(&[("B_B", 0, 3), ("B_gh_B", 1, 2)]), per_unit, &planted(plant), 4).unwrap();
    std::fs::create_dir(&store).unwrap();
    std::fs::create_dir(kit.join("bin")).unwrap();
    std::fs::copy(BIN, kit.join("bin/standin")).unwrap();
    std::fs::write(kit.join("units.tsv"), TASKS).unwrap();
    let config = format!(
        "[run]\nname = \"t\"\ntarget_chunk_s = 1.0\nmax_units_per_chunk = 1\n\
         [inputs]\npacked_index = \"root/{INDEX_FILE}\"\nmodel_file = \"root/model.json\"\nsettings = \"root/settings.toml\"\n\
         [workers]\nnuma = \"off\"\nmemory = \"none\"\n[stop_rule]\noff = \"a test\"\n\
         [backend]\nname = \"packed-standin\"\norder = 3\ngraphs_per_process = 256\n{operations}"
    );
    std::fs::write(kit.join("config.toml"), config).unwrap();
    let mut c = Cluster { dir, kit, store, sha: String::new() };
    c.seal(&["bin/standin", "config.toml", "root/model.json", &format!("root/{INDEX_FILE}"), "root/settings.toml", "units.tsv"]);
    c
}

impl Cluster {
    /// Seals the kit as it is and gives the store the same list.
    fn seal(&mut self, files: &[&str]) {
        let line = |f: &&str| format!("{}  {f}\n", gammaloop_renorm::fsutil::sha256_file(&self.kit.join(f)).unwrap());
        let text: String = files.iter().map(line).collect();
        std::fs::write(self.kit.join("SEALED"), &text).unwrap();
        std::fs::write(self.store.join("SEALED"), &text).unwrap();
        self.sha = gammaloop_renorm::fsutil::sha256_hex(text.as_bytes());
    }

    /// A job over `tasks` with its own copy of the kit.
    fn job(&self, job: &str, tasks: &str, more: &[&str]) -> Command {
        let own = (0..).map(|n| self.dir.path().join(format!("{job}.{n}"))).find(|p| !p.exists()).unwrap();
        std::fs::create_dir_all(own.join("bin")).unwrap();
        for f in ["bin/standin", "config.toml", "units.tsv", "SEALED"] {
            std::fs::copy(self.kit.join(f), own.join(f)).unwrap();
        }
        std::os::unix::fs::symlink(self.kit.join("root"), own.join("root")).unwrap();
        let mut c = Command::new(own.join("bin/standin"));
        c.args(["share", "--units", "units.tsv", "--mem-mb", "100000", "--sealed-sha256", &self.sha]);
        if !more.contains(&"--workers") {
            c.args(["--workers", "2"]);
        }
        c.args(["--job", job, "--tasks", tasks]).args(more).arg("--run").arg(&own).arg("--store").arg(&self.store);
        c.stdin(Stdio::null()).stdout(Stdio::piped()).stderr(Stdio::piped());
        c
    }

    /// The end of a job: its code and the last line it printed.
    fn end(&self, job: &str, tasks: &str, more: &[&str]) -> (i32, Value, String) {
        let o = self.job(job, tasks, more).output().unwrap();
        let end = String::from_utf8_lossy(&o.stdout).lines().last().and_then(|l| serde_json::from_str(l).ok()).unwrap_or(Value::Null);
        (o.status.code().unwrap(), end, text(&o))
    }

    fn account(&self, job: &str, event: &str) -> Vec<Value> {
        let text = std::fs::read_to_string(self.store.join("jobs").join(format!("{job}.jsonl"))).unwrap_or_default();
        text.lines().map(|l| serde_json::from_str::<Value>(l).unwrap()).filter(|v| v["event"] == event).collect()
    }

    fn pack(&self, class: &str, chunk: usize) -> PathBuf {
        self.store.join("packs").join(class).join(format!("c{chunk}.pack.zst"))
    }

    fn packs(&self) -> usize {
        [("B_B", 3), ("B_gh_B", 2)].iter().flat_map(|(c, n)| (0..*n).map(|k| self.pack(c, k))).filter(|p| Pack::read(p).is_ok()).count()
    }
}

#[test]
fn a_share_computes_what_has_no_pack_and_can_be_called_again() {
    let c = cluster(4, &[("B_B#1:1", "refuse")], &operations(10.0, 20.0, ""));
    let (rc, look, _) = c.end("a", "0-2", &["--look"]);
    assert_eq!((rc, look["to_do"].as_u64(), look["open"].as_array().unwrap().len()), (5, Some(5), 5));
    assert!(!c.store.join("jobs").exists(), "a look writes nothing");
    let (rc, end, say) = c.end("a", "0", &[]);
    assert_eq!((rc, end["units"].as_u64(), end["computed"].as_u64()), (0, Some(2), Some(2)), "{say}");
    assert_eq!(c.packs(), 2);
    let units = c.account("a", "unit");
    assert_eq!(units.len(), 2, "{units:?}");
    let of = |u: &str| units.iter().find(|v| v["unit"] == u).unwrap().clone();
    assert_eq!((of("B_B#0")["end"].as_str(), of("B_B#0")["ok"].as_u64(), of("B_B#0")["graphs"].as_u64()), (Some("done"), Some(4), Some(4)));
    assert_eq!((of("B_B#1")["ok"].as_u64(), of("B_B#1")["open_graphs"][0]["id"].as_str()), (Some(3), Some("B_B-00001001")));
    let sha = gammaloop_renorm::fsutil::sha256_file(&c.pack("B_B", 0)).unwrap();
    assert_eq!(of("B_B#0")["pack_sha256"].as_str(), Some(sha.as_str()));
    // again: nothing to do, and the packs stay as they are
    let written = c.pack("B_B", 0).metadata().unwrap().modified().unwrap();
    let (rc, end, _) = c.end("a", "0", &[]);
    assert_eq!((rc, end["computed"].as_u64()), (0, Some(0)));
    assert_eq!(c.account("a", "start").iter().map(|s| s["present"].as_u64().unwrap()).collect::<Vec<_>>(), [0, 2]);
    // a later job over all tasks: the units without a pack and the one whose pack is damaged
    let bytes = std::fs::read(c.pack("B_B", 1)).unwrap();
    std::fs::write(c.pack("B_B", 1), &bytes[..bytes.len() - 3]).unwrap();
    let (rc, end, say) = c.end("sweep", "0-2", &["--wall", "30"]);
    assert_eq!((rc, end["units"].as_u64(), end["computed"].as_u64()), (0, Some(5), Some(4)), "{say}");
    assert_eq!(c.account("sweep", "start")[0]["limits"]["wall_s"], 30.0);
    assert_eq!(c.packs(), 5);
    assert_eq!(c.pack("B_B", 0).metadata().unwrap().modified().unwrap(), written);
}

#[test]
fn a_share_refuses_whatever_is_not_as_it_was_sealed() {
    let mut c = cluster(2, &[], &operations(10.0, 20.0, ""));
    let files = ["bin/standin", "config.toml", "root/model.json", "root/packed_index.jsonl", "root/settings.toml", "units.tsv"];
    let refused = |c: &Cluster, job: &str, tasks: &str, why: &str| {
        let (rc, _, say) = c.end(job, tasks, &[]);
        assert!(rc == 1 && say.contains(why), "{job}: {say}");
        let r = c.account(job, "refused");
        assert!(r.len() == 1 && r[0]["why"].as_str().unwrap().contains(why), "{r:?}");
        assert_eq!(c.packs(), 0);
    };
    let good = c.sha.clone();
    c.sha = "0".repeat(64);
    refused(&c, "call", "0", "the call says");
    c.sha = good;
    refused(&c, "tasks", "3-4", "no unit of the tasks 3 to 4");
    // a sealed file changed; the store of another kit
    std::fs::write(c.kit.join("root/settings.toml"), "standin = false\n").unwrap();
    refused(&c, "settings", "0", "[NotTheKit] root/settings.toml");
    std::fs::write(c.kit.join("root/settings.toml"), "standin = true\n").unwrap();
    let seal = std::fs::read_to_string(c.store.join("SEALED")).unwrap();
    std::fs::write(c.store.join("SEALED"), format!("{}  x\n{seal}", "1".repeat(64))).unwrap();
    refused(&c, "store", "0", "is another kit's");
    // an input, the program or the list that nobody sealed
    for (left_out, why) in [("root/model.json", "root/model.json is not sealed"), ("bin/standin", "the program that runs"), ("units.tsv", "units.tsv is not sealed")] {
        let rest: Vec<&str> = files.into_iter().filter(|f| *f != left_out).collect();
        c.seal(&rest);
        refused(&c, &left_out.replace('/', "."), "0", why);
    }
    std::fs::write(c.kit.join("units.tsv"), format!("{TASKS}3\tB_B#0\n")).unwrap();
    c.seal(&files);
    refused(&c, "twice", "0", "B_B#0: twice");
    // in order again; the units are started in the order of the list, whatever their class and number
    let order = ["B_gh_B#1", "B_B#2", "B_B#0", "B_gh_B#0", "B_B#1"];
    std::fs::write(c.kit.join("units.tsv"), order.map(|u| format!("0\t{u}\n")).concat()).unwrap();
    c.seal(&files);
    assert_eq!(c.end("good", "0", &["--workers", "1"]).0, 0);
    assert_eq!(c.packs(), 5);
    assert_eq!(c.account("good", "unit").iter().map(|u| u["unit"].as_str().unwrap()).collect::<Vec<_>>(), order);
}

#[test]
fn a_unit_that_fails_twice_stays_open_by_name_and_holds_nothing_up() {
    let c = cluster(4, &[], &operations(10.0, 20.0, ""));
    // the graph file of the second class is damaged after the index was made: both its units differ from the table
    let file = c.kit.join("root/graphs/B_gh_B/L3.tar.zst");
    let mut bytes = std::fs::read(&file).unwrap();
    for at in [bytes.len() / 4, 3 * bytes.len() / 4] {
        bytes[at] ^= 0xff;
    }
    std::fs::write(&file, bytes).unwrap();
    for round in ["first", "second"] {
        let (rc, end, say) = c.end(round, "0-2", &[]);
        assert_eq!(rc, 5, "{say}");
        let open = end["open"].as_object().unwrap();
        assert_eq!(open.keys().collect::<Vec<_>>(), ["B_gh_B#0", "B_gh_B#1"]);
        assert!(open.values().all(|w| w.as_str().unwrap().contains("crashed 2 times")), "{open:?}");
        let failed = c.account(round, "unit").iter().filter(|v| v["end"] == "failed").count();
        assert_eq!(failed, 4, "each round tries a unit twice");
        assert_eq!(c.packs(), 3);
    }
}

#[test]
fn a_stop_file_and_a_killed_job_leave_whole_packs_and_the_next_job_goes_on() {
    let slow: Vec<(String, &str)> = (0..3).map(|k| (format!("B_B#{k}:3"), "needs 3")).collect();
    let slow: Vec<(&str, &str)> = slow.iter().map(|(k, w)| (k.as_str(), *w)).collect();
    let c = cluster(4, &slow, &operations(10.0, 20.0, "drain_s = 0.5\n"));
    let stop = c.store.join("STOP");
    std::fs::write(&stop, "").unwrap();
    let (rc, end, say) = c.end("early", "0-2", &[]);
    assert_eq!((rc, c.packs()), (6, 0), "{say}");
    assert_eq!(end["open"].as_object().unwrap().len(), 5);
    std::fs::remove_file(&stop).unwrap();
    // while units run
    let running = |job: &str| c.store.join("jobs").join(format!("{job}.jsonl")).exists() && c.dir.path().join(format!("{job}.0/drive/work/B_B")).is_dir();
    let mut child = c.job("late", "0", &[]).spawn().unwrap();
    wait_for("the first units", 20, || running("late"));
    std::fs::write(&stop, "").unwrap();
    assert_eq!(child.wait().unwrap().code(), Some(6));
    assert_eq!(c.packs(), 0);
    std::fs::remove_file(&stop).unwrap();
    // the machine's own stop: the job dies at once with everything it started, and has no last line
    let mut child = c.job("killed", "0", &[]).spawn().unwrap();
    wait_for("the first units", 20, || running("killed"));
    // SAFETY: a signal to a child of this test that was not waited for.
    assert_eq!(unsafe { libc::kill(child.id() as i32, libc::SIGTERM) }, 0);
    assert_eq!(child.wait().unwrap().code(), None);
    assert!(c.account("killed", "end").is_empty());
    let own = c.dir.path().join("killed.0").to_string_lossy().into_owned();
    let left = || {
        let all = std::fs::read_dir("/proc").unwrap().flatten().filter_map(|e| std::fs::read(e.path().join("cmdline")).ok());
        all.filter(|l| String::from_utf8_lossy(l).contains(&own)).count()
    };
    wait_for("the end of the job's processes", 10, || left() == 0);
    let (rc, _, say) = c.end("again", "0-2", &[]);
    assert_eq!((rc, c.packs()), (0, 5), "{say}");
}

#[test]
fn a_class_stopped_in_one_job_is_stopped_in_all() {
    let c = cluster(4, &[("B_B#0:1", "flag")], &operations(10.0, 20.0, ""));
    let (rc, end, say) = c.end("a", "0", &[]);
    assert_eq!(rc, 5, "{say}");
    assert!(end["open"]["B_B#0"].as_str().is_some(), "{end}");
    let stop: Value = serde_json::from_slice(&std::fs::read(c.store.join("class_stops/B_B.json")).unwrap()).unwrap();
    assert_eq!(stop["graph"], "B_B-00000001");
    let (rc, end, say) = c.end("b", "1", &[]);
    assert_eq!(rc, 5, "{say}");
    assert!(end["open"]["B_B#2"].as_str().unwrap().contains("class stopped by graph"), "{end}");
    assert!(c.pack("B_gh_B", 0).exists() && !c.pack("B_B", 2).exists());
}

#[test]
fn a_last_start_and_the_state_of_the_host_hold_new_units_back() {
    let slow: Vec<(String, &str)> = (0..3).map(|k| (format!("B_B#{k}:0"), "needs 2")).collect();
    let slow: Vec<(&str, &str)> = slow.iter().map(|(k, w)| (k.as_str(), *w)).collect();
    let c = cluster(1, &slow, &operations(10.0, 20.0, ""));
    let (rc, end, say) = c.end("short", "0-2", &["--workers", "1", "--last-start", "1"]);
    assert_eq!(rc, 5, "{say}");
    assert!(end["why"].as_str().unwrap().starts_with("last start"), "{end}");
    let packs = c.packs();
    assert!((1..5).contains(&packs) && end["open"].as_object().unwrap().len() == 5 - packs, "{end}");
    // more load or less memory than allowed: held, not failed
    for hold in ["max_load_5min = 0.000001", "min_available_gib = 1.0e9"] {
        let c = cluster(1, &[], &operations(10.0, 20.0, &format!("{hold}\n")));
        let mut child = c.job("held", "0", &[]).spawn().unwrap();
        wait_for("the hold", 20, || c.account("held", "note").iter().any(|n| n["what"]["kind"] == "held"));
        assert_eq!(c.packs(), 0);
        std::fs::write(c.store.join("STOP"), "").unwrap();
        assert_eq!(child.wait().unwrap().code(), Some(6), "{hold}");
    }
}

/// The command text of a kit of the stand-in engine, in the form of `g5job`.
const COMMANDS: &str = "commands = [\n  \"set global file @KIT@/in/settings.toml\",\n  \"import model @KIT@/in/model.json\",\n  \
    \"import graphs @RUN@/dots -p grp -i grp\",\n  \"renormalize -p grp -i grp --records @RUN@/out/records.jsonl @SPACE@ --wall-limit @WALL@\",\n  \"quit\",\n]\n";

/// A kit and a store as the jobs of `g5job` leave them.
struct Store {
    kit: PathBuf,
    store: PathBuf,
    sealed_sha256: String,
}

/// An archive before it is packed: its files, the first line of `unit.jsonl`, the lines of the graphs.
struct Archive {
    files: BTreeMap<String, Vec<u8>>,
    head: Value,
    graphs: Vec<Value>,
}

impl Store {
    /// The kit of the run `w` in the folder `name`; `change` sees its files before they are sealed.
    fn new(w: &World, name: &str, change: impl FnOnce(&mut BTreeMap<&str, Vec<u8>>)) -> Store {
        let dir = w.run.parent().unwrap().join(name);
        let (kit, store) = (dir.join("kit"), dir.join("store"));
        std::fs::create_dir_all(kit.join("in")).unwrap();
        std::fs::create_dir_all(store.join("out")).unwrap();
        let of = |f: &str| std::fs::read(w.root.join(f)).unwrap();
        let mut files = BTreeMap::from([
            ("in/chunks.tsv", of("CHUNKS.tsv")),
            ("in/commands.txt", COMMANDS.as_bytes().to_vec()),
            ("in/env.txt", b"# nothing\n".to_vec()),
            ("in/model.json", of("model.json")),
            ("in/settings.toml", of("settings.toml")),
        ]);
        change(&mut files);
        let mut sealed = format!("{}  bin/gammaloop\n", sha256_file(Path::new(BIN)).unwrap());
        for (name, bytes) in &files {
            std::fs::write(kit.join(name), bytes).unwrap();
            sealed += &format!("{}  {name}\n", sha256_hex(bytes));
        }
        std::fs::write(kit.join("SEALED"), &sealed).unwrap();
        Store { kit, store, sealed_sha256: sha256_hex(sealed.as_bytes()) }
    }

    /// The file that names the attempts, as the run input `attempts`.
    fn input(&self) -> PathBuf {
        let path = self.store.with_file_name("attempts.json");
        let v = Where { store: self.store.clone(), kit: self.kit.clone(), sealed_sha256: self.sealed_sha256.clone() };
        std::fs::write(&path, serde_json::to_string(&v).unwrap()).unwrap();
        path
    }

    /// `packed attempts`: its code, and what it found.
    fn look(&self, w: &World) -> (i32, Value) {
        let mut c = Command::new(BIN);
        c.args(["packed", "attempts", "--input"]).arg(self.input()).arg("--index").arg(w.root.join(INDEX_FILE));
        let o = c.output().unwrap();
        let v: Value = serde_json::from_slice(&o.stdout).unwrap_or_else(|e| panic!("{e}: {}", text(&o)));
        (o.status.code().unwrap(), v["found"].clone())
    }

    /// `packed attempts --run`: its code, and in which archives the store and the packs differ.
    fn unread(&self, w: &World) -> (i32, Value) {
        let mut c = Command::new(BIN);
        c.args(["packed", "attempts", "--input"]).arg(self.input()).arg("--index").arg(w.root.join(INDEX_FILE)).arg("--run").arg(&w.run);
        let o = c.output().unwrap();
        (o.status.code().unwrap(), serde_json::from_slice(&o.stdout).unwrap_or_else(|e| panic!("{e}: {}", text(&o))))
    }

    /// Has the run take its units from here, where every graph had a process of its own.
    fn give(&self, run: &Path) {
        let path = run.join("config.toml");
        let text = std::fs::read_to_string(&path).unwrap();
        let text = text.replace("graphs_per_process = 256", "graphs_per_process = 1");
        std::fs::write(&path, text.replace("[inputs]\n", &format!("[inputs]\nattempts = \"{}\"\n", self.input().display()))).unwrap();
    }

    /// Runs the graphs of a unit as a job does, a second time where the first process fails, and stores the archive.
    fn unit(&self, w: &World, class: &str, chunk: usize, job: &str, change: impl FnOnce(&mut Archive)) -> PathBuf {
        let (entry, unit) = w.index.unit(class, chunk).unwrap();
        let sealed = std::fs::read_to_string(self.kit.join("SEALED")).unwrap();
        let mut inputs: BTreeMap<&str, &str> = sealed.lines().map(|l| l.split_once("  ").unwrap()).map(|(s, n)| (n, s)).collect();
        inputs.insert("seal of the graphs", &w.index.seal_sha256);
        let ghost = entry.ghost_number == 1;
        let graphs = w.index.graphs(class, chunk).unwrap();
        let mut a = Archive {
            files: BTreeMap::new(),
            head: json!({"format": "g5job.unit/2", "whole": true, "kit": self.sealed_sha256, "unit": format!("{class}#{chunk}"), "chunk_sha256": unit.tar.sha256, "ghost": ghost,
                "inputs": inputs, "job": job, "who": {"host": "n1", "cpu": "c", "kit_dir": self.kit}, "began": "a", "ended": "b", "graphs": graphs.len()}),
            graphs: Vec::new(),
        };
        for g in &graphs {
            let mut attempts = Vec::new();
            for (n, wall) in [(1, 1), (2, 30)] {
                let dir = self.store.join("scratch").join(job).join(&g.id).join(n.to_string());
                for d in ["dots", "out"] {
                    std::fs::create_dir_all(dir.join(d)).unwrap();
                }
                std::fs::write(dir.join("dots").join(format!("{}.dot", g.id)), &g.dot).unwrap();
                let space = if ghost { " --external-space four-dimensional" } else { "" };
                let text = COMMANDS.replace("@KIT@", self.kit.to_str().unwrap()).replace("@RUN@", dir.to_str().unwrap());
                let text = text.replace("@WALL@", &wall.to_string()).replace("@SPACE@", space);
                std::fs::write(dir.join("commands.toml"), &text).unwrap();
                let o = Command::new(BIN).args(["engine", "--clean-state", "-s", "x", "-n"]).arg(dir.join("commands.toml")).output().unwrap();
                let mut add = |f: &str, bytes: Vec<u8>| a.files.insert(format!("{}/{n}/{f}", g.id), bytes);
                add("graph.dot", g.dot.clone());
                add("commands.toml", text.into_bytes());
                add("engine.log", [o.stdout, o.stderr].concat());
                for e in std::fs::read_dir(dir.join("out")).unwrap() {
                    let e = e.unwrap();
                    add(e.file_name().to_str().unwrap(), std::fs::read(e.path()).unwrap());
                }
                let signal = std::os::unix::process::ExitStatusExt::signal(&o.status);
                attempts.push(json!({"attempt": n, "began": "a", "wall_limit_s": wall, "guard_mb": 300, "code": o.status.code(), "signal": signal,
                    "ended_by": if signal.is_some() { "outside" } else { "" }, "wall_s": 0.5, "cpu_s": 0.25, "peak_mb": 20.0, "seen_mb": 9.0, "dir": dir, "faults": [], "left_out": []}));
                if o.status.success() {
                    break;
                }
            }
            a.graphs.push(json!({"graph": g.id, "dot_sha256": sha256_hex(&g.dot), "attempts": attempts}));
        }
        change(&mut a);
        let good = |t: &Value| t["code"] == 0 && t["faults"].as_array().is_none_or(Vec::is_empty);
        let ended_0 = a.graphs.iter().filter(|g| g["attempts"].as_array().unwrap().iter().any(good)).count();
        let mut side = json!({"format": "g5job.side/1", "kit": self.sealed_sha256, "unit": format!("{class}#{chunk}"), "graphs": a.graphs.len(), "ended_0": ended_0, "job": job});
        // what the first format does not know
        if a.head["format"] == "g5job.unit/2" {
            (side["format"], side["whole"]) = (json!("g5job.side/2"), a.head["whole"].clone());
            a.head.as_object_mut().unwrap().entry("ended_0").or_insert(json!(ended_0));
        }
        let lines: String = std::iter::once(&a.head).chain(&a.graphs).map(|v| format!("{v}\n")).collect();
        let mut t = tar::Builder::new(zstd::Encoder::new(Vec::new(), 3).unwrap());
        for (name, body) in a.files.iter().map(|(n, b)| (n.as_str(), b.as_slice())).chain([("unit.jsonl", lines.as_bytes())]) {
            let mut h = tar::Header::new_gnu();
            h.set_size(body.len() as u64);
            h.set_mode(0o644);
            h.set_entry_type(tar::EntryType::Regular);
            t.append_data(&mut h, name, body).unwrap();
        }
        let bytes = t.into_inner().unwrap().finish().unwrap();
        let dir = self.store.join("out").join(&self.sealed_sha256[..16]).join(class);
        std::fs::create_dir_all(&dir).unwrap();
        let name = format!("c{chunk}.{job}.tar.zst");
        (side["archive"], side["bytes"], side["sha256"]) = (json!(name), json!(bytes.len()), json!(sha256_hex(&bytes)));
        std::fs::write(dir.join(&name), &bytes).unwrap();
        std::fs::write(dir.join(format!("{name}.json")), format!("{side}\n")).unwrap();
        dir.join(name)
    }
}

fn usage(p: &Pack) -> Value {
    serde_json::from_slice(p.member("usage")).unwrap()
}

/// A record of the engine with retained groups in its constant.
const HELD_RECORD: &str = include_str!("../../zside/tests/vectors/record_zero.json");

#[test]
fn the_look_into_a_store_counts_the_flags_of_every_record() {
    let w = world(&[("B_B", 0, 1), ("B_gh_B", 1, 1)], 6, &[], &operations(5.0, 0.0, ""));
    let s = Store::new(&w, "cluster", |_| ());
    s.unit(&w, "B_B", 0, "1_0_0", |_| ());
    let held: Value = serde_json::from_str(HELD_RECORD).unwrap();
    let (mut pole, mut other, mut element) = (held.clone(), held.clone(), held.clone());
    for k in pole["keys"].as_array_mut().unwrap() {
        k["k"] = json!(k["k"].as_u64().unwrap() + 1);
    }
    other["retained_constant_groups"] = json!([]);
    element["checks"] = json!({});
    element["keys"] = json!([]);
    element["retained_constant_groups"] = json!([]);
    element["elements"] = json!([{"checks": {"logarithm": true}, "retained_constant_groups": held["retained_constant_groups"]}]);
    s.unit(&w, "B_gh_B", 0, "1_1_0", |a| {
        for (n, r) in [&held, &pole, &other, &element].into_iter().enumerate() {
            a.files.insert(format!("B_gh_B-0000000{n}/1/records.jsonl"), format!("{r}\n").into_bytes());
        }
    });
    let out = w.root.join("groups");
    let mut c = Command::new(BIN);
    c.args(["packed", "attempts", "--input"]).arg(s.input()).arg("--index").arg(w.root.join(INDEX_FILE)).arg("--with-groups").arg(&out);
    let o = c.output().unwrap();
    assert_eq!(o.status.code(), Some(2), "{}", text(&o));
    let v = serde_json::from_slice::<Value>(&o.stdout).unwrap()["found"].clone();
    let count = |class: &str| serde_json::from_value::<Count>(v["flags"][class].clone()).unwrap();
    assert_eq!(count("B_B"), Count { records: 6, clear: 6, clean: 6, ..Count::default() });
    let c = count("B_gh_B");
    assert_eq!((c.records, c.clear, c.clean, c.own_constant, c.in_a_pole, c.not_explained), (6, 2, 2, 1, 1, 1));
    assert_eq!((c.element_zero, c.element_not_zero, c.element_not_explained), (1, 0, 1));
    let stops: Vec<&str> = v["class_stops"].as_array().unwrap().iter().map(|s| s.as_str().unwrap()).collect();
    assert!(stops.len() == 2 && stops[0].contains("B_gh_B-00000001/1: [InAPole]") && stops[1].contains("B_gh_B-00000002/1: [FlagNotExplained]"), "{stops:?}");
    assert_eq!(v["held"], json!({"own_constant": ["B_gh_B-00000000"], "element_zero": ["B_gh_B-00000003"]}));
    // what the second decider is given: the records with groups as they are, and no file for a class without any
    let given = std::fs::read_to_string(out.join("B_gh_B.jsonl")).unwrap();
    assert!(given.starts_with(&format!("{held}\n")) && !out.join("B_B.jsonl").exists());
}

#[test]
fn a_run_takes_its_units_from_the_archives_of_a_cluster() {
    let plant = [("B_B#0:1", "needs 1.5"), ("B_B#0:3", "refuse"), ("B_B#1:2", "kill"), ("B_B#1:4", "import")];
    let w = world(&[("B_B", 0, 2), ("B_gh_B", 1, 1)], 6, &plant, &operations(5.0, 0.0, ""));
    let s = Store::new(&w, "cluster", |_| ());
    for (class, chunk, job) in [("B_B", 0, "1_0_0"), ("B_B", 0, "2_0_0"), ("B_B", 1, "1_1_0"), ("B_gh_B", 0, "1_2_0")] {
        s.unit(&w, class, chunk, job, |_| ());
    }
    // a third archive of the first unit whose job died before the side file
    let died = s.unit(&w, "B_B", 0, "3_0_0", |_| ());
    std::fs::remove_file(died.with_file_name("c0.3_0_0.tar.zst.json")).unwrap();
    let look = s.look(&w);
    assert_eq!((look.0, &look.1["archives"], &look.1["units"], &look.1["graphs"]), (0, &json!(4), &json!(3), &json!(24)), "{}", look.1);
    assert_eq!((&look.1["ends"]["attempt 1: code 124"], &look.1["ends"]["attempt 2: signal 9 by outside"]), (&json!(2), &json!(1)), "{}", look.1);
    s.give(&w.run);
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    use GraphState::*;
    let states = |p: &Pack| p.index.graphs.iter().map(|g| g.state).collect::<Vec<_>>();
    let a = w.pack("B_B", "c0");
    assert_eq!(states(&a), [Ok, Ok, Ok, Refused, Ok, Ok]);
    assert_eq!((graph(&a, 0).attempts, graph(&a, 1).attempts, graph(&a, 1).pass, graph(&a, 3).detail.as_str()), (2, 4, 2, "ordered"));
    let u = usage(&a);
    let names: Vec<&str> = u["attempts"]["archives"].as_array().unwrap().iter().map(|a| a["name"].as_str().unwrap()).collect();
    assert_eq!(names, ["c0.1_0_0.tar.zst", "c0.2_0_0.tar.zst"]);
    assert!(u["attempts"]["not_complete"][0].as_str().unwrap().starts_with("c0.3_0_0.tar.zst: no side file"), "{u}");
    assert_eq!(u["attempts"]["chunk_table_sha256"], w.index.chunk_table_sha256.as_str());
    // every graph of the first archive with a value has a second one, and it is equal; the four runs of the refused graph
    // are void, and none of them must repeat another
    let repeats = u["repeats"].as_array().unwrap();
    assert_eq!((graph(&a, 3).attempts, repeats.iter().filter(|r| r["id"] == "B_B-00000003").count()), (4, 0));
    assert!(repeats.len() == 5 && repeats.iter().all(|r| r["compared"]["result"] == "equal"), "{repeats:?}");
    assert_eq!(std::str::from_utf8(a.member("void")).unwrap().lines().count(), 2, "the two first runs of graph 1");
    let b = w.pack("B_B", "c1");
    assert_eq!(states(&b), [Ok, Ok, Crashed, Ok, NotStarted, Ok]);
    assert!(graph(&b, 2).detail.contains("signal 9, ended by outside"), "{}", graph(&b, 2).detail);
    assert_eq!(states(&w.pack("B_gh_B", "c0")), [Ok; 6]);
    // the gate reads these packs as any others
    let c = w.gate("gate", &[], None);
    assert!(c.units.len() >= 3, "{:?}", c.units);
    assert!(c.why.iter().any(|r| r.contains("B_B-00001002 is crashed")), "{:?}", c.why);

    // named graphs of the same root, cut out of it: their attempts are found in the archives of the sealed chunks
    let ids = ["B_B-00000001", "B_B-00001005", "B_gh_B-00000002"].map(str::to_owned).into();
    let dir = w.run.parent().unwrap().join("sample");
    let root = dir.join("root");
    std::fs::create_dir_all(&root).unwrap();
    let (sha256, chunks_sha256) = (w.index.seal_sha256.clone(), w.index.chunk_table_sha256.clone());
    let seal = SealInput { path: w.root.join("SEAL.tsv"), sha256, chunks: w.root.join("CHUNKS.tsv"), chunks_sha256 };
    let index = build_index(&root, &cut(&w.root.join("graphs"), &seal, &ids, 256, &root).unwrap(), None, 1).unwrap();
    let (model, settings) = (w.root.join("model.json"), w.root.join("settings.toml"));
    let r = run_over(&dir, "run", root, index, &model, &settings, &operations(5.0, 0.0, ""), 2);
    s.give(&r.run);
    let o = r.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    assert!(r.incomplete().is_empty(), "{:?}", r.incomplete());
    let p = r.pack("B_B", "c0");
    assert_eq!((states(&p), usage(&p)["attempts"]["archives"].as_array().unwrap().len()), (vec![Ok, Ok], 3));

    // of a graph of the first chunk alone, the archives of the first chunk are taken and no other
    let dir = w.run.parent().unwrap().join("one");
    let r = cut_of(&w, &dir, &["B_B-00000001"], &settings, &operations(5.0, 0.0, ""));
    s.give(&r.run);
    let o = r.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let p = r.pack("B_B", "c0");
    let of: Vec<String> = usage(&p)["attempts"]["archives"].as_array().unwrap().iter().map(|a| a["unit"].as_str().unwrap().to_owned()).collect();
    assert!(states(&p) == [Ok] && !of.is_empty() && of.iter().all(|u| u == "B_B#0"), "{of:?}");
}

/// A graph with a value from the second process of an archive, after a first that ended without one: the class passes only
/// when the graph was computed once more, alone, and compared; the store's own list names it.
#[test]
fn a_value_after_a_failed_run_counts_when_another_run_has_it_too() {
    let probe = world(&[("B_B", 0, 1)], 6, &[], &operations(5.0, 0.0, ""));
    let place = (0..6).find(|g| !probe.index.units["B_B"][0].control.contains(g)).unwrap();
    let id = format!("B_B-00000{place:03}");
    let w = world(&[("B_B", 0, 1)], 6, &[(&format!("B_B#0:{place}"), "needs 1.5")], &operations(5.0, 0.0, ""));
    let s = Store::new(&w, "cluster", |_| ());
    s.unit(&w, "B_B", 0, "1_0_0", |_| ());
    s.give(&w.run);
    assert_eq!(w.drive().status.code(), Some(0));
    let c = w.gate("not_again", &[], None);
    let at = w.run.display();
    let why = format!("B_B\t[ComputeAgain] {id}: 2 runs, 1 of them with a value in {at}; no further run of it was compared with its value in {at}");
    assert_eq!(c.second, [format!("B_B\t{id}\t{at}\tno\t{at}\t2 runs, 1 of them with a value")]);
    assert_eq!((c.verdict.accepted, c.why, c.packs.len()), (false, vec![why], 0));
    // the store's list, and the run with it
    let dir = w.run.parent().unwrap();
    let list = dir.join("again.txt");
    let mut look = Command::new(BIN);
    look.args(["packed", "attempts", "--input"]).arg(s.input()).arg("--index").arg(w.root.join(INDEX_FILE)).arg("--again").arg(&list);
    let o = look.output().unwrap();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    assert_eq!(std::fs::read_to_string(&list).unwrap(), format!("{id}\n"));
    assert_eq!(look.output().unwrap().status.code(), Some(1), "the file exists");
    let (model, settings) = (w.root.join("model.json"), w.root.join("settings.toml"));
    let run = |name: &str, list: &Path| {
        let r = run_over(dir, name, w.root.clone(), w.index.clone(), &model, &settings, &operations(5.0, 0.0, ""), 2);
        s.give(&r.run);
        with_input(&r.run, "compute_again", list);
        r
    };
    let r = run("with_it", &list);
    let o = r.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let c = r.gate("again", &[], None);
    assert!(c.verdict.accepted, "{:?}", c.why);
    let pairs = std::fs::read_to_string(dir.join("again/run0/control_pairs.tsv")).unwrap();
    assert_eq!(pairs.lines().filter(|l| l.split('\t').nth(1) == Some(&id) && l.ends_with("\tyes")).count(), 1, "{pairs}");
    // a graph the index does not have, and one named twice
    for (name, lines, why) in [("unknown", "B_B-99999999\n".to_owned(), "[NoSuchGraph]"), ("twice", format!("{id}\n{id}\n"), "[ComputeAgain]")] {
        let list = dir.join(format!("{name}.txt"));
        std::fs::write(&list, lines).unwrap();
        let o = run(name, &list).drive();
        assert!(o.status.code() != Some(0) && text(&o).contains(why), "{name}: {}", text(&o));
    }
}

/// A first run that failed is void: the value of the second one counts, and needs another run beside it.
#[test]
fn a_value_after_a_void_run_is_the_value_of_its_graph() {
    let w = world(&[("B_B", 0, 1)], 6, &[("B_B#0:2", "below 2 fail")], &operations(5.0, 0.0, ""));
    let s = Store::new(&w, "cluster", |_| ());
    s.unit(&w, "B_B", 0, "1_0_0", |_| ());
    s.give(&w.run);
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let p = w.pack("B_B", "c0");
    assert!(p.index.graphs.iter().all(|g| g.state == GraphState::Ok));
    assert_eq!((graph(&p, 2).attempts, graph(&p, 2).pass), (2, 2));
    let ends: Vec<GraphState> = session(&p)
        .iter()
        .filter_map(|e| match e {
            Event::Sealed { graph, state, .. } if graph == "B_B-00000002" => Some(*state),
            _ => None,
        })
        .collect();
    assert_eq!((ends, &usage(&p)["repeats"]), (vec![GraphState::Failed, GraphState::Ok], &json!([])));
    let of_pack = second_value::of_pack(&p, &usage(&p)).unwrap();
    assert_eq!(of_pack, BTreeMap::from([("B_B-00000002".to_owned(), "2 runs, 1 of them with a value".to_owned())]));
}

/// Gives the engine's record of a graph's attempt in an archive another text and seals it again.
fn reseal(a: &mut Archive, at: &str, change: impl FnOnce(&mut Value)) {
    let (records, journal) = (format!("{at}/records.jsonl"), format!("{at}/records.jsonl.journal"));
    let was = a.files[&records].clone();
    let mut record: Value = serde_json::from_slice(&was).unwrap();
    change(&mut record);
    let now = format!("{record}\n").into_bytes();
    let text = String::from_utf8(a.files[&journal].clone()).unwrap();
    a.files.insert(journal, text.replace(&sha256_hex(&was), &sha256_hex(&now)).into_bytes());
    a.files.insert(records, now);
}

/// Every kind of a run in which something is unknown or bad puts its graph on the list, in the look into the store and in
/// the gate; the same publication under another name does not.
#[test]
fn a_graph_with_a_doubtful_run_needs_a_second_value() {
    let probe = world(&[("B_B", 0, 1)], 12, &[], &operations(5.0, 0.0, ""));
    // graphs that no control sample compares anyway
    let free: Vec<usize> = (0..12).filter(|g| !probe.index.units["B_B"][0].control.contains(g)).collect();
    let id = |g: usize| format!("B_B-00000{:03}", free[g]);
    let key = |g: usize| format!("B_B#0:{}", free[g]);
    let plant = [(key(0), "attempt 2"), (key(1), "started_twice"), (key(2), "needs 1.5"), (key(3), "refuse")];
    let plant: Vec<(&str, &str)> = plant.iter().map(|(k, w)| (k.as_str(), *w)).collect();
    let w = world(&[("B_B", 0, 1), ("H_H", 0, 1)], 12, &plant, &operations(5.0, 0.0, ""));
    let s = Store::new(&w, "cluster", |_| ());
    let doubtful = |a: &mut Archive| {
        let attempt = |a: &mut Archive, g: usize, k: &str, v: Value| a.graphs[free[g]]["attempts"][0][k] = v;
        attempt(a, 4, "log_cut", json!({"bytes": 5, "warnings_kept": 0, "warnings_not_kept": 0}));
        a.files.get_mut(&format!("{}/1/engine.log", id(5))).unwrap().extend_from_slice(b"[g5job: 7 bytes cut]\n");
        // the engine sealed its run, and the process did not end well
        attempt(a, 6, "code", json!(1));
    };
    s.unit(&w, "B_B", 0, "1_0_0", doubtful);
    // one publication under two names, and a unit done twice
    let first = s.unit(&w, "H_H", 0, "1_1_0", |_| ());
    let copy = first.with_file_name("c0.1_1_0.w2.tar.zst");
    std::fs::copy(&first, &copy).unwrap();
    let side = std::fs::read_to_string(first.with_file_name("c0.1_1_0.tar.zst.json")).unwrap();
    std::fs::write(first.with_file_name("c0.1_1_0.w2.tar.zst.json"), side.replace("c0.1_1_0.tar.zst", "c0.1_1_0.w2.tar.zst")).unwrap();
    let listed = [(0, "attempts 2"), (1, "the 5 lines begin, started, started, done, finished"), (2, "2 runs, 1 of them with a value"), (3, "2 runs, 0 of them with a value"), (4, "was cut"), (5, "was cut"), (6, "did not end by itself with 0")];
    let (rc, look) = s.look(&w);
    let of_look: BTreeMap<String, String> = serde_json::from_value(look["compute_again"].clone()).unwrap();
    assert_eq!((rc, look["graphs_with_two_values"].as_u64(), look["same_publication"].as_array().map(Vec::len)), (0, Some(0), Some(1)), "{look}");
    s.give(&w.run);
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let p = w.pack("B_B", "c0");
    let of_pack = second_value::of_pack(&p, &usage(&p)).unwrap();
    for (g, why) in listed {
        for list in [&of_look, &of_pack] {
            assert!(list[&id(g)].contains(why), "{g} {why}: {list:?}");
        }
    }
    assert_eq!((of_look.len(), &of_look), (listed.len(), &of_pack));
    // the copy is named and is no second run
    let twice = w.pack("H_H", "c0");
    let archives = usage(&twice)["attempts"]["archives"].clone();
    assert!(archives[0]["same_as"].is_null() && archives[1]["same_as"] == "c0.1_1_0.tar.zst", "{archives}");
    assert!(usage(&twice)["repeats"] == json!([]) && twice.index.graphs.iter().all(|g| g.attempts == 1));
    // only a pack with a comparison names the program that made it
    let names = |p: &Pack| p.index.identity.contains_key(COMPARE_TOOL);
    assert!(!names(&p) && !names(&twice) && names(&w.pack("H_H", "control0")));
    let c = w.gate("gate", &[], None);
    let again: BTreeSet<&str> = c.why.iter().filter_map(|w| w.strip_prefix("B_B\t[ComputeAgain] ")?.split_once(':')).map(|(g, _)| g).collect();
    // the refused graph has no value yet: it is open, and its name stays on the list
    let with_a_value: BTreeSet<String> = [0, 1, 2, 4, 5, 6].map(id).into();
    assert_eq!(again, with_a_value.iter().map(String::as_str).collect(), "{:?}", c.why);
    assert_eq!((c.verdict.passed, c.second.len()), (1, listed.len()));
    assert!(c.second.iter().any(|l| l.starts_with(&format!("B_B\t{}\t-\tno\t", id(3)))), "{:?}", c.second);
}

/// Two processes of one graph came home with a value: both are in order for all anybody knows, and the graph is computed a
/// third time. A comparison an earlier worker left half done is in nobody's way.
#[test]
fn a_graph_with_two_values_is_computed_once_more_alone() {
    let w = world(&[("B_B", 0, 1)], 4, &[], &operations(5.0, 0.0, ""));
    let s = Store::new(&w, "cluster", |_| ());
    for job in ["1_0_0", "2_0_0"] {
        s.unit(&w, "B_B", 0, job, |_| ());
    }
    let (rc, look) = s.look(&w);
    assert_eq!((rc, look["graphs_with_two_values"].as_u64(), look["compute_again"].as_object().map(serde_json::Map::len)), (0, Some(4), Some(4)), "{look}");
    s.give(&w.run);
    let list = w.root.join("again.txt");
    std::fs::write(&list, w.index.graphs("B_B", 0).unwrap().iter().map(|g| format!("{}\n", g.id)).collect::<String>()).unwrap();
    assert_eq!(w.drive().status.code(), Some(0));
    let p = w.pack("B_B", "c0");
    assert!(p.index.identity.contains_key(COMPARE_TOOL) && usage(&p)["repeats"].as_array().unwrap().len() == 4);
    let c = w.gate("not_again", &[], None);
    assert!(!c.verdict.accepted && c.why.iter().filter(|w| w.contains("[ComputeAgain]") && w.contains("2 runs, 2 of them with a value")).count() >= 3, "{:?}", c.why);
    let dir = w.run.parent().unwrap();
    let r = run_over(dir, "with_it", w.root.clone(), w.index.clone(), &w.root.join("model.json"), &w.root.join("settings.toml"), &operations(5.0, 0.0, ""), 1);
    s.give(&r.run);
    with_input(&r.run, "compute_again", &list);
    // the work folder of the unit, as a worker leaves it that dies while it compares
    let parts: Vec<String> = p.index.identity.iter().filter(|(k, _)| *k != COMPARE_TOOL).map(|(k, v)| format!("{k}={v}")).collect();
    let left = r.run.join("work/B_B").join(format!("c0-{}", &sha256_parts(&parts)[..12])).join("repeats/0");
    std::fs::create_dir_all(&left).unwrap();
    std::fs::write(left.join("000"), "left").unwrap();
    let o = r.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    assert!(!left.exists() && r.pack("B_B", "c0").index.identity == p.index.identity);
    let c = r.gate("again", &[], None);
    assert!(c.verdict.accepted && c.second.len() == 4 && c.second.iter().all(|l| l.contains("\tyes\t")), "{:?}", c.why);

    // the second value has another count beside it: the graph is named, also when a third run agrees with the first
    let w = world(&[("B_B", 0, 1), ("X_X", 0, 1)], 4, &[], &operations(5.0, 0.0, ""));
    let s = Store::new(&w, "cluster", |_| ());
    s.unit(&w, "B_B", 0, "1_0_0", |_| ());
    s.unit(&w, "B_B", 0, "2_0_0", |a| reseal(a, "B_B-00000001/1", |r| r["account"] = json!(7)));
    s.unit(&w, "X_X", 0, "1_1_0", |_| ());
    s.give(&w.run);
    with_input(&w.run, "compute_again", &list);
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let c = w.gate("other_account", &[], None);
    assert_eq!((c.verdict.accepted, c.verdict.passed, c.why.len()), (false, 1, 1), "{:?}", c.why);
    assert!(c.why[0].starts_with("B_B\tB_B#0: [NotEqual] B_B-00000001: two runs of it are no other value, another account (account: (None, Some(7)))"), "{:?}", c.why);
}

/// The list goes with a graph from the run in which it failed into the cut that gives its value: that value needs a second
/// one there, though nothing is wrong with the run that made it.
#[test]
fn a_repaired_graph_needs_a_second_value_in_the_repair() {
    let w = world(&[("B_B", 0, 1)], 6, &[("B_B#0:1", "needs 3"), ("B_B#0:4", "needs 3")], &operations(1.0, 1.5, "")).twice();
    assert_eq!(w.drive().status.code(), Some(0));
    let ids = ["B_B-00000001", "B_B-00000004"];
    let confirmed = w.confirm("list.json", &ids, &[]);
    let settings = w.root.join("settings.toml");
    let r = repair(&w, "repair", &ids, &settings, &operations(20.0, 0.0, ""));
    let c = w.gate_with("once", &[&r], None, &confirmed);
    // one of the two is the cut's control sample
    let other = ids.iter().find(|id| control_key(id) != ids.iter().map(|i| control_key(i)).min().unwrap()).unwrap();
    assert!(!c.verdict.accepted && c.why.len() == 1 && c.why[0].starts_with(&format!("B_B\t[ComputeAgain] {other}: ")), "{:?}", c.why);
    assert!(c.why[0].contains(&format!("was compared with its value in {}", r.run.display())), "{:?}", c.why);
    let list = w.root.join("again.txt");
    std::fs::write(&list, format!("{other}\n")).unwrap();
    let twice = run_over(r.run.parent().unwrap(), "twice", r.root.clone(), r.index.clone(), &w.root.join("model.json"), &settings, &operations(20.0, 0.0, ""), 2);
    with_input(&twice.run, "compute_again", &list);
    let o = twice.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let c = w.gate_with("twice", &[&twice], None, &confirmed);
    assert!(c.verdict.accepted && c.second.iter().all(|l| l.contains("\tyes\t")), "{:?}", c.why);
}

/// A graph that never ends in the run gets its value in a cut whose engine has a switch of its own, which its pack names. It
/// counts only as it was confirmed: the name, the switch, the DOT file, the run; and only for a cut with the run's plan.
#[test]
fn a_graph_that_never_ends_is_computed_with_a_switch_and_named() {
    let id = "B_B-00000001";
    let w = world(&[("B_B", 0, 1), ("X_X", 0, 1)], 4, &[("B_B#0:1", "unless GAMMALOOP_EARLY=0 needs 60")], &operations(1.0, 1.5, "")).twice();
    let (dir, settings) = (w.run.parent().unwrap().to_path_buf(), w.root.join("settings.toml"));
    let plan = |name: &str| {
        let path = dir.join(name);
        std::fs::write(&path, name).unwrap();
        path
    };
    let (own_plan, other_plan) = (plan("plan"), plan("other_plan"));
    with_input(&w.run, "plan", &own_plan);
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let again = dir.join("again.txt");
    std::fs::write(&again, format!("{id}\n")).unwrap();
    let switch = "other_switches = { GAMMALOOP_EARLY = \"0\" }\n";
    let cut_run = |name: &str, ids: &[&str], first: &str, plan: &Path| {
        let r = cut_of(&w, &dir.join(name), ids, &settings, &format!("{first}{}", operations(20.0, 0.0, "")));
        with_input(&r.run, "plan", plan);
        with_input(&r.run, "compute_again", &again);
        r
    };
    let r = cut_run("early", &[id], switch, &own_plan);
    let o = r.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let p = r.pack("B_B", "c0");
    assert_eq!((p.index.graphs[0].state, p.index.identity[SWITCHES].as_str()), (GraphState::Ok, r#"{"GAMMALOOP_EARLY":"0"}"#));
    let list = w.confirm("list.json", &[id], &[("GAMMALOOP_EARLY", "0")]);
    let c = w.gate_with("closed", &[&r], None, &list);
    assert!(c.verdict.accepted, "{:?}", c.why);
    let s = c.verdict.supplement.as_ref().unwrap();
    assert_eq!((s.sha256.clone(), s.graphs.len(), s.graphs[0].graph.as_str(), s.graphs[0].reason.as_str()), (sha256_file(&list).unwrap(), 1, id, "it does not end"));
    assert!(s.without_a_value.is_empty());
    let table = std::fs::read_to_string(dir.join("closed/supplement_graphs.tsv")).unwrap();
    let head: Vec<&str> = table.lines().next().unwrap().split('\t').collect();
    let row: BTreeMap<&str, &str> = head.iter().copied().zip(c.from_cuts[0].split('\t')).collect();
    assert_eq!((c.from_cuts.len(), c.from_cuts[0].split('\t').count()), (1, head.len()));
    assert_eq!((row["graph"], row["reason"], row["engine_switches"]), (id, "it does not end", r#"{"GAMMALOOP_EARLY":"0"}"#));
    assert_eq!((row["failed_runs"].matches("timed_out: ").count(), row["unit"], row["second_unit"], row["same_host"]), (2, "B_B#0", "B_B#control0", "yes"));
    for used in ["used", "second_used"] {
        assert!(row[used].contains("limits 20 s, 0 s in a second pass, 300 MB"), "{row:?}");
    }
    // not confirmed, or confirmed otherwise
    let why = |name: &str, list: Option<&Path>| w.gate_by(name, &[&r], None, true, list).why;
    let l = why("no_list", None);
    assert!(l.len() == 2 && l[0].contains("[NotConfirmed] no supplement") && l[1].contains("[MadeOtherwise]") && l[1].contains(SWITCHES), "{l:?}");
    for (name, list, says) in [
        ("no_switch", w.confirm("no_switch.json", &[id], &[]), "[MadeOtherwise]"),
        ("other_value", w.confirm("other_value.json", &[id], &[("GAMMALOOP_EARLY", "1")]), "[MadeOtherwise]"),
        ("one_more", w.confirm("one_more.json", &[id], &[("GAMMALOOP_EARLY", "0"), ("GL_X", "1")]), "[MadeOtherwise]"),
        ("not_open", w.confirm("not_open.json", &[id, "B_B-00000002"], &[("GAMMALOOP_EARLY", "0")]), "[NotOpen] the supplement names B_B-00000002"),
    ] {
        let l = why(name, Some(&list));
        assert!(l.len() == 1 && l[0].starts_with("B_B\t") && l[0].contains(says), "{name}: {l:?}");
    }
    let edit = |name: &str, at: &str, value: Value| {
        let mut doc: Value = serde_json::from_slice(&std::fs::read(&list).unwrap()).unwrap();
        *doc.pointer_mut(at).unwrap() = value;
        std::fs::write(dir.join(name), doc.to_string()).unwrap();
        dir.join(name)
    };
    let l = why("other_dot", Some(&edit("other_dot.json", "/graphs/0/dot_sha256", json!("a".repeat(64)))));
    assert!(l.len() == 1 && l[0].contains("[NotConfirmed] the supplement names it with the DOT file"), "{l:?}");
    // a list for another run, another file than the one that was named, and a cut with another plan, of a plain repair too
    let refused = |name: &str, cut: &World, list: Option<(&Path, String)>, says: &str| {
        let out = dir.join(name);
        let mut c = Command::new(BIN);
        c.args(["gate", "--run"]).arg(&w.run).arg("--with").arg(&cut.run).arg("--out").arg(&out);
        if let Some((path, sha256)) = &list {
            c.arg("--supplement").arg(path).args(["--supplement-sha256", sha256]);
        }
        let o = c.output().unwrap();
        assert!(o.status.code() == Some(1) && text(&o).contains(says) && !out.join("verdict.json").exists(), "{name}: {}", text(&o));
    };
    for (name, at) in [("seal", "/seal_sha256"), ("table", "/chunk_table_sha256"), ("settings", "/inputs/settings")] {
        let path = edit(&format!("{name}.json"), at, json!("a".repeat(64)));
        refused(name, &r, Some((&path, sha256_file(&path).unwrap())), "[OtherSupplement]");
    }
    refused("another_file", &r, Some((&list, "0".repeat(64))), "[OtherFile]");
    let repair_with = cut_run("repair_with_another_plan", &[id], "", &other_plan);
    refused("repair", &repair_with, None, r#"[JudgedOtherwise]"#);
    let with_switch = cut_run("switch_with_another_plan", &[id], switch, &other_plan);
    refused("supplement", &with_switch, Some((&list, sha256_file(&list).unwrap())), r#"another {"plan_sha256"}"#);
}

/// A variable of the engine that nobody stated ends the drive by its name, before an engine starts; any other that the
/// workers have reaches no engine, and what an engine here gets is in the identity of the packs.
#[test]
fn an_engine_starts_with_no_switch_that_nobody_stated() {
    let w = world(&[("B_B", 0, 1)], 3, &[("B_B#0:1", "unless OTHER=1 refuse")], &operations(5.0, 0.0, ""));
    let config = w.run.join("config.toml");
    let was = std::fs::read_to_string(&config).unwrap();
    std::fs::write(&config, was.replace("[workers]\n", "[workers]\nenv = { OTHER = \"1\" }\n")).unwrap();
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    assert_eq!(graph(&w.pack("B_B", "c0"), 1).state, GraphState::Refused, "no engine had OTHER");
    assert!(["c0", "control0"].iter().all(|p| w.pack("B_B", p).index.identity[ENVIRONMENT] == "{}"));
    let w = world(&[("B_B", 0, 1)], 3, &[], &operations(5.0, 0.0, ""));
    let config = w.run.join("config.toml");
    let was = std::fs::read_to_string(&config).unwrap();
    std::fs::write(&config, was.replace("[workers]\n", "[workers]\nenv = { GAMMALOOP_HIDDEN = \"1\" }\n")).unwrap();
    let o = w.drive();
    assert_eq!(o.status.code(), Some(4), "{}", text(&o));
    assert!(text(&o).contains("SwitchNotStated") && text(&o).contains("GAMMALOOP_HIDDEN"), "{}", text(&o));
    assert!(!w.run.join("packs/B_B/c0.pack.zst").exists());
}

/// A value that no attempt gave, with its record and journal, in a pack whose digests all agree: the unit is refused, of
/// the run's own graphs as of its control graphs; and where such a pack is read, its graph is on the list all the same.
#[test]
fn a_value_without_an_attempt_is_refused_by_its_name() {
    let w = world(&[("B_B", 0, 1)], 4, &[], &operations(5.0, 0.0, "")).twice();
    assert_eq!(w.drive().status.code(), Some(0));
    assert!(w.gate("good", &[], None).verdict.accepted);
    let id = "B_B-00000001";
    for (name, stem, unit) in [("main", "c0", "B_B#0"), ("control", "control0", "B_B#control0")] {
        let path = w.run.join(format!("packs/B_B/{stem}.pack.zst"));
        let was = std::fs::read(&path).unwrap();
        // the change alone, with no attempt taken away, is a pack like any other
        std::fs::write(&path, with_index(&was, |_| ())).unwrap();
        assert_eq!(Pack::read(&path).unwrap().index, Pack::from_bytes(&was).unwrap().index);
        let none = |i: &mut Value| i["graphs"].as_array_mut().unwrap().iter_mut().filter(|g| g["id"] == id).for_each(|g| g["attempts"] = json!(0));
        std::fs::write(&path, with_index(&was, none)).unwrap();
        let c = w.gate(name, &[], None);
        let (at, why) = (format!("B_B\t{unit}: "), format!("graph {id}: ok with 0 attempts"));
        let says = |u: &String| u.starts_with(&at) && u.contains("[PackDamaged]") && u.contains(&why);
        assert!(!c.verdict.accepted && c.why.iter().any(says), "{name}: {:?}", c.why);
        std::fs::write(&path, was).unwrap();
    }
    // the rule by itself, for one that was read before its index said so: nothing tells of a run of the graph
    let mut parts = parts_of(&w.pack("B_B", "c0"));
    let told = String::from_utf8(parts.members["session"].clone()).unwrap();
    let left: String = told.lines().filter(|l| !(l.contains("\"sealed\"") && l.contains(id))).map(|l| format!("{l}\n")).collect();
    parts.members.insert("session".into(), left.into_bytes());
    let path = w.root.join("nothing_told.pack.zst");
    gammaloop_renorm::packed::container::write_proven(&path, &parts).unwrap();
    let mut p = Pack::read(&path).unwrap();
    p.index.graphs.iter_mut().filter(|g| g.id == id).for_each(|g| g.attempts = 0);
    let local = usage(&p);
    let mut archived = local.clone();
    archived["attempts"] = json!({"logs_cut": []});
    assert_eq!(second_value::of_pack(&p, &local).unwrap()[id], "computed here, with 0 ends of runs in its session");
    assert_eq!(second_value::of_pack(&p, &archived).unwrap()[id], "the ends of its attempts [] are told, it had 0");
}

/// No value made here stands alone, whatever its session tells of the runs before it.
#[test]
fn a_value_made_here_needs_another_run_whatever_its_session_tells() {
    let w = world(&[("B_B", 0, 1)], 4, &[], &operations(5.0, 0.0, ""));
    assert_eq!(w.drive().status.code(), Some(0));
    let sampled: BTreeSet<usize> = w.index.units["B_B"][0].control.iter().copied().collect();
    let c = w.gate("alone", &[], None);
    let why = |g: usize| format!("B_B\t[ComputeAgain] B_B-0000000{g}: computed here, with 1 ends of runs in its session");
    let missing: Vec<usize> = (0..4).filter(|g| !sampled.contains(g)).collect();
    assert!(!c.verdict.accepted && c.why.len() == missing.len() && missing.len() < 4, "{:?}", c.why);
    assert!(missing.iter().zip(&c.why).all(|(g, w)| w.starts_with(&why(*g))), "{:?}", c.why);
    // a run before it that was interrupted excuses nothing
    let p = w.pack("B_B", "c0");
    let mut parts = parts_of(&p);
    let sealed = String::from_utf8(parts.members["session"].clone()).unwrap();
    let cut = json!({"event": "cut", "graph": "B_B-00000001", "process": 7, "place": 0, "pass": 1, "attempt": 1, "why": "interrupted", "detail": "", "seconds": 1.0, "peak_rss_mb": 1.0});
    parts.members.insert("session".into(), format!("{cut}\n{sealed}").into_bytes());
    let path = w.root.join("interrupted.pack.zst");
    gammaloop_renorm::packed::container::write_proven(&path, &parts).unwrap();
    let p = Pack::read(&path).unwrap();
    let of = second_value::of_pack(&p, &usage(&p)).unwrap();
    assert_eq!((of.len(), of["B_B-00000001"].as_str()), (4, "computed here, with 2 ends of runs in its session"));
    let w = world(&[("B_B", 0, 1)], 4, &[], &operations(5.0, 0.0, "")).twice();
    assert_eq!(w.drive().status.code(), Some(0));
    let c = w.gate("compared", &[], None);
    assert!(c.verdict.accepted && c.second.len() == 4 && c.second.iter().all(|l| l.contains("\tyes\t")), "{:?}", c.why);
}

/// A control run that shows an inner retry or a bad end does not count, though its record is equal: it is made again, and
/// where that does not help, the class does not pass.
#[test]
fn a_control_run_that_is_not_clean_is_made_again() {
    for (order, passes) in [("attempt 2", false), ("once attempt 2", true), ("exit 3", false), ("once exit 3", true)] {
        let w = world(&[("B_B", 0, 1)], 3, &[("B_B#0:1", &format!("alone {order}"))], &operations(5.0, 0.0, "")).twice();
        let o = w.drive();
        assert_eq!(o.status.code(), Some(0), "{order}: {}", text(&o));
        assert!(w.pack("B_B", "c0").index.graphs.iter().all(|g| g.state == GraphState::Ok), "{order}");
        let control = w.pack("B_B", "control0");
        let of = control.index.graphs.iter().find(|g| g.id == "B_B-00000001").unwrap();
        let cuts = session(&control).iter().filter(|e| matches!(e, Event::Cut { graph, why: Why::Crashed, .. } if *graph == of.id)).count();
        assert_eq!((of.state == GraphState::Ok, cuts > 0), (passes, true), "{order}: {of:?}");
        let c = w.gate("gate", &[], None);
        assert_eq!(c.verdict.accepted, passes, "{order}: {:?}", c.why);
        assert!(passes || c.why.iter().any(|w| w.contains("[ComputeAgain] B_B-00000001: ")), "{order}: {:?}", c.why);
    }
}

/// What the run states about where its values come from holds for every pack: one made here, one from the archives and one
/// from the archives of another kit do not stand for each other.
#[test]
fn a_pack_of_another_source_is_none_of_the_run_s() {
    let w = world(&[("B_B", 0, 1)], 3, &[], &operations(5.0, 0.0, "")).twice();
    let dir = w.run.parent().unwrap().to_path_buf();
    assert_eq!(w.drive().status.code(), Some(0));
    let from = |name: &str, env: &str| {
        let s = Store::new(&w, name, |f| drop(f.insert("in/env.txt", env.as_bytes().to_vec())));
        s.unit(&w, "B_B", 0, "1_0_0", |_| ());
        let r = run_over(&dir, &format!("run_{name}"), w.root.clone(), w.index.clone(), &w.root.join("model.json"), &w.root.join("settings.toml"), &operations(5.0, 0.0, ""), 2);
        s.give(&r.run);
        let o = r.drive();
        assert_eq!(o.status.code(), Some(0), "{}", text(&o));
        r
    };
    let (a, b) = (from("cluster", "# nothing\n"), from("other", "# nothing at all\n"));
    let packs = |r: &World| r.run.join("packs/B_B/c0.pack.zst");
    let own: BTreeMap<&str, Vec<u8>> = [("local", &w), ("a", &a), ("b", &b)].map(|(n, r)| (n, std::fs::read(packs(r)).unwrap())).into();
    assert!(!a.pack("B_B", "c0").index.identity.contains_key(ENVIRONMENT));
    // without the list of what was cut out of its logs, no graph of an archive counts as clean
    let p = a.pack("B_B", "c0");
    let of = |u: &Value| second_value::of_pack(&p, u).unwrap();
    let mut not_told = usage(&p);
    assert!(of(&not_told).is_empty() && not_told["attempts"].as_object_mut().unwrap().remove("logs_cut").is_some());
    assert!(of(&not_told).len() == 3 && of(&not_told).values().all(|w| w.contains("nothing says that the log of its run was read")), "{:?}", of(&not_told));
    // nor does one whose index names another run than the one that is told
    let moves: [fn(&mut PackedGraph); 3] = [|g| g.process += 1, |g| g.place += 1, |g| g.pass += 1];
    for change in moves {
        let mut p = p.clone();
        change(&mut p.index.graphs[1]);
        let list = second_value::of_pack(&p, &usage(&p)).unwrap();
        assert!(list.len() == 1 && list["B_B-00000001"].starts_with("its index names process "), "{list:?}");
    }
    for (n, (at, name)) in [(&w, "a"), (&a, "local"), (&a, "b")].into_iter().enumerate() {
        let was = Pack::read(&packs(at)).unwrap();
        std::fs::write(packs(at), &own[name]).unwrap();
        let c = at.gate(&format!("exchanged{n}"), &[], None);
        assert!(!c.verdict.accepted && c.units.iter().any(|u| u.starts_with("B_B#0\trefused") && u.contains("[OtherSource]")), "{n}: {:?}", c.units);
        // a worker takes it over no more than the gate counts it
        for d in ["results", "merged", "claims"] {
            let _ = std::fs::remove_dir_all(at.run.join(d));
        }
        let _ = std::fs::remove_file(at.run.join("packs/B_B/control0.pack.zst"));
        let o = at.drive();
        assert_eq!(o.status.code(), Some(0), "{n}: {}", text(&o));
        let now = Pack::read(&packs(at)).unwrap();
        assert_eq!(usage(&now)["attempts"].is_null(), n == 0, "{n}");
        assert!(n == 0 || (&now.index.graphs, &usage(&now)["attempts"]) == (&was.index.graphs, &usage(&was)["attempts"]), "{n}: read from the same archive again");
    }
}

/// A graph that failed on the cluster is closed by a value computed here, not by another archive's.
#[test]
fn a_cut_read_from_archives_closes_no_graph() {
    let id = "B_B-00000001";
    let w = world(&[("B_B", 0, 1)], 4, &[("B_B#0:1", "needs 1.5")], &operations(5.0, 0.0, ""));
    let dir = w.run.parent().unwrap().to_path_buf();
    let first = Store::new(&w, "cluster", |_| ());
    // both processes at their limit of time
    first.unit(&w, "B_B", 0, "1_0_0", |a| {
        let one = a.graphs[1]["attempts"][0].clone();
        a.graphs[1]["attempts"][1] = one;
        a.graphs[1]["attempts"][1]["attempt"] = json!(2);
        a.files.retain(|f, _| !f.starts_with(&format!("{id}/2/")));
        let again: Vec<(String, Vec<u8>)> = a.files.iter().filter_map(|(f, b)| Some((format!("{id}/2/{}", f.strip_prefix(&format!("{id}/1/"))?), b.clone()))).collect();
        a.files.extend(again);
    });
    first.give(&w.run);
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    assert_eq!(graph(&w.pack("B_B", "c0"), 1).state, GraphState::TimedOut);
    let more = Store::new(&w, "more", |_| ());
    more.unit(&w, "B_B", 0, "2_0_0", |_| ());
    let r = cut_of(&w, &dir.join("from_archives"), &[id], &w.root.join("settings.toml"), &operations(5.0, 0.0, ""));
    more.give(&r.run);
    let o = r.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    assert_eq!(graph(&r.pack("B_B", "c0"), 0).state, GraphState::Ok);
    let c = w.gate_with("gate", &[&r], None, &w.confirm("list.json", &[id], &[]));
    assert!(!c.verdict.accepted && c.why.iter().any(|w| w.contains(&format!("[TakenOver] the value of {id} in "))), "{:?}", c.why);
}

/// Two processes of a graph failed on the cluster at their memory: its value comes from the supplement, and the
/// reconciliation counts it apart.
#[test]
fn the_graphs_of_the_supplement_are_counted_apart_from_the_archives() {
    let id = "B_B-00000001";
    let w = world(&[("B_B", 0, 1)], 4, &[("B_B#0:1", "unless GAMMALOOP_EARLY=0 kill")], &operations(5.0, 0.0, ""));
    let dir = w.run.parent().unwrap().to_path_buf();
    let s = Store::new(&w, "cluster", |_| ());
    let ended = |by: [&'static str; 2]| move |a: &mut Archive| (0..2).for_each(|n| a.graphs[1]["attempts"][n]["ended_by"] = json!(by[n]));
    s.unit(&w, "B_B", 0, "1_0_0", ended(["guard", "guard"]));
    s.give(&w.run);
    assert_eq!(w.drive().status.code(), Some(0));
    let again = dir.join("again.txt");
    std::fs::write(&again, format!("{id}\n")).unwrap();
    let switch = format!("other_switches = {{ GAMMALOOP_EARLY = \"0\" }}\n{}", operations(5.0, 0.0, ""));
    let r = cut_of(&w, &dir.join("early"), &[id], &w.root.join("settings.toml"), &switch);
    with_input(&r.run, "compute_again", &again);
    let o = r.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let list = w.confirm("list.json", &[id], &[("GAMMALOOP_EARLY", "0")]);
    let c = w.gate_with("gate", &[&r], None, &list);
    assert!(c.verdict.accepted, "{:?}", c.why);
    let frozen = dir.join("frozen.tsv");
    let o = Command::new(BIN).args(["packed", "freeze", "--kit-sha256", &s.sealed_sha256, "--store"]).arg(&s.store).arg("--out").arg(&frozen).output().unwrap();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let call = |name: &str, verdict: &Path| {
        let of = |p: &Path| sha256_file(p).unwrap();
        let mut c = Command::new(BIN);
        c.args(["packed", "reconcile", "--list"]).arg(&frozen).args(["--list-sha256", &of(&frozen), "--verdict"]).arg(verdict);
        c.args(["--verdict-sha256", &of(verdict), "--index"]).arg(w.root.join(INDEX_FILE)).args(["--kit-sha256", &s.sealed_sha256]);
        c.args(["--plan-sha256", "none", "--seal-sha256", &w.index.seal_sha256, "--stages", "standin", "--classes", "B_B", "--out"]).arg(dir.join(name));
        let o = c.output().unwrap();
        let doc: Reconciliation = serde_json::from_slice(&std::fs::read(dir.join(name).join("reconciliation.json")).unwrap()).unwrap();
        (o.status.code().unwrap(), doc, text(&o))
    };
    let verdict = dir.join("gate/verdict.json");
    let (rc, doc, said) = call("complete", &verdict);
    assert_eq!((rc, doc.complete, doc.from_supplement, doc.classes["B_B"].from_supplement, doc.classes["B_B"].graphs), (0, true, 1, 1, 4), "{doc:?}");
    assert!(said.contains("\ncomplete, with 1 graphs from the supplement\n") && doc.supplement_sha256 == Some(sha256_file(&list).unwrap()), "{said}");
    // a verdict that names no such graph, and one that names another
    let was: Value = serde_json::from_slice(&std::fs::read(&verdict).unwrap()).unwrap();
    for (name, graphs, n) in [("none", json!([]), 1), ("another", {
        let mut g = was["supplement"]["graphs"].clone();
        g[0]["graph"] = json!("B_B-00000002");
        g
    }, 2)] {
        let mut v = was.clone();
        v["supplement"]["graphs"] = graphs;
        let path = dir.join(format!("gate/verdict_{name}.json"));
        std::fs::write(&path, v.to_string()).unwrap();
        let (rc, doc, said) = call(name, &path);
        assert!(rc == 2 && !doc.complete && doc.exceptions.len() == n && said.contains("not complete"), "{name}: {:?}", doc.exceptions);
        assert!(doc.exceptions.iter().any(|e| e.starts_with(&format!("The graph {id} has no value in "))), "{:?}", doc.exceptions);
        assert_eq!(doc.exceptions.iter().filter(|e| e.contains("B_B-00000002 from the supplement")).count(), n - 1);
    }
    // the pack of the cut is read as well: another one in its place, whole as it is
    let pack = r.run.join("packs/B_B/c0.pack.zst");
    let good = std::fs::read(&pack).unwrap();
    let mut parts = parts_of(&r.pack("B_B", "c0"));
    let mut other = usage(&r.pack("B_B", "c0"));
    other["utc"] = json!("2026-01-01T00:00:00Z");
    parts.members.insert("usage".into(), format!("{other}\n").into_bytes());
    gammaloop_renorm::packed::container::write_proven(&pack, &parts).unwrap();
    let mut c = Command::new(BIN);
    c.args(["packed", "reconcile", "--list"]).arg(&frozen).args(["--list-sha256", &sha256_file(&frozen).unwrap(), "--verdict"]).arg(&verdict);
    c.args(["--verdict-sha256", &sha256_file(&verdict).unwrap(), "--index"]).arg(w.root.join(INDEX_FILE)).args(["--kit-sha256", &s.sealed_sha256]);
    c.args(["--plan-sha256", "none", "--seal-sha256", &w.index.seal_sha256, "--stages", "standin", "--classes", "B_B", "--out"]).arg(dir.join("cut_changed"));
    let o = c.output().unwrap();
    assert!(o.status.code() == Some(1) && text(&o).contains("[PackChanged]"), "{}", text(&o));
    std::fs::write(&pack, good).unwrap();
    // a second process that died in another way is no failure at a limit
    let t = Store::new(&w, "crashed", |_| ());
    t.unit(&w, "B_B", 0, "1_0_0", ended(["guard", "outside"]));
    let crashed = run_over(&dir, "crashed_run", w.root.clone(), w.index.clone(), &w.root.join("model.json"), &w.root.join("settings.toml"), &operations(5.0, 0.0, ""), 2);
    t.give(&crashed.run);
    assert_eq!(crashed.drive().status.code(), Some(0));
    let c = crashed.gate_with("crashed_gate", &[&r], None, &list);
    assert!(c.why.len() == 1 && c.why[0].contains("[NotFailedTwice] 1 of its 2 runs") && c.why[0].contains("crashed: "), "{:?}", c.why);
}

/// The control run of a value that came from elsewhere ran on another node.
#[test]
fn a_control_on_the_node_of_the_value_is_none() {
    let w = world(&[("B_B", 0, 1), ("X_X", 0, 1), ("Y_Y", 0, 1)], 4, &[], &operations(5.0, 0.0, ""));
    let s = Store::new(&w, "cluster", |_| ());
    // its first label in lower case is this node's
    s.unit(&w, "B_B", 0, "1_0_0", |a| a.head["who"]["host"] = json!(format!("{}.lab", node_name().to_uppercase())));
    s.unit(&w, "X_X", 0, "1_1_0", |a| drop(a.head["who"].as_object_mut().unwrap().remove("host")));
    s.unit(&w, "Y_Y", 0, "1_2_0", |_| ());
    s.give(&w.run);
    assert_eq!(w.drive().status.code(), Some(0));
    let c = w.gate("gate", &[], None);
    assert_eq!((c.verdict.passed, c.verdict.runs[0].same_host.len()), (1, 0), "{:?}", c.why);
    for (class, why) in [("B_B", "[SameHost]"), ("X_X", "[UnknownHost]")] {
        assert!(c.why.iter().any(|w| w.starts_with(&format!("{class}\t{class}#control0: ")) && w.contains(why)), "{class}: {:?}", c.why);
    }
}

/// Packs read from archives whose session tells of one start more, there before the control runs are made: another process
/// that names a graph with a value and of which nothing else is told, and a second start of the very process of a value,
/// which would move that value to another node.
#[test]
fn one_start_too_many_leaves_no_value_alone_and_no_pair_standing() {
    let classes = ["B_B", "H_H", "X_X", "Y_Y"];
    let w = world(&classes.map(|c| (c, 0, 1)), 12, &[], &operations(5.0, 0.0, ""));
    let s = Store::new(&w, "cluster", |_| ());
    // the values of two classes were made on the node of the control runs
    let here = |a: &mut Archive| a.head["who"]["host"] = json!(node_name());
    s.unit(&w, "B_B", 0, "1_0_0", here);
    s.unit(&w, "X_X", 0, "1_1_0", here);
    s.unit(&w, "Y_Y", 0, "1_2_0", |_| ());
    s.unit(&w, "H_H", 0, "1_3_0", |_| ());
    s.give(&w.run);
    assert_eq!(w.drive().status.code(), Some(0));
    let sampled = |class: &str| w.index.units[class][0].control[0];
    let free = |class: &str| (0..12).find(|g| !w.index.units[class][0].control.contains(g)).unwrap();
    for (class, number, named) in [("B_B", None, sampled("B_B")), ("X_X", None, free("X_X")), ("Y_Y", Some(99), free("Y_Y")), ("H_H", Some(99), 12)] {
        let p = w.pack(class, "c0");
        let mut parts = parts_of(&p);
        let of = graph(&p, sampled(class)).process;
        // of the last class a graph that the unit does not have: the same change of the pack, and nothing against it
        let id = format!("{class}-{named:08}");
        let more = json!({"event": "process", "utc": "2026-01-01T00:00:00Z", "host": "far", "process": number.unwrap_or(of), "pass": 1, "graphs": [id]});
        parts.members.get_mut("session").unwrap().extend_from_slice(format!("{more}\n").as_bytes());
        gammaloop_renorm::packed::container::write_proven(&w.run.join(format!("packs/{class}/c0.pack.zst")), &parts).unwrap();
        std::fs::remove_file(w.run.join(format!("packs/{class}/control0.pack.zst"))).unwrap();
    }
    for d in ["results", "merged", "claims"] {
        let _ = std::fs::remove_dir_all(w.run.join(d));
    }
    let o = w.drive();
    let c = w.gate("gate", &[], None);
    assert_eq!(c.verdict.not_passed.keys().map(String::as_str).collect::<Vec<_>>(), ["B_B", "X_X", "Y_Y"], "{:?}\n{}", c.why, text(&o));
    let y = format!("Y_Y-{:08}", free("Y_Y"));
    let of = graph(&w.pack("Y_Y", "c0"), free("Y_Y")).process;
    let alone = format!("Y_Y\t[ComputeAgain] {y}: the starts of the processes [{of}, 99] name it, its runs ended in [{of}]");
    assert!(c.why.iter().filter(|w| w.starts_with("Y_Y\t")).count() == 1 && c.why.iter().any(|w| w.starts_with(&alone)), "{:?}", c.why);
    for class in ["B_B", "X_X"] {
        let says = |w: &&String| w.starts_with(&format!("{class}\t{class}#0: ")) && w.contains("[NoReceipt]") && w.contains("2 starts are told, not one");
        assert_eq!(c.why.iter().filter(says).count(), 1, "{class}: {:?}", c.why);
    }
}

/// An index whose control sample is not the one its graphs' ids give.
#[test]
fn a_control_place_that_was_moved_is_seen() {
    let w = world(&[("B_B", 0, 2)], 6, &[], &operations(5.0, 0.0, ""));
    let path = w.root.join(INDEX_FILE);
    let was = std::fs::read_to_string(&path).unwrap();
    let (unit, place) = w.index.units["B_B"].iter().find_map(|u| Some((u.unit, *u.control.first()?))).unwrap();
    let moved = was.replacen(&format!("\"control\":[{place}"), &format!("\"control\":[{}", (place + 1) % 6), 1);
    assert_ne!(moved, was);
    std::fs::write(&path, moved).unwrap();
    let index = Index::read(&path).unwrap();
    let w = World { index, ..w }.twice();
    assert_eq!(w.drive().status.code(), Some(0));
    let c = w.gate("moved", &[], None);
    assert!(!c.verdict.accepted && c.why.len() == 1 && c.why[0].starts_with(&format!("B_B\tB_B#{unit}: [ControlSample] ")), "{:?}", c.why);
}

/// The frozen list of a store against the packs a gate let pass.
#[test]
fn the_archives_of_a_store_are_reconciled_with_the_packs_that_count() {
    let w = world(&[("B_B", 0, 2), ("X_X", 0, 1), ("Y_Y", 0, 1)], 4, &[("Y_Y#0:1", "refuse")], &operations(5.0, 0.0, ""));
    let s = Store::new(&w, "cluster", |_| ());
    let last = s.unit(&w, "B_B", 0, "1_0_0", |_| ());
    s.unit(&w, "B_B", 1, "1_1_0", |_| ());
    s.unit(&w, "X_X", 0, "1_2_0", |_| ());
    s.unit(&w, "Y_Y", 0, "1_3_0", |_| ());
    s.give(&w.run);
    assert_eq!(w.drive().status.code(), Some(0));
    let dir = w.run.parent().unwrap().to_path_buf();
    let c = w.gate("gate", &[], None);
    assert_eq!((c.verdict.passed, c.verdict.trial.clone()), (2, None), "{:?}", c.why);
    let freeze = |name: &str| -> PathBuf {
        let out = dir.join(name);
        let o = Command::new(BIN).args(["packed", "freeze", "--kit-sha256", &s.sealed_sha256, "--store"]).arg(&s.store).arg("--out").arg(&out).output().unwrap();
        assert_eq!(o.status.code(), Some(0), "{}", text(&o));
        out
    };
    // the exit code, and the document or the words of the refusal; the third class did not pass
    let call = |name: &str, list: &Path, gate: &str, change: &[(&str, &str)]| -> (i32, Result<Reconciliation, String>) {
        let verdict = dir.join(gate).join("verdict.json");
        let out = dir.join(name);
        let of = |p: &Path| sha256_file(p).unwrap();
        let mut args: BTreeMap<&str, String> = BTreeMap::from([
            ("--list", list.display().to_string()),
            ("--list-sha256", of(list)),
            ("--verdict", verdict.display().to_string()),
            ("--verdict-sha256", of(&verdict)),
            ("--index", w.root.join(INDEX_FILE).display().to_string()),
            ("--kit-sha256", s.sealed_sha256.clone()),
            ("--plan-sha256", "none".into()),
            ("--seal-sha256", w.index.seal_sha256.clone()),
            ("--stages", "standin".into()),
            ("--classes", "B_B,X_X".into()),
            ("--out", out.display().to_string()),
        ]);
        change.iter().for_each(|(k, v)| drop(args.insert(k, (*v).to_owned())));
        let o = Command::new(BIN).args(["packed", "reconcile"]).args(args.iter().flat_map(|(k, v)| [*k, v.as_str()])).output().unwrap();
        let doc = std::fs::read(out.join("reconciliation.json")).map(|b| serde_json::from_slice(&b).unwrap()).map_err(|_| text(&o));
        assert_eq!(out.exists(), doc.is_ok());
        (o.status.code().unwrap(), doc)
    };
    let list = freeze("list.tsv");
    let (rc, doc) = call("complete", &list, "gate", &[]);
    let doc = doc.unwrap();
    assert_eq!((rc, doc.partial, doc.complete, doc.exceptions.len()), (3, true, false, 0), "{doc:?}");
    assert_eq!(doc.omitted.iter().map(|(c, s)| format!("{c}: {s}")).collect::<Vec<_>>(), ["Y_Y: not passed, 1 reasons"]);
    let count = |c: &str| (doc.classes[c].graphs, doc.classes[c].packs, doc.classes[c].archives);
    assert_eq!((count("B_B"), count("X_X"), doc.classes.len()), ((8, 2, 2), (4, 1, 1), 2));
    assert_eq!((doc.outside.archives, &doc.outside.classes[..]), (1, &["Y_Y".to_owned()][..]));
    assert_eq!(doc.passed_packs_sha256, c.verdict.files["passed_packs.tsv"]);
    // a passed class that is not asked for is named as well
    let (rc, doc) = call("one_class", &list, "gate", &[("--classes", "B_B")]);
    let doc = doc.unwrap();
    assert_eq!((rc, doc.complete, doc.omitted["X_X"].as_str(), doc.omitted.len()), (3, false, "passed", 2), "{doc:?}");
    // a scope that is empty or of something else has no answer
    let zero = "0".repeat(64);
    for (name, change, why) in [
        ("no_class", ("--classes", ""), "[Scope]"),
        ("not_passed", ("--classes", "B_B,X_X,Y_Y"), "the gate let 0 packs of Y_Y pass, the seal has 1 chunks"),
        ("unknown", ("--classes", "B_B,Z_Z"), "the seal has no class Z_Z"),
        ("twice", ("--classes", "B_B,B_B"), "one twice"),
        ("stage", ("--stages", "2a"), "no class with graphs in the stage"),
        ("kit", ("--kit-sha256", zero.as_str()), "the kit of the list is"),
        ("plan", ("--plan-sha256", zero.as_str()), "the plan of the run is none"),
        ("seal", ("--seal-sha256", zero.as_str()), "the seal of the run is"),
        ("list", ("--list-sha256", zero.as_str()), "has the sha256"),
        ("verdict", ("--verdict-sha256", zero.as_str()), "has the sha256"),
    ] {
        let (rc, doc) = call(name, &list, "gate", &[change]);
        let said = doc.unwrap_err();
        assert!(rc == 1 && said.contains(why), "{name}: {rc} {said}");
    }
    // a verdict on a trial is said to be one
    w.gate_by("trial", &[], None, false, None);
    let (rc, doc) = call("on_a_trial", &list, "trial", &[]);
    let doc = doc.unwrap();
    assert!(rc == 2 && !doc.complete && doc.exceptions.len() == 1 && doc.exceptions[0].contains("on a trial"), "{doc:?}");
    // an archive that came later, one of a job that died before its side file, one with other bytes, one that is gone
    let late = s.unit(&w, "B_B", 1, "2_0_0", |_| ());
    let dead = s.unit(&w, "X_X", 0, "2_1_0", |_| ());
    std::fs::remove_file(dead.with_file_name("c0.2_1_0.tar.zst.json")).unwrap();
    let mut bytes = std::fs::read(&last).unwrap();
    *bytes.last_mut().unwrap() ^= 1;
    std::fs::write(&last, bytes).unwrap();
    std::fs::remove_file(last.with_file_name("c1.1_1_0.tar.zst")).unwrap();
    let (rc, doc) = call("differs", &freeze("later.tsv"), "gate", &[]);
    let doc = doc.unwrap();
    let has = |a: &str, b: &str| doc.exceptions.iter().filter(|e| e.contains(a) && e.contains(b)).count();
    assert_eq!((rc, doc.complete, doc.exceptions.len()), (2, false, 4), "{:?}", doc.exceptions);
    assert_eq!(has("B_B/c1.2_0_0.tar.zst", "no pack knows it") + has("X_X/c0.2_1_0.tar.zst", "no pack knows it"), 2);
    assert_eq!((has("B_B/c0.1_0_0.tar.zst", "in the list, and packs/B_B/c0.pack.zst was read from"), has("B_B/c1.1_1_0.tar.zst", "is not in the list")), (1, 1));
    // a pack changed after the gate
    drop(late);
    std::fs::copy(w.run.join("packs/B_B/c0.pack.zst"), w.run.join("packs/B_B/c1.pack.zst")).unwrap();
    assert!(call("changed", &list, "gate", &[]).1.unwrap_err().contains("[PackChanged]"));
}

/// Archives of the first format; one whose job ended early, with a graph without a process and one that was stopped; and
/// one of whose attempts a file could not be read. What an archive has finished counts, and nothing else does.
#[test]
fn a_unit_that_is_not_whole_counts_for_what_it_has_finished() {
    let w = world(&[("B_B", 0, 1), ("C_C", 0, 1)], 4, &[], &operations(5.0, 0.0, ""));
    let s = Store::new(&w, "cluster", |_| ());
    fn first_format(a: &mut Archive) {
        a.head["format"] = json!("g5job.unit/1");
        a.head.as_object_mut().unwrap().remove("whole");
        for t in a.graphs.iter_mut().flat_map(|g| g["attempts"].as_array_mut().unwrap()) {
            let t = t.as_object_mut().unwrap();
            assert!(t.remove("faults").is_some() && t.remove("left_out").is_some());
        }
    }
    s.unit(&w, "C_C", 0, "1_0_0", first_format);
    s.unit(&w, "B_B", 0, "1_0_0", |a| {
        a.head["whole"] = json!(false);
        // graph 0 is finished; 1 has no process; 2 was stopped; of 3 the log could not be read, though its record is there
        a.graphs[1]["attempts"] = json!([]);
        a.files.retain(|f, _| !f.starts_with("B_B-00000001/") && f != "B_B-00000002/1/records.jsonl.journal" && f != "B_B-00000003/1/engine.log");
        let stopped = &mut a.graphs[2]["attempts"][0];
        (stopped["code"], stopped["signal"], stopped["ended_by"]) = (json!(null), json!(9), json!("stop"));
        a.graphs[3]["attempts"][0]["faults"] = json!(["engine.log: Input/output error"]);
        a.graphs[0]["attempts"][0]["left_out"] = json!(["folder"]);
        a.files.insert("B_B-00000000/1/notes.txt".into(), b"?".to_vec());
    });
    let (rc, look) = s.look(&w);
    assert_eq!((rc, &look["archives"], &look["graphs"], &look["graphs_ended_0"], &look["graphs_not_begun"]), (0, &json!(2), &json!(8), &json!(5), &json!(1)), "{look}");
    assert_eq!(look["not_whole"], json!(["B_B/c0.1_0_0.tar.zst"]));
    assert_eq!(look["faults"], json!(["B_B/c0.1_0_0.tar.zst: B_B-00000003/1: engine.log: Input/output error"]));
    let other = ["notes.txt", "folder"].map(|f| format!("B_B-00000000/1/{f}"));
    assert_eq!(look["other_files"], json!(other.each_ref().map(|f| format!("B_B/c0.1_0_0.tar.zst: {f}"))));
    s.give(&w.run);
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    use GraphState::*;
    let states = |p: &Pack| p.index.graphs.iter().map(|g| g.state).collect::<Vec<_>>();
    assert_eq!(states(&w.pack("C_C", "c0")), [Ok; 4]);
    let p = w.pack("B_B", "c0");
    assert_eq!(states(&p), [Ok, NotStarted, Crashed, Crashed]);
    let details = [(1, "no process of it"), (2, "ended by stop"), (3, "not stored whole (engine.log: Input/output error)")];
    for (k, why) in details {
        assert!(graph(&p, k).detail.contains(why), "{k}: {}", graph(&p, k).detail);
    }
    let u = &usage(&p)["attempts"];
    assert_eq!((&u["archives"][0]["whole"], &u["archives"][0]["other_files"]), (&json!(false), &json!(other)));
    assert_eq!(u["faults"], json!([{"graph": "B_B-00000003", "attempt": "c0.1_0_0.tar.zst/1", "faults": ["engine.log: Input/output error"]}]));

    // the unit done again: the finished graphs of both archives count, and the one they share is compared
    let again = world(&[("B_B", 0, 1)], 4, &[], &operations(5.0, 0.0, ""));
    let s = Store::new(&again, "cluster", |_| ());
    s.unit(&again, "B_B", 0, "1_0_0", |a| {
        a.head["whole"] = json!(false);
        a.graphs[1]["attempts"] = json!([]);
        a.files.retain(|f, _| !f.starts_with("B_B-00000001/"));
        a.graphs[3]["attempts"][0]["faults"] = json!(["graph.dot: not the text that was meant"]);
        *a.files.get_mut("B_B-00000003/1/graph.dot").unwrap() = b"other".to_vec();
    });
    s.unit(&again, "B_B", 0, "2_0_0", |_| ());
    s.give(&again.run);
    let o = again.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let p = again.pack("B_B", "c0");
    assert_eq!(states(&p), [Ok; 4]);
    assert_eq!([0, 1, 2, 3].map(|k| graph(&p, k).attempts), [2, 1, 2, 2]);
    let repeats: Vec<Value> = usage(&p)["repeats"].as_array().unwrap().clone();
    assert!(repeats.len() == 2 && repeats.iter().all(|r| r["compared"]["result"] == "equal"), "{repeats:?}");
}

/// A store that is still being filled: each drive reads the units whose every graph ended with 0 and leaves the others,
/// with their control units, for the next; the last drive reads what there is.
#[test]
fn a_store_is_read_as_its_archives_arrive() {
    let w = world(&[("B_B", 0, 2), ("B_gh_B", 1, 1)], 4, &[], &operations(5.0, 0.0, "attempts_arrive = true\n"));
    let s = Store::new(&w, "cluster", |_| ());
    s.give(&w.run);
    // a process that was larger there than this host's memory
    s.unit(&w, "B_B", 0, "1_0_0", |a| a.graphs[0]["attempts"][0]["peak_mb"] = json!(5e5));
    s.unit(&w, "B_B", 1, "1_1_0", |a| {
        a.head["whole"] = json!(false);
        a.graphs[1]["attempts"] = json!([]);
        a.files.retain(|f, _| !f.starts_with("B_B-00001001/"));
    });
    let there = || -> Vec<String> {
        let find = |c: &str| std::fs::read_dir(w.run.join("packs").join(c)).into_iter().flatten().map(|e| format!("{c}/{}", e.unwrap().file_name().to_str().unwrap())).collect::<Vec<_>>();
        let mut all: Vec<String> = ["B_B", "B_gh_B"].iter().flat_map(|c| find(c)).filter(|n| !n.contains("control")).collect();
        all.sort();
        all
    };
    let o = w.drive();
    assert_eq!(o.status.code(), Some(6), "{}", text(&o));
    assert!(text(&o).contains("2 units wait for their attempts"), "{}", text(&o));
    assert_eq!(there(), ["B_B/c0.pack.zst"]);
    let (rc, v) = s.unread(&w);
    assert_eq!((rc, &v["packs"], &v["units_with_archives_and_no_pack"], &v["differ"]), (0, &json!(1), &json!(1), &json!([])), "{v}");
    let (records, _) = gammaloop_renorm::fsutil::read_checked_lines(&first_file(&w.run.join("records/standin"))).unwrap();
    let record = records.iter().map(|l| serde_json::from_str::<Value>(l).unwrap()).find(|r| r["unit"] == "B_B#0").unwrap();
    assert!(record["peak_rss_mb"].as_f64().unwrap() < 1e5, "{record}");
    assert_eq!(graph(&w.pack("B_B", "c0"), 0).peak_rss_mb, 5e5, "the pack keeps it");
    let left = &w.events("not_home")[0]["units"];
    assert_eq!(left, &json!({"B_B#1": "c1.1_1_0.tar.zst: 3 of 4 graphs ended with 0", "B_gh_B#0": "no archive"}));
    s.unit(&w, "B_gh_B", 0, "2_0_0", |_| ());
    let o = w.drive();
    assert_eq!(o.status.code(), Some(6), "{}", text(&o));
    assert_eq!(there(), ["B_B/c0.pack.zst", "B_gh_B/c0.pack.zst"]);
    assert!(w.events("quarantined").is_empty() && w.events("crash").is_empty(), "a unit on its way has not failed");
    // nothing more comes
    let path = w.run.join("config.toml");
    let config = std::fs::read_to_string(&path).unwrap();
    std::fs::write(&path, config.replace("attempts_arrive = true", "attempts_arrive = false")).unwrap();
    let o = w.drive();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    assert_eq!(there(), ["B_B/c0.pack.zst", "B_B/c1.pack.zst", "B_gh_B/c0.pack.zst"]);
    let states: Vec<GraphState> = w.pack("B_B", "c1").index.graphs.iter().map(|g| g.state).collect();
    assert_eq!(states, [GraphState::Ok, GraphState::NotStarted, GraphState::Ok, GraphState::Ok]);
    // an archive that comes after that is found, and so is one that is gone
    s.unit(&w, "B_B", 1, "3_0_0", |_| ());
    let first = s.store.join("out").join(&s.sealed_sha256[..16]).join("B_B/c0.1_0_0.tar.zst.json");
    std::fs::remove_file(first).unwrap();
    let (rc, v) = s.unread(&w);
    let differ = json!(["B_B/c0.1_0_0.tar.zst: read, and not in the store as it was", "B_B/c1.3_0_0.tar.zst: its unit was read without it"]);
    assert_eq!((rc, &v["packs"], &v["differ"]), (2, &json!(3), &differ), "{v}");
}

#[test]
fn an_archive_that_is_not_as_it_was_sealed_is_refused_by_name() {
    type Change = fn(&mut Archive);
    fn first(a: &mut Archive, file: &str) -> Vec<u8> {
        let key = a.files.keys().find(|k| k.ends_with(&format!("/1/{file}"))).unwrap().clone();
        a.files.get_mut(&key).unwrap().push(b' ');
        a.files[&key].clone()
    }
    let changes: [(&str, Change, &str); 15] = [
        ("A_A", |a| a.head["kit"] = json!("k"), "another kit"),
        ("B_B", |a| a.head["chunk_sha256"] = json!("c"), "another chunk_sha256"),
        ("C_C", |a| a.head["ghost"] = json!(true), "another ghost number"),
        ("D_D", |a| a.head["inputs"]["seal of the graphs"] = json!("s"), "another inputs"),
        ("E_E", |a| drop(first(a, "graph.dot")), "the DOT file is not the one its line names"),
        ("F_F", |a| a.graphs[0]["dot_sha256"] = json!(sha256_hex(&first(a, "graph.dot"))), "the DOT file is not that of the sealed chunk"),
        ("G_G", |a| drop(first(a, "commands.toml")), "its command text is not the kit's"),
        ("H_H", |a| drop(a.files.insert("G_G-0/1/x".into(), vec![])), "files of no attempt"),
        ("I_I", |a| drop(first(a, "records.jsonl")), "its records are not the sealed ones"),
        ("J_J", |a| a.head["graphs"] = json!(3), "its first line says 3"),
        ("K_K", |a| drop(a.graphs.pop()), "1 graphs, its first line says 2"),
        ("O_O", |a| a.head["ended_0"] = json!(1), "2 of 2 graphs ended with 0, its first line says Some(1)"),
        ("P_P", |a| a.head["whole"] = json!(null), "another whole"),
        ("Q_Q", |a| drop(a.graphs[0]["attempts"][0].as_object_mut().unwrap().remove("faults")), "does not say its faults"),
        ("R_R", |a| drop(a.files.remove(&format!("{}/1/engine.log", a.graphs[0]["graph"].as_str().unwrap()))), "has not its DOT file, command text and log"),
    ];
    let mut all: Vec<(&str, u64, usize)> = changes.iter().map(|(c, _, _)| (*c, 0, 1)).collect();
    all.extend([("L_L", 0, 1), ("M_M", 0, 1), ("N_N", 0, 1)]);
    let w = world(&all, 2, &[], &operations(5.0, 0.0, ""));
    let s = Store::new(&w, "cluster", |_| ());
    for (class, change, _) in changes {
        s.unit(&w, class, 0, "1_0_0", change);
    }
    // no archive of L_L; that of M_M is cut; N_N is as it must be
    let path = s.unit(&w, "M_M", 0, "1_0_0", |_| ());
    let bytes = std::fs::read(&path).unwrap();
    std::fs::write(&path, &bytes[..bytes.len() - 9]).unwrap();
    s.unit(&w, "N_N", 0, "1_0_0", |_| ());
    // the look at the store names them as well, but for the one whose journal speaks against its record
    let (rc, look) = s.look(&w);
    let count = |k: &str| look[k].as_array().unwrap().len();
    assert_eq!((rc, count("refused"), count("not_complete"), &look["archives"]), (2, changes.len() - 1, 1, &json!(2)), "{look}");
    s.give(&w.run);
    let o = w.drive();
    assert_eq!(o.status.code(), Some(5), "{}", text(&o));
    let events: Vec<String> = std::fs::read_dir(w.run.join("events")).unwrap().map(|e| std::fs::read_to_string(e.unwrap().path()).unwrap()).collect();
    let events = events.join("\n");
    let whys = changes.iter().map(|(c, _, why)| (*c, *why)).chain([("L_L", "no complete archive of L_L#0 ()"), ("M_M", "its side file says")]);
    for (class, why) in whys {
        assert!(events.lines().any(|l| l.contains(&format!("{class}#0")) && l.contains(why)), "{class}: {why}\n{events}");
        assert!(!w.run.join(format!("packs/{class}/c0.pack.zst")).exists(), "{class}");
    }
    // a control unit whose main unit was given up is given up by name; it is no failure of the host, which would end the drive
    let open = w.incomplete();
    assert!(open.len() == changes.len() + 2 && !open.contains_key("N_N"), "{open:?}");
    assert!(events.lines().any(|l| l.contains("L_L#control0") && l.contains("NoMainPack")), "{events}");
    assert!(w.pack("N_N", "c0").index.graphs.iter().all(|g| g.state == GraphState::Ok));
}

#[test]
fn two_results_of_a_graph_that_differ_stop_the_drive_and_a_kit_of_another_run_is_refused() {
    let w = world(&[("B_B", 0, 1)], 2, &[], &operations(5.0, 0.0, ""));
    let s = Store::new(&w, "cluster", |_| ());
    s.unit(&w, "B_B", 0, "1_0_0", |_| ());
    s.unit(&w, "B_B", 0, "2_0_0", |a| {
        let key = "B_B-00000001/1/records.jsonl";
        let mut r: Value = serde_json::from_slice(&a.files[key]).unwrap();
        r["keys"]["(0,2)"] = json!(r["keys"]["(0,2)"].as_i64().unwrap() + 1);
        a.files.insert(key.into(), format!("{r}\n").into_bytes());
        let journal = a.files.get_mut("B_B-00000001/1/records.jsonl.journal").unwrap();
        let lines: Vec<String> = std::str::from_utf8(journal).unwrap().lines().map(str::to_owned).collect();
        let mut last: Value = serde_json::from_str(lines.last().unwrap()).unwrap();
        last["records_sha256"] = json!(sha256_hex(format!("{r}\n").as_bytes()));
        *journal = format!("{}\n{last}\n", lines[..lines.len() - 1].join("\n")).into_bytes();
    });
    s.give(&w.run);
    let o = w.drive();
    assert_eq!(o.status.code(), Some(4), "{}", text(&o));
    assert!(text(&o).contains("RepeatDiffers") && text(&o).contains("B_B-00000001"), "{}", text(&o));
    assert_eq!(usage(&w.pack("B_B", "c0"))["repeats"].as_array().unwrap().len(), 2, "the evidence stays");

    let route = StandinRoute {
        program: vec![BIN.to_owned(), "engine".to_owned()],
        program_sha256: sha256_file(Path::new(BIN)).unwrap(),
        model: w.root.join("model.json"),
        model_sha256: sha256_file(&w.root.join("model.json")).unwrap(),
        settings: w.root.join("settings.toml"),
        other_switches: BTreeMap::new(),
    };
    let open = |s: &Store| Attempts::open(&s.input(), &w.index).and_then(|a| route.check_kit(&a.kit)).map_err(|e| format!("{e:#}"));
    assert_eq!(open(&s), Ok(()));
    let table = String::from_utf8(std::fs::read(w.root.join("CHUNKS.tsv")).unwrap()).unwrap();
    let other = "f".repeat(64);
    let edits: [(&str, &str, Vec<u8>, &str); 6] = [
        ("model", "in/model.json", b"{}".to_vec(), "in/model.json is not this run's"),
        ("settings", "in/settings.toml", b"a = 1\n".to_vec(), "in/settings.toml is not this run's"),
        ("options", "in/commands.txt", COMMANDS.replace("@SPACE@", "--trace on@SPACE@").into_bytes(), "--trace"),
        ("env", "in/env.txt", b"A=1\n".to_vec(), "environment"),
        ("seal", "in/chunks.tsv", table.replace(&w.index.seal_sha256, &other).into_bytes(), "OtherChunkTable"),
        ("chunk", "in/chunks.tsv", table.replace(&w.index.units["B_B"][0].tar.sha256, &other).into_bytes(), "OtherChunkTable"),
    ];
    for (name, file, bytes, why) in edits {
        let e = open(&Store::new(&w, name, |f| drop(f.insert(file, bytes)))).unwrap_err();
        assert!(e.contains(why), "{name}: {e}");
    }
    // a file of the kit that is not the sealed one, and a list that is not the one the run names
    std::fs::write(s.kit.join("in/env.txt"), "B=2\n").unwrap();
    assert!(open(&s).unwrap_err().contains("in/env.txt is not the file SEALED names"));
    std::fs::write(s.kit.join("SEALED"), "").unwrap();
    assert!(open(&s).unwrap_err().contains("SEALED of"));
}
