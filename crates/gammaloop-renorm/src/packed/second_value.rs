//! Which graphs need a second value: THE rule ([`second_value`]), the same for the look into a cluster's store
//! ([`super::take::Attempts::survey`]) and for the gate ([`of_pack`]); and what speaks against a run that is to give one
//! ([`Told::doubt`]).
//!
//! A value computed here never stands alone: every graph of a main unit of a run here that has a value or was begun is
//! on the list, whatever its session and its index tell of the runs. A value from a cluster's archives stands alone
//! only on positive evidence: exactly one run of the graph was begun, it left a value, its process is told once, with
//! this graph alone, no other start names the graph, it is the run that the index names, and it ended by itself with 0,
//! its log is whole and was read for warnings, and the engine's journal has one start and one end of the graph, both of
//! its first attempt, not resumed and bound to the record. What is not told, told twice or told in another form is no
//! evidence.
//!
//! Every other graph is on the list, with the reason, whether it has a value or not: the list goes with the graph into
//! every cut that repairs it, and a value of it passes only when another run of the graph alone has the same
//! ([`super::unit::AGAIN_INPUT`], [`super::closing`]). Two values that came home are no exception: that their processes were
//! in order is not known of either.
//!
//! That other run, a control unit's, is asked for the same evidence at each step, when it is made, when its pack is written
//! or taken over and when the gate judges it. One that does not show it does not count, and is made again.

use std::collections::{BTreeMap, BTreeSet};

use eyre::{Result, WrapErr};
use serde_json::{Value, json};

use super::container::{GraphState, Pack, PackedGraph};
use super::session::Event;
use crate::fsutil::sha256_hex;

/// The log of a process.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Log {
    /// Whole, and read for warnings.
    Read,
    /// Its middle was left out before anybody read it.
    Cut,
    /// Lost, or nothing says that it was read.
    NotRead,
}

/// One run of a graph.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RunOf {
    /// The engine sealed it with a value.
    pub value: bool,
    /// What is wrong with its process or with what is told of it; `None`: it had this graph alone and ended by itself with 0.
    pub process: Option<String>,
    pub log: Log,
    /// What is wrong with its journal ([`journal_fault`]).
    pub journal: Option<String>,
}

/// Why a graph of a cluster's archives with these runs needs a second value; `None`: it does not, or it never ran.
#[must_use]
pub fn second_value(runs: &[RunOf]) -> Option<String> {
    let run = match runs {
        [] => return None,
        [run] => run,
        many => return Some(format!("{} runs, {} of them with a value", many.len(), many.iter().filter(|r| r.value).count())),
    };
    let mut why: Vec<String> = Vec::new();
    if !run.value {
        why.push("its run left no value".into());
    }
    why.extend(run.process.clone());
    match run.log {
        Log::Read => {}
        Log::Cut => why.push("the log of its run was cut".into()),
        Log::NotRead => why.push("nothing says that the log of its run was read to its end".into()),
    }
    why.extend(run.journal.clone());
    (!why.is_empty()).then(|| why.join("; "))
}

/// What is wrong with the end of a process, which must be by itself with 0. `killed_for`: why somebody ended it.
#[must_use]
pub fn end_fault(code: Option<i32>, signal: Option<i32>, killed_for: Option<&str>) -> Option<String> {
    if (code, signal, killed_for) == (Some(0), None, None) {
        return None;
    }
    let number = |n: Option<i32>| n.map_or_else(|| "none".to_owned(), |n| n.to_string());
    let by = killed_for.map(|w| format!(", ended for {w}")).unwrap_or_default();
    Some(format!("its process did not end by itself with 0 (code {}, signal {}{by})", number(code), number(signal)))
}

fn lines(journal: &[u8]) -> Option<Vec<Value>> {
    let text = std::str::from_utf8(journal).ok()?.strip_suffix('\n')?;
    text.lines().map(|l| serde_json::from_str(l).ok()).collect()
}

/// The lines of the journal of a finished run of one graph.
const JOURNAL: [&str; 4] = ["begin", "started", "done", "finished"];

/// What is wrong with the journal of a finished run of the graph `id` alone. It must have exactly the lines [`JOURNAL`] in
/// this order: not resumed, the start and the end of this graph, each of the first attempt, and the digest of `records`.
#[must_use]
pub fn journal_fault(id: &str, records: &[u8], journal: &[u8]) -> Option<String> {
    let Some(lines) = lines(journal) else { return Some("its journal cannot be read".into()) };
    let events: Vec<&str> = lines.iter().map(|l| l["event"].as_str().unwrap_or("?")).collect();
    let [begin, started, done, finished] = &lines[..] else {
        return Some(format!("its journal has the {} lines {}, not {}", events.len(), events.join(", "), JOURNAL.join(", ")));
    };
    if events != JOURNAL {
        return Some(format!("its journal has the lines {}, not {}", events.join(", "), JOURNAL.join(", ")));
    }
    let must = [
        (begin, "resume", json!(false)),
        (started, "id", json!(id)),
        (started, "attempt", json!(1)),
        (done, "id", json!(id)),
        (done, "attempts", json!(1)),
        (finished, "records_sha256", json!(sha256_hex(records))),
    ];
    let bad = must.into_iter().find(|(line, key, value)| line[*key] != *value);
    bad.map(|(line, key, value)| format!("its journal says {} with {key} {}, not {value}", line["event"].as_str().unwrap_or("?"), line[key]))
}

/// Whether `journal` seals `records` as a finished run with a value: its last line names their digest, and the one record
/// says `ok`. For a reader without the engine's own completion check.
#[must_use]
pub fn sealed_with_a_value(records: &[u8], journal: &[u8]) -> bool {
    let last = lines(journal).and_then(|mut l| l.pop()).unwrap_or(Value::Null);
    last["event"] == "finished"
        && last["records_sha256"] == *sha256_hex(records)
        && serde_json::from_slice::<Value>(records).is_ok_and(|r| r["status"] == "ok")
}

/// The end of a run as a session tells it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct End {
    process: u32,
    place: usize,
    pass: u32,
    attempt: u32,
    /// `None`: it was cut.
    sealed: Option<GraphState>,
}

/// The start of a process as a session tells it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Start {
    /// When, and on which node.
    pub utc: String,
    pub host: String,
    pass: u32,
    /// In the order in which it takes them.
    graphs: Vec<String>,
}

/// What the session in a pack tells of its processes and runs, every line of it.
#[derive(Debug, Default)]
pub struct Told {
    /// The limits its processes had, a text for each set of them.
    pub limits: BTreeSet<String>,
    /// By process: each of its starts.
    starts: BTreeMap<u32, Vec<Start>>,
    /// By graph: the processes of the starts that name it.
    begun: BTreeMap<String, Vec<u32>>,
    /// By process: how many runs ended in it, and what is wrong with each of its own ends.
    runs_in: BTreeMap<u32, usize>,
    ends: BTreeMap<u32, Vec<Option<String>>>,
    runs: BTreeMap<String, Vec<End>>,
}

impl Told {
    /// The member `session` of a pack.
    ///
    /// # Errors
    ///
    /// A line that is no [`Event`], or one that lacks a part of it.
    pub fn of(session: &[u8]) -> Result<Told> {
        let mut told = Told::default();
        for line in std::str::from_utf8(session)?.lines() {
            let (graph, end) = match serde_json::from_str(line).wrap_err("the member session")? {
                Event::Open { wall_s, second_wall_s, rss_guard_mb, .. } => {
                    told.limits.insert(format!("{wall_s:.0} s, {second_wall_s:.0} s in a second pass, {rss_guard_mb:.0} MB"));
                    continue;
                }
                Event::Process { utc, host, process, pass, graphs } => {
                    for g in &graphs {
                        told.begun.entry(g.clone()).or_default().push(process);
                    }
                    told.starts.entry(process).or_default().push(Start { utc, host, pass, graphs });
                    continue;
                }
                Event::End { process, rc, signal, killed_for, .. } => {
                    told.ends.entry(process).or_default().push(end_fault(rc, signal, killed_for.as_deref()));
                    continue;
                }
                Event::Sealed { graph, process, place, pass, attempt, state, .. } => (graph, End { process, place, pass, attempt, sealed: Some(state) }),
                Event::Cut { graph, process, place, pass, attempt, .. } => (graph, End { process, place, pass, attempt, sealed: None }),
            };
            *told.runs_in.entry(end.process).or_default() += 1;
            told.runs.entry(graph).or_default().push(end);
        }
        Ok(told)
    }

    fn runs(&self, id: &str) -> &[End] {
        self.runs.get(id).map_or(&[], Vec::as_slice)
    }

    /// The start of the process that gave the graph `g` of a pack its value: the only one of that number, in the pass and
    /// with the graph at the place that the index names. Other graphs may have been in it, and other processes before it.
    ///
    /// # Errors
    ///
    /// What is told instead, in words: then nothing says where and when the value was made.
    pub fn start_of(&self, g: &PackedGraph) -> Result<&Start, String> {
        match self.starts_of(g.process) {
            [s] if s.pass == g.pass && s.graphs.get(g.place) == Some(&g.id) => Ok(s),
            [s] => {
                let (n, of) = (g.process, s.graphs.len());
                Err(format!("its process {n} was started in pass {} with {of} graphs, it not at place {} in pass {}", s.pass, g.place, g.pass))
            }
            many => Err(format!("of its process {} {} starts are told, not one", g.process, many.len())),
        }
    }

    fn starts_of(&self, process: u32) -> &[Start] {
        self.starts.get(&process).map_or(&[], Vec::as_slice)
    }

    /// What is wrong with what is told of the process of a run of the graph `id`.
    fn process_fault(&self, id: &str, run: &End) -> Option<String> {
        let n = run.process;
        let starts = self.starts_of(n);
        if !matches!(starts, [s] if s.graphs == [id] && s.pass == run.pass) || run.place != 0 {
            let of: Vec<(usize, u32)> = starts.iter().map(|s| (s.graphs.len(), s.pass)).collect();
            let at = format!("it at place {} in pass {}", run.place, run.pass);
            return Some(format!("of its process {n} {} starts are told, with (graphs, pass) {of:?}, {at}, not one with it alone", starts.len()));
        }
        if self.runs_in[&n] != 1 {
            return Some(format!("of its process {n} the ends of {} runs are told, not one", self.runs_in[&n]));
        }
        match self.ends.get(&n).map_or(&[][..], Vec::as_slice) {
            [end] => end.clone(),
            ends => Some(format!("of its process {n} {} ends are told, not one", ends.len())),
        }
    }

    /// What speaks against the run that gave the graph `g` of a pack its value, with this record and journal; `None` only on
    /// positive evidence for each of these: one start of its process, with this graph alone, one seal with a value, that of
    /// the pack, and one end, with the code 0, no signal and nobody who killed it, behind which its log was read to the end
    /// ([`Event::End`]); and a journal without a fault ([`journal_fault`]). Earlier runs of the graph do not matter.
    #[must_use]
    pub fn doubt(&self, g: &PackedGraph, records: &[u8], journal: &[u8]) -> Option<String> {
        let own = |r: &&End| (r.process, r.place, r.pass, r.attempt) == (g.process, g.place, g.pass, g.attempts);
        let Some(run) = self.runs(&g.id).iter().find(own).filter(|r| r.sealed == Some(GraphState::Ok)) else {
            return Some("its session does not tell of the run of its value".into());
        };
        self.process_fault(&g.id, run).or_else(|| journal_fault(&g.id, records, journal))
    }
}

/// The graphs of a main unit's pack that need a second value, with the reasons. `usage`: its member of that name.
///
/// # Errors
///
/// A session that cannot be read.
pub fn of_pack(pack: &Pack, usage: &Value) -> Result<BTreeMap<String, String>> {
    let told = Told::of(pack.member("session"))?;
    let source = &usage["attempts"];
    if source.is_null() {
        let here = pack.index.graphs.iter().filter(|g| g.state == GraphState::Ok || g.attempts > 0 || !told.runs(&g.id).is_empty());
        return Ok(here.map(|g| (g.id.clone(), format!("computed here, with {} ends of runs in its session", told.runs(&g.id).len()))).collect());
    }
    // whoever does not say of every log whether it was cut says it of none
    let cut: Option<BTreeSet<&str>> = source["logs_cut"].as_array().and_then(|all| all.iter().map(|l| l["graph"].as_str()).collect());
    let mut out = BTreeMap::new();
    for g in &pack.index.graphs {
        let ends = told.runs(&g.id);
        if !ends.iter().map(|e| e.attempt).eq(1..=g.attempts) || (g.state == GraphState::Ok && ends.is_empty()) {
            let attempts: Vec<u32> = ends.iter().map(|e| e.attempt).collect();
            out.insert(g.id.clone(), format!("the ends of its attempts {attempts:?} are told, it had {}", g.attempts));
            continue;
        }
        // a start that names it is that of one of these runs, and each of them has its own
        let begun = told.begun.get(&g.id).map_or(&[][..], Vec::as_slice);
        let ended: Vec<u32> = ends.iter().map(|e| e.process).collect();
        if begun != ended {
            out.insert(g.id.clone(), format!("the starts of the processes {begun:?} name it, its runs ended in {ended:?}"));
            continue;
        }
        if let [e] = ends
            && (e.process, e.place, e.pass) != (g.process, g.place, g.pass)
        {
            let of = |n: u32, place: usize, pass: u32| format!("process {n} at place {place} in pass {pass}");
            out.insert(g.id.clone(), format!("its index names {}, its run ended in {}", of(g.process, g.place, g.pass), of(e.process, e.place, e.pass)));
            continue;
        }
        let mut runs = Vec::with_capacity(ends.len());
        for e in ends {
            let value = e.sealed == Some(GraphState::Ok);
            let journal = match (g.records, g.journal) {
                _ if !value => None,
                (Some(records), Some(journal)) if e.process == g.process => journal_fault(&g.id, pack.span("records", records)?, pack.span("journals", journal)?),
                _ => Some("no journal of its run".to_owned()),
            };
            let log = match &cut {
                Some(cut) if cut.contains(g.id.as_str()) => Log::Cut,
                Some(_) => Log::Read,
                None => Log::NotRead,
            };
            runs.push(RunOf { value, process: told.process_fault(&g.id, e), log, journal });
        }
        out.extend(second_value(&runs).map(|why| (g.id.clone(), why)));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    const GOOD: RunOf = RunOf { value: true, process: None, log: Log::Read, journal: None };

    #[test]
    fn only_one_run_without_a_fault_needs_no_second_value() {
        assert_eq!((second_value(&[GOOD]), second_value(&[])), (None, None));
        for (run, why) in [
            (RunOf { value: false, ..GOOD }, "left no value"),
            (RunOf { process: end_fault(Some(1), None, None), ..GOOD }, "did not end by itself with 0 (code 1, signal none)"),
            (RunOf { log: Log::Cut, ..GOOD }, "was cut"),
            (RunOf { log: Log::NotRead, ..GOOD }, "nothing says that the log"),
            (RunOf { journal: Some("planted".into()), ..GOOD }, "planted"),
        ] {
            assert!(second_value(std::slice::from_ref(&run)).unwrap().contains(why), "{why}");
            assert!(second_value(&[run, GOOD]).unwrap().starts_with("2 runs, "), "{why}");
        }
        assert_eq!(second_value(&[GOOD, GOOD]).unwrap(), "2 runs, 2 of them with a value");
    }

    fn text(lines: &[Value]) -> String {
        lines.iter().map(|l| format!("{l}\n")).collect()
    }

    /// `v` with the value `to` at `key`, or without the key.
    fn with(v: &Value, key: &str, to: Option<Value>) -> Value {
        let mut v = v.clone();
        match to {
            Some(to) => v[key] = to,
            None => drop(v.as_object_mut().unwrap().remove(key)),
        }
        v
    }

    fn journal_of(records: &[u8]) -> [Value; 4] {
        [
            json!({"event": "begin", "resume": false}),
            json!({"event": "started", "id": "g", "attempt": 1}),
            json!({"event": "done", "id": "g", "attempts": 1}),
            json!({"event": "finished", "records_sha256": sha256_hex(records)}),
        ]
    }

    #[test]
    fn a_journal_has_one_start_and_one_end_of_a_first_attempt() {
        let good = journal_of(b"r");
        let fault = |lines: &[Value]| journal_fault("g", b"r", text(lines).as_bytes());
        assert_eq!(fault(&good), None);
        for (line, key, to, why) in [
            (0, "resume", Some(json!(true)), "begin with resume true"),
            (0, "resume", None, "begin with resume null"),
            (0, "resume", Some(json!("false")), "begin with resume \"false\""),
            (1, "id", Some(json!("h")), "started with id \"h\", not \"g\""),
            (1, "attempt", Some(json!(2)), "started with attempt 2"),
            (1, "attempt", None, "started with attempt null"),
            (2, "id", Some(json!("h")), "done with id"),
            (2, "attempts", Some(json!(2)), "done with attempts 2"),
            (2, "attempts", None, "done with attempts null"),
            (2, "event", Some(json!("other")), "begin, started, other, finished"),
            (3, "records_sha256", Some(json!("x")), "finished with records_sha256 \"x\""),
            (3, "event", None, "begin, started, done, ?"),
        ] {
            let mut bad = good.clone();
            bad[line] = with(&good[line], key, to);
            let said = fault(&bad).unwrap();
            assert!(said.contains(why), "{why}: {said}");
        }
        let [begin, started, done, finished] = good.clone();
        for (lines, why) in [
            (vec![begin.clone(), started.clone(), started.clone(), done.clone(), finished.clone()], "5 lines begin, started, started"),
            (vec![begin.clone(), done.clone(), started.clone(), finished.clone()], "the lines begin, done, started, finished, not"),
            (vec![begin.clone(), started.clone(), finished.clone()], "3 lines"),
            (vec![started, done, finished], "3 lines started"),
        ] {
            let said = fault(&lines).unwrap();
            assert!(said.contains(why), "{why}: {said}");
        }
        let good = text(&good);
        for bad in [&good[..good.len() - 1], &good[..good.len() - 4], ""] {
            assert!(journal_fault("g", b"r", bad.as_bytes()).unwrap().contains("cannot be read"), "{bad:?}");
        }
    }

    #[test]
    fn a_run_counts_only_on_positive_evidence() {
        let graph = |id: &str, process: u32, attempts: u32| PackedGraph {
            id: id.into(),
            content_sha256: String::new(),
            state: GraphState::Ok,
            detail: String::new(),
            attempts,
            pass: 1,
            process,
            place: 0,
            seconds: 0.0,
            peak_rss_mb: 0.0,
            records: None,
            journal: None,
            receipts: None,
        };
        let start = |n: u32, graphs: &[&str]| json!({"event": "process", "utc": "", "host": "n", "process": n, "pass": 1, "graphs": graphs});
        let seal = |g: &str, n: u32, attempt: u32| {
            json!({"event": "sealed", "graph": g, "process": n, "place": 0, "pass": 1, "attempt": attempt, "seconds": 0.0, "peak_rss_mb": 0.0, "state": "ok"})
        };
        let cut = |g: &str, n: u32, attempt: u32| {
            json!({"event": "cut", "graph": g, "process": n, "place": 0, "pass": 1, "attempt": attempt, "why": "crashed", "detail": "", "seconds": 0.0, "peak_rss_mb": 0.0})
        };
        let end = |n: u32| {
            json!({"event": "end", "utc": "", "process": n, "rc": 0, "signal": null, "killed_for": null, "cpu_s": 0.0, "wall_s": 0.0, "peak_rss_mb": 0.0, "warnings": {}})
        };
        let records = b"r";
        let journal = text(&journal_of(records));
        let doubt = |lines: &[Value], g: &PackedGraph| Told::of(text(lines).as_bytes()).map(|t| t.doubt(g, records, journal.as_bytes()));
        // the process of another graph beside it, and an earlier run of its own that did not count, are nobody's fault
        let other = [start(1, &["h"]), seal("h", 1, 1), end(1)];
        let first = graph("g", 2, 1);
        let good = [&other[..], &[start(2, &["g"]), seal("g", 2, 1), end(2)]].concat();
        assert_eq!(doubt(&good, &first).unwrap(), None);
        let again = [&good[..], &[cut("g", 2, 1), start(3, &["g"]), seal("g", 3, 2), end(3)]].concat();
        assert_eq!(doubt(&again, &graph("g", 3, 2)).unwrap(), None);
        assert!(doubt(&again, &first).unwrap().unwrap().contains("the ends of 2 runs"));

        let run = |lines: &[Value]| [&other[..], lines].concat();
        for (lines, why) in [
            (run(&[]), "does not tell of the run"),
            (run(&[seal("g", 2, 1), end(2)]), "0 starts"),
            (run(&[start(2, &["g"]), start(2, &["g"]), seal("g", 2, 1), end(2)]), "2 starts"),
            (run(&[start(2, &["g", "f"]), seal("g", 2, 1), end(2)]), "with (graphs, pass) [(2, 1)]"),
            (run(&[start(2, &["f"]), seal("g", 2, 1), end(2)]), "not one with it alone"),
            (run(&[with(&start(2, &["g"]), "pass", Some(json!(2))), seal("g", 2, 1), end(2)]), "with (graphs, pass) [(1, 2)], it at place 0 in pass 1"),
            (run(&[start(2, &["g"]), seal("g", 2, 1)]), "0 ends are told"),
            (run(&[start(2, &["g"]), seal("g", 2, 1), end(2), end(2)]), "2 ends are told"),
            (run(&[start(2, &["g"]), seal("g", 2, 1), seal("g", 2, 1), end(2)]), "the ends of 2 runs"),
            (run(&[start(2, &["g"]), with(&seal("g", 2, 1), "state", Some(json!("refused"))), end(2)]), "does not tell of the run"),
            (run(&[start(2, &["g"]), seal("g", 2, 2), end(2)]), "does not tell of the run"),
            (run(&[start(2, &["g"]), seal("g", 2, 1), with(&end(2), "rc", Some(json!(1)))]), "(code 1, signal none)"),
            (run(&[start(2, &["g"]), seal("g", 2, 1), with(&end(2), "signal", Some(json!(9)))]), "signal 9"),
            (run(&[start(2, &["g"]), seal("g", 2, 1), with(&end(2), "killed_for", Some(json!("memory")))]), "ended for memory"),
        ] {
            let said = doubt(&lines, &first).unwrap().unwrap();
            assert!(said.contains(why), "{why}: {said}");
        }
        // an end that does not say all of it is none
        for key in ["rc", "signal", "killed_for", "warnings"] {
            assert!(doubt(&run(&[start(2, &["g"]), seal("g", 2, 1), with(&end(2), key, None)]), &first).is_err(), "{key}");
        }
        assert!(doubt(&run(&[start(2, &["g"]), seal("g", 2, 1), with(&end(2), "warnings", Some(json!(3)))]), &first).is_err());
        // and the journal
        let resumed = journal.replace("\"resume\":false", "\"resume\":true");
        let told = Told::of(text(&good).as_bytes()).unwrap();
        assert!(told.doubt(&first, records, resumed.as_bytes()).unwrap().contains("resume true"));
        assert!(told.doubt(&first, b"other", journal.as_bytes()).unwrap().contains("records_sha256"));
    }

    #[test]
    fn a_value_has_the_one_start_that_its_index_names() {
        let start = |host: &str, n: u32, pass: u32, graphs: &[&str]| {
            json!({"event": "process", "utc": "", "host": host, "process": n, "pass": pass, "graphs": graphs})
        };
        let at = |process: u32, place: usize, pass: u32| PackedGraph {
            id: "g".into(),
            content_sha256: String::new(),
            state: GraphState::Ok,
            detail: String::new(),
            attempts: 1,
            pass,
            process,
            place,
            seconds: 0.0,
            peak_rss_mb: 0.0,
            records: None,
            journal: None,
            receipts: None,
        };
        let of = |lines: &[Value], g: &PackedGraph| Told::of(text(lines).as_bytes()).unwrap().start_of(g).map(|s| s.host.clone());
        // several graphs in its process, and processes before and after it that say nothing of this one
        let lines = [start("a", 1, 1, &["g"]), start("b", 2, 2, &["f", "g"]), start("c", 3, 1, &["f"])];
        assert_eq!(of(&lines, &at(2, 1, 2)).unwrap(), "b");
        for (g, why) in [
            (at(2, 0, 2), "it not at place 0"),
            (at(2, 2, 2), "it not at place 2"),
            (at(2, 1, 1), "started in pass 2 with 2 graphs, it not at place 1 in pass 1"),
            (at(3, 0, 1), "started in pass 1 with 1 graphs"),
            (at(4, 0, 1), "of its process 4 0 starts are told"),
        ] {
            let said = of(&lines, &g).unwrap_err();
            assert!(said.contains(why), "{why}: {said}");
        }
        // another start of the number, with the graph or without it
        for second in [start("far", 2, 2, &["f", "g"]), start("far", 2, 1, &["f"])] {
            assert!(of(&[&lines[..], &[second]].concat(), &at(2, 1, 2)).unwrap_err().contains("of its process 2 2 starts are told"));
        }
    }

    #[test]
    fn a_value_is_sealed_by_the_last_line_of_its_journal() {
        let record = b"{\"status\":\"ok\"}\n";
        let journal = |records: &[u8]| format!("{}\n", json!({"event": "finished", "records_sha256": sha256_hex(records)}));
        assert!(sealed_with_a_value(record, journal(record).as_bytes()));
        assert!(!sealed_with_a_value(record, journal(b"other").as_bytes()));
        assert!(!sealed_with_a_value(record, b"{\"event\":\"started\"}\n") && !sealed_with_a_value(record, b""));
        let refused = b"{\"status\":\"refused\"}\n";
        assert!(!sealed_with_a_value(refused, journal(refused).as_bytes()));
    }
}
