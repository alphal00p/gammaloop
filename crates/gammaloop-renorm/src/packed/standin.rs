//! A stand-in for the engine and the back-end of a packed run, for tests and dry runs of the run control.
//!
//! NOTHING HERE COMPUTES PHYSICS, and the driver of a real run does not offer it: the program
//! `gammaloop-renorm-standin` alone registers the back-end. The stand-in engine reads the same command file as the
//! engine ([`super::unit::command_file`]), makes one run per graph in the same way (a journal sealed by its last line,
//! an own watchdog that voids the run, the end of the process at a graph without a value) and invents small whole numbers
//! as values from the graph's name.
//!
//! A graph's DOT file may order a failure in a line `// standin: WORDS`:
//!
//! | words | what happens |
//! |---|---|
//! | `needs S` | the graph takes `S` seconds (above the wall limit: a time-out, exit 124) |
//! | `slow_in_company S` | the same, unless the graph is the first of its process |
//! | `kill` | the engine is killed (SIGKILL) while the graph runs |
//! | `kill_in_company` | the same, unless the graph is the first of its process |
//! | `memory MB` | the engine takes and holds `MB` of memory |
//! | `memory_in_company MB` | the same, unless the graph is the first of its process |
//! | `refuse`, `fail` | a record with that status, which the last line of the journal names, and the end of the process |
//! | `refuse HOW` | the same, but `killed`: a kill between the record and that line; `cut`: half of the line; `digest`: the digest of other bytes in it; `graph`: the name of another graph |
//! | `exit N` | the engine ends with the code `N` right behind the seal of the graph |
//! | `import` | the engine ends when it imports the graph, before any run of it |
//! | `space` | the record names the other external space |
//! | `spelling` | the value's text depends on the place in the process, its value does not |
//! | `account` | a count beside the value depends on the place in the process, the value does not |
//! | `attempt N` | the journal says that the value is of the graph's attempt `N` |
//! | `started_twice` | the journal has two starts of the graph |
//! | `unreadable` | the value's text cannot be compared when the graph is the first of its process |
//! | `flag` | the record has a flag that stops its class |
//! | `flagged` | a part of the record is flagged and needs a proof from outside |
//! | `held` | the record has one retained group, which the second decider must call zero ([`held_of`]) |
//! | `warn WORDS` | the engine logs a warning |
//! | `differ` | the value itself depends on the place in the process |
//! | `foreign` | the graph has no place in the run: the route refuses it |
//! | `unless NAME=VALUE WORDS` | what `WORDS` order, unless the engine's environment has this variable with this value |
//! | `alone WORDS` | what `WORDS` order, if the graph is the only one of its process |
//! | `below S WORDS` | what `WORDS` order, if the wall limit is below `S` seconds |
//! | `once WORDS` | what `WORDS` order, only in the first run of this copy of the DOT file |

use std::collections::BTreeMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, Instant};

use eyre::{Result, WrapErr, eyre};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use super::container::{GraphState, Pack};
use super::session::{Job, Limits, Run, Seal};
use super::account::{account, close};
use super::closing::{ANSWER_SCHEMA, Answer, Checker, HeldGraph, Proof, answer_path};
use super::flags::Group;
use super::roster::{CheckFile, ClassRow, RosterFile, SCHEMA as SEALED_GRAPHS, text_of};
use super::seal::{ToSeal, write_seal};
use super::second::Held;
use super::source::{ChunkGraph, ExternalSpace, Index, build_index, graphs_digest, write_graph_files};
use super::supplement::{SWITCHES, admit_switches};
use super::take::{ATTEMPTS_INPUT, Kit};
use super::unit::{
    AGAIN_INPUT, COMPARE_TOOL, ClassPlan, Compared, INDEX_INPUT, Judged, PART_INPUT, PackedEvaluator, PackedPayload, Pair, Route, again_of, classes_of, command_file,
    part_of, plan_units,
};
use crate::backend::{
    Backend, BackendFactory, BarrierContext, BarrierOutcome, OrderContext, PhaseSpec, PlanContext, UnitEvaluator, UnitSpec, WorkerContext,
};
use crate::fsutil::{sha256_file, sha256_hex};

/// The name of the back-end.
pub const NAME: &str = "packed-standin";
/// The exit code of the engine's own watchdog.
const WATCHDOG_EXIT: i32 = 124;
/// The exit codes of the engine behind a graph that was refused or failed.
const WITHOUT_VALUE_EXIT: [(&str, i32); 2] = [("refused", 120), ("failed", 121)];

/// The values of a record: key -> whole number.
type Keys = BTreeMap<String, i64>;

/// A record of the stand-in engine.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct Record {
    graph: String,
    status: String,
    model_sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    external_space: Option<String>,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    reason: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    keys: Option<Keys>,
    /// How the keys are spelled: no value.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    spelling: Option<String>,
    /// A count beside the keys: no value either.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    account: Option<usize>,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    flag: bool,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    flagged: bool,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    held: bool,
    seconds: f64,
}

/// The orders in a DOT file.
fn orders(dot: &str) -> Vec<Vec<String>> {
    dot.lines()
        .filter_map(|l| l.trim().strip_prefix("// standin: "))
        .map(|l| l.split_whitespace().map(str::to_owned).collect())
        .collect()
}

fn keys_of(graph: &str) -> Keys {
    let h = sha256_hex(graph.as_bytes());
    let n = |i: usize| i64::from_str_radix(&h[i..i + 4], 16).unwrap_or(0) - 32768;
    BTreeMap::from([("(0,1)".to_owned(), n(0)), ("(0,2)".to_owned(), n(4)), ("(0,3)".to_owned(), n(8))])
}

fn journal(path: &Path, line: &Value) -> Result<()> {
    let mut f = std::fs::OpenOptions::new().create(true).append(true).open(path)?;
    f.write_all(format!("{line}\n").as_bytes())?;
    Ok(())
}

/// The engine: the command line of the real one, `--clean-state -s STATE -n COMMANDS`.
pub fn engine_main(args: &[String]) -> Result<i32> {
    let at = args.iter().position(|a| a == "-n").ok_or_else(|| eyre!("no -n COMMANDS"))?;
    let path = args.get(at + 1).ok_or_else(|| eyre!("no command file"))?;
    let doc: toml::Table = toml::from_str(&std::fs::read_to_string(path)?)?;
    let commands: Vec<String> = doc
        .get("commands")
        .and_then(|c| c.as_array())
        .ok_or_else(|| eyre!("no commands"))?
        .iter()
        .map(|c| c.as_str().map(str::to_owned).ok_or_else(|| eyre!("a command is not text")))
        .collect::<Result<_>>()?;
    let mut model = String::new();
    let mut graphs: BTreeMap<String, PathBuf> = BTreeMap::new();
    let mut place = 0usize;
    let alone = commands.iter().filter(|c| c.starts_with("renormalize ")).count() == 1;
    for c in &commands {
        let w: Vec<&str> = c.split_whitespace().collect();
        let option = |name: &str| w.iter().position(|x| *x == name).and_then(|i| w.get(i + 1)).copied();
        match w[..] {
            ["set", "global", "file", _] => {}
            ["import", "model", path] => model = sha256_file(Path::new(path))?,
            ["import", "graphs", dot, ..] => {
                let name = option("-p").ok_or_else(|| eyre!("no name"))?;
                // a folder: the one graph in it
                let mut dot = PathBuf::from(dot);
                if dot.is_dir() {
                    let files: Vec<PathBuf> = std::fs::read_dir(&dot)?.map(|e| Ok(e?.path())).collect::<Result<_>>()?;
                    let [one] = &files[..] else { return Err(eyre!("{} graphs in {}", files.len(), dot.display())) };
                    dot = one.clone();
                }
                if orders(&std::fs::read_to_string(&dot)?).iter().any(|o| o[0] == "import") {
                    eprintln!("error: the graph {} cannot be imported", dot.display());
                    return Ok(1);
                }
                graphs.insert(name.to_owned(), dot);
            }
            ["renormalize", ..] => {
                let need = |n: &str| option(n).ok_or_else(|| eyre!("no {n}"));
                let dot = graphs.get(need("-p")?).ok_or_else(|| eyre!("not imported"))?;
                let records = PathBuf::from(need("--records")?);
                let wall: f64 = need("--wall-limit")?.parse()?;
                if let Some(rc) = one_run(dot, &records, wall, option("--external-space"), &model, (place, alone))? {
                    return Ok(rc);
                }
                place += 1;
            }
            ["quit"] => return Ok(0),
            _ => return Err(eyre!("unknown command {c:?}")),
        }
    }
    Ok(0)
}

/// One graph's run. `at`: its place in the process, and whether it is the only one there. Returns the code the process ends
/// with at once, if it does.
fn one_run(dot: &Path, records: &Path, wall: f64, space: Option<&str>, model: &str, at: (usize, bool)) -> Result<Option<i32>> {
    let (place, alone) = at;
    let graph = dot.file_stem().and_then(|s| s.to_str()).ok_or_else(|| eyre!("the graph's name"))?.to_owned();
    let log = PathBuf::from(format!("{}.journal", records.display()));
    let text = std::fs::read_to_string(dot)?;
    std::fs::File::create_new(records)?;
    let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH)?;
    journal(&log, &json!({"event": "begin", "resume": false}))?;
    let started = json!({"event": "started", "id": graph, "attempt": 1, "pid": std::process::id(), "at_ns": now.as_nanos() as u64});
    journal(&log, &started)?;
    let t0 = Instant::now();
    let mut r = Record {
        graph: graph.clone(),
        status: "ok".into(),
        model_sha256: model.to_owned(),
        external_space: space.map(|s| s.replace('-', "_")),
        reason: String::new(),
        keys: Some(keys_of(&graph)),
        spelling: Some("d0".into()),
        account: None,
        flag: false,
        flagged: false,
        held: false,
        seconds: 0.0,
    };
    let mut held: Vec<Vec<u8>> = Vec::new();
    let (mut attempts, mut exit, mut how) = (1, None, String::new());
    for mut o in orders(&text) {
        let mut holds = true;
        while let Some(when) = o.first().filter(|w| ["unless", "alone", "once", "below"].contains(&w.as_str())).cloned() {
            if when == "unless" {
                let (name, value) = o.get(1).and_then(|v| v.split_once('=')).ok_or_else(|| eyre!("{o:?} needs NAME=VALUE"))?;
                holds &= !std::env::var(name).is_ok_and(|v| v == value);
                o.remove(1);
            } else if when == "below" {
                holds &= wall < o.get(1).ok_or_else(|| eyre!("{o:?} needs a number"))?.parse::<f64>()?;
                o.remove(1);
            } else {
                holds = holds && if when == "alone" { alone } else { std::fs::File::create_new(dot.with_extension("once")).is_ok() };
            }
            o.remove(0);
        }
        if !holds {
            continue;
        }
        let number = || -> Result<f64> { Ok(o.get(1).ok_or_else(|| eyre!("{o:?} needs a number"))?.parse()?) };
        match o[0].as_str() {
            "needs" | "slow_in_company" if place > 0 || o[0] == "needs" => {
                let s = number()?;
                std::thread::sleep(Duration::from_secs_f64(s.min(wall)));
                if s > wall {
                    r.status = "timed_out".into();
                    (r.keys, r.spelling) = (None, None);
                    std::fs::write(records, serde_json::to_string(&r)? + "\n")?;
                    journal(&log, &json!({"event": "stopped", "reason": "wall limit", "id": graph, "void": true}))?;
                    return Ok(Some(WATCHDOG_EXIT));
                }
            }
            "kill" => kill_self(),
            "kill_in_company" if place > 0 => kill_self(),
            "memory" | "memory_in_company" if place > 0 || o[0] == "memory" => {
                held.push(vec![1u8; number()? as usize * 1_000_000]);
                std::thread::sleep(Duration::from_secs(1));
            }
            "refuse" | "fail" => {
                r.status = if o[0] == "refuse" { "refused" } else { "failed" }.into();
                r.reason = "ordered".into();
                how = o.get(1).cloned().unwrap_or_default();
                (r.keys, r.spelling) = (None, None);
            }
            "space" => {
                r.external_space = if space.is_some() { None } else { Some("four_dimensional".into()) };
            }
            "flag" => r.flag = true,
            "flagged" => r.flagged = true,
            "held" => r.held = true,
            "spelling" => r.spelling = Some(format!("d{place}")),
            "account" => r.account = Some(place),
            "attempt" => attempts = number()? as u64,
            "exit" => exit = Some(number()? as i32),
            "started_twice" => journal(&log, &started)?,
            "unreadable" if place == 0 => r.spelling = Some("?".into()),
            "warn" => println!("[now] @standin WARNING : graph {graph}: {}", o[1..].join(" ")),
            "differ" => {
                if let Some(k) = r.keys.as_mut() {
                    k.insert("(0,1)".into(), 40_000 + place as i64);
                }
            }
            _ => {}
        }
    }
    r.seconds = t0.elapsed().as_secs_f64();
    std::fs::write(records, serde_json::to_string(&r)? + "\n")?;
    journal(&log, &json!({"event": "done", "id": graph, "attempts": attempts, "status": r.status}))?;
    drop(held);
    let Some((status, code)) = WITHOUT_VALUE_EXIT.into_iter().find(|(status, _)| *status == r.status) else {
        journal(&log, &json!({"event": "finished", "records_sha256": sha256_file(records)?, "seconds": r.seconds}))?;
        return Ok(exit);
    };
    if how == "killed" {
        kill_self();
    }
    let id = if how == "graph" { "another" } else { &graph };
    let sha256 = if how == "digest" { sha256_hex(b"other bytes") } else { sha256_file(records)? };
    let line = json!({"event": "stopped", "reason": status, "void": true, "id": id, "status": status, "records_sha256": sha256, "seconds": r.seconds});
    if how == "cut" {
        let text = line.to_string();
        std::fs::OpenOptions::new().append(true).open(&log)?.write_all(&text.as_bytes()[..text.len() / 2])?;
    } else {
        journal(&log, &line)?;
    }
    Ok(exit.or(Some(code)))
}

fn kill_self() {
    // SAFETY: a signal to this very process (the stand-in's planted death; no core is written).
    unsafe { libc::kill(libc::getpid(), libc::SIGKILL) };
    std::thread::sleep(Duration::from_secs(5));
}

/// The stand-in's route: its engine is `program` (this binary's `engine` mode).
pub struct StandinRoute {
    pub program: Vec<String>,
    pub program_sha256: String,
    pub model: PathBuf,
    pub model_sha256: String,
    pub settings: PathBuf,
    /// The switches of a run over a cut ([`super::supplement`]).
    pub other_switches: BTreeMap<String, String>,
}

fn record_of(bytes: &[u8]) -> Result<Record> {
    let text = std::str::from_utf8(bytes)?.strip_suffix('\n').ok_or_else(|| eyre!("the records file is cut"))?;
    serde_json::from_str(text).wrap_err("the record")
}

impl Route for StandinRoute {
    fn identity(&self, p: &PackedPayload) -> Result<BTreeMap<String, String>> {
        Ok(BTreeMap::from([
            ("engine".to_owned(), self.program_sha256.clone()),
            ("model".to_owned(), self.model_sha256.clone()),
            ("settings".to_owned(), sha256_file(&self.settings)?),
            ("ghost_number".to_owned(), p.ghost_number.to_string()),
            (SWITCHES.to_owned(), json!(self.other_switches).to_string()),
        ]))
    }

    fn environment(&self) -> Result<BTreeMap<String, String>> {
        Ok(self.other_switches.clone())
    }

    fn command(&self, p: &PackedPayload, job: &Job) -> Result<Command> {
        let text = command_file(&self.settings, &self.model, &[], p.external_space, job.runs)?;
        let commands = job.dir.join("commands.toml");
        std::fs::write(&commands, text)?;
        let mut c = Command::new(&self.program[0]);
        c.args(&self.program[1..]).arg("--clean-state").arg("-s").arg(job.dir.join("state")).arg("-n").arg(commands);
        Ok(c)
    }

    fn seal(&self, run: &Run) -> Result<Seal> {
        let log = PathBuf::from(format!("{}.journal", run.records().display()));
        let text = match std::fs::read_to_string(&log) {
            Ok(t) => t,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(Seal::NotBegun),
            Err(e) => return Err(e.into()),
        };
        let last = text.strip_suffix('\n').and_then(|t| t.lines().last()).unwrap_or_default();
        let last: Value = serde_json::from_str(last).unwrap_or(Value::Null);
        let without_value = last["event"] == "stopped" && WITHOUT_VALUE_EXIT.iter().any(|(status, _)| last["status"] == *status);
        if last["event"] != "finished" && !without_value {
            return Ok(Seal::Open { timed_out: last["reason"] == "wall limit" });
        }
        let bytes = std::fs::read(run.records())?;
        let bound = last["records_sha256"] == json!(sha256_hex(&bytes));
        if without_value && !(bound && last["id"] == run.id.as_str() && last["status"] == record_of(&bytes)?.status.as_str()) {
            return Ok(Seal::Open { timed_out: false });
        }
        if !bound {
            return Err(eyre!("graph {}: its records are not the sealed ones", run.id));
        }
        let r = record_of(&bytes)?;
        if r.graph != run.id {
            return Err(eyre!("the record of {} in the run of {}", r.graph, run.id));
        }
        let state = match r.status.as_str() {
            "ok" => GraphState::Ok,
            "refused" => GraphState::Refused,
            "failed" => GraphState::Failed,
            s => return Err(eyre!("a sealed record of status {s:?}")),
        };
        Ok(Seal::Sealed { state, detail: r.reason, seconds: last["seconds"].as_f64().unwrap_or(0.0) })
    }

    fn planned_settings(&self, p: &PackedPayload) -> Result<BTreeMap<String, String>> {
        Ok(BTreeMap::from([
            ("external_space".to_owned(), p.external_space.name().to_owned()),
            ("model".to_owned(), self.model_sha256.clone()),
        ]))
    }

    fn used_settings(&self, record: &[u8], _journal: &[u8]) -> Result<BTreeMap<String, String>> {
        let r = record_of(record)?;
        // a record that names no space was made in the default one
        let space = r.external_space.unwrap_or_else(|| ExternalSpace::DDimensional.name().to_owned());
        Ok(BTreeMap::from([("external_space".to_owned(), space), ("model".to_owned(), r.model_sha256)]))
    }

    fn stops_class(&self, record: &[u8]) -> Result<Option<String>> {
        Ok(record_of(record)?.flag.then(|| "the flag of the stand-in".to_owned()))
    }

    fn same_record(&self, a: &[u8], b: &[u8]) -> Result<bool> {
        let (mut a, mut b) = (record_of(a)?, record_of(b)?);
        (a.seconds, b.seconds) = (0.0, 0.0);
        Ok(a == b)
    }

    fn compare_tool(&self) -> &str {
        &self.program_sha256
    }

    fn compare(&self, pairs: &[Pair], work: &Path) -> Result<(Vec<Compared>, f64)> {
        // as the real one lays its files out: a folder somebody used before is no folder for it
        for (i, p) in pairs.iter().enumerate() {
            std::fs::hard_link(&p.own, work.join(format!("{i:03}"))).wrap_err("the folder of the comparison")?;
        }
        let one = |p: &Pair| -> Result<Compared> {
            let (mut a, mut b) = (record_of(&std::fs::read(&p.reference)?)?, record_of(&std::fs::read(&p.own)?)?);
            if a.graph != p.id || b.graph != p.id {
                return Err(eyre!("the records of {} and {} for {}", a.graph, b.graph, p.id));
            }
            (a.seconds, b.seconds) = (0.0, 0.0);
            if a == b {
                return Ok(Compared::Equal);
            }
            let spelled = (a.spelling.take(), b.spelling.take());
            let account = (a.account.take(), b.account.take());
            Ok(if spelled.1.as_deref() == Some("?") {
                Compared::Undecided { detail: "a spelling nobody can read".into() }
            } else if a == b && account.0 != account.1 {
                Compared::OtherAccount { detail: format!("account: {account:?}") }
            } else if a == b {
                Compared::EqualByValue { detail: format!("spelled {spelled:?}") }
            } else {
                Compared::Different { detail: format!("{:?} and {:?}", a.keys, b.keys) }
            })
        };
        Ok((pairs.iter().map(one).collect::<Result<_>>()?, 0.0))
    }

    /// The stand-in's graphs of another run are planted with the word `foreign`.
    fn check_graph(&self, _p: &PackedPayload, graph: &ChunkGraph) -> Result<()> {
        if String::from_utf8_lossy(&graph.dot).contains("foreign") {
            return Err(eyre!("REFUSED [ForeignGraph] {}", graph.id));
        }
        Ok(())
    }

    fn check_kit(&self, kit: &Kit) -> Result<()> {
        // `program_sha256` is an [`exe_digest`](crate::fsutil::exe_digest), no sha256
        let program = sha256_file(Path::new(&self.program[0]))?;
        let own = [("bin/gammaloop", &program), (&kit.model, &self.model_sha256), (&kit.settings, &sha256_file(&self.settings)?)];
        for (name, sha256) in own {
            if kit.file(name)? != sha256 {
                return Err(eyre!("REFUSED [OtherKit] {name} is not this run's"));
            }
        }
        if !kit.options.is_empty() || kit.env != self.environment()? {
            return Err(eyre!("REFUSED [OtherKit] options {:?}, environment {:?}", kit.options, kit.env));
        }
        Ok(())
    }

    /// Every graph's record is its own and has a value exactly where the pack says so.
    fn judge(&self, _index: &Index, _p: &PackedPayload, pack: &Pack) -> Result<Judged> {
        let (mut own, mut flagged, mut held, mut clean) = (true, BTreeMap::new(), BTreeMap::new(), 0);
        for g in &pack.index.graphs {
            let Some(span) = g.records else { continue };
            let bytes = pack.span("records", span)?;
            let r = record_of(bytes)?;
            own &= r.graph == g.id && r.keys.is_some() == (g.state == GraphState::Ok);
            if r.flagged {
                flagged.insert(g.id.clone(), sha256_hex(bytes));
            }
            if r.held {
                held.insert(g.id.clone(), held_of(&g.id, bytes));
            }
            clean += usize::from(g.state == GraphState::Ok && !r.flagged && !r.held);
        }
        let checks = BTreeMap::from([("every_record_is_its_graph_s".to_owned(), own)]);
        Ok(Judged { checks, record: serde_json::Map::new(), flagged, held, clean })
    }
}

/// The `[backend]` table.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct StandinConfig {
    name: String,
    order: u32,
    graphs_per_process: usize,
    /// Classes with another number.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    graphs_per_process_of: BTreeMap<String, usize>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    checkers: Vec<String>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    other_switches: BTreeMap<String, String>,
}

/// The factory of the back-end [`NAME`].
pub struct StandinFactory;

struct Standin {
    config: StandinConfig,
}

impl BackendFactory for StandinFactory {
    fn name(&self) -> &str {
        NAME
    }

    fn create(&self, config: &toml::Table, _run_dir: &Path) -> Result<Box<dyn Backend>> {
        Ok(Box::new(Standin { config: toml::Value::Table(config.clone()).try_into().wrap_err("[backend]")? }))
    }
}

fn index_input(inputs: &BTreeMap<String, PathBuf>) -> Result<&PathBuf> {
    inputs.get(INDEX_INPUT).ok_or_else(|| eyre!("no run input {INDEX_INPUT}"))
}

impl Backend for Standin {
    fn name(&self) -> &str {
        NAME
    }

    fn build_id(&self) -> String {
        "packed-standin/1".to_owned()
    }

    fn science(&self) -> Result<toml::Value> {
        Ok(toml::Value::try_from(&self.config)?)
    }

    fn phases(&self) -> Result<Vec<PhaseSpec>> {
        Ok(vec![PhaseSpec {
            id: "standin".into(),
            order: self.config.order,
            deps: Vec::new(),
            has_units: true,
            plan_inputs: vec![INDEX_INPUT.into()],
            optional_inputs: vec![PART_INPUT.into(), ATTEMPTS_INPUT.into(), AGAIN_INPUT.into(), "plan".into()],
        }])
    }

    fn units(&self, ctx: &PlanContext) -> Result<Vec<UnitSpec>> {
        let index = Index::read(index_input(ctx.inputs)?)?;
        let plans = index
            .classes
            .values()
            .map(|c| {
                let legs = c.class.split('_').count();
                let plan = ClassPlan {
                    stage: format!("gh{}", c.ghost_number),
                    stratum: format!("{legs}pt-gh{}", c.ghost_number),
                    rank: format!("{}|{:08}|{}", c.ghost_number, c.units, c.class),
                    seconds_per_graph: 0.01,
                    graphs_per_process: *self.config.graphs_per_process_of.get(&c.class).unwrap_or(&self.config.graphs_per_process),
                };
                (c.class.clone(), plan)
            })
            .collect();
        let inputs = [INDEX_INPUT, "model_file", "settings"].map(str::to_owned);
        plan_units(&index, &plans, self.config.order, &inputs, part_of(ctx.inputs)?.as_deref(), &again_of(ctx.inputs)?)
    }

    fn classes(&self, ctx: &PlanContext) -> Result<Vec<String>> {
        let index = Index::read(index_input(ctx.inputs)?)?;
        Ok(match part_of(ctx.inputs)? {
            Some(part) => classes_of(&part).into_iter().collect(),
            None => index.classes.into_keys().collect(),
        })
    }

    fn open_worker(&self, ctx: &WorkerContext) -> Result<Box<dyn UnitEvaluator>> {
        let get = |n: &str| ctx.inputs.get(n).cloned().ok_or_else(|| eyre!("no run input {n}"));
        let program = std::env::current_exe()?;
        let route = StandinRoute {
            program_sha256: crate::worker::own_exe_sha256()?,
            program: vec![program.to_string_lossy().into_owned(), "engine".into()],
            model_sha256: sha256_file(&get("model_file")?)?,
            model: get("model_file")?,
            settings: get("settings")?,
            other_switches: self.config.other_switches.clone(),
        };
        let limits = Limits {
            wall_s: ctx.engine_wall_limit_s,
            second_wall_s: ctx.engine_second_wall_limit_s,
            rss_guard_mb: ctx.engine_rss_guard_mb,
        };
        let index = Index::read(index_input(ctx.inputs)?)?;
        admit_switches(&self.config.other_switches, &[], index.cut_from.is_some())?;
        Ok(Box::new(PackedEvaluator::new(ctx.run_dir, index, route, limits)?.with_attempts(ctx.inputs)?))
    }

    /// No sum: the packs the complete classes name are there with the size named (their bytes are the gate's to read).
    fn barrier(&self, ctx: &BarrierContext) -> Result<BarrierOutcome> {
        if part_of(ctx.inputs)?.is_some() {
            return close(ctx, None);
        }
        let index = Index::read(index_input(ctx.inputs)?)?;
        let stages = index.classes.values().map(|c| c.stage.clone()).chain(index.empty.values().map(|c| c.stage.clone()));
        close(ctx, Some(&account(&index, &stages.collect(), &BTreeMap::new(), ctx.sums)?))
    }

    fn not_home(&self, inputs: &BTreeMap<String, PathBuf>) -> Result<BTreeMap<String, String>> {
        super::take::not_home(inputs, &Index::read(index_input(inputs)?)?)
    }

    fn values_of(&self) -> BTreeMap<String, String> {
        BTreeMap::from([("max_vertex_loop_order".to_owned(), "0".to_owned()), ("order".to_owned(), self.config.order.to_string())])
    }

    /// The stand-in has a plan only where a test gives it one.
    fn judged_by(&self, inputs: &BTreeMap<String, PathBuf>) -> Result<BTreeMap<String, String>> {
        let checkers = serde_json::to_string(&self.config.checkers)?;
        let mut by = BTreeMap::from([("checkers".to_owned(), checkers), (COMPARE_TOOL.to_owned(), crate::worker::own_exe_sha256()?)]);
        if let Some(plan) = inputs.get("plan") {
            by.insert("plan_sha256".into(), sha256_file(plan)?);
        }
        Ok(by)
    }

    fn checkers(&self) -> Vec<String> {
        self.config.checkers.clone()
    }

    fn insertion_model(&self, _ctx: &OrderContext) -> Result<()> {
        Err(eyre!("the stand-in has no model"))
    }

    fn add_values(&self, _a: &str, _b: &str) -> Result<String> {
        Err(eyre!("the stand-in has no rows"))
    }

    fn values_equal(&self, a: &str, b: &str) -> Result<bool> {
        Ok(a == b)
    }
}

/// A class of [`make_inputs`].
#[derive(Debug, Clone, PartialEq)]
pub struct MadeClass {
    pub class: String,
    pub ghost_number: u64,
    pub units: usize,
}

/// Makes the inputs of a stand-in run below `root`: `per_unit` graphs in each unit, the lines of `planted`
/// (`<class>#<unit>:<place>` -> words) in their DOT files, a model file, a settings file and the index. Graph `g` of unit `k` is `<class>-<k><g>`, zero-filled to five and three
/// digits.
pub fn make_inputs(root: &Path, classes: &[MadeClass], per_unit: usize, planted: &BTreeMap<String, String>, threads: usize) -> Result<Index> {
    std::fs::create_dir_all(root)?;
    std::fs::write(root.join("model.json"), "{\"standin\":\"model\"}\n")?;
    std::fs::write(root.join("settings.toml"), "standin = true\n")?;
    let model = sha256_file(&root.join("model.json"))?;
    let mut left: std::collections::BTreeSet<&String> = planted.keys().collect();
    for c in classes {
        let mut units = Vec::with_capacity(c.units);
        for k in 0..c.units {
            let mut unit = Vec::with_capacity(per_unit);
            for g in 0..per_unit {
                let id = format!("{}-{k:05}{g:03}", c.class);
                let key = format!("{}#{k}:{g}", c.class);
                left.remove(&key);
                let order = planted.get(&key).map(|w| format!("// standin: {w}\n")).unwrap_or_default();
                unit.push((id.clone(), sha256_hex(id.as_bytes()), format!("digraph g {{}}\n{order}").into_bytes()));
            }
            units.push(unit);
        }
        write_graph_files(&root.join("graphs").join(&c.class), &c.class, c.ghost_number, &model, &units)?;
    }
    if let Some(k) = left.first() {
        return Err(eyre!("no graph {k} to plant a failure in"));
    }
    let sealed: Vec<ToSeal> = classes
        .iter()
        .map(|c| ToSeal {
            class: c.class.clone(),
            stage: "standin".into(),
            ghost_number: c.ghost_number,
            graphs: c.units * per_unit,
            chunks: c.units,
        })
        .collect();
    let seal = write_seal(&root.join("SEAL.tsv"), &root.join("graphs"), "the stand-in", None, &model, &sealed)?;
    build_index(root, &seal, None, threads)
}

/// Writes into the new folder `dir` what a check of the sealed graphs of `index` leaves that found nothing
/// ([`super::roster`]): its path and sha256. It reads the graphs through the index; a real one does not.
pub fn write_sealed_graphs(dir: &Path, index: &Index, order: u32) -> Result<(PathBuf, String)> {
    std::fs::create_dir_all(dir)?;
    let (mut rows, mut classes) = (Vec::new(), Vec::new());
    for (class, c) in &index.classes {
        for u in &index.units[class] {
            let dots: Vec<(String, String)> = index.graphs(class, u.unit)?.iter().map(|g| (g.id.clone(), sha256_hex(&g.dot))).collect();
            let digest = graphs_digest(dots.iter().map(|(id, dot)| (id.as_str(), dot.as_str())));
            rows.push((class.as_str(), u.unit, u.tar.sha256.as_str(), u.graphs, digest));
        }
        let (class, stage) = (class.clone(), c.stage.clone());
        classes.push(ClassRow { class, stage, legs: c.legs, ghost: c.ghost_number, chunks: c.units, graphs: c.graphs });
    }
    let text = text_of(rows.iter().map(|(class, chunk, sha256, graphs, digest)| (*class, *chunk, *sha256, *graphs, digest.as_str())));
    std::fs::write(dir.join("roster.tsv"), &text)?;
    let (chunks, graphs) = (rows.len(), rows.iter().map(|r| r.3).sum());
    let [seal_sha256, chunks_sha256] = index.origin();
    let check = CheckFile {
        schema: SEALED_GRAPHS.into(),
        verdict: "pass".into(),
        refusals_total: 0,
        refusals: Vec::new(),
        seal_sha256,
        chunks_sha256,
        model_sha256: index.classes.values().next().map(|c| c.model_sha256.clone()).unwrap_or_default(),
        order,
        max_vertex_loop_order: 0,
        chunks,
        graphs,
        classes,
        tool_commit: "none".into(),
        roster: RosterFile { file: "roster.tsv".into(), sha256: sha256_hex(text.as_bytes()), chunks, graphs },
    };
    let (path, text) = (dir.join("verdict.json"), serde_json::to_string_pretty(&check)? + "\n");
    std::fs::write(&path, &text)?;
    Ok((path, sha256_hex(text.as_bytes())))
}

/// What is held of a graph with the word `held`: one group whose terms are the graph's name.
#[must_use]
pub fn held_of(graph: &str, record: &[u8]) -> Held {
    let group = Group {
        location: "record".into(),
        r: 0,
        k: 0,
        mass_state: "identified".into(),
        factor: "log".into(),
        terms_sha256: sha256_hex(graph.as_bytes()),
    };
    Held { record_sha256: sha256_hex(record), own: true, zero: true, groups: std::iter::once(group).collect() }
}

/// The answer a checker without any physics gives to the pack of a chunk: every record with a value is right and every
/// flagged part is proved to be empty. It reads the chunk and the pack by itself; `program` names it.
pub fn answer_for(run_dir: &Path, index: &Index, class: &str, chunk: usize, checker: &Checker) -> Result<Answer> {
    let (entry, unit) = index.unit(class, chunk)?;
    let pack = Pack::read(&run_dir.join("packs").join(class).join(format!("c{chunk}.pack.zst")))?;
    let (mut checked, mut open, mut proofs, mut held) = (0, Vec::new(), Vec::new(), Vec::new());
    for g in &pack.index.graphs {
        let record = g.records.map(|s| pack.span("records", s)).transpose()?;
        match record.map(|b| Ok::<_, eyre::Report>((record_of(b)?, sha256_hex(b)))).transpose()? {
            Some((r, sha256)) if r.status == "ok" => {
                if r.held {
                    let h = held_of(&g.id, b"");
                    held.push(HeldGraph { graph: g.id.clone(), record_sha256: sha256.clone(), groups: h.groups.into_iter().collect() });
                } else {
                    checked += 1;
                }
                if r.flagged {
                    proofs.push(Proof { graph: g.id.clone(), record_sha256: sha256, proven: true });
                }
            }
            _ => open.push(g.id.clone()),
        }
    }
    open.sort();
    held.sort_by(|a, b| a.graph.cmp(&b.graph));
    Ok(Answer {
        schema: ANSWER_SCHEMA.to_owned(),
        program_sha256: checker.program_sha256.clone(),
        accepted_sha256: checker.accepted_sha256.clone(),
        class: class.to_owned(),
        chunk,
        model_sha256: entry.model_sha256.clone(),
        chunk_sha256: unit.tar.sha256.clone(),
        pack_sha256: pack.sha256,
        clean: held.is_empty(),
        clean_beside_held: true,
        checked,
        open,
        proofs,
        held,
    })
}

/// Writes an answer to its place.
pub fn write_answer(run_dir: &Path, checker: &str, answer: &Answer) -> Result<()> {
    let path = answer_path(run_dir, checker, &answer.class, answer.chunk);
    std::fs::create_dir_all(path.parent().unwrap_or(run_dir))?;
    Ok(std::fs::write(path, serde_json::to_string(answer)? + "\n")?)
}

/// The digest of the graph list of a whole class, for the comparison of two runs.
pub fn class_digest(index: &Index, class: &str) -> Result<String> {
    let mut all = Vec::new();
    for u in &index.units[class] {
        all.extend(index.graphs(class, u.unit)?);
    }
    Ok(graphs_digest(all.iter().map(|g| (g.id.as_str(), g.content_sha256.as_str()))))
}
