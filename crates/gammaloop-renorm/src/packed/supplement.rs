//! The supplement: graphs to which no process of the run gave a value and which a cut computes.
//!
//! A cut closes an open graph only if its name has been confirmed by hand. The file [`Confirmed`] says of the run whose
//! graphs they are (seal, chunk table, inputs) and of each graph its class, the sha256 of its DOT file, the switches
//! the engine gets beside those of the run (none, or for example one that leaves out a step that never ends) and the
//! reason. The gate takes it by its sha256. A graph passes that way ([`lacks`]) only if
//! - it is one of the named ones, with that DOT file;
//! - in the run at least two processes of it ended at the time or the memory they were allowed, and no process of it ended
//!   in another way. One that its host stopped does not count: it says nothing of the graph;
//! - what made its value in the cut is what made those of the run, but for exactly the switches named for it, none of which
//!   the run sets itself.
//!
//! What holds for every cut holds beside that ([`mod@super::closing`]): a value in one place only, a second run of the graph
//! compared by the gate, the answers of the checkers on the cut's packs, one plan for the run and the cut.
//!
//! The switches stand in the identity of each pack ([`SWITCHES`]), and with them in that of a pack made here the whole
//! environment of its engines ([`super::unit::ENVIRONMENT`]). They get nothing else, and a worker that was given another
//! variable of the engine starts none ([`unstated`]).

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use serde::{Deserialize, Serialize};

use super::cut::class_of;
use super::session::Why;
use super::source::{ChunkGraph, Index};
use super::take::is_sha256;
use super::unit::{ControlRun, FailedRun};
use crate::fsutil::{node_of, sha256_hex};

/// The schema of [`Confirmed`].
pub const SUPPLEMENT_SCHEMA: &str = "gammaloop-renorm.supplement/1";
/// The key of a pack's identity with the switches its engine got: a JSON map of names to values.
pub const SWITCHES: &str = "engine_switches";
/// How the names of the variables begin that the engine and its libraries read.
const OF_THE_ENGINE: [&str; 5] = ["GAMMALOOP_", "GL_", "VAKINT_", "IDENSO_", "SPENSO_"];
/// The variables with such a name that the driver gives its workers: where they write a schema, and which drive they are of.
const OF_THE_DRIVER: [&str; 2] = ["GAMMALOOP_SCHEMA_PATH", "GAMMALOOP_RENORM_"];
/// The processes of a graph in the run that must have failed.
const FAILED: usize = 2;

fn no(name: &str, detail: impl std::fmt::Display) -> eyre::Report {
    eyre!("REFUSED [{name}] {detail}")
}

/// A graph confirmed by hand.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Named {
    pub class: String,
    pub graph: String,
    pub dot_sha256: String,
    /// The switches beside those of the run; an empty map says that there are none.
    pub switches: BTreeMap<String, String>,
    pub reason: String,
}

/// A file the confirmation rests on. The gate repeats it and does not read it.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Evidence {
    pub path: String,
    pub sha256: String,
}

/// The file.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Confirmed {
    pub schema: String,
    pub seal_sha256: String,
    pub chunk_table_sha256: String,
    /// Inputs of the run by name, with the sha256 of each file: the engine, the model, the settings, the plan.
    pub inputs: BTreeMap<String, String>,
    pub graphs: Vec<Named>,
    pub evidence: Vec<Evidence>,
}

/// [`Confirmed`] with the sha256 of its file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Supplement {
    pub sha256: String,
    pub confirmed: Confirmed,
}

/// What a verdict says of the supplement.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct SupplementNamed {
    pub sha256: String,
    pub inputs: BTreeMap<String, String>,
    pub evidence: Vec<Evidence>,
    /// The named graphs that have a value in a cut, whether their class passes or not; `supplement_graphs.tsv` has their
    /// runs.
    pub graphs: Vec<Named>,
    /// The other named ones.
    pub without_a_value: Vec<String>,
}

impl Supplement {
    /// The file `path`, which must have the sha256 `sha256`.
    ///
    /// # Errors
    ///
    /// Another file; one of another form, without a graph, an input or a reason, or with a graph twice.
    pub fn read(path: &Path, sha256: &str) -> Result<Supplement> {
        let bytes = std::fs::read(path).wrap_err_with(|| format!("reading {}", path.display()))?;
        let is = sha256_hex(&bytes);
        if is != sha256 {
            return Err(no("OtherFile", format!("{} has the sha256 {is}, not {sha256}", path.display())));
        }
        let confirmed: Confirmed = serde_json::from_slice(&bytes).map_err(|e| no("Supplement", format!("{}: {e}", path.display())))?;
        let c = &confirmed;
        let mut bad = Vec::new();
        if c.schema != SUPPLEMENT_SCHEMA {
            bad.push(format!("the form {}, not {SUPPLEMENT_SCHEMA}", c.schema));
        }
        if c.graphs.is_empty() || c.inputs.is_empty() {
            bad.push(format!("{} graphs and {} inputs", c.graphs.len(), c.inputs.len()));
        }
        let digests = c.inputs.values().chain(c.evidence.iter().map(|e| &e.sha256)).chain(c.graphs.iter().map(|g| &g.dot_sha256));
        bad.extend(digests.filter(|d| !is_sha256(d)).map(|d| format!("{d:?} is no sha256")));
        let mut seen = BTreeSet::new();
        for g in &c.graphs {
            if !seen.insert(&g.graph) {
                bad.push(format!("{} twice", g.graph));
            }
            if class_of(&g.graph).ok() != Some(g.class.as_str()) {
                bad.push(format!("{} is not of the class {:?}", g.graph, g.class));
            }
            if g.reason.trim().is_empty() {
                bad.push(format!("{} without a reason", g.graph));
            }
            bad.extend(not_switches(&g.switches).map(|s| format!("{}: {s:?} is no switch of the engine with a value", g.graph)));
        }
        if bad.is_empty() { Ok(Supplement { sha256: is, confirmed }) } else { Err(no("Supplement", bad.join("; "))) }
    }

    /// Refuses a supplement to another run than the one over `index` with the inputs `inputs` (name -> sha256).
    ///
    /// # Errors
    ///
    /// `OtherSupplement` with every difference.
    pub fn is_of(&self, index: &Index, inputs: &BTreeMap<String, String>) -> Result<()> {
        let c = &self.confirmed;
        let mut bad = Vec::new();
        for (what, theirs, ours) in [("seal", &c.seal_sha256, &index.seal_sha256), ("chunk table", &c.chunk_table_sha256, &index.chunk_table_sha256)] {
            if theirs != ours {
                bad.push(format!("the {what} {theirs} (the run's {ours})"));
            }
        }
        for (name, theirs) in &c.inputs {
            let ours = inputs.get(name).map_or("none", String::as_str);
            if theirs != ours {
                bad.push(format!("the input {name} {theirs} (the run's {ours})"));
            }
        }
        bad.extend(c.graphs.iter().filter(|g| !index.classes.contains_key(&g.class)).map(|g| format!("the run has no class {}", g.class)));
        if bad.is_empty() { Ok(()) } else { Err(no("OtherSupplement", bad.join("; "))) }
    }

    /// The graph `id`, if it is named.
    #[must_use]
    pub fn graph(&self, id: &str) -> Option<&Named> {
        self.confirmed.graphs.iter().find(|g| g.graph == id)
    }

    /// The named graphs of `class`.
    pub fn of_class<'a>(&'a self, class: &'a str) -> impl Iterator<Item = &'a Named> {
        self.confirmed.graphs.iter().filter(move |g| g.class == class)
    }

    /// What a verdict says of it, where `closed` have a value in a cut.
    #[must_use]
    pub fn named(&self, closed: &[SupplementGraph]) -> SupplementNamed {
        let c = &self.confirmed;
        let closed: BTreeSet<&str> = closed.iter().map(|g| g.graph.as_str()).collect();
        let (graphs, without): (Vec<&Named>, Vec<&Named>) = c.graphs.iter().partition(|g| closed.contains(g.graph.as_str()));
        SupplementNamed {
            sha256: self.sha256.clone(),
            inputs: c.inputs.clone(),
            evidence: c.evidence.clone(),
            graphs: graphs.into_iter().cloned().collect(),
            without_a_value: without.into_iter().map(|g| g.graph.clone()).collect(),
        }
    }
}

/// The names in `switches` that are none of the engine's variables, or have no value.
fn not_switches(switches: &BTreeMap<String, String>) -> impl Iterator<Item = &String> {
    let is = |k: &str| OF_THE_ENGINE.iter().any(|p| k.starts_with(p)) && !OF_THE_DRIVER.iter().any(|p| k.starts_with(p));
    switches.iter().filter(move |(k, v)| !is(k) || v.is_empty()).map(|(k, _)| k)
}

/// Refuses switches beside those of the run, `[backend.other_switches]`, in a run that is no cut, and any of them that is
/// one of `known` or no variable of the engine.
///
/// # Errors
///
/// `OtherSwitches`.
pub fn admit_switches(switches: &BTreeMap<String, String>, known: &[&str], cut: bool) -> Result<()> {
    if switches.is_empty() {
        return Ok(());
    }
    if !cut {
        return Err(no("OtherSwitches", format!("{switches:?} in a run that is not over a cut: only a supplement has switches of its own")));
    }
    let bad: Vec<&String> = not_switches(switches).chain(switches.keys().filter(|k| known.contains(&k.as_str()))).collect();
    if bad.is_empty() { Ok(()) } else { Err(no("OtherSwitches", format!("{bad:?}: not variables of the engine beside those the run states anyway, each with a value"))) }
}

/// The engine's variables in the environment of this process that are not in `stated` with their value. No engine gets
/// them; that somebody gave them to the workers says that a run was meant which this one is not.
#[must_use]
pub fn unstated(stated: &BTreeMap<String, String>) -> Vec<String> {
    let text = |t: std::ffi::OsString| t.to_string_lossy().into_owned();
    unstated_of(std::env::vars_os().map(|(k, v)| (text(k), text(v))), stated)
}

/// The names of those among `variables` that are neither the driver's nor in `stated`.
fn unstated_of(variables: impl Iterator<Item = (String, String)>, stated: &BTreeMap<String, String>) -> Vec<String> {
    let begins = |k: &str, with: &[&str]| with.iter().any(|p| k.starts_with(p));
    let not = variables.filter(|(k, v)| begins(k, &OF_THE_ENGINE) && !begins(k, &OF_THE_DRIVER) && stated.get(k) != Some(v));
    not.map(|(k, _)| k).collect()
}

/// A pack's identity without that of its unit ([`mod@super::closing`]).
type Identity = BTreeMap<String, String>;

/// The switches in an identity; `None`: it has none, or something else in their place.
fn switches_of(identity: &Identity) -> Option<BTreeMap<String, String>> {
    serde_json::from_str(identity.get(SWITCHES)?).ok()
}

/// Why the value `g` has in a cut does not close it. `named`: what the supplement says of it. `failed`: its runs in the
/// run. `ours`, `theirs`: what made the values of the run and of the cut.
#[must_use]
pub fn lacks(named: Option<&Named>, g: &ChunkGraph, failed: &[FailedRun], ours: &Identity, theirs: &Identity) -> Vec<String> {
    let mut out = Vec::new();
    let mut must = ours.clone();
    match named {
        None => out.push("[NotConfirmed] no supplement names it".to_owned()),
        Some(n) => {
            let dot = sha256_hex(&g.dot);
            if n.dot_sha256 != dot {
                out.push(format!("[NotConfirmed] the supplement names it with the DOT file {}, its own is {dot}", n.dot_sha256));
            }
            // what is named cannot be asked for beside switches that nobody can read, or against one of the run
            match switches_of(ours) {
                _ if n.switches.is_empty() => {}
                None => out.push(format!("[SwitchesOfTheRun] the supplement names {:?}, and the run does not say which switches its engine had", n.switches)),
                Some(mut all) => {
                    let also: Vec<&String> = n.switches.keys().filter(|k| all.contains_key(*k)).collect();
                    if also.is_empty() {
                        all.extend(n.switches.clone());
                        must.insert(SWITCHES.to_owned(), serde_json::json!(all).to_string());
                    } else {
                        out.push(format!("[SwitchesOfTheRun] the supplement names {also:?}, which the run sets itself"));
                    }
                }
            }
        }
    }
    let of_the_graph: Vec<&FailedRun> = failed.iter().filter(|r| r.why != Some(Why::Interrupted)).collect();
    let limit = of_the_graph.iter().filter(|r| matches!(r.why, Some(Why::TimedOut | Why::Memory))).count();
    if limit < FAILED || limit != of_the_graph.len() {
        let ends: Vec<String> = failed.iter().map(FailedRun::told).collect();
        out.push(format!("[NotFailedTwice] {limit} of its {} runs in the run ended at their time or memory, {FAILED} must have and no other end counts: {ends:?}", failed.len()));
    }
    let differ: BTreeSet<&String> = must.keys().chain(theirs.keys()).filter(|k| must.get(*k) != theirs.get(*k)).collect();
    if !differ.is_empty() {
        let said = if differ.contains(&SWITCHES.to_owned()) {
            let of = |i: &Identity| i.get(SWITCHES).cloned().unwrap_or_else(|| "none".into());
            format!(" (its switches {}, not {})", of(theirs), of(&must))
        } else {
            String::new()
        };
        out.push(format!("[MadeOtherwise] it was made with another {differ:?}{said}"));
    }
    out
}

/// A run of a graph that a comparison names, with its unit and pack.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RunIn {
    pub unit: String,
    pub pack_sha256: String,
    pub run: ControlRun,
}

/// A graph that was open in the run and has a value in a cut.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SupplementGraph {
    pub class: String,
    pub graph: String,
    pub dot_sha256: String,
    pub named: Option<Named>,
    /// The switches in the identity of its pack.
    pub switches: String,
    pub failed: Vec<FailedRun>,
    pub value_in: PathBuf,
    /// The run of its value and the one it was compared with, if there is a comparison that stands.
    pub runs: Option<[RunIn; 2]>,
}

/// The table of these graphs, a line for each.
#[must_use]
pub fn table(graphs: &[SupplementGraph]) -> String {
    let mut out = "class\tgraph\tdot_sha256\treason\tengine_switches\tfailed_runs\tvalue_in\tunit\tpack_sha256\thost\tutc\tused\t\
        second_unit\tsecond_pack_sha256\tsecond_host\tsecond_utc\tsecond_used\tsame_host\n"
        .to_owned();
    for g in graphs {
        let reason = g.named.as_ref().map_or("not confirmed", |n| n.reason.as_str());
        let failed = g.failed.iter().map(FailedRun::told).collect::<Vec<_>>().join(" | ");
        let of = |r: &RunIn| [&r.unit, &r.pack_sha256, &r.run.host, &r.run.utc, &r.run.used].map(|s| super::gate::one_line(s)).join("\t");
        let none = || ["-"; 5].join("\t");
        let (first, second, same) = match &g.runs {
            Some([a, b]) => (of(a), of(b), if node_of(&a.run.host) == node_of(&b.run.host) { "yes" } else { "no" }),
            None => (none(), none(), "-"),
        };
        let own = [&g.class, &g.graph, &g.dot_sha256, reason, &g.switches, &failed, &g.value_in.display().to_string()].map(super::gate::one_line);
        out.push_str(&format!("{}\t{first}\t{second}\t{same}\n", own.join("\t")));
    }
    out
}

#[cfg(test)]
mod tests {
    use serde_json::{Value, json};

    use super::*;

    fn map(of: &[(&str, &str)]) -> BTreeMap<String, String> {
        of.iter().map(|(k, v)| ((*k).to_owned(), (*v).to_owned())).collect()
    }

    fn file() -> Value {
        json!({"schema": SUPPLEMENT_SCHEMA, "seal_sha256": "s", "chunk_table_sha256": "t", "inputs": {"plan": "a".repeat(64)},
            "graphs": [{"class": "B_B", "graph": "B_B-0000000000000001", "dot_sha256": sha256_hex(b"dot"), "switches": {"GAMMALOOP_X": "0"}, "reason": "it does not end"}],
            "evidence": [{"path": "p", "sha256": "b".repeat(64)}]})
    }

    fn read(doc: &Value) -> Result<Supplement, String> {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("f.json");
        std::fs::write(&path, doc.to_string()).unwrap();
        Supplement::read(&path, &sha256_hex(doc.to_string().as_bytes())).map_err(|e| e.to_string())
    }

    #[test]
    fn a_supplement_is_read_as_a_whole_or_not_at_all() {
        let good = read(&file()).unwrap();
        assert_eq!(good.graph("B_B-0000000000000001").unwrap().reason, "it does not end");
        assert_eq!((good.of_class("B_B").count(), good.of_class("B").count()), (1, 0));
        for (at, value, why) in [
            ("/schema", json!("gammaloop-renorm.supplement/2"), "the form"),
            ("/graphs", json!([]), "0 graphs"),
            ("/inputs", json!({}), "0 inputs"),
            ("/inputs/plan", json!("a"), "is no sha256"),
            ("/evidence/0/sha256", json!("B"), "is no sha256"),
            ("/graphs/0/dot_sha256", json!("x"), "is no sha256"),
            ("/graphs/0/class", json!("H_H"), "is not of the class"),
            ("/graphs/0/reason", json!(" "), "without a reason"),
            ("/graphs/0/switches", json!({"GAMMALOOP_X": ""}), "is no switch"),
            ("/graphs/0/switches", json!({"PATH": "/"}), "is no switch"),
            ("/graphs/0/switches", json!({"GAMMALOOP_RENORM_X": "1"}), "is no switch"),
            ("/graphs/0/switches", json!(null), "invalid type"),
            ("/graphs/0", json!({"class": "B_B", "graph": "B_B-1", "dot_sha256": "a".repeat(64), "reason": "r"}), "missing field `switches`"),
        ] {
            let mut bad = file();
            *bad.pointer_mut(at).unwrap() = value;
            let e = read(&bad).unwrap_err();
            assert!(e.contains("REFUSED [Supplement]") && e.contains(why), "{at}: {e}");
        }
        let mut twice = file();
        let one = twice["graphs"][0].clone();
        twice["graphs"].as_array_mut().unwrap().push(one);
        assert!(read(&twice).unwrap_err().contains("twice"));
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("f"), file().to_string()).unwrap();
        assert!(Supplement::read(&dir.path().join("f"), &"0".repeat(64)).unwrap_err().to_string().contains("[OtherFile]"));
    }

    #[test]
    fn a_graph_is_closed_only_as_it_was_confirmed() {
        let named = read(&file()).unwrap().confirmed.graphs.remove(0);
        let g = ChunkGraph { id: named.graph.clone(), content_sha256: "c".into(), dot: b"dot".to_vec() };
        let run = |why: Option<Why>| FailedRun { why, detail: "d".into() };
        let twice = [run(Some(Why::TimedOut)), run(Some(Why::Memory))];
        let made = |switches: &str| map(&[("engine", "e"), (SWITCHES, switches)]);
        let (ours, theirs) = (made(r#"{"A":"on"}"#), made(r#"{"A":"on","GAMMALOOP_X":"0"}"#));
        assert_eq!(lacks(Some(&named), &g, &twice, &ours, &theirs), [""; 0]);
        // without a switch of its own the two are made alike
        let plain = Named { switches: BTreeMap::new(), ..named.clone() };
        assert_eq!(lacks(Some(&plain), &g, &twice, &ours, &ours), [""; 0]);
        let one = |named: Option<&Named>, g: &ChunkGraph, failed: &[FailedRun], ours: &Identity, theirs: &Identity, why: &str| {
            let l = lacks(named, g, failed, ours, theirs);
            assert!(l.len() == 1 && l[0].contains(why), "{why}: {l:?}");
        };
        one(None, &g, &twice, &ours, &ours, "[NotConfirmed] no supplement");
        one(Some(&named), &ChunkGraph { dot: b"other".to_vec(), ..g.clone() }, &twice, &ours, &theirs, "[NotConfirmed] the supplement names it with the DOT file");
        // the switch is missing, has another value, is one more; one of the run's own is another
        for (n, o, t) in [
            (&named, &ours, made(r#"{"A":"on"}"#)),
            (&named, &ours, made(r#"{"A":"on","GAMMALOOP_X":"1"}"#)),
            (&named, &ours, made(r#"{"A":"on","GAMMALOOP_X":"0","GAMMALOOP_Y":"0"}"#)),
            (&named, &ours, made(r#"{"A":"off","GAMMALOOP_X":"0"}"#)),
            (&plain, &ours, theirs.clone()),
        ] {
            one(Some(n), &g, &twice, o, &t, "[MadeOtherwise]");
        }
        // a cut that changes nothing, where what is named is a switch of the run, alone or beside another, with another value
        // or with its own; where nothing is named, the same cut passes
        let both = Named { switches: map(&[("A", "off"), ("GAMMALOOP_X", "0")]), ..named.clone() };
        for (n, o) in [(&both, &ours), (&named, &made(r#"{"GAMMALOOP_X":"1"}"#)), (&named, &made(r#"{"GAMMALOOP_X":"0"}"#))] {
            one(Some(n), &g, &twice, o, o, "[SwitchesOfTheRun] the supplement names [\"");
            assert_eq!(lacks(Some(&plain), &g, &twice, o, o), [""; 0]);
        }
        // the same where nobody can read what the run had
        for o in [map(&[("engine", "e")]), made("A=on")] {
            one(Some(&named), &g, &twice, &o, &o, "the run does not say which switches its engine had");
            assert_eq!(lacks(Some(&plain), &g, &twice, &o, &o), [""; 0]);
        }
        // and a cut that has them does not help
        let l = lacks(Some(&both), &g, &twice, &ours, &made(r#"{"A":"off","GAMMALOOP_X":"0"}"#));
        assert!(l.len() == 2 && l[0].starts_with("[SwitchesOfTheRun] ") && l[1].starts_with("[MadeOtherwise] "), "{l:?}");
        // and with the switch, another engine
        let mut other = theirs.clone();
        other.insert("engine".into(), "f".into());
        one(Some(&named), &g, &twice, &ours, &other, r#"another {"engine"}"#);
        // one process is not two; one that was stopped is none; one that ended by itself says something else
        let (time, stop) = (Some(Why::TimedOut), Some(Why::Interrupted));
        for failed in [vec![], vec![time], vec![time, stop], vec![time, time, Some(Why::Crashed)], vec![time, time, None], vec![time, time, Some(Why::NotStarted)]] {
            let failed: Vec<FailedRun> = failed.into_iter().map(run).collect();
            one(Some(&named), &g, &failed, &ours, &theirs, "[NotFailedTwice]");
        }
        assert_eq!(lacks(Some(&named), &g, &[run(time), run(stop), run(time)], &ours, &theirs), [""; 0]);
    }

    #[test]
    fn the_engine_gets_no_switch_that_nobody_stated() {
        let names = ["PATH", "GAMMALOOP_SCHEMA_PATH", "GAMMALOOP_RENORM_DRIVE", "GAMMALOOP_A", "GL_B", "GL_C", "VAKINT_D", "IDENSO_E", "SPENSO_F", "HOME"];
        let given = names.map(|k| (k.to_owned(), "1".to_owned())).into_iter();
        // the one with another value is another variable
        assert_eq!(unstated_of(given, &map(&[("GAMMALOOP_A", "1"), ("GL_C", "2")])), ["GL_B", "GL_C", "VAKINT_D", "IDENSO_E", "SPENSO_F"]);
        let one = map(&[("GAMMALOOP_X", "0")]);
        assert!(admit_switches(&BTreeMap::new(), &[], false).is_ok() && admit_switches(&one, &["GAMMALOOP_A"], true).is_ok());
        for (switches, known, cut) in [(&one, &[][..], false), (&one, &["GAMMALOOP_X"][..], true), (&map(&[("PATH", "/")]), &[], true), (&map(&[("GL_X", "")]), &[], true)] {
            assert!(admit_switches(switches, known, cut).unwrap_err().to_string().contains("[OtherSwitches]"), "{switches:?} {known:?} {cut}");
        }
    }
}
