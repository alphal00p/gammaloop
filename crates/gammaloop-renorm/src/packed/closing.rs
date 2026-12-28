//! The closing of the classes of a packed run: which of them pass, and why the others do not.
//!
//! A class passes only if
//! - every chunk the seal has of it left a pack of its own in which nothing fails but single graphs;
//! - every graph has a value in exactly one run: in the run itself or, where it is open there, in one of the cuts
//!   ([`mod@super::cut`]) given with it. The graph is the same in both by its id, its content and its DOT file, and the
//!   same programs, model, settings and options made both packs. A second value is refused, also an equal one: values
//!   are compared by the control units, not here;
//! - every graph that a cut closes was confirmed by its name, and two processes of it or more failed in the run at their
//!   time or memory ([`super::supplement`]);
//! - its graphs are those a check outside this crate read out of the seal's own chunks, by id, place and DOT file
//!   ([`super::roster`]; without that check the gate's verdict is a trial);
//! - the graphs of the control sample are those the ids in the packs give, not those the index names;
//! - every control graph was compared (one that is open in the run is a control graph of the cut that closes it), and each
//!   comparison was made between two runs: the one in the run's own main pack and the control unit's, with journals that
//!   are not the same. That both were made with the run's engine, model, settings and options each pack's identity says,
//!   which the gate compares with the run's for every pack ([`super::unit`]). The worker's word that the two are equal is
//!   not enough: the gate compares the records of the two packs itself ([`Again`]);
//! - both runs of a comparison name their nodes ([`node_of`]); the control run of a value that was made elsewhere ran on
//!   another one. Of a value that was computed here it may have run on the same one; the verdict counts those;
//! - a cut has only graphs that are open in the run, each with a value in it, and what it closes was computed here: the
//!   archives of a cluster close no graph;
//! - every graph that needs a second value ([`super::second_value`]) in the run or in any cut has one: where its value is,
//!   another run of it was compared like a control graph ([`super::unit::AGAIN_INPUT`]). The list goes with a graph from
//!   the run in which it failed into the cut that repairs it;
//! - no comparison found another account of a value ([`super::unit::Compared::OtherAccount`]) or was left undecided;
//! - every independent checker the run asks for has answered for every pack of the class, in the run and in the cuts;
//! - every graph held because of retained groups in its own constant is zero in every group also for the second decider
//!   ([`super::second`]);
//! - every graph in which only elements have such groups has the zero of two programs for each of them
//!   ([`super::element`]). A gate that was not told whose proof counts lets none of them pass.
//!
//! An answer is the file `RUN/checks/<checker>/<class>/c<chunk>.json` ([`Answer`]). It counts only as a whole: from the
//! program asked for with the table of accepted runs asked for ([`Checker`]), about this chunk, this model and these
//! bytes, without a finding, naming the open graphs and the held ones with their groups exactly as the pack has them and
//! every other graph as checked, and with a proof for each graph that has a flagged part.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use serde::{Deserialize, Serialize};

use super::container::{GraphState, read_index};
use super::element::ElementWords;
use super::flags::{Group, State};
use super::roster::SealedGraphs;
use super::second::{Held, Verdicts, verdicts_path};
use super::source::{ChunkGraph, Index, Keys, control_places};
use super::supplement::{RunIn, SWITCHES, Supplement, SupplementGraph, lacks as supplement_lacks};
use super::unit::{Again, COMPARE_TOOL, ControlRun, DOTS, ENVIRONMENT, ForClosing, Kind};
use crate::fsutil::{node_of, sha256_hex};

/// The schema of an [`Answer`].
pub const ANSWER_SCHEMA: &str = "gammaloop-renorm.independent-check/4";
/// What a pack's identity says of its graphs, their grouping and a comparison it holds, not of what made the values. The
/// comparing program is one for a run and its cuts ([`crate::backend::Backend::judged_by`]). The environment is named only
/// by a pack made here; of each run it is the one of its kind, the switches in it are compared
/// ([`super::supplement::SWITCHES`]).
const OF_THE_UNIT: [&str; 5] = ["graphs_per_process", "graphs_sha256", DOTS, COMPARE_TOOL, ENVIRONMENT];

/// An independent checker as the gate is told it: whose answers count.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Checker {
    pub program_sha256: String,
    /// The table of accepted runs it had to read, by which it explains values that are zero; `None`: it had none to read.
    pub accepted_sha256: Option<String>,
}

/// Whose answers the gate is told to count.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Judges {
    /// Each checker the run asks for, by its name.
    pub checkers: BTreeMap<String, Checker>,
    /// The sha256 of the source of the second decider.
    pub second_decider: Option<String>,
    /// The sha256 of the source of `zside conserve` ([`super::element`]).
    pub conservation: Option<String>,
    /// The check of the sealed graphs.
    pub sealed_graphs: Option<SealedGraphs>,
    /// The graphs that a cut may close.
    pub supplement: Option<Supplement>,
}

impl std::str::FromStr for Checker {
    type Err = eyre::Report;

    /// `PROGRAM_SHA256,TABLE_SHA256`, or `PROGRAM_SHA256,none` for a checker without a table: that is said, not left out.
    fn from_str(text: &str) -> Result<Checker> {
        let (program, table) = text.split_once(',').ok_or_else(|| eyre!("{text:?} is not PROGRAM_SHA256,TABLE_SHA256 (or none)"))?;
        Ok(Checker { program_sha256: program.to_owned(), accepted_sha256: (table != "none").then(|| table.to_owned()) })
    }
}

/// The answer of an independent checker to one pack of a main unit.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Answer {
    pub schema: String,
    /// The checker's own program.
    pub program_sha256: String,
    /// The table of accepted runs it read; `null` if it was given none. A file without the field is no answer.
    #[serde(deserialize_with = "Option::deserialize")]
    pub accepted_sha256: Option<String>,
    pub class: String,
    pub chunk: usize,
    /// The model file it read.
    pub model_sha256: String,
    /// The compressed chunk of the graph file it read.
    pub chunk_sha256: String,
    pub pack_sha256: String,
    /// Nothing refused and nothing found, in no graph, and no graph held.
    pub clean: bool,
    /// The same of all graphs that are not held.
    pub clean_beside_held: bool,
    /// The graphs whose record with a value was checked and is right; a held one is not among them.
    pub checked: usize,
    /// The graphs without such a record, sorted.
    pub open: Vec<String>,
    /// One for every graph with a flagged part.
    pub proofs: Vec<Proof>,
    /// The held graphs, whose groups are zero for the checker too: right but for the second decider's word.
    pub held: Vec<HeldGraph>,
}

/// A held graph as the checker names it, with every retained group of its record.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct HeldGraph {
    pub graph: String,
    pub record_sha256: String,
    pub groups: Vec<Group>,
}

/// Whether the flags in the record of a graph are proved to be empty.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Proof {
    pub graph: String,
    pub record_sha256: String,
    pub proven: bool,
}

/// Where the answer of `checker` to a chunk's pack lies.
pub fn answer_path(run_dir: &Path, checker: &str, class: &str, chunk: usize) -> PathBuf {
    run_dir.join("checks").join(checker).join(class).join(format!("c{chunk}.json"))
}

/// A unit of a class as the gate judged it.
#[derive(Debug, Clone, PartialEq)]
pub struct ClosingUnit {
    pub unit: String,
    pub kind: Kind,
    pub chunk: usize,
    /// The pack, relative to the run, and its sha256.
    pub pack: String,
    pub sha256: String,
    /// Why the pack cannot stand, whatever a cut or an answer adds.
    pub fault: Option<String>,
    pub closing: ForClosing,
    /// Of a control unit: its comparisons as the gate made them itself, or why it could not.
    pub compared: Result<BTreeMap<String, Again>, String>,
}

/// A judged run: the units of its classes.
#[derive(Debug, Clone, PartialEq)]
pub struct ClosingRun {
    pub dir: PathBuf,
    pub index: Index,
    pub units: BTreeMap<String, Vec<ClosingUnit>>,
}

fn state_name(state: GraphState) -> String {
    serde_json::to_value(state).ok().and_then(|v| v.as_str().map(str::to_owned)).unwrap_or_default()
}

/// The most characters of a reason in the verdict; the pack has it whole.
const REASON: usize = 200;

/// In brackets why the graph `id` of a unit was refused or failed, by its sealed record; nothing for any other end.
fn reason_of(closing: &ForClosing, id: &str, state: GraphState) -> String {
    let runs = closing.failed.get(id).filter(|_| matches!(state, GraphState::Refused | GraphState::Failed));
    let sealed = runs.into_iter().flatten().rev().find(|run| run.why.is_none());
    match sealed.and_then(|run| run.detail.split_once(": ")) {
        Some((_, text)) if !text.is_empty() => {
            format!(" ({})", super::gate::one_line(text).chars().take(REASON).collect::<String>())
        }
        _ => String::new(),
    }
}

/// A held graph with the sha256 of its record and its groups.
type NamedHeld<'a> = (&'a String, &'a String, BTreeSet<&'a Group>);

/// What is missing before the answer of the checker `name` lets the pack of `u` pass.
fn answer_lacks(run: &ClosingRun, class: &str, u: &ClosingUnit, name: &str, checker: &Checker) -> Result<Vec<String>> {
    let path = answer_path(&run.dir, name, class, u.chunk);
    let bytes = match std::fs::read(&path) {
        Ok(b) => b,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(vec!["no answer".into()]),
        Err(e) => return Err(e).wrap_err_with(|| format!("reading {}", path.display())),
    };
    let a: Answer = match serde_json::from_slice(&bytes) {
        Ok(a) => a,
        Err(e) => return Ok(vec![format!("an answer that is not of the form {ANSWER_SCHEMA}: {e}")]),
    };
    let (entry, sealed) = run.index.unit(class, u.chunk)?;
    let (chunk, their_chunk) = (u.chunk.to_string(), a.chunk.to_string());
    let table = |t: &Option<String>| t.clone().unwrap_or_else(|| "null (no table)".to_owned());
    let (their_table, table) = (table(&a.accepted_sha256), table(&checker.accepted_sha256));
    let about: [(&str, &str, &str); 8] = [
        ("schema", &a.schema, ANSWER_SCHEMA),
        ("program", &a.program_sha256, &checker.program_sha256),
        ("table of accepted runs", &their_table, &table),
        ("class", &a.class, class),
        ("chunk number", &their_chunk, &chunk),
        ("model", &a.model_sha256, &entry.model_sha256),
        ("chunk", &a.chunk_sha256, &sealed.tar.sha256),
        ("pack", &a.pack_sha256, &u.sha256),
    ];
    let about: Vec<String> = about
        .into_iter()
        .filter(|(_, theirs, ours)| theirs != ours)
        .map(|(what, theirs, ours)| format!("an answer with another {what}: {theirs}, not {ours}"))
        .collect();
    if !about.is_empty() {
        return Ok(about);
    }
    let mut out = Vec::new();
    if !a.clean_beside_held {
        out.push("a negative answer".to_owned());
    } else if a.clean != a.held.is_empty() {
        out.push(format!("clean is {} beside {} held graphs", a.clean, a.held.len()));
    }
    let open: Vec<&String> = u.closing.open.keys().collect();
    if !a.open.iter().eq(open.iter().copied()) {
        out.push(format!("it names {} open graphs, the pack has {} (compared by id)", a.open.len(), open.len()));
    }
    if a.checked + open.len() + a.held.len() != sealed.graphs {
        out.push(format!("{} graphs checked, {} open and {} held of {}", a.checked, open.len(), a.held.len(), sealed.graphs));
    }
    let ours: Vec<NamedHeld> =
        u.closing.held.iter().filter(|(_, h)| h.own).map(|(g, h)| (g, &h.record_sha256, h.groups.iter().collect())).collect();
    let theirs: Vec<NamedHeld> = a.held.iter().map(|h| (&h.graph, &h.record_sha256, h.groups.iter().collect())).collect();
    if ours != theirs {
        let not_in = |a: &[NamedHeld], b: &[NamedHeld]| a.iter().filter(|h| !b.contains(h)).map(|h| h.0.clone()).take(3).collect::<Vec<_>>();
        let (more, less) = (not_in(&theirs, &ours), not_in(&ours, &theirs));
        out.push(format!("its held graphs are not those of the pack by id, record and groups: {more:?} and {less:?}"));
    }
    for (graph, record) in &u.closing.flagged {
        let proofs: Vec<&Proof> = a.proofs.iter().filter(|p| p.graph == *graph).collect();
        match proofs[..] {
            [p] if p.record_sha256 != *record => out.push(format!("the proof for {graph} is about another record")),
            [p] if !p.proven => out.push(format!("{graph} has a flagged part that is not proved to be empty")),
            [_] => {}
            _ => out.push(format!("{} proofs for {graph}, which has a flagged part", proofs.len())),
        }
    }
    Ok(out)
}

/// The run of the control graph `id` of the unit `control` in the main unit it was compared with, or why that comparison
/// does not stand.
fn reference_of<'a>(units: &'a [ClosingUnit], control: &ClosingUnit, id: &str, own: &ControlRun) -> Result<(&'a ClosingUnit, &'a ControlRun), String> {
    let (chunk, sha256) = own.compared_with.as_ref().ok_or("it names no pack it was compared with")?;
    let main = units.iter().find(|u| u.kind == Kind::Main && u.chunk == *chunk).ok_or(format!("the run has no unit of chunk {chunk}"))?;
    if main.sha256 != *sha256 {
        return Err(format!("it was compared with the pack {sha256}, that of {} is {}", main.unit, main.sha256));
    }
    let theirs = main.closing.control.get(id).ok_or(format!("{} has no such control graph with a value", main.unit))?;
    if theirs.journal_sha256 == own.journal_sha256 {
        return Err(format!("one run on both sides, with the journal {}", own.journal_sha256));
    }
    let node = |r: &ControlRun, whose: &str| node_of(&r.host).ok_or_else(|| format!("[UnknownHost] {whose} names no node but {:?}", r.host));
    let (there, here) = (node(theirs, "the run of its value")?, node(own, "the control run")?);
    if main.closing.taken_over && there == here {
        return Err(format!("[SameHost] its value was made elsewhere, on {:?}, and the control run on {:?}", theirs.host, own.host));
    }
    let gate = control.compared.as_ref().map_err(|why| format!("the gate could not compare it: {why}"))?;
    let gate = gate.get(id).ok_or("the gate has not compared it")?;
    if gate.with != (*chunk, sha256.clone()) || gate.control_pack_sha256 != control.sha256 {
        return Err(format!("the gate compared the packs {} of chunk {} and {}", gate.with.1, gate.with.0, gate.control_pack_sha256));
    }
    if !gate.compared.is_equal() {
        return Err(format!("[NotEqual] for the gate its two records are {}", gate.compared.told()));
    }
    Ok((main, theirs))
}

/// The control comparisons of a judged run, a line for each: the two runs by unit, pack, journal, node and time, what the
/// gate found, and whether both ran on one node. Beside them the number of the latter among those that stand, by class.
pub fn control_pairs(run: &ClosingRun) -> (String, BTreeMap<String, usize>) {
    let mut out = "class\tgraph\tunit\tpack_sha256\tjournal_sha256\thost\tutc\tcontrol_unit\tcontrol_pack_sha256\t\
        control_journal_sha256\tcontrol_host\tcontrol_utc\tby_the_gate\tsame_host\tstands\n"
        .to_owned();
    let mut same: BTreeMap<String, usize> = BTreeMap::new();
    for (class, units) in &run.units {
        for u in units.iter().filter(|u| u.kind == Kind::Control) {
            for (id, own) in &u.closing.control {
                let side = |u: &ClosingUnit, r: &ControlRun| format!("{}\t{}\t{}\t{}\t{}", u.unit, u.sha256, r.journal_sha256, r.host, r.utc);
                let gate = u.compared.as_ref().ok().and_then(|c| c.get(id)).map_or("-".into(), |a| a.compared.told());
                let (theirs, one_host, stands) = match reference_of(units, u, id, own) {
                    Ok((main, theirs)) => (side(main, theirs), if node_of(&theirs.host) == node_of(&own.host) { "yes" } else { "no" }, "yes".to_owned()),
                    Err(why) => ("-\t-\t-\t-\t-".to_owned(), "-", why),
                };
                *same.entry(class.clone()).or_default() += usize::from(one_host == "yes");
                let line = format!("{class}\t{id}\t{theirs}\t{}\t{}\t{one_host}\t{}", side(u, own), super::gate::one_line(&gate), super::gate::one_line(&stands));
                out.push_str(&(line + "\n"));
            }
        }
    }
    same.retain(|_, n| *n > 0);
    (out, same)
}

/// The control graphs of `units` whose comparison stands.
fn compared_in(units: &[ClosingUnit]) -> BTreeSet<&String> {
    let control = units.iter().filter(|u| u.kind == Kind::Control && u.fault.is_none());
    control.flat_map(|u| u.closing.control.iter().filter(move |(id, own)| reference_of(units, u, id, own).is_ok()).map(|(id, _)| id)).collect()
}

/// A graph that needs a second value ([`super::second_value`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SecondValue {
    pub class: String,
    pub graph: String,
    /// The runs that list it, each with its reason.
    pub listed: Vec<(PathBuf, String)>,
    /// The run with its value, and whether another run of the graph was compared with it there.
    pub value_in: Option<PathBuf>,
    pub compared: bool,
}

/// The table of the graphs that need a second value.
#[must_use]
pub fn second_values_table(graphs: &[SecondValue]) -> String {
    let mut out = "class\tgraph\tvalue_in\tcompared\tlisted_in\twhy\n".to_owned();
    for g in graphs {
        let value = g.value_in.as_ref().map_or("-".into(), |d| d.display().to_string());
        for (dir, why) in &g.listed {
            let compared = if g.compared { "yes" } else { "no" };
            out.push_str(&format!("{}\t{}\t{value}\t{compared}\t{}\t{}\n", g.class, g.graph, dir.display(), super::gate::one_line(why)));
        }
    }
    out
}

/// Where the control sample of a class as the index of the run names it is not the one its graphs' ids give. Nothing where
/// a unit is missing or faulty: the class is held back by that already, and the ids are not all known.
fn sample_lacks(run: &ClosingRun, class: &str, units: &[ClosingUnit]) -> Vec<String> {
    let main: BTreeMap<usize, &ClosingUnit> = units.iter().filter(|u| u.kind == Kind::Main && u.fault.is_none()).map(|u| (u.chunk, u)).collect();
    let named = run.index.units.get(class).map_or(&[][..], Vec::as_slice);
    if main.len() != named.len() {
        return Vec::new();
    }
    let keys: Vec<Keys> = main.values().map(|u| u.closing.keys.clone()).collect();
    let given = control_places(&keys);
    let differ = main.values().zip(named).zip(&given).filter(|((_, named), given)| named.control != **given);
    differ
        .map(|((u, named), given)| format!("{}: [ControlSample] the index names the places {:?}, the ids give {given:?}", u.unit, named.control))
        .collect()
}

/// Why the held graphs of a unit do not pass. `verdicts`: those of the second decider on the class, or why there are none.
/// `words`: what two programs say of the groups at elements, if the gate was told whose proof counts, and the DOT files of
/// the unit's graphs, by their sha256, that they must have read.
fn held_lack(u: &ClosingUnit, verdicts: &Result<Verdicts, String>, words: Option<(&ElementWords, &BTreeMap<String, String>)>) -> Vec<String> {
    let one = |(graph, held): (&String, &Held)| -> Vec<String> {
        let state = held.state();
        if let (State::ElementZero | State::ElementNotZero, Some((words, dots))) = (state, words) {
            let name = if state == State::ElementZero { "ElementZero" } else { "ElementNotZero" };
            let dot = dots.get(graph).map_or("", String::as_str);
            let why = words.lacks(graph, held, dot, verdicts).into_iter();
            return why.map(|w| if w.starts_with('[') { format!("{graph}: {w}") } else { format!("{graph}: [{name}] {w}") }).collect();
        }
        let lacks = match verdicts {
            Err(why) => Some(why.clone()),
            Ok(v) => v.lacks(graph, held),
        };
        let why: Option<String> = match state {
            State::OwnConstant => lacks.map(|why| format!("[Held] {why}")),
            State::ElementZero => Some(format!(
                "[ElementZero] retained groups at an element only, zero for the reader; second decider: {}; the gate was told no proof at elements",
                lacks.unwrap_or_else(|| "zero".into())
            )),
            State::ElementNotZero => Some(
                "[ElementNotZero] a retained group at an element is not zero for the reader, and the gate was told no proof by the element's momentum conservation".into(),
            ),
        };
        why.map(|why| format!("{graph}: {why}")).into_iter().collect()
    };
    u.closing.held.iter().flat_map(one).collect()
}

/// What the units of a class in one run lack by themselves.
fn units_lack(run: &ClosingRun, class: &str, units: &[ClosingUnit], judges: &Judges) -> Result<Vec<String>> {
    let states: BTreeSet<State> = units.iter().flat_map(|u| u.closing.held.values().map(Held::state)).collect();
    let at_elements = states.contains(&State::ElementZero) || states.contains(&State::ElementNotZero);
    let words = match &judges.conservation {
        Some(source) if at_elements => Some(ElementWords::read(&run.dir, class, &judges.checkers, source)?),
        _ => None,
    };
    let is_held = words.is_some() || states.iter().any(|s| *s != State::ElementNotZero);
    let verdicts = match &judges.second_decider {
        Some(decider) if is_held => Verdicts::read(&verdicts_path(&run.dir, class), decider)?,
        _ => Err("the gate was told no second decider".to_owned()),
    };
    let compared: BTreeSet<&String> = units.iter().filter(|u| u.kind == Kind::Control).flat_map(|u| u.closing.control.keys()).collect();
    let mut out = sample_lacks(run, class, units);
    for u in units {
        let mut why: Vec<String> = Vec::new();
        if u.fault.is_none() {
            why.extend(u.closing.not_equal.iter().map(|(id, what)| format!("[NotEqual] {id}: two runs of it are {what}")));
        }
        match (&u.fault, u.kind) {
            (Some(fault), _) => why.push(fault.clone()),
            (None, Kind::Main) => {
                for (name, checker) in &judges.checkers {
                    why.extend(answer_lacks(run, class, u, name, checker)?.into_iter().map(|w| format!("checker {name}: {w}")));
                }
                let mut dots = BTreeMap::new();
                if words.is_some() && !u.closing.held.is_empty() {
                    dots.extend(run.index.graphs(class, u.chunk)?.into_iter().map(|g| (g.id, sha256_hex(&g.dot))));
                }
                why.extend(held_lack(u, &verdicts, words.as_ref().map(|w| (w, &dots))));
                // also where the run has no control unit at all
                let not = u.closing.control.keys().filter(|id| !compared.contains(id));
                why.extend(not.map(|id| format!("the control graph {id} was not compared")));
            }
            (None, Kind::Control) => {
                // a main unit that cannot stand keeps the class back by itself
                let faulty: BTreeSet<usize> = units.iter().filter(|m| m.kind == Kind::Main && m.fault.is_some()).map(|m| m.chunk).collect();
                let runs = u.closing.control.iter().filter(|(_, own)| !own.compared_with.as_ref().is_some_and(|(c, _)| faulty.contains(c)));
                why.extend(runs.filter_map(|(id, own)| Some(format!("the control graph {id}: {}", reference_of(units, u, id, own).err()?))));
            }
        }
        out.extend(why.into_iter().map(|w| format!("{}: {w}", u.unit)));
    }
    Ok(out)
}

/// The first line of [`held_groups`].
pub const HELD_GROUPS: &str =
    "class\tgraph\tlocation\tmass_state\tr\tk\tfactor\tterms_sha256\trecord_sha256\tstate\tsecond_decider\tconservation\trun\n";

/// Every retained group of every graph of `class` in `run`, a line for each: what it is by the record in the pack, the
/// state of its graph, and what the second decider and `zside conserve` say of it, `-` for one that was not asked. Nothing
/// is decided here. No two lines have the same graph, location, mass state, r, k, factor and digest of the terms: a record
/// with a group twice stops its class ([`super::flags`]).
///
/// # Errors
///
/// A list that is there and cannot be read.
pub fn held_groups(run: &ClosingRun, class: &str, judges: &Judges) -> Result<String> {
    let units = || run.units.get(class).into_iter().flatten().filter(|u| u.kind == Kind::Main && !u.closing.held.is_empty());
    let mut out = String::new();
    if units().next().is_none() {
        return Ok(out);
    }
    let words = judges.conservation.as_ref().map(|source| ElementWords::read(&run.dir, class, &judges.checkers, source)).transpose()?;
    let plain = match &judges.second_decider {
        Some(decider) => Verdicts::read(&verdicts_path(&run.dir, class), decider)?.ok(),
        None => None,
    };
    let word = |said: Option<(&str, &str)>| said.map_or("-".to_owned(), |(outcome, detail)| super::gate::one_line(&format!("{outcome} {detail}")).trim_end().to_owned());
    for (graph, held) in units().flat_map(|u| &u.closing.held) {
        let state = serde_json::to_value(held.state())?;
        for g in &held.groups {
            let said = [word(plain.as_ref().and_then(|v| v.said(graph, g))), word(words.as_ref().and_then(|w| w.conserved(graph, g)))].join("\t");
            let [location, mass, factor] = [&g.location, &g.mass_state, &g.factor].map(|t| super::gate::one_line(t));
            out.push_str(&format!(
                "{class}\t{graph}\t{location}\t{mass}\t{}\t{}\t{factor}\t{}\t{}\t{}\t{said}\t{}\n",
                g.r,
                g.k,
                g.terms_sha256,
                held.record_sha256,
                state.as_str().unwrap_or_default(),
                run.dir.display()
            ));
        }
    }
    Ok(out)
}

/// The graphs of a run's unit, and what made their values.
fn made(run: &ClosingRun, class: &str, u: &ClosingUnit) -> Result<(Vec<ChunkGraph>, BTreeMap<String, String>)> {
    let mut identity = read_index(&run.dir.join(&u.pack))?.identity;
    identity.retain(|k, _| !OF_THE_UNIT.contains(&k.as_str()));
    Ok((run.index.graphs(class, u.chunk)?, identity))
}

/// The run of the value of `id` in `units` and the one it was compared with, if a comparison stands.
fn pair_of(units: &[ClosingUnit], id: &str) -> Option<[RunIn; 2]> {
    let of = |u: &ClosingUnit, run: &ControlRun| RunIn { unit: u.unit.clone(), pack_sha256: u.sha256.clone(), run: run.clone() };
    units.iter().filter(|u| u.kind == Kind::Control && u.fault.is_none()).find_map(|u| {
        let own = u.closing.control.get(id)?;
        let (main, theirs) = reference_of(units, u, id, own).ok()?;
        Some([of(main, theirs), of(u, own)])
    })
}

/// What a class lacks to pass, in the run `base` with its cuts, its graphs that need a second value, and those that a cut
/// closes.
fn class_lacks(base: &ClosingRun, cuts: &[ClosingRun], class: &str, judges: &Judges) -> Result<(Vec<String>, Vec<SecondValue>, Vec<SupplementGraph>)> {
    let Some(units) = base.units.get(class) else {
        return Ok((vec!["a cut has units of the class, the run has none".into()], Vec::new(), Vec::new()));
    };
    let mut out = units_lack(base, class, units, judges)?;
    if let Some(sealed) = &judges.sealed_graphs {
        // a cut's graphs are compared with the run's below
        out.extend(base.index.classes.get(class).into_iter().flat_map(|entry| sealed.class_lacks(entry)));
        for u in units.iter().filter(|u| u.kind == Kind::Main && u.fault.is_none()) {
            let (_, chunk) = base.index.unit(class, u.chunk)?;
            let lacks = sealed.chunk_lacks(class, u.chunk, &chunk.tar.sha256, chunk.graphs, &u.closing.dots_sha256);
            out.extend(lacks.into_iter().map(|w| format!("{}: {w}", u.unit)));
        }
    }
    let main = |units: &[ClosingUnit]| -> Vec<ClosingUnit> { units.iter().filter(|u| u.kind == Kind::Main).cloned().collect() };
    let units = main(units);
    let sealed = base.index.classes.get(class).map_or(0, |c| c.units);
    if units.iter().map(|u| u.chunk).collect::<BTreeSet<_>>() != (0..sealed).collect() || units.len() != sealed {
        out.push(format!("{} units for the {sealed} chunks of the seal", units.len()));
    }
    let open: BTreeMap<&String, (&ClosingUnit, GraphState)> =
        units.iter().flat_map(|u| u.closing.open.iter().map(move |(id, s)| (id, (u, *s)))).collect();
    let mut in_base = BTreeMap::new();
    let mut closed: BTreeMap<String, &ClosingRun> = BTreeMap::new();
    let mut from_cuts = Vec::new();
    for named in judges.supplement.iter().flat_map(|s| s.of_class(class)).filter(|n| !open.contains_key(&n.graph)) {
        out.push(format!("[NotOpen] the supplement names {}, which is not open in the run", named.graph));
    }
    for cut in cuts {
        let Some(theirs) = cut.units.get(class) else { continue };
        let at = cut.dir.display().to_string();
        out.extend(units_lack(cut, class, theirs, judges)?.into_iter().map(|w| format!("{at}: {w}")));
        for u in main(theirs).iter().filter(|u| u.fault.is_none()) {
            let (graphs, by) = made(cut, class, u)?;
            for g in &graphs {
                if u.closing.open.contains_key(&g.id) {
                    if !open.contains_key(&g.id) {
                        out.push(format!("[NotOpen] {at} has the graph {}, which is not open in the run", g.id));
                    }
                    continue;
                }
                let before = closed.insert(g.id.clone(), cut);
                let (Some((b, _)), None) = (open.get(&g.id), before) else {
                    let other = before.map_or_else(|| "the run".into(), |c| c.dir.display().to_string());
                    out.push(format!("[TwoValues] {} has a value in {other} and in {at}", g.id));
                    continue;
                };
                let (ours, our_by) = match in_base.entry(b.chunk) {
                    Entry::Occupied(e) => e.into_mut(),
                    Entry::Vacant(e) => e.insert(made(base, class, b)?),
                };
                if !ours.contains(g) {
                    out.push(format!("[AnotherGraph] {} in {at} is not the graph of the run", g.id));
                }
                if u.closing.taken_over {
                    out.push(format!("[TakenOver] the value of {} in {at} is from the archives of a cluster; a graph is closed by one computed here", g.id));
                }
                let named = judges.supplement.as_ref().and_then(|s| s.graph(&g.id));
                let failed = b.closing.failed.get(&g.id).cloned().unwrap_or_default();
                let why = supplement_lacks(named, g, &failed, our_by, &by);
                out.extend(why.into_iter().map(|w| format!("{} in {at}: {w}", g.id)));
                from_cuts.push(SupplementGraph {
                    class: class.to_owned(),
                    graph: g.id.clone(),
                    dot_sha256: sha256_hex(&g.dot),
                    named: named.cloned(),
                    switches: by.get(SWITCHES).cloned().unwrap_or_else(|| "none".into()),
                    failed,
                    value_in: cut.dir.clone(),
                    runs: pair_of(theirs, &g.id),
                });
            }
        }
    }
    for (id, (u, state)) in open.iter().filter(|(id, _)| !closed.contains_key(**id)) {
        out.push(format!("{}: {id} is {}{}, and no cut closes it", u.unit, state_name(*state), reason_of(&u.closing, id, *state)));
    }
    // the list of one run holds in all of them
    let runs = || std::iter::once(base).chain(cuts);
    let mut listed: BTreeMap<&String, Vec<(PathBuf, String)>> = BTreeMap::new();
    for r in runs() {
        for (id, why) in r.units.get(class).into_iter().flatten().flat_map(|u| &u.closing.again) {
            listed.entry(id).or_default().push((r.dir.clone(), why.clone()));
        }
    }
    let compared: BTreeSet<(&Path, &String)> =
        runs().flat_map(|r| compared_in(r.units.get(class).map_or(&[], Vec::as_slice)).into_iter().map(|id| (r.dir.as_path(), id))).collect();
    let mut second = Vec::with_capacity(listed.len());
    for (id, listed) in listed {
        let value_in = closed.get(id).copied().or_else(|| (!open.contains_key(id)).then_some(base)).map(|r| r.dir.as_path());
        let compared = value_in.is_some_and(|dir| compared.contains(&(dir, id)));
        if let Some(dir) = value_in.filter(|_| !compared) {
            let why = listed.iter().map(|(at, why)| format!("{why} in {}", at.display())).collect::<Vec<_>>().join("; ");
            out.push(format!("[ComputeAgain] {id}: {why}; no further run of it was compared with its value in {}", dir.display()));
        }
        second.push(SecondValue { class: class.to_owned(), graph: id.clone(), listed, value_in: value_in.map(Path::to_path_buf), compared });
    }
    Ok((out, second, from_cuts))
}

/// What [`close_classes`] finds.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Closed {
    /// What each class lacks to pass; an empty list: it passes.
    pub lacks: BTreeMap<String, Vec<String>>,
    pub second_values: Vec<SecondValue>,
    /// The graphs that a cut closes, by class.
    pub from_cuts: Vec<SupplementGraph>,
}

/// What each class of the first run lacks to pass, together with the others, which are cuts of its root.
///
/// # Errors
///
/// A further run that is not over a cut of the first run's seal and chunk table (`NotACutOfTheRun`); a file that cannot
/// be read.
pub fn close_classes(runs: &[ClosingRun], judges: &Judges) -> Result<Closed> {
    let (base, cuts) = runs.split_first().ok_or_else(|| eyre!("no run to close"))?;
    let from = [base.index.seal_sha256.clone(), base.index.chunk_table_sha256.clone()];
    for c in cuts {
        if c.index.cut_from.as_ref() != Some(&from) {
            let why = format!("cut from {:?}, the first run has the seal and the chunk table {from:?}", c.index.cut_from);
            return Err(eyre!("REFUSED [NotACutOfTheRun] {}: {why}", c.dir.display()));
        }
    }
    let classes: BTreeSet<&String> = runs.iter().flat_map(|r| r.units.keys()).collect();
    let mut out = Closed::default();
    for class in classes {
        let (lacks, second, from_cuts) = class_lacks(base, cuts, class, judges).wrap_err_with(|| format!("class {class}"))?;
        out.lacks.insert(class.clone(), lacks);
        out.second_values.extend(second);
        out.from_cuts.extend(from_cuts);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use super::*;
    use crate::packed::standin::{MadeClass, make_inputs, write_sealed_graphs};
    use crate::packed::session::Why;
    use crate::packed::unit::{Compared, FailedRun};

    #[test]
    fn the_reason_of_a_refusal_is_one_short_line() {
        let run = |why: Option<Why>, detail: String| FailedRun { why, detail };
        let runs = vec![run(Some(Why::Crashed), "killed".into()), run(None, format!("Refused: a\nb: {}", "ü".repeat(300))), run(Some(Why::Memory), "too much".into())];
        let closing = ForClosing { failed: BTreeMap::from([("g".to_owned(), runs)]), ..ForClosing::default() };
        assert_eq!(reason_of(&closing, "g", GraphState::Refused), format!(" (a b: {})", "ü".repeat(195)));
        assert_eq!(reason_of(&closing, "g", GraphState::Memory), "");
        assert_eq!(reason_of(&closing, "h", GraphState::Refused), "");
    }

    /// A judged run of one class with two chunks of three graphs, in which `B_B-00001001` timed out and `B_B-00000002` has
    /// a flagged part, and the right answers of a checker.
    fn run(dir: &Path) -> ClosingRun {
        let class = MadeClass { class: "B_B".into(), ghost_number: 0, units: 2 };
        let index = make_inputs(&dir.join("root"), &[class], 3, &BTreeMap::new(), 1).unwrap();
        let keys = |chunk: usize| Keys::of(index.graphs("B_B", chunk).unwrap().iter().map(|g| g.id.as_str()));
        let dots = |chunk: usize| {
            let graphs: Vec<(String, String)> =
                index.graphs("B_B", chunk).unwrap().iter().map(|g| (g.id.clone(), crate::fsutil::sha256_hex(&g.dot))).collect();
            crate::packed::source::graphs_digest(graphs.iter().map(|(id, dot)| (id.as_str(), dot.as_str())))
        };
        let unit = |chunk: usize, open: &[(&str, GraphState)], flagged: &[&str]| ClosingUnit {
            unit: format!("B_B#{chunk}"),
            kind: Kind::Main,
            chunk,
            pack: format!("packs/B_B/c{chunk}.pack.zst"),
            sha256: format!("pack{chunk}"),
            fault: None,
            closing: ForClosing {
                open: open.iter().map(|(g, s)| ((*g).to_owned(), *s)).collect(),
                flagged: flagged.iter().map(|g| ((*g).to_owned(), format!("record of {g}"))).collect(),
                dots_sha256: dots(chunk),
                keys: keys(chunk),
                ..ForClosing::default()
            },
            compared: Ok(BTreeMap::new()),
        };
        let units = vec![unit(0, &[], &["B_B-00000002"]), unit(1, &[("B_B-00001001", GraphState::TimedOut)], &[])];
        let run = ClosingRun { dir: dir.join("run"), index, units: BTreeMap::from([("B_B".to_owned(), units)]) };
        for (k, checked, open) in [(0, 3, vec![]), (1, 2, vec!["B_B-00001001".to_owned()])] {
            write(&run, k, &right(&run, k, checked, open));
        }
        run
    }

    fn right(run: &ClosingRun, chunk: usize, checked: usize, open: Vec<String>) -> Answer {
        let (c, u) = run.index.unit("B_B", chunk).unwrap();
        let flagged = &run.units["B_B"][chunk].closing.flagged;
        Answer {
            schema: ANSWER_SCHEMA.into(),
            program_sha256: "program".into(),
            accepted_sha256: Some("table".into()),
            class: "B_B".into(),
            chunk,
            model_sha256: c.model_sha256.clone(),
            chunk_sha256: u.tar.sha256.clone(),
            pack_sha256: format!("pack{chunk}"),
            clean: true,
            clean_beside_held: true,
            held: Vec::new(),
            checked,
            open,
            proofs: flagged.iter().map(|(g, r)| Proof { graph: g.clone(), record_sha256: r.clone(), proven: true }).collect(),
        }
    }

    fn write(run: &ClosingRun, chunk: usize, a: &Answer) {
        let path = answer_path(&run.dir, "graph", "B_B", chunk);
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(path, serde_json::to_string(a).unwrap()).unwrap();
    }

    fn lacks(run: &ClosingRun) -> Vec<String> {
        lacks_with(run, "program,table")
    }

    fn lacks_with(run: &ClosingRun, checker: &str) -> Vec<String> {
        let checkers = BTreeMap::from([("graph".to_owned(), checker.parse().unwrap())]);
        closed(run, &Judges { checkers, second_decider: Some("decider".into()), ..Judges::default() })
    }

    fn closed(run: &ClosingRun, judges: &Judges) -> Vec<String> {
        close_classes(std::slice::from_ref(run), judges).unwrap().lacks.remove("B_B").unwrap()
    }

    #[test]
    fn an_answer_counts_only_as_a_whole() {
        let dir = tempfile::tempdir().unwrap();
        let run = run(dir.path());
        let open = "B_B#1: B_B-00001001 is timed_out, and no cut closes it";
        assert_eq!(lacks(&run), [open]);
        let good = right(&run, 0, 3, vec![]);
        type Change = fn(&mut Answer);
        let changes: [(Change, &str); 18] = [
            (|a| a.schema = "gammaloop-renorm.independent-check/3".into(), "another schema"),
            (|a| a.program_sha256 = "x".into(), "another program"),
            (|a| a.accepted_sha256 = Some("x".into()), "another table of accepted runs: x, not table"),
            (|a| a.accepted_sha256 = None, "another table of accepted runs: null (no table), not table"),
            (|a| a.class = "H_H".into(), "another class"),
            (|a| a.chunk = 1, "another chunk number"),
            (|a| a.model_sha256 = "x".into(), "another model"),
            (|a| a.chunk_sha256 = "x".into(), "another chunk"),
            (|a| a.pack_sha256 = "x".into(), "another pack"),
            (|a| (a.clean, a.clean_beside_held) = (false, false), "a negative answer"),
            (|a| a.clean_beside_held = false, "a negative answer"),
            (|a| a.clean = false, "clean is false beside 0 held graphs"),
            (|a| a.checked = 0, "0 graphs checked, 0 open and 0 held of 3"),
            (|a| a.checked = 4, "4 graphs checked"),
            (|a| a.open = vec!["B_B-00000001".into()], "names 1 open graphs, the pack has 0"),
            (|a| a.proofs.clear(), "0 proofs for B_B-00000002"),
            (|a| a.proofs[0].proven = false, "not proved to be empty"),
            (|a| a.proofs[0].record_sha256 = "x".into(), "about another record"),
        ];
        for (change, why) in changes {
            let mut a = good.clone();
            change(&mut a);
            write(&run, 0, &a);
            let l = lacks(&run);
            assert!(l.len() == 2 && l[0].starts_with("B_B#0: checker graph: ") && l[0].contains(why), "{why}: {l:?}");
        }
        // two proofs, a field too many, a cut file, no file
        let mut a = good.clone();
        a.proofs.push(Proof { proven: false, ..a.proofs[0].clone() });
        write(&run, 0, &a);
        assert!(lacks(&run)[0].contains("2 proofs"));
        let path = answer_path(&run.dir, "graph", "B_B", 0);
        let text = serde_json::to_string(&good).unwrap();
        // the table's field is written also where there is none
        let no_field = text.replacen("\"accepted_sha256\":\"table\",", "", 1);
        assert!(no_field.len() < text.len());
        for bad in [text.replacen('{', "{\"code\":0,", 1), no_field, text[..text.len() - 1].to_owned(), String::new()] {
            std::fs::write(&path, bad).unwrap();
            assert!(lacks(&run)[0].contains("not of the form"), "{:?}", lacks(&run));
        }
        std::fs::remove_file(&path).unwrap();
        assert_eq!(lacks(&run)[0], "B_B#0: checker graph: no answer");
        write(&run, 0, &good);
        assert_eq!(lacks(&run), [open]);
        // an open graph the answer does not name: an answer about nothing, called clean
        write(&run, 1, &right(&run, 1, 2, vec![]));
        assert!(lacks(&run)[0].contains("names 0 open graphs, the pack has 1"));
        // a checker without a table is asked for as one, and then only `null` counts; the table is never left out in silence
        assert!(lacks_with(&run, "program,none")[0].contains("another table of accepted runs: table, not null"));
        let none = [right(&run, 0, 3, vec![]), right(&run, 1, 2, vec!["B_B-00001001".to_owned()])];
        for (k, a) in none.into_iter().enumerate() {
            write(&run, k, &Answer { accepted_sha256: None, ..a });
        }
        assert_eq!(lacks_with(&run, "program,none"), [open]);
        assert!("program".parse::<Checker>().is_err());
        // without a checker nothing is asked
        assert_eq!(closed(&run, &Judges::default()), [open]);
    }

    #[test]
    fn the_graphs_are_those_of_the_seal_and_the_sample_that_of_their_ids() {
        let dir = tempfile::tempdir().unwrap();
        let good = run(dir.path());
        let (path, sha256) = write_sealed_graphs(&dir.path().join("sealed"), &good.index, 3).unwrap();
        let judges = Judges { sealed_graphs: Some(SealedGraphs::read(&path, &sha256).unwrap()), ..Judges::default() };
        let open = "B_B#1: B_B-00001001 is timed_out, and no cut closes it";
        assert_eq!(closed(&good, &judges), [open]);
        type Change = fn(&mut ClosingRun);
        let main: fn(&mut ClosingRun) -> &mut ClosingUnit = |r| &mut r.units.get_mut("B_B").unwrap()[0];
        let changes: [(Change, &str); 6] = [
            // the chunk is the right one, and one id, place or DOT file of its graphs is not
            (|r| r.units.get_mut("B_B").unwrap()[0].closing.dots_sha256 = "x".into(), "B_B#0: [SealedGraphs] graphs by id, place and DOT file: "),
            (|r| r.index.units.get_mut("B_B").unwrap()[1].tar.sha256 = "x".into(), "B_B#1: [SealedGraphs] chunk file: "),
            (|r| r.index.units.get_mut("B_B").unwrap()[1].graphs = 4, "B_B#1: [SealedGraphs] number of graphs: 3 in the roster, 4 in the run"),
            (|r| r.index.classes.get_mut("B_B").unwrap().ghost_number = 1, "[SealedGraphs] ghost number: 0 in the check of the sealed graphs, 1 in the index"),
            (|r| r.index.classes.get_mut("B_B").unwrap().model_sha256 = "x".into(), "[SealedGraphs] model: "),
            // one place of the control sample shifted
            (|r| {
                let control = r.index.units["B_B"].iter().position(|u| !u.control.is_empty()).unwrap();
                let places = &mut r.index.units.get_mut("B_B").unwrap()[control].control;
                places[0] = (places[0] + 1) % 3;
            }, "[ControlSample] the index names the places ["),
        ];
        for (change, why) in changes {
            let mut bad = good.clone();
            change(&mut bad);
            let l = closed(&bad, &judges);
            assert!(l.len() == 2 && l.iter().any(|w| w.starts_with(why) || w.contains(why)) && l.contains(&open.to_owned()), "{why}: {l:?}");
        }
        // two graphs of a pack have changed their places: the same ids and files, and another digest
        let mut ids: Vec<(String, String)> =
            good.index.graphs("B_B", 0).unwrap().iter().map(|g| (g.id.clone(), crate::fsutil::sha256_hex(&g.dot))).collect();
        ids.swap(0, 1);
        let mut bad = good.clone();
        main(&mut bad).closing.dots_sha256 = crate::packed::source::graphs_digest(ids.iter().map(|(id, dot)| (id.as_str(), dot.as_str())));
        assert!(closed(&bad, &judges)[0].contains("[SealedGraphs] graphs by id, place"), "{:?}", closed(&bad, &judges));
    }

    #[test]
    fn a_held_graph_passes_with_the_second_deciders_zero_and_one_held_at_an_element_with_nothing() {
        let dir = tempfile::tempdir().unwrap();
        let mut run = run(dir.path());
        let open = "B_B#1: B_B-00001001 is timed_out, and no cut closes it";
        let group = Group { location: "record".into(), r: 0, k: 0, mass_state: "identified".into(), factor: "l".into(), terms_sha256: "t".into() };
        let held = Held { record_sha256: "r".into(), own: true, zero: true, groups: BTreeSet::from([group]) };
        let put = |run: &mut ClosingRun, held: Held| {
            run.units.get_mut("B_B").unwrap()[0].closing.held = BTreeMap::from([("B_B-00000001".to_owned(), held)]);
        };
        put(&mut run, held.clone());
        let named = HeldGraph { graph: "B_B-00000001".into(), record_sha256: "r".into(), groups: held.groups.iter().cloned().collect() };
        let good = Answer { clean: false, checked: 2, held: vec![named.clone()], ..right(&run, 0, 3, vec![]) };
        // the checker holds what the pack holds, with every group, or its answer is none
        let not_ours = "its held graphs are not those of the pack";
        for (a, why) in [
            (right(&run, 0, 3, vec![]), not_ours),
            (Answer { held: vec![HeldGraph { graph: "B_B-00000000".into(), ..named.clone() }], ..good.clone() }, not_ours),
            (Answer { held: vec![HeldGraph { record_sha256: "x".into(), ..named.clone() }], ..good.clone() }, not_ours),
            (Answer { held: vec![HeldGraph { groups: vec![], ..named.clone() }], ..good.clone() }, not_ours),
            (Answer { held: vec![named.clone(), named], checked: 1, ..good.clone() }, not_ours),
            (Answer { checked: 3, ..good.clone() }, "3 graphs checked, 0 open and 1 held of 3"),
            (Answer { clean: true, ..good.clone() }, "clean is true beside 1 held graphs"),
        ] {
            write(&run, 0, &a);
            assert!(lacks(&run)[0].contains(why), "{why}: {:?}", lacks(&run));
        }
        write(&run, 0, &good);
        let path = verdicts_path(&run.dir, "B_B");
        let of = |outcome: &str, decider: &str| {
            let head = json!({"decider": "second_decider", "decider_sha256": decider, "header": true, "inputs": [], "schema": "zside/1", "tool": "zside", "tool_version": "0"});
            let line = json!({"schema": "zside/1", "graph": "B_B-00000001", "location": "record", "r": 0, "k": 0, "mass_state": "identified",
                "factor": "l", "terms_sha256": "t", "decider": "second_decider", "decider_sha256": decider, "outcome": outcome, "detail": ""});
            std::fs::create_dir_all(path.parent().unwrap()).unwrap();
            std::fs::write(&path, format!("{head}\n{line}\n")).unwrap();
        };
        assert_eq!(lacks(&run), ["B_B#0: B_B-00000001: [Held] no verdicts of the second decider", open]);
        of("nonzero", "decider");
        assert!(lacks(&run)[0].starts_with("B_B#0: B_B-00000001: [Held] not every one of its 1 groups is zero"), "{:?}", lacks(&run));
        of("zero", "another");
        assert!(lacks(&run)[0].contains("another second decider"), "{:?}", lacks(&run));
        of("zero", "decider");
        assert_eq!(lacks(&run), [open]);
        // a gate that was told none asks for one
        let l = closed(&run, &Judges::default());
        assert!(l.len() == 2 && l[0].ends_with("[Held] the gate was told no second decider"), "{l:?}");
        // an element with a group that is not zero for the reader: no zero of the second decider lets it pass
        put(&mut run, Held { zero: false, ..held.clone() });
        assert!(lacks(&run).len() == 2 && lacks(&run)[0].contains("[ElementNotZero]"), "{:?}", lacks(&run));
        // only an element: neither, and the verdict is named
        write(&run, 0, &right(&run, 0, 3, vec![]));
        for (outcome, said) in [("zero", "second decider: zero;"), ("nonzero", "second decider: not every one")] {
            of(outcome, "decider");
            for (zero, why) in [(true, "[ElementZero]"), (false, "[ElementNotZero]")] {
                put(&mut run, Held { own: false, zero, ..held.clone() });
                assert!(lacks(&run).len() == 2 && lacks(&run)[0].contains(why) && lacks(&run)[0].contains(said) == zero, "{:?}", lacks(&run));
            }
        }
    }

    #[test]
    fn a_graph_held_at_an_element_passes_with_the_zero_of_two_programs() {
        use crate::packed::element::tests::{both_zero, group, write as write_words};

        let dir = tempfile::tempdir().unwrap();
        let mut run = run(dir.path());
        let open = "B_B#1: B_B-00001001 is timed_out, and no cut closes it";
        let id = "B_B-00000001";
        let dot = run.index.graphs("B_B", 0).unwrap().iter().find(|g| g.id == id).map(|g| sha256_hex(&g.dot)).unwrap();
        let groups = [group("element:2", "a"), group("element:4", "b")];
        let held = Held { record_sha256: "record".into(), own: false, zero: false, groups: groups.iter().cloned().collect() };
        let checkers = BTreeMap::from([("graph".to_owned(), "program,table".parse().unwrap())]);
        let told = Judges { checkers, conservation: Some("source".into()), ..Judges::default() };
        let not_told = Judges { conservation: None, ..told.clone() };
        let good = both_zero(id, "record", &dot, &groups);
        for (zero, name) in [(false, "[ElementNotZero]"), (true, "[ElementZero]")] {
            run.units.get_mut("B_B").unwrap()[0].closing.held = BTreeMap::from([(id.to_owned(), Held { zero, ..held.clone() })]);
            write_words(&run.dir, "B_B", &good);
            assert_eq!(closed(&run, &told), [open]);
            // a line for each group, of the record in the pack and with the word that lets it pass
            let table = held_groups(&run, "B_B", &told).unwrap();
            let lines: Vec<Vec<&str>> = table.lines().map(|l| l.split('\t').collect()).collect();
            assert!(lines.len() == 2 && lines.iter().all(|l| l.len() == HELD_GROUPS.split('\t').count()), "{table}");
            for (l, (at, terms)) in lines.iter().zip([("element:2", "a"), ("element:4", "b")]) {
                assert_eq!(l[..9], ["B_B", id, at, "identified", "0", "0", "l", terms, "record"], "{table}");
                assert_eq!(l[9..12], [if zero { "element_zero" } else { "element_not_zero" }, "-", "zero by the element's conservation"], "{table}");
            }
            assert!(held_groups(&run, "B_B", &not_told).unwrap().lines().all(|l| l.contains("\t-\t-\t")));
            // the lists alone are no permission
            let l = closed(&run, &not_told);
            assert!(l.len() == 2 && l[0].starts_with(&format!("B_B#0: {id}: {name}")) && l[0].contains("was told no proof"), "{l:?}");
            // the DOT file is that of the run's own chunk
            write_words(&run.dir, "B_B", &both_zero(id, "record", "another", &groups));
            let l = closed(&run, &told);
            assert!(l.len() == 2 && l[0].starts_with(&format!("B_B#0: {id}: {name} of its 2 groups")) && l[0].contains("another DOT file"), "{l:?}");
            // a group that is not zero has a name of its own
            let mut bad = good.clone();
            bad[0][2]["outcome"] = json!("not_zero");
            write_words(&run.dir, "B_B", &bad);
            let l = closed(&run, &told);
            assert!(l.len() == 2 && l[0].starts_with(&format!("B_B#0: {id}: [GroupNotZero] of its 2 groups 1 not_zero")), "{l:?}");
            // the same graph with a group in its own value waits, whatever the lists say
            let own = Held { own: true, zero: false, groups: groups.iter().cloned().chain([group("record", "c")]).collect(), ..held.clone() };
            let all: Vec<Group> = own.groups.iter().cloned().collect();
            write_words(&run.dir, "B_B", &both_zero(id, "record", &dot, &all));
            run.units.get_mut("B_B").unwrap()[0].closing.held = BTreeMap::from([(id.to_owned(), own)]);
            // the checker's answer has no such held graph, which is another reason
            assert!(closed(&run, &told).iter().any(|w| w.contains("1 in the graph's own value")), "{:?}", closed(&run, &told));
        }
    }

    #[test]
    fn a_class_needs_every_chunk_and_every_comparison() {
        let dir = tempfile::tempdir().unwrap();
        let good = run(dir.path());
        let mut bad = good.clone();
        bad.units.get_mut("B_B").unwrap().remove(0);
        assert!(lacks(&bad)[0].contains("1 units for the 2 chunks"), "{:?}", lacks(&bad));
        let mut bad = good.clone();
        bad.units.get_mut("B_B").unwrap()[0].fault = Some("no pack".into());
        assert_eq!(lacks(&bad)[0], "B_B#0: no pack");
        // a run that is no cut of the first one
        let e = close_classes(&[good.clone(), good], &Judges::default()).unwrap_err().to_string();
        assert!(e.contains("NotACutOfTheRun"), "{e}");
    }

    #[test]
    fn a_control_comparison_stands_between_two_runs_of_the_graph() {
        let dir = tempfile::tempdir().unwrap();
        let mut good = run(dir.path());
        let id = "B_B-00000000".to_owned();
        let of = |journal: &str, compared_with: Option<(usize, String)>| {
            let run = ControlRun { journal_sha256: journal.into(), host: "node".into(), utc: "now".into(), compared_with, used: String::new() };
            BTreeMap::from([(id.clone(), run)])
        };
        let gate = |with: (usize, &str), control: &str, compared: Compared| {
            let again = Again { with: (with.0, with.1.into()), control_pack_sha256: control.into(), compared };
            Ok(BTreeMap::from([(id.clone(), again)]))
        };
        let units = good.units.get_mut("B_B").unwrap();
        units[0].closing.control = of("first", None);
        let control = ClosingUnit {
            unit: "B_B#control0".into(),
            kind: Kind::Control,
            sha256: "control".into(),
            closing: ForClosing { control: of("second", Some((0, "pack0".into()))), ..ForClosing::default() },
            compared: gate((0, "pack0"), "control", Compared::Equal),
            ..units[0].clone()
        };
        units.push(control);
        let open = "B_B#1: B_B-00001001 is timed_out, and no cut closes it".to_owned();
        assert_eq!(lacks(&good), [open.clone()]);
        // a value made here may be compared on its own node, and that is told
        let (pairs, same_host) = control_pairs(&good);
        assert_eq!((pairs.lines().count(), same_host), (2, BTreeMap::from([("B_B".to_owned(), 1)])));
        let line = "B_B\tB_B-00000000\tB_B#0\tpack0\tfirst\tnode\tnow\tB_B#control0\tcontrol\tsecond\tnode\tnow\tequal\tyes\tyes";
        assert_eq!(pairs.lines().nth(1), Some(line));
        assert_eq!(pairs.lines().next().unwrap().split('\t').count(), line.split('\t').count());

        type Change = Box<dyn Fn(&mut Vec<ClosingUnit>)>;
        let own = |c: BTreeMap<String, ControlRun>| -> Change { Box::new(move |u| u[2].closing.control = c.clone()) };
        let judged = |c: Result<BTreeMap<String, Again>, String>| -> Change { Box::new(move |u| u[2].compared = c.clone()) };
        // the nodes of the value and of the control run
        let on = |taken_over: bool, there: &'static str, here: &'static str| -> Change {
            let id = id.clone();
            Box::new(move |u| {
                u[0].closing.taken_over = taken_over;
                for (at, host) in [(0, there), (2, here)] {
                    u[at].closing.control.get_mut(&id).unwrap().host = host.into();
                }
            })
        };
        let changes: [(Change, &str); 23] = [
            // the worker's word alone: the gate has its own, on these two packs, or none
            (judged(gate((0, "pack0"), "control", Compared::Different { detail: "planted".into() })), "[NotEqual] for the gate its two records are different (planted)"),
            (judged(gate((0, "pack0"), "control", Compared::OtherAccount { detail: "degree".into() })), "[NotEqual] for the gate its two records are no other value, another account (degree)"),
            (judged(gate((0, "another"), "control", Compared::Equal)), "the gate compared the packs another of chunk 0 and control"),
            (judged(gate((0, "pack0"), "another", Compared::Equal)), "the gate compared the packs pack0 of chunk 0 and another"),
            (judged(Ok(BTreeMap::new())), "the gate has not compared it"),
            (judged(Err("no tool".into())), "the gate could not compare it: no tool"),
            (on(true, "node", "node"), "[SameHost]"),
            (on(true, "Node.lab.example", "node"), "[SameHost]"),
            (on(true, "node.lab", "NODE.other"), "[SameHost]"),
            (on(true, "?", "node"), "[UnknownHost] the run of its value names no node but \"?\""),
            (on(true, "", "node"), "[UnknownHost] the run of its value"),
            (on(true, "host", "node"), "[UnknownHost] the run of its value"),
            (on(true, "far", "?"), "[UnknownHost] the control run"),
            (on(true, "far", ""), "[UnknownHost] the control run"),
            (on(true, "far", "host.lab"), "[UnknownHost] the control run"),
            // also where both ran here
            (on(false, "node", "?"), "[UnknownHost] the control run"),
            (own(of("first", Some((0, "pack0".into())))), "one run on both sides"),
            (own(of("second", Some((0, "another".into())))), "it was compared with the pack another, that of B_B#0 is pack0"),
            (own(of("second", Some((1, "pack1".into())))), "B_B#1 has no such control graph"),
            (own(of("second", Some((7, "pack7".into())))), "the run has no unit of chunk 7"),
            (own(of("second", None)), "it names no pack"),
            (own(BTreeMap::new()), "B_B#0: the control graph B_B-00000000 was not compared"),
            // a run without a control unit
            (Box::new(|u| drop(u.pop())), "B_B#0: the control graph B_B-00000000 was not compared"),
        ];
        for (change, why) in changes {
            let mut bad = good.clone();
            change(bad.units.get_mut("B_B").unwrap());
            let l = lacks(&bad);
            assert!(l.len() == 2 && l[0].contains(why) && l[1] == open, "{why}: {l:?}");
        }
        // made on another node; one whose name only looks like the other's without its point is another one
        for (there, here) in [("far", "node"), ("node.lab", "nodelab"), ("nodelab", "node.lab")] {
            let mut other = good.clone();
            on(true, there, here)(other.units.get_mut("B_B").unwrap());
            assert_eq!((lacks(&other), control_pairs(&other).1), (vec![open.clone()], BTreeMap::new()), "{there} {here}");
        }
        // what a comparison left undecided or found as another account is named, by a main unit too
        for at in [0, 2] {
            let mut bad = good.clone();
            bad.units.get_mut("B_B").unwrap()[at].closing.not_equal.insert("g".into(), "no other value, another account (1 account: d)".into());
            assert!(lacks(&bad)[0].contains("[NotEqual] g: two runs of it are no other value, another account (1 account: d)"), "{:?}", lacks(&bad));
        }
        // a graph that needs a second value has one only by a comparison that stands
        let mut listed = good.clone();
        listed.units.get_mut("B_B").unwrap()[0].closing.again = BTreeMap::from([(id.clone(), "planted".to_owned())]);
        let second = |run: &ClosingRun| close_classes(std::slice::from_ref(run), &Judges::default()).unwrap().second_values;
        assert_eq!((lacks(&listed), second(&listed)[0].compared), (vec![open.clone()], true));
        listed.units.get_mut("B_B").unwrap()[2].compared = Err("no tool".into());
        assert!(lacks(&listed).iter().any(|w| w.starts_with(&format!("[ComputeAgain] {id}: planted in "))), "{:?}", lacks(&listed));
        assert!(!second(&listed)[0].compared && second(&listed)[0].value_in == Some(listed.dir.clone()));
        // a control graph that is open in its chunk has nothing to be compared with
        let mut none = good.clone();
        let units = none.units.get_mut("B_B").unwrap();
        units.pop();
        units[0].closing.control.clear();
        assert_eq!(lacks(&none), [open]);
    }
}
