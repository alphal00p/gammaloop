//! The class verdict of a campaign that is one run of the engine's own runner: campaign B, the graphs with a
//! counterterm vertex.
//!
//! The run's plan, its gate and the class records of its runner take the place of the seal, the packs and the
//! reconciliation of campaign A ([`crate::class_verdict`]). [`judge`] reads by digest what other programs found about the
//! classes. It says that all of it is about this run and about the same raw records, and that nothing stands against a
//! class; it computes no physics and does not repeat a check of the gate, which binds every class record by its digest.
//!
//! | what | made by | read for |
//! |---|---|---|
//! | gate verdict, frozen identity, plan | the run | the scope; per class the record and the number of graphs, or the proof that it has none |
//! | [`RECEIPT_FORMAT`] | the script of the gate, after its verdict | the gate came to its end and this is its verdict; a trial's gate counts only for a trial |
//! | [`CONTRACTION_SCHEMA`] | the contraction's check, the program that contracted or a later one | the contracted lines equal the raw records, in two primes that the engine does not use |
//! | [`SUM_SCHEMA`] | the second summation | the class record is the sum of the same lines |
//! | [`GRAPH_CHECK`] | the check of every graph | the graph files are those that were checked: the run was frozen to the table of this check, and their digest is made again here |
//! | [`DROPPED_TERMS`], [`CLOSED_PATHS`] | the readers of the raw records | nothing found, in the same raw records |
//!
//! The last three may still be missing. The verdict then names them in `not_checked` and is a trial:
//! [`Document::admit`] gives it only to a caller that asks for one, and no value made with it counts. So is the verdict
//! on a run of a selection of the plan's classes (`not_run`).
//!
//! The documents of a trial have the form of those of the production run, and none of them says of itself which it is
//! about. So the caller names verdict and receipt of the gate ([`Gate`]), and every document has to state that verdict.
//! Contracted lines that do not state the digests of their raw records, so that the check of the contraction had to
//! make them itself, are refused.
//!
//! No class record may name a group of a graph that the contraction took out (`header.erased_groups`): in campaign A a
//! second program holds these groups to a table of the gate, and for a run there is neither.
//!
//! The rulings name the program that contracted and the program that checked the contraction, each by commit and
//! digest. The files name programs by digest; that the digests are of these commits, and that the later commit contains
//! the other one, is for those who write the rulings.
//!
//! Beside the verdict stands [`FILES`], as beside that of campaign A: every file that was read with its digest and the
//! lines it was read for, by campaign A's numbers: `1` the graphs, `2` the run, `6` the closed paths, `7` the dropped
//! terms, `8` the class records and the two checks of them, and `plan` and `list`. The graph files of a class are one
//! row, the folder with the digest that the graph check states. A file read for another program is so found by its
//! digest: the closed paths and their table are all files of line `6`. Which file of closed paths counts for a class is
//! found as in campaign A: `list` of the verdict names [`WRITTEN_LIST`], `classes[X].closure` in it a pointer, and the
//! pointer the class and the file. That list is the one that was judged with the pointers in it; the file is one for
//! all classes here, so this program writes the pointers and closure-join does not.
//!
//! The dropped terms rest on four programs, [`DROPPED_PROGRAMS`], and on a list of the graphs that must have a second
//! run, made by a rule before the first of these runs. The rulings pin all of them; that each graph of that list has
//! its run is for the program that reads the dropped terms.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

use rayon::prelude::*;
use serde::de::{DeserializeOwned, IgnoredAny};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::campaign::records_sha256;
use crate::class_verdict::{FileRef, json_of};
use crate::direct_verdict::{DirectOutcome, DirectVerdict};
use crate::exact::{PrimeField, PrimeSequence, RECONSTRUCTION_PRIMES};
use crate::group_graphs::sha256_hex;
use crate::group_plan::plan3::{ClassStatus, Plan3, Plan3Class};
use crate::group_plan::vertex_cut::VertexCut;

pub const LIST_SCHEMA: &str = "gamma5.run-class-verdict.list/1";
pub const RULINGS_SCHEMA: &str = "gamma5.run-class-verdict.rulings/1";
pub const VERDICT_SCHEMA: &str = "gamma5.run-class-verdict/1";
pub const CONTRACTION_SCHEMA: &str = "gamma5.run-contraction-check/1";
pub const SUM_SCHEMA: &str = "gamma5.run-class-sum-check/1";

/// The checks that may still be missing, by their names in the list and in the rulings, and the form of each.
pub const GRAPH_CHECK: &str = "graph-check";
pub const DROPPED_TERMS: &str = "dropped-terms";
pub const CLOSED_PATHS: &str = "closed-paths";
pub const CHECKS: [(&str, &str); 3] =
    [(CLOSED_PATHS, "gamma5.run-closed-paths/1"), (DROPPED_TERMS, "gamma5.run-dropped-terms/1"), (GRAPH_CHECK, "gamma5.graph-check/1")];
/// The conditions of the graph check. Every one must hold, and must have found its planted cases. V11 compares each
/// graph with the generator's own table; a check without it does not count.
pub const GRAPH_CONDITIONS: [&str; 17] = ["D0", "D1", "D2", "D3", "D4", "D5", "V1", "V2", "V3", "V4", "V5", "V6", "V7", "V8", "V9", "V10", "V11"];
/// The programs whose answers the dropped terms rest on, by their names there and in the rulings. The last one also reads the
/// answers of the others, and so is the program of [`DROPPED_TERMS`].
pub const DROPPED_PROGRAMS: [&str; 4] = ["wz2", "wzb", "wzform", "zgrounds"];
/// The numbers of generations for which the contraction must be checked, each with its table of couplings.
pub const GENERATIONS: [u64; 4] = [1, 2, 3, 4];
/// The form of the receipt of a gate that came to its end.
pub const RECEIPT_FORMAT: &str = "gamma5.run-b-gate-receipt/1";
/// The programs of the contraction, of its check and of the second summation, by their names in the rulings.
const CONTRACTION: &str = "contraction";
const CONTRACTION_CHECK: &str = "check";
const SUM: &str = "sumcheck";
/// The table of the files that were read, and its head line, that of campaign A's class verdict.
pub const FILES: &str = "files.tsv";
pub const FILES_COLUMNS: &str = "sha256\tlines\tpath";
/// The list that was judged, with the pointers to the closed paths by class, and the form of a pointer.
pub const WRITTEN_LIST: &str = "list.json";
pub const CLOSURE_POINTER_SCHEMA: &str = "gamma5.run-closure-pointer/1";
/// The table of the closed paths, beside the file that names it.
const CLOSED_PATHS_TABLE: &str = "lorentz_status.tsv";

/// The refusal of a verdict that is a trial, where none was asked for.
pub const RUN_CLASS_VERDICT_TRIAL: &str = "RunClassVerdictTrial";
/// The refusal of a verdict that cannot be read, or whose parts do not agree.
pub const RUN_CLASS_VERDICT_MALFORMED: &str = "RunClassVerdictMalformed";

/// The run that a check is about: the digests of its gate verdict and of what its frozen identity states.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RunId {
    pub gate_verdict_sha256: String,
    pub plan_sha256: String,
    pub model_sha256: String,
    pub engine_sha256: String,
    pub contraction_sha256: String,
}

/// The gate of the run that is to be judged, by the digests of its verdict and of its receipt: from the caller, not from a
/// file of the list.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Gate {
    pub verdict_sha256: String,
    pub receipt_sha256: String,
}

/// Where the files are.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct List {
    pub schema: String,
    pub rulings: FileRef,
    /// The folder of the run: `frozen.json` and the graph files `dots/<class>/<graph>.dot`.
    pub run: PathBuf,
    pub gate: FileRef,
    /// The receipt of the gate.
    pub receipt: FileRef,
    pub plan: FileRef,
    /// Each of [`CHECKS`]; `null`: not there yet.
    pub checks: BTreeMap<String, Option<FileRef>>,
    /// The classes of the plan that a run of a selection left out. A trial, if there is one.
    pub not_run: BTreeSet<String>,
    /// Every other class with graphs.
    pub classes: BTreeMap<String, ClassFiles>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClassFiles {
    pub class_record: FileRef,
    pub contraction_check: FileRef,
    pub sum_check: FileRef,
    /// The pointer to the closed paths. Only in [`WRITTEN_LIST`], `null` there if they are missing.
    #[serde(default)]
    pub closure: Option<FileRef>,
}

/// A program whose results count.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Program {
    pub commit: String,
    pub sha256: String,
    pub reviews: Vec<FileRef>,
}

/// The graphs that must have a second run: the digest of the rule, and the list that was made by it.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RequiredRuns {
    pub rule_sha256: String,
    pub required: FileRef,
}

/// What counts. It is written by hand, never by a program.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Rulings {
    pub schema: String,
    pub utc: String,
    pub order: usize,
    pub stage_scope: String,
    pub run: RunId,
    /// By each of [`GENERATIONS`] the digest of the table of couplings with which the contraction must be checked.
    pub value_tables: BTreeMap<u64, String>,
    pub programs: BTreeMap<String, Program>,
    /// Missing: no dropped terms count.
    #[serde(default)]
    pub second_runs: Option<RequiredRuns>,
}

/// What stands in a class record for the class verdict: the rest of it is the gate's.
#[derive(Deserialize)]
struct Record {
    header: RecordHeader,
    graphs: Vec<RecordGraph>,
    keys: Vec<IgnoredAny>,
    keys_zero_in_sum: Vec<IgnoredAny>,
}

#[derive(Deserialize)]
struct RecordHeader {
    #[serde(default)]
    erased_groups: Vec<ErasedGroup>,
}

/// A group of a graph that the contraction took out.
#[derive(Deserialize)]
struct ErasedGroup {
    group: String,
}

#[derive(Deserialize)]
struct RecordGraph {
    id: String,
    loops: usize,
}

/// A file of contracted lines. Two checks read the same one if digest and graphs are the same, whatever its name.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Lines {
    #[serde(rename = "name")]
    _name: String,
    sha256: String,
    graphs: usize,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ValueTable {
    n_g: u64,
    sha256: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ContractionCheck {
    #[serde(rename = "schema")]
    _schema: String,
    class: String,
    /// The program that made this check. The one that wrote the contracted lines is that of the run.
    program_sha256: String,
    run: RunId,
    records_sha256: String,
    class_record_sha256: String,
    lines: Vec<Lines>,
    graphs: usize,
    keys: usize,
    mismatches: usize,
    not_contracted: Vec<String>,
    /// The lines do not state the digests of their raw records: the program made them from the records it read.
    raw_digests_computed: bool,
    primes: Vec<u64>,
    value_tables: Vec<ValueTable>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SumCheck {
    #[serde(rename = "schema")]
    _schema: String,
    class: String,
    program_sha256: String,
    run: RunId,
    records_sha256: String,
    class_record_sha256: String,
    lines: Vec<Lines>,
    graphs: usize,
    keys: usize,
    keys_zero: usize,
    #[serde(rename = "terms")]
    _terms: usize,
    equal_after_identities: usize,
    /// As the program counted them in the class record: how many, how many under a gate, and by which side files.
    erased_groups: Value,
    mismatches: usize,
}

/// The dropped terms, or the closed index paths, of the whole run.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RecordsCheck {
    #[serde(rename = "schema")]
    _schema: String,
    program_sha256: String,
    run: RunId,
    findings_total: usize,
    /// The program's own table, which says what its numbers count: of the closed paths [`CLOSED_PATHS_TABLE`], whose
    /// digest is compared; that of the dropped terms is not read.
    table_sha256: Option<String>,
    /// Of the dropped terms only, and there always: the digests of [`DROPPED_PROGRAMS`], and by which rule and which list
    /// graphs had to have a second run.
    programs: Option<BTreeMap<String, String>>,
    second_runs: Option<SecondRuns>,
    classes: BTreeMap<String, CheckedRecords>,
}

#[derive(Debug, PartialEq, Eq, Deserialize)]
#[serde(deny_unknown_fields)]
struct SecondRuns {
    rule_sha256: String,
    required_sha256: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct CheckedRecords {
    graphs: usize,
    records_sha256: String,
    findings: usize,
    /// Of the dropped terms only: how many texts or graphs it could not decide, and the digest of the class's table of
    /// the dropped texts, `null` while there is none.
    open: Option<usize>,
    dropped_sha256: Option<String>,
}

/// The check of every graph file, as far as it is read here. It is made before the run starts, so it cannot name the run.
#[derive(Deserialize)]
struct GraphCheck {
    verdict: String,
    findings_total: usize,
    program_sha256: String,
    model_sha256: String,
    plan_sha256: String,
    /// Its table of all graph files, to which the run was frozen before it started.
    graphs_file_sha256: String,
    order: usize,
    min_vertex_loop_order: u32,
    conditions: BTreeMap<String, String>,
    /// By condition: how many cases were planted, and how many of them it found.
    planted: BTreeMap<String, [usize; 2]>,
    /// Every class of the plan, also one without a graph.
    classes: BTreeMap<String, CheckedGraphs>,
}

#[derive(Deserialize)]
struct CheckedGraphs {
    ghost_number: i32,
    graphs: usize,
    by_loops: BTreeMap<usize, usize>,
    graphs_sha256: String,
}

/// The verdict. That it exists says that every class passed.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Document {
    pub schema: String,
    pub program_sha256: String,
    /// The list that was judged.
    pub list_sha256: String,
    /// [`WRITTEN_LIST`]: the same list with the pointers to the closed paths.
    pub list: FileRef,
    pub rulings_sha256: String,
    pub order: usize,
    pub stage_scope: String,
    pub run: RunId,
    /// The digests of the checks of the whole run that were read, by name.
    pub checks: BTreeMap<String, String>,
    /// The others of [`CHECKS`]. Not empty: a trial.
    pub not_checked: BTreeSet<String>,
    /// The classes of the plan that were not run. Not empty: a trial.
    pub not_run: BTreeSet<String>,
    /// The classes whose contracted lines do not state the digests of their raw records: none, such a class is refused.
    pub digests_computed: BTreeSet<String>,
    /// The digests of the programs whose results count, each named in the rulings.
    pub programs: BTreeMap<String, String>,
    pub classes: BTreeMap<String, Class>,
    /// The digest of [`FILES`].
    pub files_sha256: String,
}

/// A class: with graphs its sum, without one the proof of that.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Class {
    pub ghost_number: i32,
    /// The graphs by their number of loops.
    pub graphs: BTreeMap<usize, usize>,
    pub sum: Option<ClassSum>,
    /// The plan's `{route, proof}`.
    pub proof: Option<Value>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClassSum {
    pub class_record_sha256: String,
    pub contraction_check_sha256: String,
    pub sum_check_sha256: String,
    pub records_sha256: String,
    pub keys: usize,
    pub keys_zero: usize,
    /// The coordinates that agree with the second sum only after identities of the four-dimensional gammas.
    pub equal_after_identities: usize,
}

impl Document {
    /// Reads the verdict. `trial`: also one that is a trial.
    ///
    /// # Errors
    ///
    /// [`RUN_CLASS_VERDICT_TRIAL`] with what makes it one; [`RUN_CLASS_VERDICT_MALFORMED`].
    pub fn admit(bytes: &[u8], trial: bool) -> Result<Self, String> {
        let bad = |e: String| format!("{RUN_CLASS_VERDICT_MALFORMED}: {e}");
        let d: Self = json_of("the class verdict of a run", &[VERDICT_SCHEMA], bytes).map_err(bad)?;
        let named: Vec<&str> = d.checks.keys().chain(&d.not_checked).map(String::as_str).collect();
        if named.len() != CHECKS.len() || CHECKS.iter().any(|(name, _)| !named.contains(name)) {
            return Err(bad(format!("of the checks it names {named:?} (refused)")));
        }
        let with_graphs = |c: &Class| c.graphs.values().any(|n| *n > 0);
        if let Some((id, _)) = d.classes.iter().find(|(_, c)| (c.sum.is_some(), c.proof.is_some()) != (with_graphs(c), !with_graphs(c))) {
            return Err(bad(format!("{id} has not a sum for its graphs, or a proof that it has none (refused)")));
        }
        if let Some(id) = d.not_run.iter().find(|id| d.classes.contains_key(*id)) {
            return Err(bad(format!("{id} was run and was not (refused)")));
        }
        let lacks = [&d.not_checked, &d.not_run, &d.digests_computed];
        if lacks.iter().any(|l| !l.is_empty()) && !trial {
            let [checks, run, digests] = lacks;
            return Err(format!("{RUN_CLASS_VERDICT_TRIAL}: not checked: {checks:?}, not run: {run:?}, digests computed: {digests:?} (refused)"));
        }
        Ok(d)
    }
}

/// The files read so far: by path the digest and the lines.
#[derive(Default)]
struct Files(Mutex<BTreeMap<PathBuf, (String, BTreeSet<&'static str>)>>);

impl Files {
    /// A file of the form `schema`.
    fn read<T: DeserializeOwned>(&self, line: &'static str, what: &str, schema: &str, file: &FileRef) -> Result<T, String> {
        json_of(what, &[schema], &self.bytes(line, what, file)?)
    }

    fn bytes(&self, line: &'static str, what: &str, file: &FileRef) -> Result<Vec<u8>, String> {
        let bytes = file.read(what, "the list").map_err(|(_, why)| why)?;
        self.add(line, &file.path, &file.sha256)?;
        Ok(bytes)
    }

    fn add(&self, line: &'static str, path: &Path, sha256: &str) -> Result<(), String> {
        let mut seen = self.0.lock().expect("no panic holds the lock");
        let (digest, lines) = seen.entry(path.to_owned()).or_insert_with(|| (sha256.to_owned(), BTreeSet::new()));
        lines.insert(line);
        equal(&format!("{}, read twice", path.display()), &digest.as_str(), &sha256)
    }

    fn table(&self) -> String {
        let seen = self.0.lock().expect("no panic holds the lock");
        let rows = seen.iter().map(|(path, (digest, lines))| {
            format!("{digest}\t{}\t{}\n", lines.iter().copied().collect::<Vec<_>>().join(","), path.display())
        });
        std::iter::once(format!("{FILES_COLUMNS}\n")).chain(rows).collect()
    }
}

/// [`WRITTEN_LIST`] and the pointers in it, by their names below `out`: for each class of `list` the closed paths that were
/// read, or none.
fn pointed(list: &List, out: &Path) -> BTreeMap<String, String> {
    let pretty = |v: Value| format!("{v:#}\n");
    let (mut written, mut list) = (BTreeMap::new(), list.clone());
    if let Some(file) = &list.checks[CLOSED_PATHS] {
        for (class, files) in &mut list.classes {
            let text = pretty(json!({"schema": CLOSURE_POINTER_SCHEMA, "class": class, "path": file.path, "sha256": file.sha256}));
            let name = format!("closure/{class}.json");
            files.closure = Some(FileRef { path: out.join(&name), sha256: sha256_hex(text.as_bytes()) });
            written.insert(name, text);
        }
    }
    written.insert(WRITTEN_LIST.to_owned(), pretty(json!(list)));
    written
}

/// Refuses where `have` is not `want`.
fn equal<T: PartialEq + std::fmt::Debug>(what: &str, have: &T, want: &T) -> Result<(), String> {
    if have == want { Ok(()) } else { Err(format!("{what}: {have:?}, not {want:?}")) }
}

/// By class the digest of its record, as the gate's verdict of a run states it; a class without a graph has none.
pub(crate) fn class_records(gate: &Value) -> Result<BTreeMap<String, String>, String> {
    let of = |class: &Value| {
        let sha256 = class["class_record_sha256"].as_str()?;
        Some(class["id"].as_str().map(|id| (id.to_owned(), sha256.to_owned())).ok_or_else(|| "no id is stated".to_owned()))
    };
    gate["classes"].as_array().into_iter().flatten().filter_map(of).collect()
}

/// The loop numbers with a graph.
pub(crate) fn counted(by_loops: &BTreeMap<usize, usize>) -> BTreeMap<usize, usize> {
    by_loops.iter().filter(|(_, n)| **n > 0).map(|(l, n)| (*l, *n)).collect()
}

/// The digest of the graph files of a class in its folder `dir`, whose names must be `ids`: of the lines of [`records_sha256`] with the
/// digest of each file.
fn graph_files(dir: &Path, ids: &BTreeSet<&str>) -> Result<String, String> {
    let unread = |e: std::io::Error| format!("{}: {e}", dir.display());
    let mut files = BTreeMap::new();
    for entry in std::fs::read_dir(dir).map_err(unread)? {
        let path = entry.map_err(unread)?.path();
        let name = path.file_name().unwrap_or_default().to_string_lossy().into_owned();
        if name == "graphs.json" {
            continue;
        }
        let id = name.strip_suffix(".dot").ok_or_else(|| format!("{} is no graph file", path.display()))?;
        files.insert(id.to_owned(), sha256_hex(&std::fs::read(&path).map_err(unread)?));
    }
    if !files.keys().map(String::as_str).eq(ids.iter().copied()) {
        return Err(format!("{} has {} graph files, not those of the {} graphs of the class record", dir.display(), files.len(), ids.len()));
    }
    Ok(records_sha256(&files))
}

/// What holds for the whole run.
struct Run<'a> {
    list: &'a List,
    files: &'a Files,
    rulings: Rulings,
    plan: Plan3,
    /// By class the digest of its record, as the gate states it.
    records: BTreeMap<String, String>,
    /// The table of the checked graph files, from which alone the workers took theirs (the frozen identity).
    checked_graphs_sha256: String,
    /// The checks of the raw records that are there, by name.
    readings: BTreeMap<&'static str, RecordsCheck>,
    graph_check: Option<GraphCheck>,
}

impl<'a> Run<'a> {
    fn read(list: &'a List, gate: &Gate, files: &'a Files) -> Result<Self, String> {
        let named = Gate { verdict_sha256: list.gate.sha256.clone(), receipt_sha256: list.receipt.sha256.clone() };
        equal("the gate of the list, and the one that the caller names", &named, gate)?;
        let rulings: Rulings = files.read("list", "the rulings", RULINGS_SCHEMA, &list.rulings)?;
        equal("the numbers of generations in the rulings", &rulings.value_tables.keys().copied().collect(), &GENERATIONS.to_vec())?;
        let of = &rulings.run;
        equal("the gate's verdict", &list.gate.sha256, &of.gate_verdict_sha256)?;
        equal("the plan", &list.plan.sha256, &of.plan_sha256)?;
        let gate = files.bytes("2", "the gate's verdict", &list.gate)?;
        if DirectVerdict::admit(&gate, None).map_err(|e| e.to_string())?.outcome != DirectOutcome::Pass {
            return Err("the gate did not pass the run".into());
        }
        let gate: Value = serde_json::from_slice(&gate).map_err(|e| format!("the gate's verdict: {e}"))?;
        let receipt = json_strict::parse_bytes(&files.bytes("2", "the gate's receipt", &list.receipt)?).map_err(|e| format!("the gate's receipt: {e}"))?;
        let kind = if list.not_run.is_empty() { "campaign" } else { "trial" };
        let stated = ["format", "kind", "verdict_sha256"].map(|key| receipt[key].as_str().unwrap_or_default());
        equal("form, kind and verdict of the gate's receipt", &stated, &[RECEIPT_FORMAT, kind, &list.gate.sha256])?;
        let text = |doc: &Value, key: &str| doc[key].as_str().map(str::to_owned).ok_or_else(|| format!("no {key} is stated"));
        let frozen = FileRef { path: list.run.join("frozen.json"), sha256: text(&gate, "frozen_sha256")? };
        let frozen: Value = serde_json::from_slice(&files.bytes("2", "the frozen identity", &frozen)?).map_err(|e| format!("the frozen identity: {e}"))?;
        let own = RunId {
            gate_verdict_sha256: list.gate.sha256.clone(),
            plan_sha256: text(&frozen, "plan_sha256")?,
            model_sha256: text(&frozen, "model_sha256")?,
            engine_sha256: text(&frozen, "engine_sha256")?,
            contraction_sha256: text(&frozen, "contraction_tool_sha256")?,
        };
        equal("the run", &own, of)?;
        let records = class_records(&gate)?;
        let plan = String::from_utf8(files.bytes("plan", "the plan", &list.plan)?).map_err(|e| format!("the plan: {e}"))?;
        let plan = Plan3::read_with_cut(&plan).map_err(|e| format!("the plan: {}", e.0))?;
        plan.require_complete()?;
        let h = &plan.header;
        equal("model and cut of the plan", &(&h.model_sha256, h.vertex_cut), &(&of.model_sha256, VertexCut::Counterterms))?;
        equal("order and stages of the plan", &(h.order, h.stage_scope.label()), &(rulings.order, rulings.stage_scope.as_str()))?;
        let checked_graphs_sha256 = text(&frozen, "checked_graphs_sha256")?;
        let mut run = Self { list, files, rulings, plan, records, checked_graphs_sha256, readings: BTreeMap::new(), graph_check: None };
        run.made_by(CONTRACTION, &run.rulings.run.contraction_sha256)?;
        run.whole_checks()?;
        Ok(run)
    }

    /// The checks of the whole run that are there.
    fn whole_checks(&mut self) -> Result<(), String> {
        equal("the checks of the list", &self.list.checks.keys().map(String::as_str).collect(), &CHECKS.map(|(name, _)| name).to_vec())?;
        for (name, schema) in CHECKS {
            let Some(file) = &self.list.checks[name] else { continue };
            if name == GRAPH_CHECK {
                let g: GraphCheck = self.files.read("1", name, schema, file)?;
                self.made_by(name, &g.program_sha256)?;
                let of = &self.rulings.run;
                equal("model and plan of the graph check", &(&g.model_sha256, &g.plan_sha256), &(&of.model_sha256, &of.plan_sha256))?;
                equal("the table of the graph files in the graph check, and the one the run was frozen to", &g.graphs_file_sha256, &self.checked_graphs_sha256)?;
                equal("order and cut of the graph check", &(g.order, g.min_vertex_loop_order), &(self.rulings.order, 1))?;
                equal("the graph check", &(g.verdict.as_str(), g.findings_total), &("passed", 0))?;
                equal("the conditions of the graph check", &g.conditions, &GRAPH_CONDITIONS.map(|c| (c.to_owned(), "holds".to_owned())).into())?;
                if !g.planted.keys().eq(g.conditions.keys()) || g.planted.values().any(|[planted, found]| *planted == 0 || found != planted) {
                    return Err(format!("the planted cases of the graph check were not all found: {:?}", g.planted));
                }
                self.graph_check = Some(g);
            } else {
                let line = if name == CLOSED_PATHS { "6" } else { "7" };
                let r: RecordsCheck = self.files.read(line, name, schema, file)?;
                self.made_by(name, &r.program_sha256)?;
                equal(&format!("the run of {name}"), &r.run, &self.rulings.run)?;
                equal(&format!("the findings of {name}"), &r.findings_total, &0)?;
                if name == CLOSED_PATHS {
                    let sha256 = r.table_sha256.clone().ok_or("the closed paths name no table")?;
                    self.files.bytes(line, "the table of the closed paths", &FileRef { path: file.path.with_file_name(CLOSED_PATHS_TABLE), sha256 })?;
                    equal("programs and second runs, of the dropped terms only", &(&r.programs, &r.second_runs), &(&None, &None))?;
                } else {
                    self.dropped_terms(line, &r)?;
                }
                self.readings.insert(name, r);
            }
        }
        Ok(())
    }

    /// The dropped terms rest on the programs and on the list of second runs that the rulings pin.
    fn dropped_terms(&self, line: &'static str, r: &RecordsCheck) -> Result<(), String> {
        let programs = r.programs.as_ref().ok_or("the dropped terms do not name their programs")?;
        equal("the programs of the dropped terms", &programs.keys().map(String::as_str).collect(), &DROPPED_PROGRAMS.to_vec())?;
        programs.iter().try_for_each(|(name, sha256)| self.made_by(name, sha256))?;
        equal("the program that read the answers", &programs[DROPPED_PROGRAMS[3]], &r.program_sha256)?;
        let have = r.second_runs.as_ref().ok_or("the dropped terms do not name the list of second runs")?;
        let want = self.rulings.second_runs.as_ref().ok_or("the rulings pin no list of second runs")?;
        let pinned = SecondRuns { rule_sha256: want.rule_sha256.clone(), required_sha256: want.required.sha256.clone() };
        equal("rule and list of the second runs", have, &pinned)?;
        self.files.bytes(line, "the list of second runs", &want.required).map(drop)
    }

    /// `have` is the program `name` that counts.
    fn made_by(&self, name: &str, have: &String) -> Result<(), String> {
        let p = self.rulings.programs.get(name).filter(|p| !p.reviews.is_empty());
        let p = p.ok_or_else(|| format!("the rulings name no program {name} with a review"))?;
        p.reviews.iter().try_for_each(|review| self.files.bytes("list", "a review", review).map(drop))?;
        equal(&format!("the program {name}"), have, &p.sha256)
    }

    /// The classes of the plan's scope that were run, and that no file names another one.
    fn classes(&self) -> Result<Vec<&Plan3Class>, String> {
        let mut classes: Vec<&Plan3Class> = self.plan.classes.iter().filter(|c| self.plan.header.needs(c)).collect();
        if let Some(id) = self.list.not_run.iter().find(|id| !classes.iter().any(|c| c.id == **id)) {
            return Err(format!("{id} is named as not run, and is no class of the plan"));
        }
        classes.retain(|c| !self.list.not_run.contains(&c.id));
        let all: BTreeSet<&str> = classes.iter().map(|c| c.id.as_str()).collect();
        let with_graphs: BTreeSet<&str> = classes.iter().filter(|c| c.total().unwrap_or(0) > 0).map(|c| c.id.as_str()).collect();
        let same = |what: &str, names: Vec<&String>, want: &BTreeSet<&str>| {
            let names: BTreeSet<&str> = names.into_iter().map(String::as_str).collect();
            let other: Vec<_> = names.symmetric_difference(want).collect();
            if other.is_empty() { Ok(()) } else { Err(format!("{what}: these classes are in it or in the plan only: {other:?}")) }
        };
        same("the classes with a record of the gate", self.records.keys().collect(), &with_graphs)?;
        same("the classes of the list", self.list.classes.keys().collect(), &with_graphs)?;
        for (name, r) in &self.readings {
            same(name, r.classes.keys().collect(), &with_graphs)?;
        }
        if let Some(g) = &self.graph_check {
            same(GRAPH_CHECK, g.classes.keys().collect(), &all)?;
        }
        Ok(classes)
    }

    fn class(&self, c: &Plan3Class) -> Result<Class, String> {
        let graphs = counted(c.graphs.as_ref().unwrap_or(&BTreeMap::new()));
        let n: usize = graphs.values().sum();
        let checked = self.graph_check.as_ref().map(|g| &g.classes[&c.id]);
        if let Some(g) = checked {
            equal("ghost number and graphs in the graph check", &(g.ghost_number, g.graphs, counted(&g.by_loops)), &(c.ghost_number, n, graphs.clone()))?;
        }
        if n == 0 {
            if c.status != Some(ClassStatus::ProvedEmpty) || c.proof.is_none() {
                return Err("no graph, and no proof of that in the plan".into());
            }
            return Ok(Class { ghost_number: c.ghost_number, graphs, sum: None, proof: c.proof.clone() });
        }
        let files = &self.list.classes[&c.id];
        equal("a pointer to closed paths in the list that is judged", &files.closure.is_some(), &false)?;
        equal("the class record", &files.class_record.sha256, &self.records[&c.id])?;
        let record: Record = serde_json::from_slice(&self.files.bytes("8", "the class record", &files.class_record)?).map_err(|e| format!("the class record: {e}"))?;
        let ids: BTreeSet<&str> = record.graphs.iter().map(|g| g.id.as_str()).collect();
        let mut by_loops = BTreeMap::new();
        for g in &record.graphs {
            *by_loops.entry(g.loops).or_insert(0) += 1;
        }
        equal("the graphs of the class record", &(ids.len(), by_loops), &(n, graphs.clone()))?;
        if let Some(first) = record.header.erased_groups.first() {
            return Err(format!("the contraction took out {} of its groups, the first {}, and nothing checks that a second time for a run", record.header.erased_groups.len(), first.group));
        }
        if let Some(g) = checked {
            let dir = self.list.run.join("dots").join(&c.id);
            equal("the graph files", &graph_files(&dir, &ids)?, &g.graphs_sha256)?;
            self.files.add("1", &dir, &g.graphs_sha256)?;
        }
        let contraction: ContractionCheck = self.files.read("8", "the check of the contraction", CONTRACTION_SCHEMA, &files.contraction_check)?;
        let sum: SumCheck = self.files.read("8", "the check of the sum", SUM_SCHEMA, &files.sum_check)?;
        self.made_by(CONTRACTION_CHECK, &contraction.program_sha256)?;
        self.made_by(SUM, &sum.program_sha256)?;
        for (what, class, run, of) in [
            ("the check of the contraction", &contraction.class, &contraction.run, &contraction.class_record_sha256),
            ("the check of the sum", &sum.class, &sum.run, &sum.class_record_sha256),
        ] {
            equal(what, &(class, run, of), &(&c.id, &self.rulings.run, &files.class_record.sha256))?;
        }
        let lines = |lines: &[Lines]| {
            let mut all: Vec<(String, usize)> = lines.iter().map(|l| (l.sha256.clone(), l.graphs)).collect();
            all.sort_unstable();
            all
        };
        let of_contraction = lines(&contraction.lines);
        equal("the lines of the check of the sum, and of the contraction", &lines(&sum.lines), &of_contraction)?;
        let in_lines = of_contraction.iter().try_fold(0usize, |sum, l| sum.checked_add(l.1));
        equal("the graphs of both checks and of their lines", &(contraction.graphs, sum.graphs, in_lines), &(n, n, Some(n)))?;
        let (keys, keys_zero) = (record.keys.len(), record.keys_zero_in_sum.len());
        equal("the groups that were taken out, in the check of the sum", &sum.erased_groups, &json!({"entries": 0, "with_gate": 0, "side_files": []}))?;
        equal("the keys of both checks", &(contraction.keys, sum.keys, sum.keys_zero), &(keys, keys, keys_zero))?;
        equal("the mismatches of both checks, and the graphs not contracted", &(contraction.mismatches, sum.mismatches, &contraction.not_contracted), &(0, 0, &Vec::new()))?;
        let engine: Vec<u64> = PrimeSequence::standard().take(RECONSTRUCTION_PRIMES).map(|f| f.p()).collect();
        let own: BTreeSet<u64> = contraction.primes.iter().copied().filter(|p| !engine.contains(p) && PrimeField::is_prime(*p)).collect();
        if own.len() < 2 {
            return Err(format!("the contraction was checked in {:?}: two primes are needed that the engine does not use", contraction.primes));
        }
        let tables: BTreeMap<u64, String> = contraction.value_tables.iter().map(|t| (t.n_g, t.sha256.clone())).collect();
        equal("the tables of values", &(contraction.value_tables.len(), &tables), &(self.rulings.value_tables.len(), &self.rulings.value_tables))?;
        equal("whether the check of the contraction made the digests of the raw records itself", &contraction.raw_digests_computed, &false)?;
        equal("the raw records of the check of the sum", &sum.records_sha256, &contraction.records_sha256)?;
        for (name, r) in &self.readings {
            let r = &r.classes[&c.id];
            equal(&format!("graphs, raw records and findings of {name}"), &(r.graphs, &r.records_sha256, r.findings), &(n, &contraction.records_sha256, 0))?;
            let decided = if *name == DROPPED_TERMS { (Some(0), true) } else { (None, false) };
            equal(&format!("what {name} left open, and whether it names its table"), &(r.open, r.dropped_sha256.is_some()), &decided)?;
        }
        let sum = ClassSum {
            class_record_sha256: files.class_record.sha256.clone(),
            contraction_check_sha256: files.contraction_check.sha256.clone(),
            sum_check_sha256: files.sum_check.sha256.clone(),
            records_sha256: contraction.records_sha256,
            keys,
            keys_zero,
            equal_after_identities: sum.equal_after_identities,
        };
        Ok(Class { ghost_number: c.ghost_number, graphs, sum: Some(sum), proof: None })
    }
}

/// The verdict on the run with the gate `gate`, whose files the list `list` names, and by name the files that stand beside
/// it: [`FILES`], [`WRITTEN_LIST`] and the pointers. `out`: the folder in which all of them will stand, since they name each other by path.
/// `program_sha256`: the digest of this program.
///
/// # Errors
///
/// What stands against the run, or for every class the first thing that stands against it. There is no verdict then.
pub fn judge(list: &FileRef, gate: &Gate, out: &Path, program_sha256: &str) -> Result<(Document, BTreeMap<String, String>), Vec<String>> {
    let one = |e: String| vec![e];
    let files = Files::default();
    let of: List = files.read("list", "the list", LIST_SCHEMA, list).map_err(one)?;
    let run = Run::read(&of, gate, &files).map_err(one)?;
    let (mut classes, mut against) = (BTreeMap::new(), Vec::new());
    let judged: Vec<_> = run.classes().map_err(one)?.into_par_iter().map(|c| (c.id.clone(), run.class(c))).collect();
    for (id, class) in judged {
        match class {
            Ok(class) => drop(classes.insert(id, class)),
            Err(why) => against.push(format!("{id}: {why}")),
        }
    }
    if !against.is_empty() {
        return Err(against);
    }
    let checks: BTreeMap<String, String> = of.checks.iter().filter_map(|(name, file)| Some((name.clone(), file.as_ref()?.sha256.clone()))).collect();
    let mut beside = pointed(&of, out);
    beside.insert(FILES.to_owned(), files.table());
    let digest = |name: &str| sha256_hex(beside[name].as_bytes());
    let counts = |name: &str| {
        [CONTRACTION, CONTRACTION_CHECK, SUM].contains(&name) || checks.contains_key(name) || (checks.contains_key(DROPPED_TERMS) && DROPPED_PROGRAMS.contains(&name))
    };
    let r = &run.rulings;
    let verdict = Document {
        schema: VERDICT_SCHEMA.to_owned(),
        program_sha256: program_sha256.to_owned(),
        list_sha256: list.sha256.clone(),
        list: FileRef { path: out.join(WRITTEN_LIST), sha256: digest(WRITTEN_LIST) },
        rulings_sha256: of.rulings.sha256.clone(),
        order: r.order,
        stage_scope: r.stage_scope.clone(),
        run: r.run.clone(),
        not_checked: of.checks.keys().filter(|name| !checks.contains_key(*name)).cloned().collect(),
        not_run: of.not_run.clone(),
        digests_computed: BTreeSet::new(),
        programs: r.programs.iter().filter(|(name, _)| counts(name)).map(|(name, p)| (name.clone(), p.sha256.clone())).collect(),
        files_sha256: digest(FILES),
        checks: checks.clone(),
        classes,
    };
    Ok((verdict, beside))
}
