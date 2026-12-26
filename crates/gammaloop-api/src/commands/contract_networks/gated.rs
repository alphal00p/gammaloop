//! A class under the verdict of its campaign: the packs that the end gate let pass, and the raw records in them.
//!
//! [`GatedClass::read`] takes the gate's `verdict.json` and the `reconciliation.json` of it, each by the digest its
//! caller names, and `passed_packs.tsv` by the digest the verdict names, and answers for one class.
//! [`GatedClass::records`] opens every listed pack of the class: each graph of the class has its value in exactly one of
//! them. A graph that a supplement or a repair closed is open in the pack of the run and has its value in the pack of the
//! cut, which the list names like the others. A contracted line counts only with the digest of that one record
//! ([`GatedRecords::admit`]), and a sum only with a line for every graph ([`GatedRecords::graphs`]).

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use feynkit_renorm::campaign::{Campaign, RAW_LINE_FIELD, records_sha256};
use gammaloop_renorm::fsutil::{sha256_file, sha256_hex};
use gammaloop_renorm::packed::container::{GraphState, Pack, PackedGraph};
use gammaloop_renorm::packed::gate::{GATE_SCHEMA, Verdict};
use gammaloop_renorm::packed::reconcile::{RECONCILIATION_SCHEMA, Reconciliation};
use serde::de::DeserializeOwned;
use serde_json::Value;

use super::erasure::second_decider_sha256;
use super::held::of_gate;
use super::members::class_of;

/// The gate's table of the packs that passed, beside its verdict, and its columns.
pub const PASSED_PACKS: &str = "passed_packs.tsv";
const PASSED_COLUMNS: &str = "class\trun\tunit\tpack\tsha256\tvalues_of";
/// The inputs that a run and the cuts that complete it have in common: the engine, the plan, the model.
const ENGINE: &str = "engine";
const PLAN: &str = "plan";
pub(super) const MODEL: &str = "rules";

/// The verdict and the reconciliation a class is summed under, each with the sha256 its caller names.
#[derive(Clone, Debug)]
pub struct GateFiles {
    /// The gate's `verdict.json`, in its folder.
    pub verdict: (PathBuf, String),
    /// The `reconciliation.json` of that verdict.
    pub reconciliation: (PathBuf, String),
}

/// A pack of the class.
#[derive(Clone, Debug)]
struct PassedPack {
    file: PathBuf,
    unit: String,
    sha256: String,
}

/// What the gate and the reconciliation say of one class.
#[derive(Clone, Debug)]
pub struct GatedClass {
    class: String,
    /// The member of the class header, but for the program and the records.
    campaign: Campaign,
    values_of: BTreeMap<String, String>,
    packs: Vec<PassedPack>,
}

/// The raw records of a class: per graph the pack that holds its value and the sha256 of the record's line without the
/// newline.
#[derive(Clone, Debug)]
pub struct GatedRecords {
    verdict_sha256: String,
    of: BTreeMap<String, (usize, String)>,
}

pub(super) fn no(name: &str, detail: impl std::fmt::Display) -> eyre::Report {
    eyre!("REFUSED [{name}] {detail}")
}

/// The bytes of the file `path`, whose sha256 has to be `sha256` (`OtherFile`).
pub(super) fn pinned(path: &Path, sha256: &str) -> Result<Vec<u8>> {
    let bytes = std::fs::read(path).wrap_err_with(|| format!("could not read '{}'", path.display()))?;
    let is = sha256_hex(&bytes);
    if is != sha256 {
        return Err(no("OtherFile", format!("'{}' has the sha256 {is}, not {sha256}", path.display())));
    }
    Ok(bytes)
}

/// A document of the ONE form `schema`; every other form, an earlier one too, is refused by its name.
pub(super) fn document<T: DeserializeOwned>((path, sha256): &(PathBuf, String), schema: &str) -> Result<T> {
    let bytes = pinned(path, sha256)?;
    let at = || format!("'{}'", path.display());
    let stated = json_strict::parse_bytes(&bytes).map_err(|e| no("OtherForm", format!("{}: {e}", at())))?;
    if stated["schema"] != schema {
        return Err(no("OtherForm", format!("{} is of the form {}, not {schema}", at(), stated["schema"])));
    }
    serde_json::from_value(stated).wrap_err_with(at)
}

impl GatedClass {
    /// What `files` say of the class `class` of the order `order`, computed from the model file of sha256
    /// `model_sha256`.
    ///
    /// # Errors
    ///
    /// `OtherFile`, `OtherForm`; `TrialVerdict`; `OtherReconciliation`: one of another verdict, list, seal, chunk
    /// table, plan or supplement; `Exceptions`: it found any; `OtherModel`, `OtherValues`; `GraphWithoutValue`: the
    /// list names a graph of the class that has no value; `OtherDecider`: the gate heard another second decider than
    /// the one of this build; `ClassNotPassed`; `ClassNotReconciled`; `PassedPacks`: a table that does not read, a pack
    /// twice or of a run the verdict does not know; `OtherRun`: a run with another engine, plan or model than the
    /// first; `PackMissing`: another number of packs than reconciled.
    pub fn read(files: &GateFiles, class: &str, order: i64, model_sha256: &str) -> Result<Self> {
        let verdict: Verdict = document(&files.verdict, GATE_SCHEMA)?;
        let said: Reconciliation = document(&files.reconciliation, RECONCILIATION_SCHEMA)?;
        if let Some(why) = &verdict.trial {
            return Err(no("TrialVerdict", why));
        }
        let run = verdict.runs.first().ok_or_else(|| no("OtherForm", "a verdict on no run"))?;
        let table = verdict.files.get(PASSED_PACKS).ok_or_else(|| no("OtherForm", format!("the verdict names no {PASSED_PACKS}")))?;
        let input = |name: &str| run.inputs.get(name).ok_or_else(|| no("OtherForm", format!("the run has no input {name}")));
        let none = "none".to_owned();
        for (what, is, must) in [
            ("verdict", &said.verdict_sha256, &files.verdict.1),
            ("list of packs", &said.passed_packs_sha256, table),
            ("seal", &said.scope.seal_sha256, &run.seal_sha256),
            ("chunk table", &said.scope.chunk_table_sha256, &run.chunk_table_sha256),
            ("plan", &said.scope.plan_sha256, input(PLAN)?),
            (
                "supplement",
                said.supplement_sha256.as_ref().unwrap_or(&none),
                verdict.supplement.as_ref().map_or(&none, |s| &s.sha256),
            ),
        ] {
            if is != must {
                return Err(no("OtherReconciliation", format!("it is about the {what} {is}, the verdict about {must}")));
            }
        }
        if let Some(first) = said.exceptions.first() {
            return Err(no("Exceptions", format!("the reconciliation has {}, the first: {first}", said.exceptions.len())));
        }
        if input(MODEL)? != model_sha256 {
            return Err(no("OtherModel", format!("the run's model is {}, the sum's {model_sha256}", input(MODEL)?)));
        }
        if verdict.values_of.get("order") != Some(&order.to_string()) || verdict.values_of.contains_key("sample") {
            return Err(no("OtherValues", format!("the packs hold values of {:?}, the sum is of order {order}", verdict.values_of)));
        }
        let decider = second_decider_sha256();
        if let Some(other) = verdict.second_decider.as_ref().filter(|of| **of != decider) {
            return Err(no("OtherDecider", format!("the gate heard the second decider {other}, this build has {decider}")));
        }
        // of the class
        let without = verdict.supplement.iter().flat_map(|s| &s.without_a_value).find(|graph| class_of(graph) == class);
        if let Some(graph) = without {
            return Err(no("GraphWithoutValue", format!("{graph} is on the verdict's list of graphs without a value")));
        }
        if let Some(reasons) = verdict.not_passed.get(class) {
            return Err(no("ClassNotPassed", format!("the gate has {reasons} reasons against {class}")));
        }
        let count = said.classes.get(class).ok_or_else(|| no("ClassNotReconciled", format!("the reconciliation leaves out {class}")))?;
        let text = String::from_utf8(pinned(&files.verdict.0.with_file_name(PASSED_PACKS), table)?).wrap_err(PASSED_PACKS)?;
        let bad = |line: &str| no("PassedPacks", format!("{line:?}"));
        let mut lines = text.strip_suffix('\n').ok_or_else(|| bad("its last line has no end"))?.split('\n');
        if lines.next() != Some(PASSED_COLUMNS) {
            return Err(bad("another head line"));
        }
        let mut packs: BTreeMap<PathBuf, PassedPack> = BTreeMap::new();
        for line in lines {
            let [of, dir, unit, pack, sha256, _] = line.split('\t').collect::<Vec<_>>()[..] else { return Err(bad(line)) };
            if of != class {
                continue;
            }
            let theirs = verdict.runs.iter().find(|r| r.run == Path::new(dir)).ok_or_else(|| bad(line))?;
            if let Some(what) = [ENGINE, PLAN, MODEL].iter().find(|name| theirs.inputs.get(**name) != run.inputs.get(**name)) {
                return Err(no("OtherRun", format!("{dir} has another {what} than {}", run.run.display())));
            }
            let file = theirs.run.join(pack);
            let passed = PassedPack { file: file.clone(), unit: unit.to_owned(), sha256: sha256.to_owned() };
            if packs.insert(file, passed).is_some() {
                return Err(bad(line));
            }
        }
        if packs.is_empty() || packs.len() != count.packs {
            return Err(no("PackMissing", format!("{} packs of {class} are listed, {} reconciled", packs.len(), count.packs)));
        }
        Ok(GatedClass {
            class: class.to_owned(),
            campaign: Campaign {
                gate_verdict_sha256: files.verdict.1.clone(),
                reconciliation_sha256: files.reconciliation.1.clone(),
                passed_packs_sha256: table.clone(),
                seal_sha256: run.seal_sha256.clone(),
                plan_sha256: input(PLAN)?.clone(),
                engine_sha256: input(ENGINE)?.clone(),
                contract_sha256: String::new(),
                graphs: count.graphs,
                packs: packs.len(),
                records_sha256: String::new(),
            },
            values_of: verdict.values_of,
            packs: packs.into_values().collect(),
        })
    }

    /// The pack `n`, whole and the one that was judged.
    fn open(&self, n: usize) -> Result<Pack> {
        let PassedPack { file, unit, sha256 } = &self.packs[n];
        let at = file.display();
        let pack = Pack::read(file)?;
        if pack.sha256 != *sha256 {
            return Err(no("PackChanged", format!("'{at}' has the sha256 {}, the gate judged {sha256}", pack.sha256)));
        }
        if pack.index.class != self.class || pack.index.unit != *unit {
            return Err(no("PackOfAnother", format!("'{at}' is of {} {}, the list has {} {unit}", pack.index.class, pack.index.unit, self.class)));
        }
        Ok(pack)
    }

    /// The record of every graph of the class, from all its packs.
    ///
    /// # Errors
    ///
    /// `PackChanged`, `PackOfAnother`; `RecordLine`: a record that is not one line; `GraphInTwoPacks`: a second value, the
    /// run's beside the one of a cut too; `GraphInNoPack`: a graph that is open in every listed pack that knows it, or
    /// fewer graphs than the seal has; `GraphNotSealed`: more than those.
    pub fn records(&self) -> Result<GatedRecords> {
        let mut records: BTreeMap<String, (usize, String)> = BTreeMap::new();
        let mut open = Vec::new();
        for n in 0..self.packs.len() {
            let pack = self.open(n)?;
            for graph in &pack.index.graphs {
                if graph.state != GraphState::Ok {
                    open.push((graph.id.clone(), n));
                } else if let Some((other, _)) = records.insert(graph.id.clone(), (n, sha256_hex(line_of(&pack, graph)?))) {
                    let [a, b] = [other, n].map(|n| self.packs[n].file.display());
                    return Err(no("GraphInTwoPacks", format!("{} has a value in '{a}' and in '{b}'", graph.id)));
                }
            }
        }
        if let Some((graph, n)) = open.iter().find(|(graph, _)| !records.contains_key(graph)) {
            return Err(no("GraphInNoPack", format!("{graph} is open in '{}' and has no value in any other", self.packs[*n].file.display())));
        }
        if records.len() != self.campaign.graphs {
            let name = if records.len() < self.campaign.graphs { "GraphInNoPack" } else { "GraphNotSealed" };
            return Err(no(name, format!("{} graphs of {} in the packs, {} in the seal", records.len(), self.class, self.campaign.graphs)));
        }
        Ok(GatedRecords { verdict_sha256: self.campaign.gate_verdict_sha256.clone(), of: records })
    }

    /// The raw records of the graphs `graphs`, each read out of its pack.
    pub fn raw<'a>(&self, records: &GatedRecords, graphs: impl Iterator<Item = &'a String>) -> Result<BTreeMap<String, Value>> {
        let mut by_pack: BTreeMap<usize, BTreeSet<&str>> = BTreeMap::new();
        for graph in graphs {
            by_pack.entry(records.record(graph)?.0).or_default().insert(graph);
        }
        let mut raw = BTreeMap::new();
        for (n, wanted) in by_pack {
            let pack = self.open(n)?;
            for graph in pack.index.graphs.iter().filter(|g| wanted.contains(g.id.as_str())) {
                let record = serde_json::from_slice(line_of(&pack, graph)?).wrap_err_with(|| graph.id.clone())?;
                raw.insert(graph.id.clone(), record);
            }
        }
        Ok(raw)
    }

    /// The member of the class header once every record is summed, by this program.
    pub fn campaign(&self, records: &GatedRecords) -> Result<Campaign> {
        let lines = records.of.iter().map(|(graph, (_, line))| (graph.clone(), line.clone())).collect();
        Ok(Campaign { contract_sha256: this_program()?, records_sha256: records_sha256(&lines), ..self.campaign.clone() })
    }

    /// What the gate says the values are.
    pub fn values_of(&self) -> &BTreeMap<String, String> {
        &self.values_of
    }
}

/// The sha256 of the running program.
pub fn this_program() -> Result<String> {
    sha256_file(Path::new("/proc/self/exe"))
}

/// The record of a graph with a value in its pack: one line, without its newline.
fn line_of<'a>(pack: &'a Pack, graph: &PackedGraph) -> Result<&'a [u8]> {
    let bytes = graph.records.map(|span| pack.span("records", span)).transpose()?.unwrap_or_default();
    match bytes.strip_suffix(b"\n") {
        Some(line) if !line.is_empty() && !line.contains(&b'\n') => Ok(line),
        _ => Err(no("RecordLine", format!("the record of {} in {} is not one line", graph.id, pack.index.unit))),
    }
}

impl GatedRecords {
    fn record(&self, graph: &str) -> Result<&(usize, String)> {
        self.of.get(graph).ok_or_else(|| no("GraphInNoPack", format!("{graph}: a contracted line, and no listed pack holds its value")))
    }

    /// Whether the contracted line `line` of the graph `graph` is the contraction of the record that passed, by the
    /// build `tool_commit`, and without the groups that this gate, by its table, lets go ([`of_gate`]).
    ///
    /// # Errors
    ///
    /// `GraphInNoPack`, `NoRawDigest`, `OtherRecord`, `OtherContraction`, `OtherGate`.
    pub fn admit(&self, graph: &str, line: &Value, tool_commit: &str) -> Result<()> {
        let (_, record) = self.record(graph)?;
        let contraction = &line["contraction"];
        match contraction[RAW_LINE_FIELD].as_str() {
            None => return Err(no("NoRawDigest", format!("the contracted line of {graph} does not name its raw record"))),
            Some(raw) if raw != record => {
                return Err(no("OtherRecord", format!("{graph} was contracted from the record {raw}, the one that passed is {record}")));
            }
            Some(_) => {}
        }
        if contraction["tool_commit"] != tool_commit {
            return Err(no("OtherContraction", format!("{graph} was contracted by the build {}, this one is {tool_commit}", contraction["tool_commit"])));
        }
        of_gate(graph, line, Some(&self.verdict_sha256))
    }

    /// The graphs of the class.
    pub fn graphs(&self) -> impl Iterator<Item = &String> {
        self.of.keys()
    }
}
