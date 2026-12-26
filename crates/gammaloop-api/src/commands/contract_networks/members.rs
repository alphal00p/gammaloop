//! Which graphs a class sum expects, and which its files do not hold.
//!
//! A sum names the graphs it expects ([`Expected`]) and takes each of them exactly once. Beside every contracted file of the
//! direct form lies its list of refusals ([`refused_list`], written by `contract`, empty when nothing was refused). In one
//! file a graph is contracted or refused, never both, and refused once. A graph that one file refuses is summed only from
//! another: its repair, the contraction of the same raw record, or of any record where the refusal had none.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use feynkit_renorm::campaign::RAW_LINE_FIELD;
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::gated::GateFiles;

/// The graphs of a sum.
#[derive(Clone, Debug)]
pub enum Expected {
    /// Those that a file names, one id a line.
    List(PathBuf),
    /// Those of the class in the packs that the end gate of a campaign let pass.
    Gate(GateFiles),
}

/// The schema of a line of a list of refusals.
pub const REFUSED_SCHEMA: &str = "gamma5.multiplet.contraction_refused/2";

/// A line of a list of refusals: a graph of the chunk that the contracted file does not hold.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RefusedLine {
    /// [`REFUSED_SCHEMA`].
    pub schema: String,
    /// The class that was contracted.
    pub class: String,
    /// The graph.
    pub graph: String,
    /// The refusal's name, or `no_ok_record`.
    pub name: String,
    /// What and where.
    pub detail: String,
    /// The sha256 of the raw record that was refused (its line without the newline); `None`: there was no `ok` record.
    #[serde(deserialize_with = "Option::deserialize")]
    pub raw_line_sha256: Option<String>,
}

/// The list beside the contracted file `out` (`contracted.jsonl` -> `contracted.refused.jsonl`).
pub fn refused_list(out: &Path) -> PathBuf {
    out.with_extension("refused.jsonl")
}

fn no(name: &str, detail: impl std::fmt::Display) -> eyre::Report {
    eyre!("REFUSED [{name}] {detail}")
}

/// The class of a graph's id, `<class>-<digest>`.
pub(super) fn class_of(graph: &str) -> &str {
    graph.rsplit_once('-').map_or("", |(class, _)| class)
}

/// The graphs that the list `path` names, each once and of the class `class`.
pub(super) fn listed(path: &Path, class: &str) -> Result<BTreeSet<String>> {
    let text = fs::read_to_string(path).wrap_err_with(|| format!("could not read '{}'", path.display()))?;
    let mut graphs = BTreeSet::new();
    for graph in text.lines() {
        if class_of(graph) != class || !graphs.insert(graph.to_owned()) {
            return Err(no("ExpectedGraphs", format!("'{}': {graph:?} is not of {class} or named twice", path.display())));
        }
    }
    if graphs.is_empty() {
        return Err(no("ExpectedGraphs", format!("'{}' names no graph", path.display())));
    }
    Ok(graphs)
}

/// The refusals of the files of a sum: per file its list, `None` where there is none.
pub(super) struct Refusals {
    files: Vec<(PathBuf, Option<BTreeMap<String, RefusedLine>>)>,
}

impl Refusals {
    /// The lists beside the files `contracted` of the class `class`.
    pub(super) fn read(contracted: &[PathBuf], class: &str) -> Result<Self> {
        let mut files = Vec::new();
        for file in contracted {
            let list = refused_list(file);
            let at = list.display();
            if !list.try_exists().wrap_err_with(|| format!("could not look for '{at}'"))? {
                files.push((file.clone(), None));
                continue;
            }
            let text = fs::read_to_string(&list).wrap_err_with(|| format!("could not read '{at}'"))?;
            let mut refused = BTreeMap::new();
            for line in text.lines() {
                let line: RefusedLine = serde_json::from_str(line).map_err(|e| no("RefusalLine", format!("'{at}': {e}")))?;
                if line.schema != REFUSED_SCHEMA || line.class != class {
                    return Err(no("RefusalLine", format!("'{at}': of the form {} and the class {}", line.schema, line.class)));
                }
                if let Some(twice) = refused.insert(line.graph.clone(), line) {
                    return Err(no("RefusedTwice", format!("'{at}' names {} twice", twice.graph)));
                }
            }
            files.push((file.clone(), Some(refused)));
        }
        Ok(Refusals { files })
    }

    /// The contracted line `line` of the graph `graph`, read from the file `n`, is no graph that this file refuses, and is
    /// the contraction of the raw record that another file refused.
    pub(super) fn admit(&self, n: usize, graph: &str, line: &Value) -> Result<()> {
        for (other, (file, list)) in self.files.iter().enumerate() {
            let Some(refused) = list.as_ref().and_then(|list| list.get(graph)) else { continue };
            if other == n {
                return Err(no("ContractedAndRefused", format!("'{}' holds {graph} and its list names it", file.display())));
            }
            let raw = line["contraction"][RAW_LINE_FIELD].as_str();
            if let Some(wanted) = refused.raw_line_sha256.as_deref().filter(|wanted| raw != Some(*wanted)) {
                return Err(no("RepairOfAnotherRecord", format!("{graph} was refused with the raw record {wanted}, the line is of {raw:?}")));
            }
        }
        Ok(())
    }

    /// The file `n` holds lines of the direct form, or none at all, and has no list: which graphs it lacks is not known. (A
    /// file of the tagged form never has one.)
    pub(super) fn has_list(&self, n: usize) -> Result<()> {
        let (file, list) = &self.files[n];
        if list.is_none() {
            return Err(no("NoListOfRefusals", format!("'{}' has no list '{}'", file.display(), refused_list(file).display())));
        }
        Ok(())
    }

    /// Every refused graph is among the graphs `summed`.
    pub(super) fn repaired<T>(&self, class: &str, summed: &BTreeMap<String, T>) -> Result<()> {
        let missing: BTreeMap<&String, &String> = self
            .files
            .iter()
            .flat_map(|(_, list)| list.iter().flatten())
            .filter(|(graph, _)| !summed.contains_key(*graph))
            .map(|(graph, line)| (graph, &line.name))
            .collect();
        if missing.is_empty() {
            return Ok(());
        }
        let named: Vec<String> = missing.iter().map(|(graph, name)| format!("{graph} [{name}]")).collect();
        Err(no(
            "IncompleteContraction",
            format!("class {class}: {} graphs of the summed chunks are not contracted: {}", missing.len(), named.join(", ")),
        ))
    }
}
