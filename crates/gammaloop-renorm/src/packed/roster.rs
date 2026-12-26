//! The generator's graphs as a program outside this crate read them out of the sealed chunks: the vertex check of the
//! plan's builder (`gamma5.plan3.sealed_graphs/3`) and the roster it wrote in the same pass.
//!
//! The check reads every chunk of the seal, compares its bytes with the chunk table, and asks of every graph in it that it
//! belongs to the class and to the model and has no vertex but those the run may have. Its roster has a line for every
//! chunk with the digest over the graphs' ids and the sha256 of their DOT files, in the order of the file. A pack states
//! the same digest of the graphs it was computed from ([`super::unit::DOTS`]); where the two agree, the pack's graphs are
//! those of the seal by id, by place and by file, whatever the run's own index says. A verdict of the gate without this
//! check is a trial.
//!
//! The check is named by its path and its sha256; it names the roster beside it by the roster's.

use std::collections::BTreeMap;
use std::path::Path;

use eyre::{Result, WrapErr, eyre};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::source::ClassEntry;
use crate::fsutil::sha256_hex;

pub const SCHEMA: &str = "gamma5.plan3.sealed_graphs/3";
const HEAD: &str = "#class\tchunk\tchunk_sha256\tgraphs\troster_sha256";
/// What the check states of the graphs and a run of its values ([`crate::backend::Backend::values_of`]).
const OF_THE_VALUES: [&str; 2] = ["order", "max_vertex_loop_order"];

/// A class as the check found it.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct ClassRow {
    pub class: String,
    pub stage: String,
    pub legs: u32,
    pub ghost: u64,
    pub chunks: usize,
    pub graphs: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct RosterFile {
    pub file: String,
    pub sha256: String,
    pub chunks: usize,
    pub graphs: usize,
}

/// The check's verdict: the fields read here; it has others.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct CheckFile {
    pub schema: String,
    pub verdict: String,
    pub refusals_total: usize,
    pub refusals: Vec<Value>,
    pub seal_sha256: String,
    /// The generator's chunk table.
    pub chunks_sha256: String,
    pub model_sha256: String,
    pub order: u32,
    pub max_vertex_loop_order: u32,
    pub chunks: usize,
    pub graphs: usize,
    pub classes: Vec<ClassRow>,
    pub tool_commit: String,
    pub roster: RosterFile,
}

/// A line of the roster.
#[derive(Debug, Clone, PartialEq, Eq)]
struct ChunkRow {
    sha256: String,
    graphs: usize,
    roster_sha256: String,
}

/// The check and its roster, read whole.
#[derive(Debug, Clone, PartialEq)]
pub struct SealedGraphs {
    check: CheckFile,
    sha256: String,
    classes: BTreeMap<String, (ClassRow, Vec<ChunkRow>)>,
}

/// The check as the gate's verdict names it.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct SealedGraphsNamed {
    pub vertex_check_sha256: String,
    pub roster_sha256: String,
    pub seal_sha256: String,
    pub chunk_table_sha256: String,
    pub model_sha256: String,
    pub tool_commit: String,
    pub chunks: usize,
    pub graphs: usize,
}

fn no(what: impl std::fmt::Display) -> eyre::Report {
    eyre!("REFUSED [SealedGraphs] {what}")
}

impl SealedGraphs {
    /// Reads the verdict at `path` with the digest `sha256` and the roster it names beside it.
    ///
    /// # Errors
    ///
    /// A file that is missing or has another digest; another form; a check that did not pass; a roster that is not whole.
    pub fn read(path: &Path, sha256: &str) -> Result<SealedGraphs> {
        let bytes = |path: &Path, sha256: &str| -> Result<Vec<u8>> {
            let bytes = std::fs::read(path).wrap_err_with(|| format!("reading {}", path.display()))?;
            let is = sha256_hex(&bytes);
            if is == sha256 { Ok(bytes) } else { Err(no(format!("{} has the sha256 {is}, not {sha256}", path.display()))) }
        };
        let head: Value = serde_json::from_slice(&bytes(path, sha256)?).map_err(|e| no(format!("{}: {e}", path.display())))?;
        if head["schema"] != SCHEMA {
            return Err(no(format!("{} has the form {}, not {SCHEMA}", path.display(), head["schema"])));
        }
        let check: CheckFile = serde_json::from_value(head).map_err(|e| no(format!("{}: {e}", path.display())))?;
        if check.verdict != "pass" || check.refusals_total != 0 || !check.refusals.is_empty() {
            return Err(no(format!("the check says {:?} with {} refusals", check.verdict, check.refusals_total)));
        }
        if check.roster.file.contains('/') {
            return Err(no(format!("its roster {:?} is not beside it", check.roster.file)));
        }
        let text = String::from_utf8(bytes(&path.with_file_name(&check.roster.file), &check.roster.sha256)?).map_err(|e| no(format!("the roster: {e}")))?;
        let classes = of_text(&check, &text).map_err(|why| no(format!("the roster: {why}")))?;
        Ok(SealedGraphs { check, sha256: sha256.to_owned(), classes })
    }

    /// Why the check is not about the graphs of a run: `origin` is the seal and the chunk table of the run's graphs,
    /// `values_of` what the run says of its values.
    ///
    /// # Errors
    ///
    /// The differences.
    pub fn is_of(&self, origin: &[String; 2], values_of: &BTreeMap<String, String>) -> Result<()> {
        let c = &self.check;
        let said = [c.order.to_string(), c.max_vertex_loop_order.to_string()];
        let mut about = vec![("seal", &c.seal_sha256, Some(&origin[0])), ("chunk table", &c.chunks_sha256, Some(&origin[1]))];
        about.extend(OF_THE_VALUES.into_iter().zip(&said).map(|(k, theirs)| (k, theirs, values_of.get(k))));
        let differ: Vec<String> = about
            .into_iter()
            .filter(|(_, theirs, run)| Some(*theirs) != *run)
            .map(|(what, theirs, run)| format!("{what} {theirs} (the run's {})", run.map_or("not stated", String::as_str)))
            .collect();
        if differ.is_empty() { Ok(()) } else { Err(no(format!("the check is of other graphs: {}", differ.join("; ")))) }
    }

    /// Why the class `entry` of a run's index is not the one checked.
    #[must_use]
    pub fn class_lacks(&self, entry: &ClassEntry) -> Vec<String> {
        let Some((row, _)) = self.classes.get(&entry.class) else { return vec!["[SealedGraphs] the check of the sealed graphs has no such class".into()] };
        [
            ("stage", row.stage.clone(), entry.stage.clone()),
            ("legs", row.legs.to_string(), entry.legs.to_string()),
            ("ghost number", row.ghost.to_string(), entry.ghost_number.to_string()),
            ("chunks", row.chunks.to_string(), entry.units.to_string()),
            ("graphs", row.graphs.to_string(), entry.graphs.to_string()),
            ("model", self.check.model_sha256.clone(), entry.model_sha256.clone()),
        ]
        .into_iter()
        .filter(|(_, theirs, ours)| theirs != ours)
        .map(|(what, theirs, ours)| format!("[SealedGraphs] {what}: {theirs} in the check of the sealed graphs, {ours} in the index"))
        .collect()
    }

    /// Why the graphs of a pack are not those of the chunk: `sha256` and `graphs` as the index has the chunk, `dots` the
    /// digest the pack states.
    #[must_use]
    pub fn chunk_lacks(&self, class: &str, chunk: usize, sha256: &str, graphs: usize, dots: &str) -> Vec<String> {
        let Some(row) = self.classes.get(class).and_then(|(_, rows)| rows.get(chunk)) else {
            return vec![format!("[SealedGraphs] the roster has no chunk {chunk}")];
        };
        let (theirs, ours) = (row.graphs.to_string(), graphs.to_string());
        [("chunk file", row.sha256.as_str(), sha256), ("number of graphs", &theirs, &ours), ("graphs by id, place and DOT file", &row.roster_sha256, dots)]
            .into_iter()
            .filter(|(_, theirs, ours)| theirs != ours)
            .map(|(what, theirs, ours)| format!("[SealedGraphs] {what}: {theirs} in the roster, {ours} in the run"))
            .collect()
    }

    #[must_use]
    pub fn named(&self) -> SealedGraphsNamed {
        let c = &self.check;
        SealedGraphsNamed {
            vertex_check_sha256: self.sha256.clone(),
            roster_sha256: c.roster.sha256.clone(),
            seal_sha256: c.seal_sha256.clone(),
            chunk_table_sha256: c.chunks_sha256.clone(),
            model_sha256: c.model_sha256.clone(),
            tool_commit: c.tool_commit.clone(),
            chunks: c.chunks,
            graphs: c.graphs,
        }
    }
}

/// The roster's text. A class without a graph has a row in the check and none here.
#[must_use]
pub fn text_of<'a>(rows: impl IntoIterator<Item = (&'a str, usize, &'a str, usize, &'a str)>) -> String {
    let line = |(class, chunk, sha256, graphs, roster)| format!("{class}\t{chunk}\t{sha256}\t{graphs}\t{roster}\n");
    std::iter::once(format!("{HEAD}\n")).chain(rows.into_iter().map(line)).collect()
}

/// The classes of the check with their chunks: every chunk once and in order, as many chunks and graphs as the check says of
/// the class and in all.
fn of_text(check: &CheckFile, text: &str) -> Result<BTreeMap<String, (ClassRow, Vec<ChunkRow>)>, String> {
    let mut classes: BTreeMap<String, (ClassRow, Vec<ChunkRow>)> = BTreeMap::new();
    for c in &check.classes {
        if classes.insert(c.class.clone(), (c.clone(), Vec::new())).is_some() {
            return Err(format!("the class {} twice in the check", c.class));
        }
    }
    let body = text.strip_suffix('\n').ok_or("its last line has no end")?;
    let mut lines = body.split('\n');
    if lines.next() != Some(HEAD) {
        return Err(format!("its first line is not {HEAD:?}"));
    }
    for (n, line) in lines.enumerate() {
        let bad = |why: &str| format!("line {}: {why}: {line:?}", n + 2);
        let [class, chunk, sha256, graphs, roster_sha256] = line.split('\t').collect::<Vec<_>>()[..] else { return Err(bad("not five fields")) };
        let (_, rows) = classes.get_mut(class).ok_or_else(|| bad("a class the check does not name"))?;
        if chunk.parse() != Ok(rows.len()) {
            return Err(bad(&format!("chunk {} is next", rows.len())));
        }
        let graphs = graphs.parse().map_err(|_| bad("no number of graphs"))?;
        rows.push(ChunkRow { sha256: sha256.to_owned(), graphs, roster_sha256: roster_sha256.to_owned() });
    }
    for (row, rows) in classes.values() {
        let graphs: usize = rows.iter().map(|r| r.graphs).sum();
        if (rows.len(), graphs) != (row.chunks, row.graphs) {
            return Err(format!("{}: {} chunks with {graphs} graphs, {} with {} in the check", row.class, rows.len(), row.chunks, row.graphs));
        }
    }
    let all = |of: fn(&ClassRow) -> usize| classes.values().map(|(row, _)| of(row)).sum::<usize>();
    let all = (all(|r| r.chunks), all(|r| r.graphs));
    if all != (check.chunks, check.graphs) || all != (check.roster.chunks, check.roster.graphs) {
        return Err(format!("{all:?} chunks and graphs in its classes, {:?} in the check, {:?} announced", (check.chunks, check.graphs), (check.roster.chunks, check.roster.graphs)));
    }
    Ok(classes)
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use super::*;

    fn write(dir: &Path, roster: &str, change: impl Fn(&mut Value)) -> (std::path::PathBuf, String) {
        std::fs::write(dir.join("roster.tsv"), roster).unwrap();
        let row = |class: &str, chunks: usize, graphs: usize| json!({"class": class, "stage": "1", "legs": 2, "ghost": 0, "chunks": chunks, "graphs": graphs, "vertices": {}});
        let mut v = json!({"schema": SCHEMA, "verdict": "pass", "refusals_total": 0, "refusals": [], "seal_sha256": "seal",
            "chunks_sha256": "table", "model_sha256": "model", "order": 3, "max_vertex_loop_order": 0, "chunks": 3, "graphs": 8,
            "classes": [row("B_B", 2, 5), row("G_G", 1, 3), row("H_H", 0, 0)], "tool_commit": "c", "checked": "every graph",
            "roster": {"file": "roster.tsv", "sha256": sha256_hex(roster.as_bytes()), "chunks": 3, "graphs": 8}});
        change(&mut v);
        let (path, text) = (dir.join("verdict.json"), v.to_string());
        std::fs::write(&path, &text).unwrap();
        (path, sha256_hex(text.as_bytes()))
    }

    fn good() -> String {
        text_of([("B_B", 0, "a", 3, "x"), ("B_B", 1, "b", 2, "y"), ("G_G", 0, "c", 3, "z")])
    }

    #[test]
    fn a_check_counts_only_whole_and_passed() {
        let dir = tempfile::tempdir().unwrap();
        let refused = |roster: &str, change: &dyn Fn(&mut Value)| {
            let (path, sha256) = write(dir.path(), roster, change);
            SealedGraphs::read(&path, &sha256).map(|_| String::new()).unwrap_or_else(|e| format!("{e:#}"))
        };
        assert_eq!(refused(&good(), &|_| ()), "");
        type Change = fn(&mut Value);
        let changes: [(Change, &str); 8] = [
            (|v| v["schema"] = json!("gamma5.plan3.sealed_graphs/2"), "not gamma5.plan3.sealed_graphs/3"),
            (|v| v["verdict"] = json!("refused"), "\"refused\" with 0 refusals"),
            (|v| v["refusals_total"] = json!(1), "with 1 refusals"),
            (|v| drop(v.as_object_mut().unwrap().remove("roster")), "missing field `roster`"),
            (|v| v["roster"]["sha256"] = json!("0"), "has the sha256"),
            (|v| v["roster"]["file"] = json!("../roster.tsv"), "not beside it"),
            (|v| v["graphs"] = json!(9), "(3, 8) chunks and graphs in its classes, (3, 9) in the check"),
            (|v| v["classes"][0]["graphs"] = json!(4), "B_B: 2 chunks with 5 graphs, 2 with 4 in the check"),
        ];
        for (change, why) in changes {
            let said = refused(&good(), &change);
            assert!(said.contains("REFUSED [SealedGraphs]") && said.contains(why), "{why}: {said}");
        }
        for (roster, why) in [
            (good().trim_end().to_owned(), "its last line has no end"),
            (good().replacen("#class", "class", 1), "its first line"),
            (good().replacen("B_B\t1", "B_B\t2", 1), "chunk 1 is next"),
            (good().replacen("G_G\t0", "W_W\t0", 1), "a class the check does not name"),
            (good().replacen("\tz\n", "\tz\t\n", 1), "not five fields"),
            (good().replacen("B_B\t1\tb\t2\ty\n", "", 1), "B_B: 1 chunks with 3 graphs"),
        ] {
            assert!(refused(&roster, &|_| ()).contains(why), "{why}: {}", refused(&roster, &|_| ()));
        }
        // the digest the caller names is that of the very file
        let (path, sha256) = write(dir.path(), &good(), |_| ());
        assert!(SealedGraphs::read(&path, "0").unwrap_err().to_string().contains(&sha256));
    }

    #[test]
    fn a_check_of_other_graphs_is_told_from_the_runs() {
        let dir = tempfile::tempdir().unwrap();
        let (path, sha256) = write(dir.path(), &good(), |_| ());
        let check = SealedGraphs::read(&path, &sha256).unwrap();
        let of = |order: &str, max: &str| BTreeMap::from([("order".to_owned(), order.to_owned()), ("max_vertex_loop_order".to_owned(), max.to_owned())]);
        let origin = |seal: &str, table: &str| [seal.to_owned(), table.to_owned()];
        check.is_of(&origin("seal", "table"), &of("3", "0")).unwrap();
        for (origin, of, why) in [
            (origin("x", "table"), of("3", "0"), "seal seal (the run's x)"),
            (origin("seal", "x"), of("3", "0"), "chunk table table (the run's x)"),
            (origin("seal", "table"), of("2", "0"), "order 3 (the run's 2)"),
            (origin("seal", "table"), of("3", "none"), "max_vertex_loop_order 0 (the run's none)"),
            (origin("seal", "table"), BTreeMap::new(), "order 3 (the run's not stated)"),
        ] {
            assert!(check.is_of(&origin, &of).unwrap_err().to_string().contains(why), "{why}");
        }
        assert!(check.chunk_lacks("B_B", 1, "b", 2, "y").is_empty());
        for (lacks, why) in [
            (check.chunk_lacks("B_B", 1, "a", 2, "y"), "chunk file: b in the roster, a in the run"),
            (check.chunk_lacks("B_B", 1, "b", 3, "y"), "number of graphs: 2"),
            (check.chunk_lacks("B_B", 1, "b", 2, "x"), "graphs by id, place and DOT file: y in the roster, x in the run"),
            (check.chunk_lacks("B_B", 2, "b", 2, "y"), "the roster has no chunk 2"),
            (check.chunk_lacks("W_W", 0, "b", 2, "y"), "the roster has no chunk 0"),
        ] {
            assert!(lacks.len() == 1 && lacks[0].contains(why), "{why}: {lacks:?}");
        }
    }
}
