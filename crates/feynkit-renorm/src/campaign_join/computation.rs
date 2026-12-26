//! What was computed for the sample of the join: the graph files, the inputs and the engine's calls behind the records
//! on the final model.
//!
//! The draw writes the list of the pairs and a folder of graph files with its table ([`GraphFile`]). [`begin`], before the
//! first call, hashes everything that a call reads and makes for each graph a folder of its own with its file, read-only.
//! [`end`], after the last call, hashes all of it again and reads what each call left: its code and its finished records.
//! The document ([`Computation`]) exists only if nothing changed and every drawn graph has the records of a call that
//! ended with 0, of one such call. The comparison of the pairs hashes what it reads itself and holds it against this document
//! ([`super::sample`]); that the engine read these very files is what the receipt of the computation's unit says.
//!
//! The folder of a computation: `dots/<graph>/<graph>.dot`, `work/<graph>/` of the call that counts with `rc`,
//! `records.jsonl` and, if it was taken over, `taken_over`; `work/<graph>.try_<n>/` of earlier ones, `final/<graph>/records.jsonl`.

use std::collections::BTreeMap;
use std::path::Path;

use serde::{Deserialize, Serialize};

use super::is_hex;
use crate::direct_completion::{RECORDS_SHA256, journal_path};
use crate::group_graphs::sha256_hex;
use crate::native_enumeration::dot_sha256;
use crate::records_read::read_records_file;

/// The format of the document.
pub const SAMPLE_COMPUTATION_FORMAT: &str = "gamma5-join-sample-computation/1";
/// The format of what [`begin`] found.
pub const SAMPLE_BEGUN_FORMAT: &str = "gamma5-join-sample-begun/1";
/// The refusal of a computation that is not whole, or not of the files it names.
pub const JOIN_SAMPLE_NOT_COMPUTED: &str = "JoinSampleNotComputed";
/// The table in the folder of the graph files.
pub const DOTS_TABLE: &str = "dots.tsv";

fn no(t: impl std::fmt::Display) -> String {
    format!("{JOIN_SAMPLE_NOT_COMPUTED}: {t} (refused)")
}

fn read(path: &Path) -> Result<Vec<u8>, String> {
    std::fs::read(path).map_err(|e| no(format!("{}: {e}", path.display())))
}

/// A drawn pair: a line of the list, its fields by tabs.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Pair {
    /// The class.
    pub class: String,
    /// The ID on campaign A's model.
    pub a: String,
    /// The ID on the final model.
    pub final_model: String,
}

/// The list of the pairs as text.
#[must_use]
pub fn pairs_text(pairs: &[Pair]) -> String {
    pairs.iter().map(|p| format!("{}\t{}\t{}\n", p.class, p.a, p.final_model)).collect()
}

/// Reads the list of the pairs; a graph of either model stands in it once.
///
/// # Errors
///
/// [`JOIN_SAMPLE_NOT_COMPUTED`]: no pair, a line of another form, a graph twice.
pub fn read_pairs(text: &str) -> Result<Vec<Pair>, String> {
    let mut out = Vec::new();
    let mut seen = std::collections::BTreeSet::new();
    for line in text.lines() {
        let [class, a, final_model] = line.split('\t').collect::<Vec<_>>()[..] else {
            return Err(no(format!("a line of the pairs is not class, ID, ID: {line:?}")));
        };
        if let Some((_, id)) = [(0, a), (1, final_model)].into_iter().find(|x| !seen.insert(*x)) {
            return Err(no(format!("the graph {id} is drawn twice")));
        }
        out.push(Pair { class: class.into(), a: a.into(), final_model: final_model.into() });
    }
    if out.is_empty() { Err(no("no pair is drawn: nothing would be compared")) } else { Ok(out) }
}

/// A line of [`DOTS_TABLE`]: the file `<class>/<graph>.dot` of a drawn graph on the final model.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GraphFile {
    /// The class.
    pub class: String,
    /// The graph.
    pub graph: String,
    /// sha256 of the file.
    pub sha256: String,
    /// sha256 of its text in canonical form ([`dot_sha256`]): the lists `num_interface` stand there in the order in which
    /// a process first met their indices, so a file made again can have them in another order. The rest is the same for
    /// every process. The graph's name (its ID, which has the digest of the model file in it) is part of the text.
    pub canonical_sha256: String,
}

impl GraphFile {
    /// The line of the graph `graph` whose file is `dot`.
    #[must_use]
    pub fn of(class: &str, graph: &str, dot: &str) -> Self {
        let (sha256, canonical_sha256) = (sha256_hex(dot.as_bytes()), dot_sha256(dot));
        Self { class: class.to_owned(), graph: graph.to_owned(), sha256, canonical_sha256 }
    }

    /// The line as text.
    #[must_use]
    pub fn line(&self) -> String {
        format!("{}\t{}\t{}\t{}\n", self.class, self.graph, self.sha256, self.canonical_sha256)
    }
}

/// Reads the folder of the graph files: its table must be that of the files, as they are now, of exactly the graphs of
/// `pairs`, in their order. `each` gets every file's text. Returns the sha256 of the table and its lines.
///
/// # Errors
///
/// [`JOIN_SAMPLE_NOT_COMPUTED`] with the first line that differs; an error of `each`.
pub fn graph_files(
    dir: &Path,
    pairs: &[Pair],
    each: &mut dyn FnMut(&GraphFile, &str) -> Result<(), String>,
) -> Result<(String, Vec<GraphFile>), String> {
    let table = read(&dir.join(DOTS_TABLE))?;
    let text = String::from_utf8(table).map_err(|e| no(format!("{DOTS_TABLE}: {e}")))?;
    let mut lines = text.split_inclusive('\n');
    let mut out = Vec::new();
    for p in pairs {
        let path = dir.join(&p.class).join(format!("{}.dot", p.final_model));
        let dot = String::from_utf8(read(&path)?).map_err(|e| no(format!("{}: {e}", path.display())))?;
        let (file, line) = (GraphFile::of(&p.class, &p.final_model, &dot), lines.next());
        if line != Some::<&str>(&file.line()) {
            return Err(no(format!("{} is the file of {:?}, {DOTS_TABLE} has {line:?}", path.display(), file.line())));
        }
        each(&file, &dot)?;
        out.push(file);
    }
    match lines.next() {
        Some(more) => Err(no(format!("{DOTS_TABLE} has a graph that is not drawn: {more:?}"))),
        None => Ok((sha256_hex(text.as_bytes()), out)),
    }
}

/// What a computation is made of, by the caller's paths.
#[derive(Clone, Copy, Debug)]
pub struct Files<'a> {
    /// The list of the pairs.
    pub pairs: &'a Path,
    /// The folder of the graph files.
    pub dots: &'a Path,
    /// The final model.
    pub model_final: &'a Path,
    /// The settings of the engine.
    pub settings: &'a Path,
    /// The engine.
    pub engine: &'a Path,
    /// Its commit; every record must state it.
    pub engine_commit: &'a str,
}

/// The files by their sha256.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Inputs {
    pub pairs_sha256: String,
    pub dots_tsv_sha256: String,
    pub model_final_sha256: String,
    pub settings_sha256: String,
    pub engine_commit: String,
    pub engine_sha256: String,
}

impl Files<'_> {
    /// The digests of the files as they are now, and the pairs; `each` as in [`graph_files`].
    fn hash(&self, each: &mut dyn FnMut(&GraphFile, &str) -> Result<(), String>) -> Result<(Inputs, Vec<Pair>), String> {
        let text = String::from_utf8(read(self.pairs)?).map_err(|e| no(format!("the pairs: {e}")))?;
        let pairs = read_pairs(&text)?;
        let of = |path: &Path| Ok::<_, String>(sha256_hex(&read(path)?));
        let inputs = Inputs {
            pairs_sha256: sha256_hex(text.as_bytes()),
            dots_tsv_sha256: graph_files(self.dots, &pairs, each)?.0,
            model_final_sha256: of(self.model_final)?,
            settings_sha256: of(self.settings)?,
            engine_commit: self.engine_commit.to_owned(),
            engine_sha256: of(self.engine)?,
        };
        Ok((inputs, pairs))
    }
}

/// What stood there before the first call.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Begun {
    /// [`SAMPLE_BEGUN_FORMAT`].
    pub format: String,
    pub inputs: Inputs,
    /// By graph the sha256 of the file that its call reads.
    pub dots: BTreeMap<String, String>,
}

/// The file that the call of `graph` reads.
fn dot_of_call(out: &Path, graph: &str) -> std::path::PathBuf {
    out.join("dots").join(graph).join(format!("{graph}.dot"))
}

/// Before the first call (module documentation): makes `dots/` in the folder `out`, which must not have one.
///
/// # Errors
///
/// [`JOIN_SAMPLE_NOT_COMPUTED`]: a file that cannot be read or written, a list or a table that is not of these graphs.
pub fn begin(files: &Files, out: &Path) -> Result<Begun, String> {
    let at = |path: &Path, r: std::io::Result<()>| r.map_err(|e| no(format!("{}: {e}", path.display())));
    let read_only = |path: &Path| {
        let mut p = std::fs::metadata(path)?.permissions();
        p.set_readonly(true);
        std::fs::set_permissions(path, p)
    };
    let dir = out.join("dots");
    at(&dir, std::fs::create_dir(&dir))?;
    let mut dots = BTreeMap::new();
    let (inputs, _) = files.hash(&mut |file, dot| {
        let path = dot_of_call(out, &file.graph);
        let own = path.parent().unwrap_or(&dir);
        at(own, std::fs::create_dir(own))?;
        at(&path, std::fs::write(&path, dot))?;
        for p in [path.as_path(), own] {
            at(p, read_only(p))?;
        }
        dots.insert(file.graph.clone(), sha256_hex(&read(&path)?));
        Ok(())
    })?;
    at(&dir, read_only(&dir))?;
    Ok(Begun { format: SAMPLE_BEGUN_FORMAT.to_owned(), inputs, dots })
}

/// The document (module documentation).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Computation {
    /// [`SAMPLE_COMPUTATION_FORMAT`].
    pub format: String,
    /// The full commit of the program that wrote this.
    pub tool_commit: String,
    /// sha256 of that program.
    pub program_sha256: String,
    /// The inputs, before the first call and after the last one.
    pub inputs: Inputs,
    /// Every drawn graph once, in the order of their names; one engine call computes one graph.
    pub graphs: Vec<ComputedGraph>,
}

/// A drawn graph on the final model.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ComputedGraph {
    /// The class.
    pub class: String,
    /// The graph.
    #[serde(rename = "final")]
    pub graph: String,
    /// sha256 of the file that its call reads, before the first call of all and after the last one.
    pub dot_sha256_before: String,
    pub dot_sha256_after: String,
    /// The code of the call that made the records.
    pub return_code: i32,
    /// Whether the step was interrupted after this call and before its records were put in place. They were then taken as
    /// the call left them, by the digest that it wrote itself, and nothing was computed again.
    pub taken_over: bool,
    /// The calls for this graph before that one, the first one first.
    pub earlier_calls: Vec<EarlierCall>,
    /// The finished records file of the graph, below the folder of the records on the final model.
    pub records: String,
    /// sha256 of that file.
    pub records_sha256: String,
}

/// A call for a graph that was computed again. None of them ended with 0 and finished its records: a graph has one call
/// that did.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EarlierCall {
    /// Its code. `None` (written as `null`, never left out): it left none, as a call that was killed.
    #[serde(deserialize_with = "Option::deserialize")]
    pub return_code: Option<i32>,
    /// Whether it wrote the digest of its records, as the engine does at its end.
    pub finished: bool,
    /// Always `false`: the records of the graph are byte for byte those of the call that counts.
    pub records_used: bool,
}

impl EarlierCall {
    /// Whether its records could count as well as those of the call that does.
    fn finishes(&self) -> bool {
        self.finished && self.return_code == Some(0)
    }
}

impl Computation {
    /// Reads a document and checks that it says of every graph what it exists for.
    ///
    /// # Errors
    ///
    /// [`JOIN_SAMPLE_NOT_COMPUTED`].
    pub fn read(bytes: &[u8]) -> Result<Self, String> {
        let c: Self = serde_json::from_slice(bytes).map_err(|e| no(format!("the document of the computation: {e}")))?;
        c.check()?;
        Ok(c)
    }

    fn check(&self) -> Result<(), String> {
        let i = &self.inputs;
        let digests = [&self.program_sha256, &i.pairs_sha256, &i.dots_tsv_sha256, &i.model_final_sha256, &i.settings_sha256, &i.engine_sha256];
        if self.format != SAMPLE_COMPUTATION_FORMAT || !digests.iter().all(|d| is_hex(d, 64)) || !is_hex(&i.engine_commit, 40) {
            return Err(no(format!("the document of the computation has the format {:?} and the inputs {i:?}", self.format)));
        }
        if self.graphs.is_empty() || !self.graphs.is_sorted_by(|x, y| x.graph < y.graph) {
            return Err(no("the graphs of the computation are none, or not each once in the order of their names"));
        }
        let twice = |g: &&ComputedGraph| g.earlier_calls.iter().any(|c| c.records_used || c.finishes());
        if let Some(g) = self.graphs.iter().find(twice) {
            return Err(no(format!("{} is claimed by two calls, the earlier ones are {:?}", g.graph, g.earlier_calls)));
        }
        if let Some(g) = self.graphs.iter().find(|g| g.records != records_of(&g.graph)) {
            return Err(no(format!("the records of {} are those of {:?}", g.graph, g.records)));
        }
        let whole = |g: &&ComputedGraph| {
            g.return_code == 0 && g.dot_sha256_before == g.dot_sha256_after && is_hex(&g.dot_sha256_after, 64) && is_hex(&g.records_sha256, 64)
        };
        match self.graphs.iter().find(|g| !whole(g)) {
            Some(g) => Err(no(format!("the call for {} ended with {}, its file had the digests {} and {}, its records {}", g.graph, g.return_code, g.dot_sha256_before, g.dot_sha256_after, g.records_sha256))),
            None => Ok(()),
        }
    }
}

/// The finished records file of a graph, below the folder of the records.
fn records_of(graph: &str) -> String {
    format!("{graph}/records.jsonl")
}

/// The code that a call left in its folder.
fn code_of(call: &Path) -> Option<i32> {
    std::fs::read_to_string(call.join("rc")).ok()?.trim().parse().ok()
}

/// Whether the journal of a call ends with the digest of its records.
fn finished(call: &Path) -> bool {
    let journal = std::fs::read_to_string(journal_path(&call.join("records.jsonl"))).unwrap_or_default();
    let last: Option<serde_json::Value> = journal.lines().last().and_then(|l| serde_json::from_str(l).ok());
    last.is_some_and(|l| l["event"] == "finished" && l[RECORDS_SHA256].as_str().is_some_and(|s| is_hex(s, 64)))
}

/// One graph after the last call.
fn computed(p: &Pair, out: &Path, before: Option<&String>, engine_commit: &str) -> Result<ComputedGraph, String> {
    let graph = &p.final_model;
    let not = |t: String| Err(format!("{graph}: {t}"));
    let work = out.join("work");
    let call = work.join(graph);
    let Some(return_code) = code_of(&call) else { return not("its call left no code".into()) };
    if return_code != 0 {
        return not(format!("its call ended with {return_code}"));
    }
    let tries = (1..).map(|n| work.join(format!("{graph}.try_{n}"))).take_while(|d| d.exists());
    let earlier_calls: Vec<_> = tries.map(|d| EarlierCall { return_code: code_of(&d), finished: finished(&d), records_used: false }).collect();
    if let Some(n) = earlier_calls.iter().position(EarlierCall::finishes) {
        return not(format!("it is claimed by two calls: try {} ended with 0 and finished its records too", n + 1));
    }
    let dot_sha256_after = sha256_hex(&read(&dot_of_call(out, graph))?);
    let Some(before) = before.filter(|b| **b == dot_sha256_after) else {
        return not(format!("its file has the sha256 {dot_sha256_after}, before the first call it was {before:?}"));
    };
    // the records as the call finished them, and the file that is compared: the same bytes
    let records = records_of(graph);
    let mut sha256 = Vec::new();
    for file in [call.join("records.jsonl"), out.join("final").join(&records)] {
        let r = read_records_file(&file).map_err(|e| format!("{graph}: {e}"))?;
        let [(_, record)] = &r.records[..] else { return not(format!("{} has {} records", file.display(), r.records.len())) };
        if record["id"] != **graph || record["gammaloop_id"] != *engine_commit {
            return not(format!("{} has a record of {} by the engine {}", file.display(), record["id"], record["gammaloop_id"]));
        }
        sha256.push(r.sha256);
    }
    if sha256[0] != sha256[1] {
        return not(format!("its call finished the records {}, the file to compare is {}", sha256[0], sha256[1]));
    }
    Ok(ComputedGraph {
        class: p.class.clone(),
        graph: graph.clone(),
        dot_sha256_before: before.clone(),
        dot_sha256_after,
        return_code,
        taken_over: call.join("taken_over").exists(),
        earlier_calls,
        records,
        records_sha256: sha256.swap_remove(0),
    })
}

/// After the last call (module documentation). `begun`: what [`begin`] returned; `tool_commit` and `program_sha256`: of the
/// calling program.
///
/// # Errors
///
/// [`JOIN_SAMPLE_NOT_COMPUTED`]: a file that changed since [`begin`]; the number of the graphs without the finished records
/// of a call that ended with 0, and the first of them.
pub fn end(files: &Files, out: &Path, begun: &Begun, tool_commit: &str, program_sha256: &str) -> Result<Computation, String> {
    let (inputs, mut pairs) = files.hash(&mut |_, _| Ok(()))?;
    if begun.format != SAMPLE_BEGUN_FORMAT || begun.inputs != inputs {
        return Err(no(format!("the inputs are {inputs:?}, before the first call they were {:?}", begun.inputs)));
    }
    pairs.sort_by(|x, y| x.final_model.cmp(&y.final_model));
    let (mut graphs, mut against) = (Vec::new(), Vec::new());
    for p in &pairs {
        match computed(p, out, begun.dots.get(&p.final_model), files.engine_commit) {
            Ok(g) => graphs.push(g),
            Err(why) => against.push(why),
        }
    }
    if !against.is_empty() {
        return Err(no(format!("{} of {} graphs are not computed: {}", against.len(), pairs.len(), against[..against.len().min(5)].join("; "))));
    }
    let c = Computation {
        format: SAMPLE_COMPUTATION_FORMAT.to_owned(),
        tool_commit: tool_commit.to_owned(),
        program_sha256: program_sha256.to_owned(),
        inputs,
        graphs,
    };
    c.check()?;
    Ok(c)
}
