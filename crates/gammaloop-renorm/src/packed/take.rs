//! The way back from a cluster: the raw attempts of `g5job` in place of an engine session here.
//!
//! `g5job` computes and stores, it judges nothing. Its store holds per unit one or more archives with a side file each,
//!
//! ```text
//! STORE/out/<first 16 of the kit's sha256>/<class>/c<chunk>.<job>.tar.zst        and beside it  <name>.json
//!   <graph>/<attempt>/{graph.dot, commands.toml, engine.log, records.jsonl, records.jsonl.journal, writer_receipts.jsonl}
//!   unit.jsonl       the unit with its kit, chunk and inputs, then a line per graph with its attempts
//! ```
//!
//! and this module makes of them what a session gives ([`Taken`]). Everything after it is the ordinary path of a unit.
//! Nothing an archive says of itself is believed where a sealed file here says the same:
//! - the kit by its list SEALED, whose sha256 the run states; its chunk table and the seal named in it are those of the
//!   run's index (of a cut index: those it was cut from); what computes a value (engine, model, settings, options,
//!   environment) is compared by the route ([`Route::check_kit`](super::unit::Route::check_kit));
//! - an archive by the size and sha256 of its side file. One without a true side file is not complete: it is not read,
//!   and it is named. A complete archive with another kit, chunk, ghost number, input, DOT file or command text than it
//!   must have is refused with its unit;
//! - the DOT file of every attempt byte for byte against the sealed chunk.
//!
//! A job that ends early stores its units as they are: such an archive says it is not `whole`, and graphs of it may have
//! no process. It counts for the graphs it has finished. An attempt of which `g5job` could not store every file names
//! what is missing (`faults`); it never gives a result, whatever else of it is there.
//!
//! THE RULE for the result of a graph: an attempt counts when the engine sealed it (the route's own completion check, the
//! same as for a session's run), whatever its process did afterwards. Of the attempts that count, in the order (archive
//! by name, attempt), the first is the result; every further one is compared with it ([`Repeat`]). A graph without one is
//! open with the reason of its last attempt. An attempt that does not count goes into the pack's member `void`. Archives
//! with the same bytes are one publication under several names: they are read once, and each name is kept.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use serde::Deserialize;
use serde_json::{Value, json};

use super::container::{GraphState, Pack, decompress_all};
use super::flags::{Count, Flags, State};
use super::seal::{SealedChunk, sealed_chunks};
use super::second_value::{Log, RunOf, end_fault, journal_fault, sealed_with_a_value, second_value};
use super::session::{Ended, Engine, Event, Outcome, Run, Seal, Used, Why, warning_kinds};
use super::source::{ChunkGraph, ExternalSpace, Index, parallel, tar_members};
use super::unit::{PackedPayload, RECEIPTS_FILE};
use crate::fsutil::sha256_hex;

/// The run input that names the attempts: a JSON file [`Where`]. Without it a run computes its units itself.
pub const ATTEMPTS_INPUT: &str = "attempts";
/// [`Attempts::not_home`] of a run with these inputs ([`crate::backend::Backend::not_home`]).
pub fn not_home(inputs: &BTreeMap<String, PathBuf>, index: &Index) -> Result<BTreeMap<String, String>> {
    let path = inputs.get(ATTEMPTS_INPUT).ok_or_else(|| no("NoAttempts", format!("holds.attempts_arrive without the run input {ATTEMPTS_INPUT}")))?;
    Attempts::open(path, index)?.not_home(index)
}

/// The formats of an archive's unit file and side file, which go together. The acceptance sample of the engine has the
/// first; it does not know `whole` and `faults`: every unit was whole, and an unreadable file ended the job.
const FORMATS: [(&str, &str); 2] = [("g5job.unit/1", "g5job.side/1"), ("g5job.unit/2", "g5job.side/2")];
/// The name under which a unit file lists the generator's seal beside the files of the kit.
const SEAL_NAME: &str = "seal of the graphs";
/// The text `g5job` puts where it cut an engine log.
const LOG_CUT: &str = "[g5job: ";
/// The exit code of the engine's own wall limit.
const WALL_LIMIT_EXIT: i32 = 124;

/// The content of the input [`ATTEMPTS_INPUT`].
#[derive(Debug, Clone, serde::Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Where {
    /// The folder that holds `out/`.
    pub store: PathBuf,
    /// The kit, or what is needed of it: SEALED and `in/`.
    pub kit: PathBuf,
    /// The sha256 of SEALED.
    pub sealed_sha256: String,
}

/// What the cluster computed with, every file by its sealed sha256.
#[derive(Debug, Clone, PartialEq)]
pub struct Kit {
    pub sha256: String,
    /// The files of the kit: relative path -> sha256.
    pub files: BTreeMap<String, String>,
    /// The environment of every process, beside HOME, TMPDIR and the licence.
    pub env: BTreeMap<String, String>,
    /// The settings and the model of the command text, as paths in the kit.
    pub settings: String,
    pub model: String,
    /// The engine's options of the command text, without paths, external space and wall limit.
    pub options: Vec<String>,
    command: String,
    /// The seal the chunk table names.
    seal_sha256: String,
    /// class -> the rows of its chunks.
    chunks: BTreeMap<String, Vec<SealedChunk>>,
}

fn no(name: &str, detail: impl std::fmt::Display) -> eyre::Report {
    eyre!("REFUSED [{name}] {detail}")
}

pub(super) fn is_sha256(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'))
}

impl Kit {
    /// Reads the parts of the kit that are texts, each against SEALED.
    pub fn open(dir: &Path, sealed_sha256: &str) -> Result<Kit> {
        let sealed = std::fs::read(dir.join("SEALED")).wrap_err_with(|| format!("the kit {}", dir.display()))?;
        if sha256_hex(&sealed) != sealed_sha256 {
            return Err(no("OtherKit", format!("SEALED of {} has the sha256 {}, not {sealed_sha256}", dir.display(), sha256_hex(&sealed))));
        }
        let mut files = BTreeMap::new();
        for l in std::str::from_utf8(&sealed)?.lines() {
            let (sha256, name) = l.split_once("  ").filter(|(s, _)| is_sha256(s)).ok_or_else(|| no("OtherKit", format!("SEALED: the line {l:?}")))?;
            if files.insert(name.to_owned(), sha256.to_owned()).is_some() {
                return Err(no("OtherKit", format!("SEALED names {name} twice")));
            }
        }
        let text = |name: &str| -> Result<String> {
            let bytes = std::fs::read(dir.join(name)).wrap_err_with(|| format!("{name} of the kit"))?;
            if files.get(name) != Some(&sha256_hex(&bytes)) {
                return Err(no("OtherKit", format!("{name} is not the file SEALED names")));
            }
            Ok(String::from_utf8(bytes)?)
        };
        let mut env = BTreeMap::new();
        for l in text("in/env.txt")?.lines().filter(|l| !l.is_empty() && !l.starts_with('#')) {
            let (k, v) = l.split_once('=').ok_or_else(|| no("OtherKit", format!("env.txt: the line {l:?}")))?;
            if env.insert(k.to_owned(), v.to_owned()).is_some() {
                return Err(no("OtherKit", format!("env.txt names {k} twice")));
            }
        }
        let command = text("in/commands.txt")?;
        let (settings, model, options) = said(&command)?;
        let table = files.get("in/chunks.tsv").ok_or_else(|| no("OtherKit", "the kit has no in/chunks.tsv"))?;
        let (seal_sha256, chunks) = sealed_chunks(&dir.join("in/chunks.tsv"), table)?;
        Ok(Kit { sha256: sealed_sha256.to_owned(), files, env, settings, model, options, command, seal_sha256, chunks })
    }

    /// The sha256 of a file of the kit.
    pub fn file(&self, name: &str) -> Result<&str> {
        self.files.get(name).map(String::as_str).ok_or_else(|| no("OtherKit", format!("the kit has no {name}")))
    }

    /// What a pack read from archives made with this kit says of its source, by the keys of its `usage.attempts`.
    pub fn source(&self) -> Result<[(&'static str, &str); 3]> {
        Ok([("kit_sha256", &self.sha256), ("seal_sha256", &self.seal_sha256), ("chunk_table_sha256", self.file("in/chunks.tsv")?)])
    }

    /// The command text of one attempt, as `g5job` fills it in.
    fn command_text(&self, kit: &str, run: &str, wall_s: u64, space: ExternalSpace) -> String {
        let space = match space {
            ExternalSpace::DDimensional => String::new(),
            s @ ExternalSpace::FourDimensional => format!(" --external-space {}", s.option()),
        };
        self.command.replace("@KIT@", kit).replace("@RUN@", run).replace("@WALL@", &wall_s.to_string()).replace("@SPACE@", &space)
    }
}

/// The settings, the model and the engine's options that the kit's command text names. It must be the five commands of
/// one graph and nothing else: whatever this does not know could change a value.
fn said(command: &str) -> Result<(String, String, Vec<String>)> {
    let bad = |why: &str| no("OtherCommand", format!("the kit's command text: {why}"));
    let doc: toml::Table = toml::from_str(command).map_err(|e| bad(&e.to_string()))?;
    let lines: Vec<&str> = match (doc.len(), doc.get("commands").and_then(toml::Value::as_array)) {
        (1, Some(a)) => a.iter().map(|c| c.as_str().ok_or_else(|| bad("a command that is no text"))).collect::<Result<_>>()?,
        _ => return Err(bad("not a list `commands` alone")),
    };
    let [settings, model, import, renormalize, "quit"] = lines[..] else { return Err(bad("not five commands with `quit` at the end")) };
    let in_kit = |line: &str, head: &str| line.strip_prefix(head).and_then(|r| r.strip_prefix(" @KIT@/")).map(str::to_owned);
    let settings = in_kit(settings, "set global file").ok_or_else(|| bad("the settings"))?;
    let model = in_kit(model, "import model").ok_or_else(|| bad("the model"))?;
    let group = import
        .strip_prefix("import graphs @RUN@/dots -p ")
        .and_then(|r| r.split_once(" -i "))
        .filter(|(p, i)| p == i && !p.contains(' '))
        .map(|(p, _)| p)
        .ok_or_else(|| bad("the import of the graph"))?;
    let mut options = renormalize
        .strip_prefix(&format!("renormalize -p {group} -i {group} --records @RUN@/out/records.jsonl"))
        .ok_or_else(|| bad("the renormalize command"))?
        .to_owned();
    // the external space and the wall limit, each once, are the unit's and the attempt's
    for of_the_attempt in ["@SPACE@", " --wall-limit @WALL@"] {
        if options.matches(of_the_attempt).count() != 1 {
            return Err(bad(&format!("the renormalize command has not one{of_the_attempt}")));
        }
        options = options.replace(of_the_attempt, "");
    }
    if [&settings, &model].iter().any(|s| s.contains(['@', ' '])) || options.contains('@') || options.starts_with(|c| c != ' ') {
        return Err(bad("an unknown @, or a space missing or too many"));
    }
    Ok((settings, model, options.split_whitespace().map(str::to_owned).collect()))
}

#[derive(Debug, Deserialize)]
struct Side {
    format: String,
    kit: String,
    unit: String,
    archive: String,
    bytes: u64,
    sha256: String,
    graphs: usize,
    ended_0: usize,
    whole: Option<bool>,
}

/// The first line of `unit.jsonl`.
#[derive(Debug, Deserialize)]
struct Head {
    format: String,
    kit: String,
    unit: String,
    chunk_sha256: String,
    ghost: bool,
    inputs: BTreeMap<String, String>,
    job: String,
    who: Value,
    began: String,
    ended: String,
    graphs: usize,
    ended_0: Option<usize>,
    whole: Option<bool>,
}

/// Its other lines.
#[derive(Debug, Deserialize)]
struct GraphLine {
    graph: String,
    dot_sha256: String,
    attempts: Vec<Try>,
}

impl GraphLine {
    /// Whether one of its processes ended with 0 and could be stored, as `g5job` counts it.
    fn ended_0(&self) -> bool {
        self.attempts.iter().any(|t| t.code == Some(0) && !t.faulty())
    }
}

/// One process of the engine.
#[derive(Debug, Clone, Deserialize)]
struct Try {
    attempt: u32,
    began: String,
    wall_limit_s: u64,
    guard_mb: u64,
    code: Option<i32>,
    signal: Option<i32>,
    /// `wall`, `guard`, `memory` (that of the job), `stop` (the end of the job), `outside`, or nothing: it ended by itself.
    ended_by: String,
    wall_s: f64,
    cpu_s: f64,
    /// The peak as the kernel gives it at the end, and the largest that was seen while it ran.
    peak_mb: f64,
    seen_mb: f64,
    dir: String,
    /// What could not be stored of it, or is not what was meant for the engine.
    faults: Option<Vec<String>>,
    /// What the engine left beside files.
    left_out: Option<Vec<String>>,
    /// What was cut out of its log.
    log_cut: Option<Value>,
}

impl Try {
    fn faulty(&self) -> bool {
        self.faults.as_ref().is_some_and(|f| !f.is_empty())
    }

    fn peak(&self) -> f64 {
        self.peak_mb.max(self.seen_mb)
    }

    /// What is known of its log: one that is cut says so itself, or its line does.
    fn log(&self, log: Option<&[u8]>) -> Log {
        match log {
            None => Log::NotRead,
            Some(log) if self.log_cut.is_some() || log.windows(LOG_CUT.len()).any(|w| w == LOG_CUT.as_bytes()) => Log::Cut,
            Some(_) => Log::Read,
        }
    }
}

/// A complete archive, its content checked against the kit.
struct Archive {
    name: String,
    side: Side,
    head: Head,
    graphs: BTreeMap<String, GraphLine>,
    files: BTreeMap<String, Vec<u8>>,
    /// What the engine left that nothing here reads: `<graph>/<attempt>/<name>`.
    other_files: Vec<String>,
}

/// The files of an attempt; the first three are there unless its faults say otherwise.
const FILES: [&str; 6] = ["graph.dot", "commands.toml", "engine.log", "records.jsonl", "records.jsonl.journal", RECEIPTS_FILE];

impl Archive {
    fn host(&self) -> &str {
        self.head.who["host"].as_str().unwrap_or("?")
    }

    /// The side file, by which alone an archive is complete; or why it is not.
    fn side(kit: &Kit, dir: &Path, name: &str, class: &str, chunk: usize) -> Result<Result<Side, String>> {
        let side: Side = match std::fs::read(dir.join(format!("{name}.json"))) {
            Ok(b) => match serde_json::from_slice(&b) {
                Ok(s) => s,
                Err(e) => return Ok(Err(format!("its side file: {e}"))),
            },
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(Err("no side file".into())),
            Err(e) => return Err(e).wrap_err_with(|| format!("the side file of {name}")),
        };
        let unit = format!("{class}#{chunk}");
        if !FORMATS.iter().any(|(_, s)| *s == side.format) {
            return Ok(Err(format!("its side file has the format {}, known are {FORMATS:?}", side.format)));
        }
        for (what, is, must) in [("kit", &side.kit, kit.sha256.as_str()), ("unit", &side.unit, &unit), ("archive", &side.archive, name)] {
            if is != must {
                return Ok(Err(format!("its side file says {what} {is}, not {must}")));
            }
        }
        Ok(Ok(side))
    }

    /// The side file of a complete archive and its files as one tar; or why it is not complete.
    fn read(kit: &Kit, dir: &Path, name: &str, class: &str, chunk: usize) -> Result<Result<(Side, Vec<u8>), String>> {
        let side = match Archive::side(kit, dir, name, class, chunk)? {
            Ok(side) => side,
            Err(why) => return Ok(Err(why)),
        };
        let bytes = std::fs::read(dir.join(name)).wrap_err_with(|| name.to_owned())?;
        if side.bytes != bytes.len() as u64 || side.sha256 != sha256_hex(&bytes) {
            return Ok(Err(format!("{} bytes of sha256 {}, its side file says {} and {}", bytes.len(), sha256_hex(&bytes), side.bytes, side.sha256)));
        }
        Ok(Ok((side, decompress_all(&bytes).wrap_err_with(|| name.to_owned())?)))
    }

    /// Whether the text of its unit file names one of `ids`; no other file is copied.
    fn names_one(tar: &[u8], ids: &BTreeSet<&str>) -> Result<bool> {
        for entry in tar::Archive::new(std::io::Cursor::new(tar)).entries_with_seek()? {
            let mut entry = entry?;
            if entry.path()?.to_str() == Some("unit.jsonl") {
                let mut text = String::new();
                std::io::Read::read_to_string(&mut entry, &mut text)?;
                return Ok(ids.iter().any(|id| text.contains(&format!("\"{id}\""))));
            }
        }
        Err(no("OtherArchive", "no unit.jsonl"))
    }

    fn content(kit: &Kit, side: Side, tar: &[u8], class: &str, chunk: usize, space: ExternalSpace) -> Result<Archive> {
        let at = format!("the archive {} of {class}#{chunk}", side.archive);
        Archive::checked(kit, side, tar, class, chunk, space).wrap_err(at)
    }

    fn checked(kit: &Kit, side: Side, tar: &[u8], class: &str, chunk: usize, space: ExternalSpace) -> Result<Archive> {
        let mut files = BTreeMap::new();
        for (name, body) in tar_members(tar)? {
            if files.insert(name.clone(), body).is_some() {
                return Err(no("OtherArchive", format!("{name} stands twice")));
            }
        }
        let unit = files.remove("unit.jsonl").ok_or_else(|| no("OtherArchive", "no unit.jsonl"))?;
        let unit = String::from_utf8(unit)?;
        let (first, rest) = unit.split_once('\n').ok_or_else(|| no("OtherArchive", "unit.jsonl is empty"))?;
        let head: Head = serde_json::from_str(first).wrap_err("unit.jsonl")?;
        let sealed = kit.chunks.get(class).and_then(|c| c.get(chunk)).ok_or_else(|| no("OtherChunkTable", format!("no chunk {chunk} of {class}")))?;
        let mut inputs: BTreeMap<String, String> =
            kit.files.iter().filter(|(n, _)| n.starts_with("bin/") || n.starts_with("in/")).map(|(n, s)| (n.clone(), s.clone())).collect();
        inputs.insert(SEAL_NAME.to_owned(), kit.seal_sha256.clone());
        let ghost = space == ExternalSpace::FourDimensional;
        let whole = head.whole.unwrap_or(true);
        let differs: Vec<&str> = [
            ("format", FORMATS.contains(&(head.format.as_str(), side.format.as_str()))),
            ("whole", head.whole == side.whole && head.whole.is_some() == (head.format != FORMATS[0].0)),
            ("kit", head.kit == kit.sha256),
            ("unit", head.unit == side.unit),
            ("chunk_sha256", head.chunk_sha256 == sealed.sha256),
            ("ghost number", head.ghost == ghost),
            ("inputs", head.inputs == inputs),
        ]
        .into_iter()
        .filter(|(_, same)| !same)
        .map(|(what, _)| what)
        .collect();
        if !differs.is_empty() {
            return Err(no("OtherArchive", format!("its unit file has another {}", differs.join(", "))));
        }
        let mut graphs = BTreeMap::new();
        for l in rest.lines() {
            let g: GraphLine = serde_json::from_str(l).wrap_err("unit.jsonl")?;
            if g.attempts.is_empty() && whole || g.attempts.iter().zip(1u32..).any(|(a, n)| a.attempt != n) {
                return Err(no("OtherArchive", format!("the attempts of {} are not 1, 2, ...", g.graph)));
            }
            if g.attempts.iter().any(|a| a.faults.is_some() != head.whole.is_some()) {
                return Err(no("OtherArchive", format!("an attempt of {} does not say its faults", g.graph)));
            }
            if let Some(g) = graphs.insert(g.graph.clone(), g) {
                return Err(no("OtherArchive", format!("graph {} stands twice", g.graph)));
            }
        }
        if graphs.len() != head.graphs {
            return Err(no("OtherArchive", format!("{} graphs, its first line says {}", graphs.len(), head.graphs)));
        }
        let ended_0 = graphs.values().filter(|g| g.ended_0()).count();
        if (side.graphs, side.ended_0) != (graphs.len(), ended_0) || head.ended_0.is_some_and(|n| n != ended_0) {
            return Err(no(
                "OtherArchive",
                format!("{ended_0} of {} graphs ended with 0, its first line says {:?}, its side file {} of {}", graphs.len(), head.ended_0, side.ended_0, side.graphs),
            ));
        }
        let kit_dir = head.who["kit_dir"].as_str().ok_or_else(|| no("OtherArchive", "no kit_dir"))?;
        let mut bases = BTreeSet::new();
        for g in graphs.values() {
            for a in &g.attempts {
                let base = format!("{}/{}", g.graph, a.attempt);
                bases.insert(base.clone());
                if a.faulty() {
                    continue;
                }
                let file = |f: &str| files.get(&format!("{base}/{f}"));
                let (Some(dot), Some(text), Some(_)) = (file(FILES[0]), file(FILES[1]), file(FILES[2])) else {
                    return Err(no("OtherArchive", format!("{base} has not its DOT file, command text and log")));
                };
                if sha256_hex(dot) != g.dot_sha256 {
                    return Err(no("OtherDot", format!("{base}: the DOT file is not the one its line names")));
                }
                if *text != kit.command_text(kit_dir, &a.dir, a.wall_limit_s, space).as_bytes() {
                    return Err(no("OtherCommand", format!("{base}: its command text is not the kit's")));
                }
            }
        }
        let (mut stray, mut other_files) = (Vec::new(), Vec::new());
        for name in files.keys() {
            match name.rsplit_once('/') {
                Some((base, file)) if bases.contains(base) => {
                    if !FILES.contains(&file) {
                        other_files.push(name.clone());
                    }
                }
                _ => stray.push(name),
            }
        }
        if !stray.is_empty() {
            stray.truncate(5);
            return Err(no("OtherArchive", format!("files of no attempt: {stray:?}")));
        }
        for g in graphs.values() {
            let left = |a: &Try| a.left_out.iter().flatten().map(|f| format!("{}/{}/{f}", g.graph, a.attempt)).collect::<Vec<_>>();
            other_files.extend(g.attempts.iter().flat_map(left));
        }
        Ok(Archive { name: side.archive.clone(), side, head, graphs, files, other_files })
    }
}

/// A further sealed attempt of a graph that has its result.
#[derive(Debug, Clone, PartialEq)]
pub struct Repeat {
    /// The graph's place in the unit.
    pub graph: usize,
    /// Archive and attempt of the result and of this one.
    pub first: String,
    pub other: String,
    pub state: GraphState,
    pub detail: String,
    /// The folder of this run; that of the result is in its outcome.
    pub run: PathBuf,
}

/// The numbers of [`Attempts::survey`].
#[derive(Debug, Default, serde::Serialize)]
struct Survey {
    /// Complete archives as sealed, each publication once, and units with at least one.
    archives: usize,
    units: usize,
    bytes: u64,
    graphs: usize,
    /// Graphs with a process that ended with 0 (whether they have a value the record says).
    graphs_ended_0: usize,
    /// Graphs whose job ended before their first process.
    graphs_not_begun: usize,
    /// How the processes ended.
    ends: BTreeMap<String, usize>,
    /// Files by name.
    files: BTreeMap<String, usize>,
    /// Archives by machine.
    hosts: BTreeMap<String, usize>,
    logs_cut: usize,
    cpu_s: f64,
    peak_mb: f64,
    /// The graphs that need a second value, a run of the graph alone, before their class passes, with the reason
    /// ([`super::second_value`], [`super::unit::AGAIN_INPUT`]), and how many of them came home with two values or more.
    compute_again: BTreeMap<String, String>,
    graphs_with_two_values: usize,
    /// Archives with the bytes of another one of their unit: the same publication under another name.
    same_publication: Vec<String>,
    not_complete: Vec<String>,
    /// Archives of a job that ended early, or with something unreadable.
    not_whole: Vec<String>,
    /// Attempts that could not be stored whole, with what is missing.
    faults: Vec<String>,
    /// What the engine left that nothing here reads.
    other_files: Vec<String>,
    refused: Vec<String>,
    /// What the records say of a logarithm or the auxiliary mass left in them, by class; then by name: the records that
    /// stop their class, the graphs with retained groups by their state, those with a flag at an element that no groups
    /// explain, and the records that are no JSON.
    flags: BTreeMap<String, Count>,
    class_stops: Vec<String>,
    held: BTreeMap<State, BTreeSet<String>>,
    element_not_explained: BTreeSet<String>,
    records_not_read: Vec<String>,
}

/// What the archives give a unit.
#[derive(Debug)]
pub struct Taken {
    pub ended: Ended,
    pub events: Vec<Event>,
    pub repeats: Vec<Repeat>,
    /// Where everything comes from: kit, seal, chunk table, archives, and what was not complete or cut.
    pub source: Value,
}

/// The attempts a run takes its records from.
pub struct Attempts {
    store: PathBuf,
    pub kit: Kit,
    /// The run's units are the generator's chunks (no cut index): an archive then belongs to one unit.
    whole: bool,
}

impl Attempts {
    /// Opens what the input file `path` names, for a run over `index`.
    pub fn open(path: &Path, index: &Index) -> Result<Attempts> {
        let from: Where = serde_json::from_slice(&std::fs::read(path)?).wrap_err_with(|| path.display().to_string())?;
        let kit = Kit::open(&from.kit, &from.sealed_sha256)?;
        let [seal, table] = index.origin();
        if kit.seal_sha256 != seal || kit.file("in/chunks.tsv")? != table {
            return Err(no(
                "OtherChunkTable",
                format!("the kit has the seal {} and the table {}, the index {seal} and {table}", kit.seal_sha256, kit.file("in/chunks.tsv")?),
            ));
        }
        Ok(Attempts { store: from.store, kit, whole: index.cut_from.is_none() })
    }

    /// The complete archives of the unit `p`, whose graphs are `own`, by name, and what is wrong with the others. Of a cut
    /// index a unit's graphs may stand in any archive of the class: of those it takes the ones that name one of `own`, and
    /// keeps of them the files of `own` alone. A class has more archives than a host holds in its memory.
    fn archives(&self, p: &PackedPayload, own: &BTreeSet<&str>) -> Result<(Vec<Archive>, Vec<String>)> {
        let (mut complete, mut not) = (Vec::new(), Vec::new());
        for (name, chunk) in self.names(&p.class)?.into_iter().filter(|(_, k)| !self.whole || *k == p.chunk) {
            let (side, tar) = match Archive::read(&self.kit, &self.dir(&p.class), &name, &p.class, chunk)? {
                Ok(a) => a,
                Err(why) => {
                    not.push(format!("{name}: {why}"));
                    continue;
                }
            };
            if self.whole || Archive::names_one(&tar, own).wrap_err_with(|| name.clone())? {
                let mut a = Archive::content(&self.kit, side, &tar, &p.class, chunk, p.external_space)?;
                if !self.whole {
                    a.files.retain(|file, _| file.split_once('/').is_some_and(|(id, _)| own.contains(id)));
                }
                complete.push(a);
            }
        }
        Ok((complete, not))
    }

    /// The units of the generator's chunks that have no archive with every graph ended with 0, each with what there is:
    /// more may come from the cluster ([`crate::config::HoldsSection::attempts_arrive`]). Side files alone are read.
    pub fn not_home(&self, index: &Index) -> Result<BTreeMap<String, String>> {
        if !self.whole {
            return Err(no("CutIndex", "holds.attempts_arrive: in a cut index no archive belongs to one unit"));
        }
        let mut left = BTreeMap::new();
        for (class, units) in &index.units {
            let mut there: BTreeMap<usize, Vec<String>> = BTreeMap::new();
            let mut home = BTreeSet::new();
            for (name, chunk) in self.names(class)? {
                let graphs = index.unit(class, chunk)?.1.graphs;
                match Archive::side(&self.kit, &self.dir(class), &name, class, chunk)? {
                    Ok(s) if s.whole != Some(false) && (s.graphs, s.ended_0) == (graphs, graphs) => {
                        home.insert(chunk);
                    }
                    Ok(s) => there.entry(chunk).or_default().push(format!("{name}: {} of {graphs} graphs ended with 0", s.ended_0)),
                    Err(why) => there.entry(chunk).or_default().push(format!("{name}: {why}")),
                }
            }
            for u in units.iter().filter(|u| !home.contains(&u.unit)) {
                let why = there.get(&u.unit).map_or_else(|| "no archive".to_owned(), |w| w.join("; "));
                left.insert(format!("{class}#{}", u.unit), why);
            }
        }
        Ok(left)
    }

    fn dir(&self, class: &str) -> PathBuf {
        self.store.join("out").join(&self.kit.sha256[..16]).join(class)
    }

    /// The names of the archives of a class, sorted, with their chunks.
    fn names(&self, class: &str) -> Result<Vec<(String, usize)>> {
        let dir = self.dir(class);
        let mut names: Vec<(String, usize)> = Vec::new();
        let there = match std::fs::read_dir(&dir) {
            // a store without this class is not a host without a store
            Err(e) if e.kind() == std::io::ErrorKind::NotFound && self.store.join("out").is_dir() => return Ok(names),
            r => r.wrap_err_with(|| dir.display().to_string())?,
        };
        for e in there {
            let name = e?.file_name().into_string().map_err(|n| eyre!("a file name that is not UTF-8: {n:?}"))?;
            let chunk = name.strip_suffix(".tar.zst").and_then(|n| n.strip_prefix('c')).and_then(|n| n.split('.').next()?.parse().ok());
            // left-overs of a killed start begin with a point; a side file belongs to its archive
            if let Some(k) = chunk {
                names.push((name, k));
            }
        }
        names.sort();
        Ok(names)
    }

    /// What the store holds of a whole index: every archive read and checked as [`Attempts::take`] does it, its DOT files
    /// against the sealed chunks, except for the records and journals, which only the engine's own reader can judge. Of
    /// the records it reads what the engine left in them ([`Flags`]), of every attempt; those with retained groups are
    /// copied to `with_groups/<class>.jsonl`.
    ///
    /// # Errors
    ///
    /// A cut index; a store or an index that cannot be read. An archive that is refused is no error here: it is named.
    pub fn survey(&self, index: &Index, with_groups: Option<&Path>, threads: usize) -> Result<Value> {
        if !self.whole {
            return Err(no("CutIndex", "a store is compared with the index of the sealed chunks"));
        }
        let classes: Vec<&String> = index.classes.keys().collect();
        let found = parallel(&classes, threads, |class| self.survey_class(index, class, with_groups).wrap_err_with(|| format!("class {class}")))?;
        let mut all = Survey::default();
        for s in found {
            all.archives += s.archives;
            all.bytes += s.bytes;
            all.units += s.units;
            all.graphs += s.graphs;
            all.graphs_ended_0 += s.graphs_ended_0;
            all.graphs_not_begun += s.graphs_not_begun;
            all.logs_cut += s.logs_cut;
            all.cpu_s += s.cpu_s;
            all.peak_mb = all.peak_mb.max(s.peak_mb);
            all.compute_again.extend(s.compute_again);
            all.graphs_with_two_values += s.graphs_with_two_values;
            all.same_publication.extend(s.same_publication);
            all.not_complete.extend(s.not_complete);
            all.not_whole.extend(s.not_whole);
            all.faults.extend(s.faults);
            all.other_files.extend(s.other_files);
            all.refused.extend(s.refused);
            all.flags.extend(s.flags);
            all.class_stops.extend(s.class_stops);
            for (state, graphs) in s.held {
                all.held.entry(state).or_default().extend(graphs);
            }
            all.element_not_explained.extend(s.element_not_explained);
            all.records_not_read.extend(s.records_not_read);
            for (into, from) in [(&mut all.ends, s.ends), (&mut all.hosts, s.hosts), (&mut all.files, s.files)] {
                for (k, n) in from {
                    *into.entry(k).or_default() += n;
                }
            }
        }
        let units: usize = index.units.values().map(Vec::len).sum();
        Ok(json!({"kit_sha256": self.kit.sha256, "seal_sha256": self.kit.seal_sha256, "options": self.kit.options, "env": self.kit.env,
            "units_of_the_index": units, "found": all}))
    }

    /// The archives in which the store and the packs of `run` differ: a complete one that came after its unit was read,
    /// and one a pack names that is not there with the same bytes. Side files and packs are read, no archive.
    ///
    /// # Errors
    ///
    /// A cut index; a store or a pack that cannot be read; a pack made without archives.
    pub fn unread(&self, index: &Index, run: &Path, threads: usize) -> Result<Value> {
        if !self.whole {
            return Err(no("CutIndex", "a store is compared with the run over the sealed chunks"));
        }
        let classes: Vec<&String> = index.units.keys().collect();
        let found = parallel(&classes, threads, |class| {
            let mut there: BTreeMap<usize, BTreeMap<String, String>> = BTreeMap::new();
            for (name, chunk) in self.names(class)? {
                if let Ok(side) = Archive::side(&self.kit, &self.dir(class), &name, class, chunk)? {
                    there.entry(chunk).or_default().insert(name, side.sha256);
                }
            }
            let (mut packs, mut waiting, mut differ) = (0, 0, Vec::new());
            for u in &index.units[*class] {
                let stored = there.remove(&u.unit).unwrap_or_default();
                let path = run.join(format!("packs/{class}/c{}.pack.zst", u.unit));
                if !path.exists() {
                    waiting += usize::from(!stored.is_empty());
                    continue;
                }
                packs += 1;
                let usage: Value = serde_json::from_slice(Pack::read(&path)?.member("usage"))?;
                let named = usage["attempts"]["archives"].as_array().ok_or_else(|| no("NoAttempts", format!("{} was not made from archives", path.display())))?;
                let read: BTreeMap<String, String> =
                    named.iter().filter_map(|a| Some((a["name"].as_str()?.to_owned(), a["sha256"].as_str()?.to_owned()))).collect();
                let not_in = |a: &BTreeMap<String, String>, b: &BTreeMap<String, String>| a.iter().filter(|(n, s)| b.get(*n) != Some(s)).map(|(n, _)| n.clone()).collect::<Vec<_>>();
                differ.extend(not_in(&stored, &read).into_iter().map(|n| format!("{class}/{n}: its unit was read without it")));
                differ.extend(not_in(&read, &stored).into_iter().map(|n| format!("{class}/{n}: read, and not in the store as it was")));
            }
            Ok((packs, waiting, differ))
        })?;
        let (packs, waiting) = found.iter().fold((0usize, 0usize), |(p, w), f| (p + f.0, w + f.1));
        let differ: Vec<String> = found.into_iter().flat_map(|f| f.2).collect();
        Ok(json!({"kit_sha256": self.kit.sha256, "packs": packs, "units_with_archives_and_no_pack": waiting, "differ": differ}))
    }

    fn survey_class(&self, index: &Index, class: &str, with_groups: Option<&Path>) -> Result<Survey> {
        let mut s = Survey::default();
        let (mut flags, mut groups) = (Count::default(), Vec::new());
        // the sealed DOT texts of one chunk at a time: those of a store are more than a host holds beside its work
        let (mut read, mut sealed) = (None, BTreeMap::new());
        let mut names = self.names(class)?;
        names.sort_by_key(|(_, chunk)| *chunk);
        let mut runs: BTreeMap<String, Vec<RunOf>> = BTreeMap::new();
        // the publications by their digests
        let mut published: BTreeMap<String, String> = BTreeMap::new();
        for (name, chunk) in names {
            let (entry, _) = index.unit(class, chunk)?;
            let at = format!("{class}/{name}");
            let a = match Archive::read(&self.kit, &self.dir(class), &name, class, chunk) {
                Ok(Ok((side, tar))) => Archive::content(&self.kit, side, &tar, class, chunk, entry.external_space),
                Ok(Err(why)) => {
                    s.not_complete.push(format!("{at}: {why}"));
                    continue;
                }
                Err(e) => Err(e),
            };
            let a = match a {
                Ok(a) => a,
                Err(e) => {
                    s.refused.push(format!("{at}: {e:#}"));
                    continue;
                }
            };
            if read != Some(chunk) {
                sealed = index.graphs(class, chunk)?.into_iter().map(|g| (g.id, g.dot)).collect::<BTreeMap<_, _>>();
                read = Some(chunk);
                s.units += 1;
            }
            let other = |g: &&GraphLine| {
                let dot = |t: &Try| a.files.get(&format!("{}/{}/graph.dot", g.graph, t.attempt));
                !sealed.contains_key(&g.graph) || g.attempts.iter().any(|t| !t.faulty() && dot(t) != sealed.get(&g.graph))
            };
            let foreign: Vec<&str> = a.graphs.values().filter(other).map(|g| g.graph.as_str()).collect();
            if !foreign.is_empty() {
                s.refused.push(format!("{at}: DOT files that are not those of the sealed chunk: {foreign:?}"));
                continue;
            }
            match published.entry(a.side.sha256.clone()) {
                Entry::Occupied(first) => {
                    s.same_publication.push(format!("{at}: the bytes of {}", first.get()));
                    continue;
                }
                Entry::Vacant(first) => {
                    first.insert(at.clone());
                }
            }
            s.archives += 1;
            s.bytes += a.side.bytes;
            s.graphs += a.graphs.len();
            *s.hosts.entry(format!("{} {}", a.host(), a.head.who["cpu"].as_str().unwrap_or("?"))).or_default() += 1;
            if a.head.whole == Some(false) {
                s.not_whole.push(at.clone());
            }
            s.other_files.extend(a.other_files.iter().map(|f| format!("{at}: {f}")));
            for f in a.files.keys() {
                *s.files.entry(f.rsplit('/').next().unwrap_or_default().to_owned()).or_default() += 1;
            }
            for g in a.graphs.values() {
                s.graphs_ended_0 += usize::from(g.ended_0());
                s.graphs_not_begun += usize::from(g.attempts.is_empty());
                for t in &g.attempts {
                    if t.faulty() {
                        s.faults.push(format!("{at}: {}/{}: {}", g.graph, t.attempt, t.faults.iter().flatten().cloned().collect::<Vec<_>>().join("; ")));
                    }
                    let end = t.code.map_or_else(|| format!("signal {} by {}", t.signal.unwrap_or(0), t.ended_by), |c| format!("code {c}"));
                    *s.ends.entry(format!("attempt {}: {end}", t.attempt)).or_default() += 1;
                    s.cpu_s += t.cpu_s;
                    s.peak_mb = s.peak_mb.max(t.peak());
                    let file = |f: &str| a.files.get(&format!("{}/{}/{f}", g.graph, t.attempt)).map(Vec::as_slice);
                    let log = t.log(file("engine.log"));
                    s.logs_cut += usize::from(log == Log::Cut);
                    let (records, journal) = (file("records.jsonl").unwrap_or_default(), file("records.jsonl.journal").unwrap_or_default());
                    for line in records.split_inclusive(|b| *b == b'\n') {
                        let from = format!("{at}: {}/{}", g.graph, t.attempt);
                        match serde_json::from_slice(line) {
                            Ok(record) => {
                                let f = Flags::of(&record);
                                flags.add(&f);
                                s.class_stops.extend(f.stop().map(|why| format!("{from}: {why}")));
                                if let Some(state) = f.state() {
                                    s.held.entry(state).or_default().insert(g.graph.clone());
                                }
                                if !f.unexplained.is_empty() {
                                    s.element_not_explained.insert(g.graph.clone());
                                }
                                if with_groups.is_some() && !f.groups.is_empty() {
                                    groups.extend_from_slice(line);
                                }
                            }
                            Err(e) => s.records_not_read.push(format!("{from}: {e}")),
                        }
                    }
                    let value = !t.faulty() && sealed_with_a_value(records, journal);
                    runs.entry(g.graph.clone()).or_default().push(RunOf {
                        value,
                        process: end_fault(t.code, t.signal, Some(t.ended_by.as_str()).filter(|w| !w.is_empty())),
                        log,
                        journal: if value { journal_fault(&g.graph, records, journal) } else { None },
                    });
                }
            }
        }
        if let Some(dir) = with_groups.filter(|_| !groups.is_empty()) {
            std::fs::write(dir.join(format!("{class}.jsonl")), groups)?;
        }
        if flags.records > 0 {
            s.flags.insert(class.to_owned(), flags);
        }
        s.graphs_with_two_values = runs.values().filter(|r| r.iter().filter(|r| r.value).count() > 1).count();
        s.compute_again = runs.into_iter().filter_map(|(g, r)| Some((g, second_value(&r)?))).collect();
        Ok(s)
    }

    /// The unit's graphs from the archives, their runs laid out in `dir` as a session does it.
    pub fn take(&self, p: &PackedPayload, graphs: &[ChunkGraph], engine: &mut dyn Engine, dir: &Path) -> Result<Taken> {
        if p.graphs_per_process != 1 {
            return Err(no("GraphsPerProcess", format!("the attempts were made one graph per process, the plan says {}", p.graphs_per_process)));
        }
        let own: BTreeSet<&str> = graphs.iter().map(|g| g.id.as_str()).collect();
        let (complete, not_complete) = self.archives(p, &own)?;
        if complete.is_empty() {
            return Err(no("NoAttempts", format!("no complete archive of {}#{} ({})", p.class, p.chunk, not_complete.join("; "))));
        }
        // the first name of each publication; its other names say so
        let mut published: BTreeMap<&str, &str> = BTreeMap::new();
        for a in &complete {
            published.entry(&a.side.sha256).or_insert(&a.name);
        }
        let same_as = |a: &Archive| Some(published[a.side.sha256.as_str()]).filter(|first| *first != a.name);
        let archives: Vec<&Archive> = complete.iter().filter(|a| same_as(a).is_none()).collect();
        if self.whole {
            if let Some((a, g)) = archives.iter().find_map(|a| a.graphs.keys().find(|g| !own.contains(g.as_str())).map(|g| (a, g))) {
                return Err(no("OtherArchive", format!("{}: graph {g} is not in the sealed chunk", a.name)));
            }
        }
        if dir.exists() {
            std::fs::remove_dir_all(dir)?;
        }
        for d in ["runs", "void"] {
            std::fs::create_dir_all(dir.join(d))?;
        }
        let mut events = Vec::new();
        for a in &archives {
            let limit = |f: fn(&Try) -> u64| a.graphs.values().flat_map(|g| &g.attempts).map(f).max().unwrap_or(0) as f64;
            let first = a.graphs.values().filter_map(|g| Some(g.attempts.first()?.wall_limit_s)).max().unwrap_or(0) as f64;
            events.push(Event::Open {
                utc: a.head.began.clone(),
                host: a.host().to_owned(),
                pid: 0,
                wall_s: first,
                second_wall_s: limit(|t| t.wall_limit_s),
                rss_guard_mb: limit(|t| t.guard_mb),
                graphs_per_process: 1,
            });
        }
        let mut used = Used::default();
        let (mut outcomes, mut repeats) = (Vec::with_capacity(graphs.len()), Vec::new());
        let (mut logs_cut, mut faults) = (Vec::new(), Vec::new());
        for (graph, g) in graphs.iter().enumerate() {
            let mut result: Option<(String, Outcome)> = None;
            let mut last: Option<Outcome> = None;
            // the first run that ended its process at the graph without a value
            let mut without_value: Option<Outcome> = None;
            let mut tried = 0;
            let tries = archives.iter().filter_map(|a| Some((a, a.graphs.get(&g.id)?))).flat_map(|(a, l)| l.attempts.iter().map(move |t| (a, t)));
            for (n, (a, t)) in (1u32..).zip(tries) {
                tried = n;
                let name = format!("{}/{}", a.name, t.attempt);
                let file = |f: &str| a.files.get(&format!("{}/{}/{f}", g.id, t.attempt));
                if t.faulty() {
                    faults.push(json!({"graph": g.id, "attempt": name, "faults": t.faults}));
                } else if file("graph.dot") != Some(&g.dot) {
                    return Err(no("OtherDot", format!("{name}: graph {}: the DOT file is not that of the sealed chunk", g.id)));
                }
                let run = Run {
                    graph,
                    id: g.id.clone(),
                    dot: PathBuf::from(&t.dir).join("dots").join(format!("{}.dot", g.id)),
                    dir: dir.join("runs").join(format!("{graph:03}.{n}")),
                    attempt: n,
                    wall_s: t.wall_limit_s as f64,
                };
                std::fs::create_dir(&run.dir)?;
                for f in &FILES[2..] {
                    if let Some(bytes) = file(f) {
                        std::fs::write(run.dir.join(f), bytes)?;
                    }
                }
                let log = file("engine.log").map(Vec::as_slice);
                let cut = t.log(log) == Log::Cut;
                let log = log.unwrap_or_default();
                if cut {
                    logs_cut.push(json!({"graph": g.id, "attempt": name, "cut": t.log_cut}));
                }
                used.processes += 1;
                used.cpu_s += t.cpu_s;
                used.wall_s += t.wall_s;
                used.peak_rss_mb = used.peak_rss_mb.max(t.peak());
                let process = used.processes;
                events.push(Event::Process { utc: t.began.clone(), host: a.host().to_owned(), process, pass: t.attempt, graphs: vec![g.id.clone()] });
                let mut o = Outcome {
                    state: GraphState::Ok,
                    detail: String::new(),
                    attempts: n,
                    pass: t.attempt,
                    process,
                    place: 0,
                    seconds: t.wall_s,
                    peak_rss_mb: t.peak(),
                    run: None,
                };
                // what could not be stored whole is not shown to the engine's reader: it could look complete
                let seal = if t.faulty() { Seal::Open { timed_out: false } } else { engine.seal(&run).wrap_err_with(|| format!("{name}: graph {}", g.id))? };
                match seal {
                    Seal::Sealed { state, detail, seconds } => {
                        events.push(Event::Sealed {
                            graph: g.id.clone(),
                            process,
                            place: 0,
                            pass: t.attempt,
                            attempt: n,
                            seconds,
                            peak_rss_mb: t.peak(),
                            state,
                        });
                        engine.sealed(&run, state, true)?;
                        // such a run is void: its reason is kept, and it is no result that a later attempt must repeat
                        if state != GraphState::Ok && t.code != Some(0) {
                            without_value.get_or_insert(Outcome { state, detail, seconds, run: Some(run.dir), ..o });
                        } else {
                            match &result {
                                Some((first, _)) => repeats.push(Repeat { graph, first: first.clone(), other: name.clone(), state, detail, run: run.dir }),
                                None => {
                                    (o.state, o.detail, o.seconds, o.run) = (state, detail, seconds, Some(run.dir));
                                    result = Some((name, o));
                                }
                            }
                        }
                    }
                    unsealed => {
                        let why = why_of(t, &unsealed);
                        o.state = match why {
                            Why::TimedOut => GraphState::TimedOut,
                            Why::Memory => GraphState::Memory,
                            Why::NotStarted => GraphState::NotStarted,
                            Why::Crashed | Why::Interrupted => GraphState::Crashed,
                        };
                        o.detail = told_of(t, log);
                        events.push(Event::Cut {
                            graph: g.id.clone(),
                            process,
                            place: 0,
                            pass: t.attempt,
                            attempt: n,
                            why,
                            detail: o.detail.clone(),
                            seconds: t.wall_s,
                            peak_rss_mb: t.peak(),
                        });
                        std::fs::rename(&run.dir, dir.join("void").join(format!("{graph:03}.{n}")))?;
                        last = Some(o);
                    }
                }
                events.push(Event::End {
                    utc: a.head.ended.clone(),
                    process,
                    rc: t.code,
                    signal: t.signal,
                    killed_for: Some(t.ended_by.clone()).filter(|w| !w.is_empty()),
                    cpu_s: t.cpu_s,
                    wall_s: t.wall_s,
                    peak_rss_mb: t.peak(),
                    warnings: warning_kinds(log)?,
                });
            }
            let mut o = result.map(|(_, o)| o).or(without_value).or(last).unwrap_or_else(|| Outcome {
                state: GraphState::NotStarted,
                detail: "no process of it in a complete archive".into(),
                attempts: 0,
                pass: 0,
                process: 0,
                place: 0,
                seconds: 0.0,
                peak_rss_mb: 0.0,
                run: None,
            });
            o.attempts = tried;
            outcomes.push(o);
        }
        let mut source = json!({
            "archives": complete.iter().map(|a| json!({"name": a.name, "same_as": same_as(a), "sha256": a.side.sha256, "bytes": a.side.bytes, "unit": a.head.unit,
                "chunk_sha256": a.head.chunk_sha256, "job": a.head.job, "who": a.head.who, "began": a.head.began, "ended": a.head.ended,
                "graphs": a.head.graphs, "ended_0": a.side.ended_0, "whole": a.head.whole, "other_files": a.other_files})).collect::<Vec<_>>(),
            "not_complete": not_complete,
            "faults": faults,
            "logs_cut": logs_cut,
        });
        for (k, v) in self.kit.source()? {
            source[k] = json!(v);
        }
        Ok(Taken { ended: Ended { outcomes, used }, events, repeats, source })
    }
}

/// Why an attempt has no seal, from what ended its process.
fn why_of(t: &Try, seal: &Seal) -> Why {
    if t.code == Some(WALL_LIMIT_EXIT) || t.ended_by == "wall" || matches!(seal, Seal::Open { timed_out: true }) {
        Why::TimedOut
    } else if matches!(t.ended_by.as_str(), "guard" | "memory") {
        Why::Memory
    } else if t.ended_by == "stop" {
        Why::Interrupted
    } else if matches!(seal, Seal::NotBegun) {
        Why::NotStarted
    } else {
        Why::Crashed
    }
}

fn told_of(t: &Try, log: &[u8]) -> String {
    let text = String::from_utf8_lossy(&log[log.len().saturating_sub(4096)..]).into_owned();
    let line: String = text.lines().rev().find(|l| !l.trim().is_empty()).unwrap_or("no log").chars().take(300).collect();
    let by = if t.ended_by.is_empty() { "itself" } else { &t.ended_by };
    let or = |v: Option<i32>| v.map_or_else(|| "none".to_owned(), |v| v.to_string());
    let faults = if t.faulty() { format!("not stored whole ({}); ", t.faults.iter().flatten().cloned().collect::<Vec<_>>().join("; ")) } else { String::new() };
    format!(
        "{faults}return code {}, signal {}, ended by {by} after {:.1} s of {} s, peak {:.0} MB of {} MB; its log ends with: {line}",
        or(t.code),
        or(t.signal),
        t.wall_s,
        t.wall_limit_s,
        t.peak(),
        t.guard_mb
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    const COMMAND: &str = "commands = [\n  \"set global file @KIT@/in/settings.toml\",\n  \"import model @KIT@/in/m.json\",\n  \"import graphs @RUN@/dots -p grp -i grp\",\n  \"renormalize -p grp -i grp --records @RUN@/out/records.jsonl --loop-momentum-rule on@SPACE@ --wall-limit @WALL@\",\n  \"quit\",\n]\n";

    #[test]
    fn the_command_text_of_the_kit_says_what_is_compared_with_the_run() {
        let (settings, model, options) = said(COMMAND).unwrap();
        assert_eq!((settings.as_str(), model.as_str()), ("in/settings.toml", "in/m.json"));
        assert_eq!(options, ["--loop-momentum-rule", "on"]);
        // the wall limit before another option, and the space behind that one
        let other = COMMAND.replace("rule on@SPACE@ --wall-limit @WALL@", "rule on --wall-limit @WALL@ --x y@SPACE@");
        assert_eq!(said(&other).unwrap().2, ["--loop-momentum-rule", "on", "--x", "y"]);
        for (from, to) in [
            ("\"quit\"", "\"set global kv a=1\",\n  \"quit\""),
            ("@SPACE@", ""),
            ("@SPACE@", "@SPACE@@SPACE@"),
            (" --wall-limit @WALL@", ""),
            ("records.jsonl --loop", "records.jsonl.x --loop"),
            ("-p grp -i grp\",", "-p grp -i other\","),
            ("@KIT@/in/m.json", "/elsewhere/m.json"),
            ("rule on", "rule @X@"),
            ("commands = [", "more = 1\ncommands = ["),
        ] {
            assert!(COMMAND.contains(from));
            let e = said(&COMMAND.replacen(from, to, 1)).unwrap_err().to_string();
            assert!(e.contains("OtherCommand"), "{to}: {e}");
        }
    }

    #[test]
    fn the_reason_of_an_attempt_without_a_seal() {
        let t = |code: Option<i32>, by: &str| Try {
            attempt: 1,
            began: String::new(),
            wall_limit_s: 60,
            guard_mb: 100,
            code,
            signal: None,
            ended_by: by.into(),
            wall_s: 1.0,
            cpu_s: 1.0,
            peak_mb: 1.0,
            seen_mb: 2.0,
            dir: String::new(),
            faults: Some(vec![]),
            left_out: Some(vec![]),
            log_cut: None,
        };
        let open = Seal::Open { timed_out: false };
        assert_eq!(why_of(&t(Some(124), ""), &open), Why::TimedOut);
        assert_eq!(why_of(&t(None, "wall"), &open), Why::TimedOut);
        assert_eq!(why_of(&t(None, "guard"), &open), Why::Memory);
        assert_eq!(why_of(&t(None, "memory"), &Seal::NotBegun), Why::Memory);
        assert_eq!(why_of(&t(Some(1), ""), &Seal::NotBegun), Why::NotStarted);
        assert_eq!(why_of(&t(None, "outside"), &open), Why::Crashed);
        assert_eq!(why_of(&t(None, "stop"), &open), Why::Interrupted);
        assert_eq!(why_of(&t(Some(0), ""), &open), Why::Crashed);
        assert!(told_of(&t(Some(1), ""), b"a\nlast words\n\n").ends_with("last words"));
        let lost = Try { faults: Some(vec!["engine.log: gone".into()]), ..t(Some(0), "") };
        let told = told_of(&lost, b"");
        assert!(lost.faulty() && told.starts_with("not stored whole (engine.log: gone); return code 0") && told.contains("peak 2 MB"), "{told}");
    }
}
