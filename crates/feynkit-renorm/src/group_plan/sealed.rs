//! Sealed graph files for a cut plan `/3` at order three: every graph of the given files checked once against the vertex cut
//! ([`check_sealed_graphs`]), and the finished plan compared with the seal, class by class ([`against_seal`]).
//!
//! The seal lists the classes with their stage, ghost number, legs and numbers of graphs and chunks; the chunk table
//! lists for every chunk its place in the class's archive and the sha256 of its packed bytes. A chunk is one zstd frame
//! that holds a tar of `<graph id>.dot` files. A run takes chunks of these digests only, so what holds for every sealed
//! graph holds for every graph of the run, and no job has to check it again. The check also writes the roster of the
//! graphs, the digest of every chunk's graph files, with which a reader of a run's packs compares their graphs without
//! the archives.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use feynkit_model::Model;
use rayon::prelude::*;
use serde_json::{Value, json};

use super::plan3::{ClassStatus, Plan3, differences};
use super::vertex_cut::VertexCut;
pub use super::vertex_cut::{BREAKING_COUNT, BREAKING_OPERATOR};
use crate::group_graphs::{Scheme, sha256_hex, split_class};
use crate::networks::build::{NetModel, NetRefusal, refuse};
use crate::networks::dotonly::{ClassTexts, Options, PIECE, run_texts};
use crate::networks::formats::ClassBasisLine;

/// The order of the sealed graphs (the archives `L3`).
pub const ORDER: usize = 3;
/// The refusal of a vertex whose `interaction_id`, which FeynKit reads, is not that of its `interaction`, whose loop
/// order is checked.
pub const RULE_ID: &str = "RuleId";
/// The refusal of a line whose `particle_id`, which FeynKit reads, is not that of its particle, PDG code and direction.
pub const PARTICLE_ID: &str = "ParticleId";
/// The refusal of a graph whose outer legs are not those of its class.
pub const OUTER_LEGS: &str = "OuterLegs";
/// The schema of the verdict of [`check_sealed_graphs`]. `/1` did not check that every node without a rule is the end of
/// an external line, that the vertices are connected, and the rules' ids; `/2` read any DOT text, did not check the outer
/// legs, the particles' ids and the archives' sizes, and wrote no roster.
pub const GRAPHS_SCHEMA: &str = "gamma5.plan3.sealed_graphs/3";
/// The schema of the verdict of [`against_seal`]. `/1` compared the plan with the seal only, not with its other inputs,
/// took the verdict on the graphs by its word `pass` and its seal alone, and did not read the roster.
pub const AGAINST_SEAL_SCHEMA: &str = "gamma5.plan3.against_seal/2";
/// The first line of the roster ([`check_sealed_graphs`]).
pub const ROSTER_HEAD: &str = "#class\tchunk\tchunk_sha256\tgraphs\troster_sha256\n";
/// How many refusals a verdict lists (it states their number too).
const LISTED: usize = 50;

const SEAL_FORMAT: &str = "#graphpack seal 1";
const CHUNKS_FORMAT: &str = "#graphpack chunks 1";
const CHUNKS_HEAD: &str = "#class\tchunk\toffset\tlength\tgraphs\tsha256";

/// One class of a [`Seal`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SealedClass {
    /// The stage.
    pub stage: String,
    /// The ghost number.
    pub ghost: i32,
    /// The number of legs.
    pub legs: usize,
    /// The number of graphs.
    pub graphs: usize,
    /// The number of their chunks.
    pub chunks: usize,
}

/// The seal of the graph files.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Seal {
    /// sha256 of its bytes.
    pub sha256: String,
    /// sha256 of the model file the graphs were generated from.
    pub model_sha256: String,
    /// The classes.
    pub classes: BTreeMap<String, SealedClass>,
}

/// One chunk of a class's archive.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Chunk {
    /// Where its packed bytes begin.
    pub offset: u64,
    /// How many there are.
    pub length: u64,
    /// The number of its graphs.
    pub graphs: usize,
    /// sha256 of the packed bytes.
    pub sha256: String,
}

fn number<T: std::str::FromStr>(what: &str, text: &str) -> Result<T, String> {
    text.parse().map_err(|_| format!("{what}: {text:?} is no number"))
}

/// The lines of a pinned text after its format line, without the last one, which must be `#end <n> <unit>`; and `n`.
fn body<'t>(text: &'t str, sha256: &str, format: &str, unit: &str) -> Result<(Vec<&'t str>, usize), String> {
    let have = sha256_hex(text.as_bytes());
    if have != sha256 {
        return Err(format!("{format:?}: the sha256 is {have}, not the stated {sha256} (refused)"));
    }
    let mut lines = text.lines();
    if lines.next() != Some(format) {
        return Err(format!("the text does not begin with {format:?} (refused)"));
    }
    let end = lines.next_back().and_then(|l| l.strip_prefix("#end\t")?.strip_suffix(unit)?.strip_suffix(' '));
    let n = end.ok_or_else(|| format!("{format:?}: no line #end with the number of {unit} (refused)"))?;
    Ok((lines.collect(), number("#end", n)?))
}

impl Seal {
    /// Reads the seal `text`, whose sha256 must be `sha256`.
    ///
    /// # Errors
    ///
    /// Another digest or format, a class twice, a missing column, or another number of classes than its last line says.
    pub fn read(text: &str, sha256: &str) -> Result<Self, String> {
        let (lines, n) = body(text, sha256, SEAL_FORMAT, "classes")?;
        let (mut model, mut head, mut classes) = (None, Vec::new(), BTreeMap::new());
        for l in lines {
            let f: Vec<&str> = l.split('\t').collect();
            let class = f[0];
            if class == "#class" {
                head = f;
                continue;
            }
            if class.starts_with('#') {
                if class == "#model" {
                    model = f.get(1).map(|m| (*m).to_owned());
                }
                continue;
            }
            let cell = |name: &str| {
                let at = head.iter().position(|h| *h == name);
                at.and_then(|i| f.get(i).copied()).ok_or_else(|| format!("the seal's class {class} has no {name}"))
            };
            let row = SealedClass {
                stage: cell("stage")?.to_owned(),
                ghost: number(class, cell("ghost")?)?,
                legs: number(class, cell("legs")?)?,
                graphs: number(class, cell("L3")?)?,
                chunks: number(class, cell("L3_chunks")?)?,
            };
            if classes.insert(class.to_owned(), row).is_some() {
                return Err(format!("the seal has the class {class} twice (refused)"));
            }
        }
        if n != classes.len() {
            return Err(format!("the seal's last line says {n} classes, it has {} (refused)", classes.len()));
        }
        Ok(Self { sha256: sha256.to_owned(), model_sha256: model.ok_or("the seal names no model")?, classes })
    }

    /// Reads the table of the three-loop chunks, `text`, whose sha256 must be `sha256`: made for this seal, the chunks of
    /// a class in order and without a gap, their numbers and their graphs the seal's.
    ///
    /// # Errors
    ///
    /// The first statement that does not hold.
    pub fn chunks(&self, text: &str, sha256: &str) -> Result<BTreeMap<String, Vec<Chunk>>, String> {
        let (lines, n) = body(text, sha256, CHUNKS_FORMAT, "chunks")?;
        for want in [format!("#seal\t{}", self.sha256), "#part\tL3".to_owned(), CHUNKS_HEAD.to_owned()] {
            if !lines.contains(&want.as_str()) {
                return Err(format!("the chunk table has no line {want:?} (refused)"));
            }
        }
        let mut table: BTreeMap<String, Vec<Chunk>> = BTreeMap::new();
        for l in lines.iter().filter(|l| !l.starts_with('#')) {
            let f: Vec<&str> = l.split('\t').collect();
            let [class, chunk, offset, length, graphs, sha256] = f[..] else {
                return Err(format!("the chunk table's line {l:?} (refused)"));
            };
            let of = table.entry(class.to_owned()).or_default();
            let c = Chunk {
                offset: number(class, offset)?,
                length: number(class, length)?,
                graphs: number(class, graphs)?,
                sha256: sha256.to_owned(),
            };
            if number::<usize>(class, chunk)? != of.len() || Some(c.offset) != size(of) {
                return Err(format!("the chunk table: {class} chunk {chunk} does not follow the one before (refused)"));
            }
            if c.graphs == 0 {
                return Err(format!("the chunk table: {class} chunk {chunk} has no graph (refused)"));
            }
            of.push(c);
        }
        if table.values().map(Vec::len).sum::<usize>() != n {
            return Err(format!("the chunk table's last line says {n} chunks, it has others (refused)"));
        }
        if let Some(class) = table.keys().find(|c| !self.classes.contains_key(*c)) {
            return Err(format!("the chunk table's class {class} is not in the seal (refused)"));
        }
        for (class, s) in &self.classes {
            let of = table.get(class).map_or(&[][..], Vec::as_slice);
            let graphs = of.iter().try_fold(0, |n: usize, c| n.checked_add(c.graphs));
            if (of.len(), graphs) != (s.chunks, Some(s.graphs)) {
                let have = (of.len(), graphs);
                return Err(format!("{class}: {have:?} chunks and graphs in the table, {:?} in the seal (refused)", (s.chunks, s.graphs)));
            }
            if size(of).is_none() {
                return Err(format!("the chunk table: the archive of {class} would be too long (refused)"));
            }
        }
        Ok(table)
    }
}

/// The number of bytes of the archive whose first chunks are `of`.
fn size(of: &[Chunk]) -> Option<u64> {
    of.last().map_or(Some(0), |c| c.offset.checked_add(c.length))
}

/// What a class says about each of its graphs.
#[derive(Clone, Debug)]
pub struct ClassForm {
    class: String,
    ghost: i64,
    /// The outer lines of a graph by external index, each its particle and whether it comes in; one entry per choice of
    /// particles for the class's fields.
    outer: BTreeSet<Vec<(String, bool)>>,
}

impl ClassForm {
    /// The form of the class `class`, whose number of legs and ghost number must be those of the seal's row `s`.
    ///
    /// # Errors
    ///
    /// A name that is not made of the model's fields; other legs or another ghost number.
    pub fn new(class: &str, s: &SealedClass, scheme: &Scheme) -> Result<Self, String> {
        let error = |e: &dyn std::fmt::Display| format!("the class {class}: {e} (refused)");
        let fields = split_class(class, &scheme.fields()).map_err(|e| error(&e))?;
        let (ghost, mut outer) = (i64::from(s.ghost), BTreeSet::new());
        for tuple in scheme.component_tuples(&fields).map_err(|e| error(&e))? {
            let have = scheme.ghost_number(&tuple).map_err(|e| error(&e))?;
            if (tuple.len(), have) != (s.legs, ghost) {
                return Err(error(&format!(
                    "{} legs of ghost number {have} by its fields, {} of {ghost} in the seal",
                    tuple.len(),
                    s.legs
                )));
            }
            // the generator's process: an antiparticle's leg is the outgoing particle
            let (_, _, position) = scheme.process(&tuple).map_err(|e| error(&e))?;
            let line = |leg: usize| {
                let p = &scheme.particles[&tuple[leg]];
                if p.pdg < 0 { (p.antiname.clone(), false) } else { (tuple[leg].clone(), true) }
            };
            outer.insert(position.into_iter().map(line).collect());
        }
        Ok(Self { class: class.to_owned(), ghost, outer })
    }

    /// Whether `id` is `<class>-<16 hexadecimal digits>`.
    fn names(&self, id: &str) -> bool {
        let digits = id.strip_prefix(&self.class).and_then(|d| d.strip_prefix('-'));
        digits.is_some_and(|d| d.len() == 16 && d.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f')))
    }
}

/// One sealed graph of the class `of` against the cut. Its text is in the generator's form
/// ([`super::generator_dot::read`]) and passes the cut at order three ([`VertexCut::check_dot`]); it names itself `id`, a
/// name of the class, and the model `model`; the id of every vertex's rule and of every line's particle is that of the
/// name; its outer legs are the class's; its breaking vertices are as many as the class's ghost number, each of the
/// operator [`BREAKING_OPERATOR`]. Returns its number of vertices per operator.
///
/// # Errors
///
/// The first statement that does not hold, with the graph.
pub fn check_sealed_graph(
    id: &str,
    text: &str,
    of: &ClassForm,
    scheme: &Scheme,
    model: &Model,
) -> Result<BTreeMap<String, usize>, String> {
    if !of.names(id) {
        return Err(format!("the graph {id} is none of the class {} (refused)", of.class));
    }
    let g = VertexCut::LoopOrderZero.read_dot(id, text, scheme, ORDER, of.ghost)?;
    let fingerprint = model.fingerprint().to_string();
    for (key, have, want) in [("feynkit_name", &g.name, id), ("model_fingerprint", &g.model_fingerprint, &fingerprint)] {
        if have != want {
            return Err(format!("the graph {id}: its {key} is {have:?}, not {want} (refused)"));
        }
    }
    let mut operators = BTreeMap::new();
    for (v, (at, rule)) in g.vertices.iter().enumerate() {
        if model.vertex_rules().get(*at).map(|r| r.name.as_str()) != Some(&**rule) {
            return Err(format!("{RULE_ID}: the graph {id}: the vertex v{v} has the rule {rule} and the interaction_id {at} (refused)"));
        }
        let info = &scheme.rules[&**rule]; // `read_dot` has read every rule
        *operators.entry(info.operator.clone()).or_insert(0) += 1;
    }
    for (e, line) in g.lines.iter().enumerate() {
        let (at, pdg, name) = &line.particle;
        let known = scheme.particles.get(&**name).filter(|p| p.pdg == *pdg && line.directed == (p.antiname != **name));
        if known.is_none() || model.particles().get(*at).map(|p| p.name.as_str()) != Some(&**name) {
            return Err(format!(
                "{PARTICLE_ID}: the graph {id}: the line {e} has the particle {name}, the particle_id {at}, the pdg {pdg} and directed={} (refused)",
                line.directed
            ));
        }
    }
    let outer = g.lines.iter().filter(|l| l.from.is_none() || l.to.is_none());
    let outer: Vec<(String, bool)> = outer.map(|l| (l.particle.2.to_string(), l.from.is_none())).collect();
    if !of.outer.contains(&outer) {
        return Err(format!("{OUTER_LEGS}: the graph {id}: its outer lines (particle, incoming) are {outer:?}, those of its class {:?} (refused)", of.outer));
    }
    Ok(operators)
}

/// The graph files `(id, text)` of one chunk, in the order of its tar. Its packed bytes must have its digest and be one
/// zstd frame, of a tar that holds nothing else: no other member, name or byte.
fn unpack(packed: &[u8], chunk: &Chunk) -> Result<Vec<(String, String)>, String> {
    let have = sha256_hex(packed);
    if have != chunk.sha256 {
        return Err(format!("its bytes have the sha256 {have}, the table says {} (refused)", chunk.sha256));
    }
    if zstd::zstd_safe::find_frame_compressed_size(packed) != Ok(packed.len()) {
        return Err("it is not one zstd frame (refused)".to_owned());
    }
    let plain = zstd::decode_all(packed).map_err(|e| e.to_string())?;
    let (mut out, mut end) = (Vec::new(), Some(0));
    for entry in tar::Archive::new(&plain[..]).entries().map_err(|e| e.to_string())?.raw(true) {
        let mut entry = entry.map_err(|e| e.to_string())?;
        let bytes = entry.path_bytes().into_owned();
        let id = std::str::from_utf8(&bytes).ok().and_then(|n| n.strip_suffix(".dot"));
        let id = id.filter(|_| entry.header().entry_type().is_file());
        let id = id.ok_or_else(|| format!("its member {:?} is no graph file (refused)", String::from_utf8_lossy(&bytes)))?;
        let mut text = String::new();
        entry.read_to_string(&mut text).map_err(|e| format!("{id}: {e}"))?;
        end = entry.raw_file_position().checked_add(entry.size()).and_then(|n| n.checked_next_multiple_of(512));
        out.push((id.to_owned(), text));
    }
    // a tar ends with zero blocks, and its reader stops at the first of them
    let rest = end.and_then(|n| plain.get(usize::try_from(n).ok()?..));
    if !rest.is_some_and(|r| r.len() >= 1024 && r.iter().all(|b| *b == 0)) {
        return Err("its tar does not end after the last graph file (refused)".to_owned());
    }
    if out.len() != chunk.graphs {
        return Err(format!("it has {} graphs, the table says {} (refused)", out.len(), chunk.graphs));
    }
    Ok(out)
}

/// The archive of the chunks `of` of a class, which has their number of bytes; no archive for a class without chunks.
fn archive(tree: &Path, class: &str, of: &[Chunk]) -> Result<PathBuf, String> {
    let path = tree.join(class).join("L3.tar.zst");
    let have = match std::fs::metadata(&path) {
        Ok(m) => Some(m.len()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => None,
        Err(e) => return Err(format!("{class}: its archive: {e} (refused)")),
    };
    let want = size(of).filter(|_| !of.is_empty());
    if have != want {
        return Err(format!("{class}: its archive has {have:?} bytes, the table says {want:?} (refused)"));
    }
    Ok(path)
}

fn read_range(path: &Path, chunk: &Chunk) -> std::io::Result<Vec<u8>> {
    let mut file = File::open(path)?;
    file.seek(SeekFrom::Start(chunk.offset))?;
    let mut packed = vec![0; usize::try_from(chunk.length).map_err(std::io::Error::other)?];
    file.read_exact(&mut packed)?;
    Ok(packed)
}

/// The networks mode ([`crate::networks::dotonly::run`]) on the sealed graphs: the classes `opts.classes` (empty: every
/// class of the seal) from their chunks in `tree/<class>/L3.tar.zst`, each with the digest of `table` when it is read.
/// `opts.dots` is not read. A chunk with other bytes refuses its class (`sealed_chunk`).
///
/// # Errors
///
/// Another model than the seal's (`sealed_model`), a class the seal does not have (`sealed_class`), and the refusals of
/// the mode itself: nothing is written for them.
pub fn networks(
    m: &NetModel,
    opts: &Options,
    seal: &Seal,
    table: &BTreeMap<String, Vec<Chunk>>,
    tree: &Path,
) -> Result<Vec<ClassBasisLine>, NetRefusal> {
    if m.scheme.model_sha256 != seal.model_sha256 {
        let e = format!("the model is {}, the seal's {}", m.scheme.model_sha256, seal.model_sha256);
        return Err(refuse("sealed_model", "-", e));
    }
    if let Some(c) = opts.classes.iter().find(|c| !seal.classes.contains_key(*c)) {
        return Err(refuse("sealed_class", "-", format!("the class {c} is not in the seal")));
    }
    let classes: Vec<String> = if opts.classes.is_empty() { seal.classes.keys().cloned().collect() } else { opts.classes.clone() };
    run_texts(m, opts, classes, &|class| {
        let of = table.get(class).map_or(&[][..], Vec::as_slice);
        let path = archive(tree, class, of).map_err(|e| refuse("sealed_chunk", "-", e))?;
        let largest = of.iter().map(|c| c.graphs).max().unwrap_or(0);
        let at_once = (PIECE / largest.max(1)).max(1);
        let class = class.to_owned();
        let read = move |k: usize| {
            let first = k * at_once;
            let read: Vec<Result<Vec<(String, String)>, String>> = of[first..of.len().min(first + at_once)]
                .par_iter()
                .map(|c| read_range(&path, c).map_err(|e| e.to_string()).and_then(|p| unpack(&p, c)))
                .collect();
            let mut texts = Vec::new();
            for (i, files) in read.into_iter().enumerate() {
                let files = files.map_err(|e| refuse("sealed_chunk", "-", format!("{class} chunk {}: {e}", first + i)))?;
                for (id, text) in files {
                    // the networks are named by the text, the seal's graphs by the file
                    if !text.starts_with(&format!("digraph feynkit {{\n  graph [feynkit_name=\"{id}\", ")) {
                        return Err(refuse("sealed_chunk", &id, format!("{class} chunk {}: the text of the file {id} has another name", first + i)));
                    }
                    texts.push(text);
                }
            }
            Ok(texts)
        };
        Ok(ClassTexts { pieces: of.len().div_ceil(at_once), read: Box::new(read) })
    })
}

/// The graphs of the class `class` in its sealed files `tree/<class>/L3.tar.zst`, each named by its file and by its text,
/// and the vertex rules in them. `of`: its chunks, each with its digest.
///
/// # Errors
///
/// Another archive or chunk than the table's; a text that does not read; a graph twice or under two names.
pub fn graphs_of_class(class: &str, of: &[Chunk], tree: &Path) -> Result<(BTreeSet<String>, BTreeSet<String>), String> {
    let path = archive(tree, class, of)?;
    let one = |(k, chunk): (usize, &Chunk)| -> Result<(Vec<String>, BTreeSet<String>), String> {
        let error = |e: String| format!("{class} chunk {k}: {e}");
        let packed = read_range(&path, chunk).map_err(|e| error(e.to_string()))?;
        let (mut ids, mut rules) = (Vec::new(), BTreeSet::new());
        for (id, text) in unpack(&packed, chunk).map_err(error)? {
            let graph = super::generator_dot::read(&text).map_err(|e| error(format!("{id}: {e}")))?;
            if graph.name != id {
                return Err(error(format!("the text of the file {id} is of the graph {} (refused)", graph.name)));
            }
            rules.extend(graph.vertices.into_iter().map(|(_, rule)| rule.into_owned()));
            ids.push(id);
        }
        Ok((ids, rules))
    };
    let read = of.par_iter().enumerate().map(one).collect::<Result<Vec<_>, String>>()?;
    let (mut graphs, mut rules) = (BTreeSet::new(), BTreeSet::new());
    for (ids, of_chunk) in read {
        rules.extend(of_chunk);
        for id in ids {
            if let Some(id) = graphs.replace(id) {
                return Err(format!("{class}: the graph {id} stands in two sealed files (refused)"));
            }
        }
    }
    Ok((graphs, rules))
}

/// One chunk of [`check_sealed_graphs`].
#[derive(Default)]
struct Checked {
    /// The graphs that pass.
    ids: Vec<String>,
    /// Their vertices per operator.
    operators: BTreeMap<String, usize>,
    /// sha256 over the lines `<id>\t<sha256 of the file>` of all its files, in the order of the tar.
    roster_sha256: String,
    refusals: Vec<String>,
}

/// Every graph of every chunk of `table` ([`Seal::chunks`]), read from `tree/<class>/L3.tar.zst` and checked with
/// [`check_sealed_graph`] against the model (`scheme` and `model`, of one file); the graphs of a class are
/// different and as many as the seal says, its archive holds its chunks and nothing else. The verdict (`pass` or
/// `refused`) lists every class of the seal with its graphs, its chunks and its vertices per operator, a class without
/// graphs with zeros.
///
/// With a passed verdict comes the text of the roster, which the verdict pins (`roster.sha256`): after [`ROSTER_HEAD`] one
/// line `<class>\t<chunk>\t<sha256 of the packed chunk>\t<graphs>\t<roster_sha256>` for every chunk of the seal, by class
/// and chunk, where `roster_sha256` is the sha256 over one line `<id>\t<sha256 of the file's bytes>\n` per graph file in
/// the order of the chunk's tar.
///
/// # Errors
///
/// Another model than the seal's: nothing is checked.
pub fn check_sealed_graphs(
    seal: &Seal,
    table: &BTreeMap<String, Vec<Chunk>>,
    tree: &Path,
    scheme: &Scheme,
    model: &Model,
) -> Result<(Value, Option<String>), String> {
    if scheme.model_sha256 != seal.model_sha256 {
        return Err(format!("the model is {}, the seal's {} (refused)", scheme.model_sha256, seal.model_sha256));
    }
    let (mut rows, mut refusals, mut roster) = (Vec::new(), Vec::new(), ROSTER_HEAD.to_owned());
    let (mut graphs, mut chunks) = (0, 0);
    for (class, s) in &seal.classes {
        let of = table.get(class).map_or(&[][..], Vec::as_slice);
        let checked: Vec<Checked> = match ClassForm::new(class, s, scheme).and_then(|f| Ok((f, archive(tree, class, of)?))) {
            Ok((form, path)) => of.par_iter().enumerate().map(|(k, c)| check_chunk(&path, k, c, &form, scheme, model)).collect(),
            Err(e) => vec![Checked { refusals: vec![e], ..Checked::default() }],
        };
        let (mut ids, mut operators) = (BTreeSet::new(), BTreeMap::new());
        for (k, c) in checked.into_iter().enumerate() {
            if let Some(chunk) = of.get(k) {
                roster += &format!("{class}\t{k}\t{}\t{}\t{}\n", chunk.sha256, chunk.graphs, c.roster_sha256);
            }
            ids.extend(c.ids);
            c.operators.into_iter().for_each(|(o, n)| *operators.entry(o).or_insert(0) += n);
            refusals.extend(c.refusals);
        }
        if ids.len() != s.graphs {
            refusals.push(format!("{class}: {} different graphs pass, the seal says {} (refused)", ids.len(), s.graphs));
        }
        graphs += ids.len();
        chunks += of.len();
        rows.push(json!({"class": class, "stage": s.stage, "ghost": s.ghost, "legs": s.legs, "graphs": ids.len(),
                         "chunks": of.len(), "vertices": operators}));
    }
    let pass = refusals.is_empty();
    let mut verdict = json!({
        "schema": GRAPHS_SCHEMA, "verdict": if pass { "pass" } else { "refused" },
        "tool_commit": crate::build_identity::build_commit(), "order": ORDER,
        "model_sha256": seal.model_sha256, "model_fingerprint": model.fingerprint().to_string(), "seal_sha256": seal.sha256,
        "checked": "every graph: its text in the generator's form and nothing else; one connected graph with three integration loops; every vertex with a rule, by name and by id the same, of loop order 0, no counterterm and not of bookkeeping A; every line's particle by name and by id the same; the outer legs of its class; exactly one Delta1 at ghost number one and none at zero; its id, its class and its model. Not checked: that the numerators and factors are the model's",
        "graphs": graphs, "chunks": chunks, "refusals_total": refusals.len(),
        "refusals": refusals.iter().take(LISTED).collect::<Vec<_>>(), "classes": rows,
    });
    VertexCut::LoopOrderZero.stamp(&mut verdict);
    if pass {
        verdict["roster"] = json!({"sha256": sha256_hex(roster.as_bytes()), "chunks": chunks, "graphs": graphs});
    }
    Ok((verdict, pass.then_some(roster)))
}

fn check_chunk(path: &Path, k: usize, chunk: &Chunk, of: &ClassForm, scheme: &Scheme, model: &Model) -> Checked {
    let mut out = Checked::default();
    let files = match read_range(path, chunk).map_err(|e| e.to_string()).and_then(|p| unpack(&p, chunk)) {
        Ok(files) => files,
        Err(e) => {
            out.refusals.push(format!("{} chunk {k}: {e}", of.class));
            return out;
        }
    };
    let mut lines = String::new();
    for (id, text) in files {
        lines += &format!("{id}\t{}\n", sha256_hex(text.as_bytes()));
        match check_sealed_graph(&id, &text, of, scheme, model) {
            Err(e) => out.refusals.push(format!("{} chunk {k}: {e}", of.class)),
            Ok(n) => {
                out.ids.push(id);
                n.into_iter().for_each(|(o, n)| *out.operators.entry(o).or_insert(0) += n);
            }
        }
    }
    out.roster_sha256 = sha256_hex(lines.as_bytes());
    out
}

/// The first row of `roster` that is not that of the chunk of `table` in its place.
fn roster_difference(roster: &str, table: &BTreeMap<String, Vec<Chunk>>) -> Option<Value> {
    let mut rows = roster.strip_prefix(ROSTER_HEAD).unwrap_or_default().split_inclusive('\n');
    let is_digest = |d: &str| d.len() == 64 && d.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'));
    for (class, of) in table {
        for (k, c) in of.iter().enumerate() {
            let (row, want) = (rows.next(), format!("{class}\t{k}\t{}\t{}\t", c.sha256, c.graphs));
            if !row.and_then(|r| r.strip_prefix(&want)?.strip_suffix('\n')).is_some_and(is_digest) {
                return Some(json!({"roster": {"class": class, "chunk": k}, "row": row, "wanted": want}));
            }
        }
    }
    rows.next().map(|row| json!({"roster": {"class": null, "chunk": null}, "row": row, "wanted": null}))
}

/// The complete plan `plan` against the seal and against `again`, the plan made anew from its inputs with the seal's
/// counts:
///
/// - `plan` and `again` are equal in every key of the header and of every class ([`differences`]): so its bases, its
///   proofs, its fingerprints and its classes outside the scope are those of the inputs. Of the labels of the stages only
///   the ids are compared and not the words, and the verdict says so;
/// - the same model; the classes of the plan's stage scope are the seal's; each has the same stage, ghost number, number
///   of legs, graphs and chunks; a class with graphs is `generated` with its basis, one without is `proved empty`; no
///   class outside the scope has a status;
/// - every chunk of `table`, whose sha256 is `table_sha256`, but the last of a class has the plan's size of a chunk;
/// - `graphs` is the passed verdict of [`check_sealed_graphs`] on this seal, this table and the plan's model, with the
///   seal's row for every class;
/// - `roster` is the text whose digest and numbers that verdict states, and has one row for every chunk of the table, in
///   its order, with the chunk's digest and number of graphs, and no other.
///
/// The verdict lists every difference (of the roster's rows the first one) and the zeros with their routes of proof.
///
/// # Errors
///
/// A plan that is not complete, of another order or without the cut: nothing is compared.
pub fn against_seal(
    plan: &Plan3,
    again: &Plan3,
    seal: &Seal,
    (table, table_sha256): (&BTreeMap<String, Vec<Chunk>>, &str),
    (graphs, roster): (&Value, &str),
) -> Result<Value, String> {
    plan.require_complete()?;
    let h = &plan.header;
    if h.order != ORDER || h.vertex_cut != VertexCut::LoopOrderZero {
        return Err(format!("a seal is read for a plan of order three with the cut, the plan is of order {} with {:?} (refused)", h.order, h.vertex_cut));
    }
    let mut differences = differences(plan, &with_labels_of(plan, again));
    if seal.model_sha256 != h.model_sha256 {
        differences.push(json!({"model": {"plan": h.model_sha256, "seal": seal.model_sha256}}));
    }
    let sum = |of: fn(&SealedClass) -> usize| seal.classes.values().map(of).sum::<usize>();
    let (n_graphs, n_chunks, roster_sha256) = (sum(|s| s.graphs), sum(|s| s.chunks), sha256_hex(roster.as_bytes()));
    let mut want = json!({
        "schema": GRAPHS_SCHEMA, "verdict": "pass", "order": ORDER, "refusals_total": 0,
        "model_sha256": h.model_sha256, "model_fingerprint": h.model_fingerprint,
        "seal_sha256": seal.sha256, "chunks_sha256": table_sha256, "graphs": n_graphs, "chunks": n_chunks,
        "roster": {"sha256": roster_sha256, "chunks": n_chunks, "graphs": n_graphs},
    });
    h.vertex_cut.stamp(&mut want);
    // the command names the roster's file beside its digest
    let mut stated = graphs.clone();
    if let Some(r) = stated.get_mut("roster").and_then(Value::as_object_mut) {
        r.remove("file");
    }
    for (key, want) in want.as_object().into_iter().flatten().filter(|(k, w)| stated[k.as_str()] != **w) {
        differences.push(json!({"sealed_graphs": {key: stated[key.as_str()]}, "wanted": want}));
    }
    differences.extend(roster_difference(roster, table));
    let mut have: Vec<Value> = graphs["classes"].as_array().cloned().unwrap_or_default();
    have.iter_mut().filter_map(Value::as_object_mut).for_each(|row| drop(row.remove("vertices")));
    if have.len() != seal.classes.len() {
        differences.push(json!({"sealed_graphs": {"classes": have.len()}, "wanted": seal.classes.len()}));
    }
    for (class, s) in &seal.classes {
        let want = json!({"class": class, "stage": s.stage, "ghost": s.ghost, "legs": s.legs, "graphs": s.graphs, "chunks": s.chunks});
        if !have.contains(&want) {
            differences.push(json!({"sealed_graphs": {"class": class}, "wanted": want}));
        }
        let of = table.get(class).map_or(&[][..], Vec::as_slice);
        let size = h.max_graphs_per_chunk;
        if of.split_last().is_some_and(|(last, of)| last.graphs > size || of.iter().any(|c| c.graphs != size)) {
            differences.push(json!({"chunks_of": class, "max_graphs_per_chunk": size, "table": of.iter().map(|c| c.graphs).collect::<Vec<_>>()}));
        }
    }
    let (mut seen, mut zeros, mut stages) = (BTreeSet::new(), Vec::new(), BTreeMap::<&str, [usize; 4]>::new());
    let mut outside = 0;
    for c in &plan.classes {
        let status = c.status.map(ClassStatus::as_str);
        if !h.needs(c) {
            outside += 1;
            if status.is_some() {
                differences.push(json!({"class": c.id, "difference": "a status outside the stage scope", "status": status}));
            }
            continue;
        }
        seen.insert(c.id.as_str());
        let Some(s) = seal.classes.get(&c.id) else {
            differences.push(json!({"class": c.id, "difference": "not in the seal"}));
            continue;
        };
        let total = c.total();
        let pieces = total.unwrap_or(0).div_ceil(h.max_graphs_per_chunk.max(1));
        let want_status = if s.graphs == 0 { ClassStatus::ProvedEmpty } else { ClassStatus::Generated };
        let have = json!({"stage": c.stage, "ghost": c.ghost_number, "legs": c.class_fields.len(), "graphs": total,
                          "chunks": pieces, "status": status, "basis": c.basis.is_some()});
        let want = json!({"stage": s.stage, "ghost": s.ghost, "legs": s.legs, "graphs": s.graphs,
                          "chunks": s.chunks, "status": want_status.as_str(), "basis": s.graphs != 0});
        if have != want {
            differences.push(json!({"class": c.id, "plan": have, "seal": want}));
        }
        if total == Some(0) {
            zeros.push(json!({"class": c.id, "graphs": 0, "route": c.proof.as_ref().map(|p| p["route"].clone())}));
        }
        let sum = stages.entry(s.stage.as_str()).or_default();
        for (x, y) in sum.iter_mut().zip([1, usize::from(total == Some(0)), total.unwrap_or(0), pieces]) {
            *x += y;
        }
    }
    for class in seal.classes.keys().filter(|c| !seen.contains(c.as_str())) {
        differences.push(json!({"class": class, "difference": "not in the plan's scope"}));
    }
    let sums = |n: usize| stages.values().map(|s| s[n]).sum::<usize>();
    Ok(json!({
        "schema": AGAINST_SEAL_SCHEMA, "verdict": if differences.is_empty() { "pass" } else { "refused" },
        "model_sha256": h.model_sha256, "model_fingerprint": h.model_fingerprint,
        "seal_sha256": seal.sha256, "chunks_sha256": table_sha256, "roster_sha256": roster_sha256,
        "class_bases_sha256": h.class_bases_sha256, "stage_scope": h.stage_scope.label(),
        "classes": sums(0), "sealed_classes": seal.classes.len(), "pending_outside_the_scope": outside,
        "graphs": sums(2), "chunks": sums(3),
        "stages": stages.iter().map(|(s, [c, z, g, p])| (
            (*s).to_owned(), json!({"classes": c, "without_graphs": z, "graphs": g, "chunks": p})
        )).collect::<serde_json::Map<_, _>>(),
        "zeros": zeros, "differences": differences, "not_checked": LABELS,
    }))
}

/// What [`against_seal`] does not compare.
const LABELS: &str = "the labels of the stages";

/// `again` with the labels of the stages as `plan` words them, if both label the same stages. A label is a description
/// that no reader uses, and another state of the program may word it in another way for the same plan.
fn with_labels_of(plan: &Plan3, again: &Plan3) -> Plan3 {
    let labelled = |p: &Plan3| -> Option<Vec<String>> {
        let labels = p.header.stages["labels"].as_object()?;
        labels.values().all(Value::is_string).then(|| labels.keys().cloned().collect())
    };
    let mut again = again.clone();
    if labelled(plan).is_some_and(|stages| labelled(&again).as_ref() == Some(&stages)) {
        again.header.stages["labels"] = plan.header.stages["labels"].clone();
    }
    again
}
