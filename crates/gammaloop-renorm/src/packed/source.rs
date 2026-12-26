//! What a unit of a packed run reads, and nothing else: its chunk of the class's graph file, pinned by one index.
//!
//! ```text
//! ROOT/packed_index.jsonl            the run input: pins every frame below by its sha256 (format INDEX_FORMAT)
//! ROOT/ids/<class>.zst               per unit one frame of lines `id TAB content_sha256 TAB dot_sha256`
//! ROOT/graphs/<class>/               the generator's folder: L3.tar.zst (per unit one frame, a whole tar), L3.chunks.tsv,
//!                                    MANIFEST.tsv.zst, graphs.json.zst
//! ```
//!
//! `graphs` may be a link. No path stands in the index: the same index is valid wherever ROOT lies. A run needs of the
//! generator's folder L3.tar.zst alone. [`build_index`] reads everything once, compares every class with its row of the
//! generator's seal ([`super::seal`]), and writes the index. The index accounts for every class of the seal: with its
//! units, empty with the generator's answer, or named as not indexed.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

use eyre::{Result, WrapErr, eyre};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use super::container::{LEVEL, compress, decompress, decompress_all};
use super::seal::{Seal, SealInput, SealedClass};
use crate::fsutil::{sha256_file, sha256_hex, write_atomic};

/// The format of `packed_index.jsonl`.
pub const INDEX_FORMAT: &str = "gammaloop-renorm.packed-index/1";
/// The index's file name below its root.
pub const INDEX_FILE: &str = "packed_index.jsonl";
/// The part of the generator's folder a run computes (three integration loops).
pub const PART: &str = "L3";
/// The file of those graphs.
pub(super) const TAR: &str = "L3.tar.zst";

const CHUNKS_HEAD: &str = "#chunk\toffset\tlength\tgraphs";
const MANIFEST_HEAD: &str =
    "#file\tloops\tsign\tsymmetry_factor\tcontent_sha256\tdot_sha256\tbytes\tpart\tchunk";

/// The space of the external momenta of a class: one rule, by its ghost number.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum ExternalSpace {
    DDimensional,
    FourDimensional,
}

impl ExternalSpace {
    /// Ghost number 0: d-dimensional; ghost number 1: four-dimensional; any other has no rule.
    pub fn of_ghost_number(ghost: u64) -> Result<ExternalSpace> {
        match ghost {
            0 => Ok(ExternalSpace::DDimensional),
            1 => Ok(ExternalSpace::FourDimensional),
            n => Err(eyre!("REFUSED [ExternalSpace] ghost number {n}: no external space is ruled for it")),
        }
    }

    /// As a record and the index write it.
    pub fn name(self) -> &'static str {
        match self {
            ExternalSpace::DDimensional => "d_dimensional",
            ExternalSpace::FourDimensional => "four_dimensional",
        }
    }

    /// As the engine's option `--external-space` takes it.
    pub fn option(self) -> &'static str {
        match self {
            ExternalSpace::DDimensional => "d-dimensional",
            ExternalSpace::FourDimensional => "four-dimensional",
        }
    }
}

/// One frame of a file, by place and sha256 of its compressed bytes.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Frame {
    pub offset: u64,
    pub length: u64,
    pub sha256: String,
    pub raw_bytes: u64,
    /// sha256 of the frame's content.
    pub raw_sha256: String,
}

/// One class of the index.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct ClassEntry {
    pub class: String,
    /// The stage as the seal names it.
    pub stage: String,
    pub legs: u32,
    pub ghost_number: u64,
    pub external_space: ExternalSpace,
    /// The model file the graphs were generated from.
    pub model_sha256: String,
    pub graphs: usize,
    pub units: usize,
    pub chunks_sha256: String,
    pub manifest_sha256: String,
}

/// A class of the seal without a graph.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct EmptyClass {
    pub class: String,
    pub stage: String,
    pub legs: u32,
    pub ghost_number: u64,
    /// The generator's answer.
    pub zero_reason: String,
}

/// One unit of the index.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct UnitEntry {
    pub class: String,
    pub unit: usize,
    pub graphs: usize,
    /// sha256 of the unit's lines `id TAB content_sha256 LF`.
    pub graphs_sha256: String,
    pub ids: Frame,
    pub tar: Frame,
    /// The places of the graphs of the control sample ([`control_key`]).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub control: Vec<usize>,
}

/// One graph in this many is in the control sample, and at least one of every class.
pub const CONTROL_ONE_IN: u64 = 1000;

/// THE rule of the control sample: a graph is in it when its key is divisible by [`CONTROL_ONE_IN`], or is the smallest
/// key of its class. The key is a hash of the graph's id, so the sample is fixed before anything is computed.
pub fn control_key(id: &str) -> u64 {
    let h = sha256_hex(format!("gammaloop-renorm.control/1\t{id}").as_bytes());
    u64::from_str_radix(&h[..16], 16).unwrap_or(u64::MAX)
}

/// What the ids of one unit say of the control sample of its class ([`control_places`]).
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Keys {
    /// The places of the keys divisible by [`CONTROL_ONE_IN`].
    pub sampled: Vec<usize>,
    /// The smallest key and the places that have it.
    pub smallest: Option<(u64, Vec<usize>)>,
}

impl Keys {
    /// The keys of the graphs `ids` in their order.
    pub fn of<'a>(ids: impl IntoIterator<Item = &'a str>) -> Keys {
        let mut out = Keys::default();
        for (place, id) in ids.into_iter().enumerate() {
            let key = control_key(id);
            if key % CONTROL_ONE_IN == 0 {
                out.sampled.push(place);
            }
            match &mut out.smallest {
                Some((least, places)) if *least == key => places.push(place),
                Some((least, _)) if *least < key => {}
                smallest => *smallest = Some((key, vec![place])),
            }
        }
        out
    }
}

/// The places of the control sample in each unit of a class, from the keys of all its units.
pub fn control_places(units: &[Keys]) -> Vec<Vec<usize>> {
    let smallest = units.iter().filter_map(|u| u.smallest.as_ref()).map(|(key, _)| *key).min();
    let of = |u: &Keys| {
        let least = u.smallest.iter().filter(|(key, _)| Some(*key) == smallest).flat_map(|(_, places)| places);
        u.sampled.iter().chain(least).copied().collect::<BTreeSet<usize>>().into_iter().collect()
    };
    units.iter().map(of).collect()
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
struct Head {
    format: String,
    seal_sha256: String,
    chunk_table_sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    cut_from: Option<[String; 2]>,
    /// The classes of the seal: those with units, the empty ones and those not indexed.
    sealed_classes: usize,
    classes: usize,
    units: usize,
    graphs: usize,
    empty: usize,
    #[serde(default, skip_serializing_if = "BTreeSet::is_empty")]
    not_indexed: BTreeSet<String>,
}

#[derive(Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
enum Line {
    Head(Head),
    Class(ClassEntry),
    Unit(UnitEntry),
    Empty(EmptyClass),
}

/// The index of a packed run.
#[derive(Debug, Clone, PartialEq)]
pub struct Index {
    pub root: PathBuf,
    /// The seal every class was compared with, and its table of the chunks.
    pub seal_sha256: String,
    pub chunk_table_sha256: String,
    /// Of a cut ([`super::cut`]): the seal and the chunk table its graphs were taken from.
    pub cut_from: Option<[String; 2]>,
    pub classes: BTreeMap<String, ClassEntry>,
    /// The classes the seal has without a graph.
    pub empty: BTreeMap<String, EmptyClass>,
    /// Classes of the seal left out when the index was built.
    pub not_indexed: BTreeSet<String>,
    /// class -> its units in order.
    pub units: BTreeMap<String, Vec<UnitEntry>>,
}

/// A graph of a unit as the unit reads it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ChunkGraph {
    pub id: String,
    pub content_sha256: String,
    pub dot: Vec<u8>,
}

/// The digest of a list of graphs: lines `id TAB content_sha256 LF`.
pub fn graphs_digest<'a>(graphs: impl IntoIterator<Item = (&'a str, &'a str)>) -> String {
    let mut text = String::new();
    for (id, content) in graphs {
        text.push_str(id);
        text.push('\t');
        text.push_str(content);
        text.push('\n');
    }
    sha256_hex(text.as_bytes())
}

fn class_dir(root: &Path, kind: &str, class: &str) -> PathBuf {
    root.join(kind).join(class)
}

/// A class name is one path component of plain characters.
pub(super) fn check_class_name(class: &str) -> Result<()> {
    if class.is_empty() || !class.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_') {
        return Err(eyre!("REFUSED [ClassName] {class:?}"));
    }
    Ok(())
}

fn read_frame(path: &Path, frame: &Frame) -> Result<Vec<u8>> {
    let r = (|| -> Result<Vec<u8>> {
        let mut f = File::open(path)?;
        f.seek(SeekFrom::Start(frame.offset))?;
        let mut packed = vec![0u8; usize::try_from(frame.length)?];
        f.read_exact(&mut packed)?;
        if sha256_hex(&packed) != frame.sha256 {
            return Err(eyre!("REFUSED [FrameChanged] the frame has not the sha256 of the index"));
        }
        let raw = decompress(&packed, frame.raw_bytes)?;
        if sha256_hex(&raw) != frame.raw_sha256 {
            return Err(eyre!("REFUSED [FrameChanged] the frame's content has not the sha256 of the index"));
        }
        Ok(raw)
    })();
    r.wrap_err_with(|| format!("{} at {}", path.display(), frame.offset))
}

/// The sha256 of the seal and of its chunk table, as an index names them in its head.
pub fn seal_of(path: &Path) -> Result<(String, String)> {
    head_of(path).map(|h| (h.seal_sha256, h.chunk_table_sha256))
}

/// Whether the index `path` is that of a cut, from its first line.
pub fn is_cut(path: &Path) -> Result<bool> {
    head_of(path).map(|h| h.cut_from.is_some())
}

fn head_of(path: &Path) -> Result<Head> {
    let mut line = String::new();
    BufReader::new(File::open(path).wrap_err_with(|| format!("reading {}", path.display()))?).read_line(&mut line)?;
    match serde_json::from_str(&line) {
        Ok(Line::Head(h)) if h.format == INDEX_FORMAT => Ok(h),
        _ => Err(eyre!("REFUSED [PackedIndex] {}: no head", path.display())),
    }
}

impl Index {
    /// Reads an index: every class with all its units in order, and the totals of the head.
    pub fn read(path: &Path) -> Result<Index> {
        let root = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .map_or_else(|| PathBuf::from("."), Path::to_path_buf);
        let file = File::open(path).wrap_err_with(|| format!("reading {}", path.display()))?;
        let bad = |why: String| eyre!("REFUSED [PackedIndex] {}: {why}", path.display());
        let mut head = None;
        let mut out = Index {
            root,
            seal_sha256: String::new(),
            chunk_table_sha256: String::new(),
            cut_from: None,
            classes: BTreeMap::new(),
            empty: BTreeMap::new(),
            not_indexed: BTreeSet::new(),
            units: BTreeMap::new(),
        };
        for (n, line) in BufReader::new(file).lines().enumerate() {
            let line = line?;
            let line: Line =
                serde_json::from_str(&line).map_err(|e| bad(format!("line {}: {e}", n + 1)))?;
            match line {
                Line::Head(h) if n == 0 && h.format == INDEX_FORMAT => {
                    out.seal_sha256.clone_from(&h.seal_sha256);
                    out.chunk_table_sha256.clone_from(&h.chunk_table_sha256);
                    out.cut_from.clone_from(&h.cut_from);
                    out.not_indexed.clone_from(&h.not_indexed);
                    head = Some(h);
                }
                Line::Empty(e) => {
                    check_class_name(&e.class)?;
                    if out.empty.insert(e.class.clone(), e.clone()).is_some() {
                        return Err(bad(format!("class {} twice", e.class)));
                    }
                }
                Line::Head(h) => return Err(bad(format!("line {}: a head of format {:?}", n + 1, h.format))),
                Line::Class(c) => {
                    check_class_name(&c.class)?;
                    if c.external_space != ExternalSpace::of_ghost_number(c.ghost_number)? {
                        return Err(bad(format!(
                            "class {}: ghost number {} with {}",
                            c.class,
                            c.ghost_number,
                            c.external_space.name()
                        )));
                    }
                    if out.classes.insert(c.class.clone(), c.clone()).is_some() {
                        return Err(bad(format!("class {} twice", c.class)));
                    }
                    out.units.insert(c.class, Vec::new());
                }
                Line::Unit(u) => {
                    let units = out
                        .units
                        .get_mut(&u.class)
                        .ok_or_else(|| bad(format!("a unit of the unlisted class {}", u.class)))?;
                    if u.unit != units.len() || u.graphs == 0 || u.control.iter().any(|i| *i >= u.graphs) {
                        return Err(bad(format!("class {}: unit {} out of order or empty", u.class, u.unit)));
                    }
                    units.push(u);
                }
            }
        }
        let head = head.ok_or_else(|| bad("no head".into()))?;
        for c in out.classes.values() {
            let units = &out.units[&c.class];
            let graphs: usize = units.iter().map(|u| u.graphs).sum();
            if units.len() != c.units || graphs != c.graphs {
                return Err(bad(format!(
                    "class {}: {} units and {graphs} graphs, announced {} and {}",
                    c.class,
                    units.len(),
                    c.units,
                    c.graphs
                )));
            }
        }
        let now = out.totals();
        let named: BTreeSet<&String> = out.classes.keys().chain(out.empty.keys()).chain(&out.not_indexed).collect();
        if now != head || named.len() != head.sealed_classes {
            return Err(bad(format!("holds {} classes, {now:?}, announced {head:?}", named.len())));
        }
        Ok(out)
    }

    /// The generator's seal and chunk table the graphs come from, of a cut too.
    pub fn origin(&self) -> [String; 2] {
        self.cut_from.clone().unwrap_or_else(|| [self.seal_sha256.clone(), self.chunk_table_sha256.clone()])
    }

    fn totals(&self) -> Head {
        Head {
            format: INDEX_FORMAT.to_owned(),
            seal_sha256: self.seal_sha256.clone(),
            chunk_table_sha256: self.chunk_table_sha256.clone(),
            cut_from: self.cut_from.clone(),
            sealed_classes: self.classes.len() + self.empty.len() + self.not_indexed.len(),
            classes: self.classes.len(),
            units: self.classes.values().map(|c| c.units).sum(),
            graphs: self.classes.values().map(|c| c.graphs).sum(),
            empty: self.empty.len(),
            not_indexed: self.not_indexed.clone(),
        }
    }

    /// The text of the index file.
    pub fn text(&self) -> Result<String> {
        let mut out = serde_json::to_string(&Line::Head(self.totals()))? + "\n";
        for (class, c) in &self.classes {
            out.push_str(&serde_json::to_string(&Line::Class(c.clone()))?);
            out.push('\n');
            for u in &self.units[class] {
                out.push_str(&serde_json::to_string(&Line::Unit(u.clone()))?);
                out.push('\n');
            }
        }
        for e in self.empty.values() {
            out.push_str(&serde_json::to_string(&Line::Empty(e.clone()))?);
            out.push('\n');
        }
        Ok(out)
    }

    /// The class and the unit of a unit id.
    pub fn unit(&self, class: &str, unit: usize) -> Result<(&ClassEntry, &UnitEntry)> {
        let missing = || eyre!("REFUSED [PackedIndex] no unit {unit} of class {class}");
        let c = self.classes.get(class).ok_or_else(missing)?;
        let u = self.units.get(class).and_then(|u| u.get(unit)).ok_or_else(missing)?;
        Ok((c, u))
    }

    /// The identity list of a unit: a line `id TAB content_sha256 TAB dot_sha256` for each graph.
    fn identity_list(&self, class: &str, unit: usize) -> Result<String> {
        let ids = read_frame(&self.root.join("ids").join(format!("{class}.zst")), &self.unit(class, unit)?.1.ids)?;
        String::from_utf8(ids).wrap_err("the identity list")
    }

    /// Where the graphs `ids` stand: class, unit, places.
    ///
    /// # Errors
    ///
    /// `NoSuchGraph` with those the index does not have.
    pub fn places(&self, ids: &BTreeSet<String>) -> Result<BTreeMap<String, BTreeMap<usize, Vec<usize>>>> {
        let mut out: BTreeMap<String, BTreeMap<usize, Vec<usize>>> = BTreeMap::new();
        let mut left: BTreeSet<&str> = ids.iter().map(String::as_str).collect();
        let classes: BTreeSet<&str> = ids.iter().filter_map(|id| id.rsplit_once('-')).map(|(c, _)| c).collect();
        for (class, units) in classes.iter().filter_map(|c| self.units.get_key_value(*c)) {
            for u in units {
                for (at, line) in self.identity_list(class, u.unit)?.lines().enumerate() {
                    if left.remove(line.split('\t').next().unwrap_or_default()) {
                        out.entry(class.clone()).or_default().entry(u.unit).or_default().push(at);
                    }
                }
            }
        }
        if !left.is_empty() {
            return Err(eyre!("REFUSED [NoSuchGraph] {} are not in the index: {:?}", left.len(), left.iter().take(5).collect::<Vec<_>>()));
        }
        Ok(out)
    }

    /// The graphs of a unit: its frame of the identity list, then its frame of the graph file, each graph's file
    /// checked against its sha256.
    pub fn graphs(&self, class: &str, unit: usize) -> Result<Vec<ChunkGraph>> {
        let (_, u) = self.unit(class, unit)?;
        let ids = self.identity_list(class, unit)?;
        let rows: Vec<[&str; 3]> = ids
            .lines()
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                <[&str; 3]>::try_from(f).map_err(|_| eyre!("the identity line {l:?}"))
            })
            .collect::<Result<_>>()?;
        if rows.len() != u.graphs || graphs_digest(rows.iter().map(|r| (r[0], r[1]))) != u.graphs_sha256 {
            return Err(eyre!("REFUSED [GraphsNotTheUnit] {class}#{unit}: the identity list is not the index's"));
        }
        let files = tar_files(&read_frame(&class_dir(&self.root, "graphs", class).join(format!("{PART}.tar.zst")), &u.tar)?)?;
        if files.len() != rows.len() {
            return Err(eyre!("REFUSED [GraphsNotTheUnit] {class}#{unit}: {} files for {} graphs", files.len(), rows.len()));
        }
        let mut out = Vec::with_capacity(rows.len());
        for ([id, content, dot_sha], (name, dot)) in rows.into_iter().zip(files) {
            if name.strip_suffix(".dot") != Some(id) || sha256_hex(&dot) != dot_sha {
                return Err(eyre!("REFUSED [GraphsNotTheUnit] {class}#{unit}: the file {name} is not the graph {id}"));
            }
            out.push(ChunkGraph { id: id.to_owned(), content_sha256: content.to_owned(), dot });
        }
        Ok(out)
    }

}

/// The files of a tar archive without folders ([`tar_members`]).
pub(super) fn tar_files(plain: &[u8]) -> Result<Vec<(String, Vec<u8>)>> {
    let files = tar_members(plain)?;
    match files.iter().find(|(name, _)| name.contains('/')) {
        Some((name, _)) => Err(eyre!("the file {name:?} of the tar is in a folder")),
        None => Ok(files),
    }
}

/// The regular files of a tar archive, in order; anything else in it is refused: a member of another kind, a header the
/// reader would pass over, bytes behind the end of the archive.
pub(super) fn tar_members(plain: &[u8]) -> Result<Vec<(String, Vec<u8>)>> {
    let mut out = Vec::new();
    let mut next = 0u64;
    for entry in tar::Archive::new(plain).entries()? {
        let mut entry = entry?;
        if !entry.header().entry_type().is_file() || entry.raw_header_position() != next {
            return Err(eyre!("a member of the tar is not a plain file"));
        }
        next = (entry.raw_file_position() + entry.size()).next_multiple_of(512);
        let name = entry.path()?.to_str().ok_or_else(|| eyre!("a file name is not UTF-8"))?.to_owned();
        let mut bytes = Vec::with_capacity(usize::try_from(entry.size())?);
        entry.read_to_end(&mut bytes)?;
        out.push((name, bytes));
    }
    // the end of an archive: at least two blocks of zeros, and nothing but zeros
    let rest = plain.get(usize::try_from(next)?..).unwrap_or_default();
    if rest.len() < 1024 || rest.iter().any(|b| *b != 0) {
        return Err(eyre!("REFUSED [BehindTheArchive] the tar does not end after its {} files", out.len()));
    }
    Ok(out)
}

fn fields<const N: usize>(line: &str) -> Result<[&str; N]> {
    let f: Vec<&str> = line.split('\t').collect();
    let n = f.len();
    <[&str; N]>::try_from(f).map_err(|_| eyre!("{n} fields, not {N}, in {line:?}"))
}

/// Offset, length and graphs of a class's chunks.
pub(super) type Table = Vec<(u64, u64, usize)>;

/// The table of a class's chunks as the generator wrote it.
pub(super) fn chunk_table(path: &Path) -> Result<Table> {
    let text = std::fs::read_to_string(path).wrap_err_with(|| format!("reading {}", path.display()))?;
    let mut lines = text.lines();
    if lines.next() != Some(CHUNKS_HEAD) {
        return Err(eyre!("{}: unexpected head line", path.display()));
    }
    let mut out: Table = Vec::new();
    for l in lines {
        let [chunk, offset, length, graphs] = fields::<4>(l)?;
        let next = out.last().map_or(0, |(o, n, _)| o + n);
        if chunk.parse::<usize>()? != out.len() || offset.parse::<u64>()? != next {
            return Err(eyre!("{}: chunk {chunk} out of order or not after the last one", path.display()));
        }
        out.push((next, length.parse()?, graphs.parse()?));
    }
    Ok(out)
}

/// A graph's row of the generator's manifest: id, content sha256, sha256 of its DOT file.
pub(super) struct Row {
    pub(super) id: String,
    pub(super) content: String,
    pub(super) dot: String,
}

/// The graphs of [`PART`], by chunk, from the generator's manifest: sorted by id over the class, each once, the chunks
/// as large as the chunk table says.
fn manifest_rows(dir: &Path, table: &[(u64, u64, usize)]) -> Result<Vec<Vec<Row>>> {
    let path = dir.join("MANIFEST.tsv.zst");
    let text = File::open(&path)
        .and_then(zstd::decode_all)
        .wrap_err_with(|| format!("reading {}", path.display()))?;
    let text = String::from_utf8(text)?;
    let mut lines = text.lines();
    if lines.next() != Some(MANIFEST_HEAD) {
        return Err(eyre!("{}: unexpected head line", path.display()));
    }
    let mut out: Vec<Vec<Row>> = table.iter().map(|_| Vec::new()).collect();
    let mut last: Option<String> = None;
    for l in lines {
        let [file, _, _, _, content, dot, _, part, chunk] = fields::<9>(l)?;
        if part != PART {
            continue;
        }
        let id = file.strip_suffix(".dot").ok_or_else(|| eyre!("the file name {file:?}"))?;
        if last.as_deref().is_some_and(|p| p >= id) {
            return Err(eyre!("{}: {id} out of order or twice", path.display()));
        }
        last = Some(id.to_owned());
        out.get_mut(chunk.parse::<usize>()?)
            .ok_or_else(|| eyre!("{}: chunk {chunk} is not in the chunk table", path.display()))?
            .push(Row { id: id.to_owned(), content: content.to_owned(), dot: dot.to_owned() });
    }
    for (k, (rows, (_, _, n))) in out.iter().zip(table).enumerate() {
        if rows.len() != *n {
            return Err(eyre!("{}: chunk {k} has {} rows, the table says {n}", path.display(), rows.len()));
        }
        if k > 0 && out[k - 1].last().is_some_and(|a| rows.first().is_some_and(|b| a.id >= b.id)) {
            return Err(eyre!("{}: chunk {k} does not follow chunk {}", path.display(), k - 1));
        }
    }
    Ok(out)
}

#[derive(Deserialize)]
struct Listing {
    group: String,
    ghost_number: u64,
    model_sha256: String,
}

/// Runs `work` on every item with `threads` threads; the results in the items' order, the first error by the same order.
pub(super) fn parallel<T: Sync, R: Send>(items: &[T], threads: usize, work: impl Fn(&T) -> Result<R> + Sync) -> Result<Vec<R>> {
    let next = AtomicUsize::new(0);
    let done = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|s| {
        for _ in 0..threads.clamp(1, items.len().max(1)) {
            s.spawn(|| {
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    let Some(item) = items.get(i) else { return };
                    let r = work(item);
                    done.lock().expect("no panic holds the lock").push((i, r));
                }
            });
        }
    });
    let mut done = done.into_inner().expect("the threads ended");
    done.sort_by_key(|(i, _)| *i);
    if done.len() != items.len() {
        return Err(eyre!("{} of {} items done", done.len(), items.len()));
    }
    done.into_iter().map(|(_, r)| r).collect()
}

fn append_frame(out: &mut impl Write, at: &mut u64, raw: &[u8]) -> Result<Frame> {
    let packed = compress(raw, LEVEL)?;
    out.write_all(&packed)?;
    let frame = Frame {
        offset: *at,
        length: packed.len() as u64,
        sha256: sha256_hex(&packed),
        raw_bytes: raw.len() as u64,
        raw_sha256: sha256_hex(raw),
    };
    *at += frame.length;
    Ok(frame)
}

/// A file written under a temporary name and renamed when it is whole.
struct NewFile {
    tmp: PathBuf,
    path: PathBuf,
    file: std::io::BufWriter<File>,
}

impl NewFile {
    fn create(path: &Path) -> Result<NewFile> {
        crate::fsutil::ensure_parent(path)?;
        let tmp = crate::fsutil::tmp_name(path);
        let file = std::io::BufWriter::new(File::create(&tmp).wrap_err_with(|| format!("creating {}", tmp.display()))?);
        Ok(NewFile { tmp, path: path.to_path_buf(), file })
    }

    fn finish(mut self) -> Result<()> {
        self.file.flush()?;
        self.file.get_ref().sync_all()?;
        std::fs::rename(&self.tmp, &self.path).wrap_err_with(|| format!("renaming into {}", self.path.display()))
    }
}

/// The listing, the manifest and the chunk table of a class: each the file the seal has, the numbers in them the seal's.
/// Every graph is bound to the seal by it, for the manifest has the sha256 of every DOT file.
pub(super) fn sealed_tables(gdir: &Path, seal: &Seal, s: &SealedClass) -> Result<(Table, Vec<Vec<Row>>)> {
    if !gdir.is_dir() {
        return Err(eyre!("REFUSED [ClassMissing] class {} of the seal: no folder {}", s.class, gdir.display()));
    }
    for name in super::seal::SEALED_FILES {
        let path = gdir.join(name);
        // the graph file is hashed while its chunks are read
        if name != TAR {
            let found = if path.exists() { sha256_file(&path)? } else { "-".to_owned() };
            s.require_file(name, &found)?;
        } else if path.exists() != s.files.contains_key(name) {
            return Err(eyre!("REFUSED [NotTheSealedClass] class {}: {name} there: {}", s.class, path.exists()));
        }
    }
    let path = gdir.join("graphs.json.zst");
    let f = File::open(&path).wrap_err_with(|| format!("reading {}", path.display()))?;
    let listing: Listing =
        serde_json::from_reader(BufReader::new(zstd::Decoder::new(f)?)).wrap_err_with(|| format!("{}", path.display()))?;
    s.require("group", &s.class, &listing.group)?;
    s.require("ghost number", s.ghost_number, listing.ghost_number)?;
    s.require("model", &seal.model_sha256, &listing.model_sha256)?;
    let table = if s.graphs == 0 { Vec::new() } else { chunk_table(&gdir.join(format!("{PART}.chunks.tsv")))? };
    let rows = manifest_rows(gdir, &table)?;
    let sealed: Table = seal.chunks.get(&s.class).into_iter().flatten().map(|c| (c.offset, c.length, c.graphs)).collect();
    if sealed != table {
        return Err(eyre!("REFUSED [NotTheSealedClass] class {}: its chunks are not those of the sealed chunk table", s.class));
    }
    s.require("graphs", s.graphs, rows.iter().map(Vec::len).sum::<usize>())?;
    Ok((table, rows))
}

/// The archive in the compressed bytes of chunk `k` of a class: exactly the sealed bytes, and exactly one frame.
pub(super) fn sealed_chunk(seal: &Seal, class: &str, k: usize, packed: &[u8]) -> Result<Vec<u8>> {
    let sealed = seal.chunks.get(class).and_then(|c| c.get(k)).map(|c| c.sha256.as_str());
    let found = sha256_hex(packed);
    if sealed != Some(found.as_str()) {
        return Err(eyre!("REFUSED [NotTheSealedChunk] {class}#{k}: sha256 {found}, the chunk table has {sealed:?}"));
    }
    decompress_all(packed).wrap_err_with(|| format!("REFUSED [NotOneFrame] {class}#{k}"))
}

fn index_class(root: &Path, seal: &Seal, s: &SealedClass) -> Result<(ClassEntry, Vec<UnitEntry>)> {
    let class = s.class.as_str();
    let gdir = class_dir(root, "graphs", class);
    let (table, rows) = sealed_tables(&gdir, seal, s)?;
    let mut tar = File::open(gdir.join(TAR))?;
    let mut tar_sha256 = Sha256::new();
    let mut ids = NewFile::create(&root.join("ids").join(format!("{class}.zst")))?;
    let mut at = 0u64;
    let mut units = Vec::new();
    let keys: Vec<Keys> = rows.iter().map(|unit| Keys::of(unit.iter().map(|r| r.id.as_str()))).collect();
    for ((k, (offset, length, graphs)), control) in table.iter().enumerate().zip(control_places(&keys)) {
        let mut packed = vec![0u8; usize::try_from(*length)?];
        tar.read_exact(&mut packed)?;
        tar_sha256.update(&packed);
        let raw = sealed_chunk(seal, class, k, &packed)?;
        let files = tar_files(&raw)?;
        if files.len() != rows[k].len() {
            return Err(eyre!(
                "REFUSED [GraphsNotTheUnit] {class}#{k}: {} files, the manifest has {} rows",
                files.len(),
                rows[k].len()
            ));
        }
        for (r, (name, dot)) in rows[k].iter().zip(files) {
            if name.strip_suffix(".dot") != Some(r.id.as_str()) || sha256_hex(&dot) != r.dot {
                return Err(eyre!("{}: chunk {k}: the file {name} is not the manifest's {}", gdir.display(), r.id));
            }
        }
        let lines: String = rows[k].iter().map(|r| format!("{}\t{}\t{}\n", r.id, r.content, r.dot)).collect();
        units.push(UnitEntry {
            class: class.to_owned(),
            unit: k,
            graphs: *graphs,
            graphs_sha256: graphs_digest(rows[k].iter().map(|r| (r.id.as_str(), r.content.as_str()))),
            ids: append_frame(&mut ids.file, &mut at, lines.as_bytes())?,
            tar: Frame {
                offset: *offset,
                length: *length,
                sha256: sha256_hex(&packed),
                raw_bytes: raw.len() as u64,
                raw_sha256: sha256_hex(&raw),
            },
            control,
        });
    }
    if tar.read(&mut [0u8])? != 0 {
        return Err(eyre!("{}: {TAR} has bytes after its last chunk", gdir.display()));
    }
    s.require_file(TAR, &crate::fsutil::hex(&tar_sha256.finalize()))?;
    ids.finish()?;
    Ok((
        ClassEntry {
            class: class.to_owned(),
            stage: s.stage.clone(),
            legs: s.legs,
            ghost_number: s.ghost_number,
            external_space: ExternalSpace::of_ghost_number(s.ghost_number)?,
            model_sha256: seal.model_sha256.clone(),
            graphs: s.graphs,
            units: s.chunks,
            chunks_sha256: s.files["L3.chunks.tsv"].clone(),
            manifest_sha256: s.files["MANIFEST.tsv.zst"].clone(),
        },
        units,
    ))
}

/// Builds and writes `ROOT/packed_index.jsonl` (and `ROOT/ids/`) for every class of the seal, or for those of `only`
/// with the others named as not indexed. Every frame of `ROOT/graphs` is read once, each file of each chunk checked against
/// the generator's manifest, and the manifest, the other files and the numbers of the class against the seal. Returns the
/// index as read back from the file.
///
/// # Errors
///
/// Another seal than the one asked for; a class of the seal that is missing; anything of a class that is not as the seal
/// has it.
pub fn build_index(root: &Path, seal: &SealInput, only: Option<&BTreeSet<String>>, threads: usize) -> Result<Index> {
    let seal = Seal::read(seal)?;
    let refused = |why: String| eyre!("REFUSED [NotTheSealedClasses] {why}");
    if let Some(c) = only.into_iter().flatten().find(|c| seal.classes.get(*c).is_none_or(|s| s.graphs == 0)) {
        return Err(refused(format!("class {c} is not in the seal, or empty there")));
    }
    let (empty, full): (Vec<&SealedClass>, Vec<&SealedClass>) = seal.classes.values().partition(|s| s.graphs == 0);
    let (run, not): (Vec<_>, Vec<_>) = full.into_iter().partition(|s| only.is_none_or(|o| o.contains(&s.class)));
    if run.is_empty() {
        return Err(refused("no class to index".into()));
    }
    let mut index = Index {
        root: root.to_path_buf(),
        seal_sha256: seal.sha256.clone(),
        chunk_table_sha256: seal.chunk_table_sha256.clone(),
        cut_from: seal.cut_from.clone(),
        classes: BTreeMap::new(),
        empty: BTreeMap::new(),
        not_indexed: not.into_iter().map(|s| s.class.clone()).collect(),
        units: BTreeMap::new(),
    };
    for s in empty {
        sealed_tables(&class_dir(root, "graphs", &s.class), &seal, s)?;
        let zero_reason = s.zero_reason.clone().expect("the seal gives a reason for every empty class");
        let e = EmptyClass { class: s.class.clone(), stage: s.stage.clone(), legs: s.legs, ghost_number: s.ghost_number, zero_reason };
        index.empty.insert(s.class.clone(), e);
    }
    let done = parallel(&run, threads, |s| index_class(root, &seal, s).wrap_err_with(|| format!("class {}", s.class)))?;
    for (c, u) in done {
        index.units.insert(c.class.clone(), u);
        index.classes.insert(c.class.clone(), c);
    }
    let path = root.join(INDEX_FILE);
    write_atomic(&path, index.text()?.as_bytes())?;
    let back = Index::read(&path)?;
    if back != index {
        return Err(eyre!("REFUSED [PackedIndex] {}: does not read back as written", path.display()));
    }
    Ok(back)
}

/// A class folder in the generator's form, for a sample, the dry run and tests: the graphs of `units` as
/// `(id, content_sha256, dot)`, sorted by id. No units: a class without a graph.
pub fn write_graph_files(dir: &Path, class: &str, ghost_number: u64, model_sha256: &str, units: &[Vec<(String, String, Vec<u8>)>]) -> Result<()> {
    std::fs::create_dir_all(dir)?;
    let listing = serde_json::json!({"group": class, "ghost_number": ghost_number, "model_sha256": model_sha256});
    write_atomic(&dir.join("graphs.json.zst"), &compress(listing.to_string().as_bytes(), 3)?)?;
    if units.is_empty() {
        return write_atomic(&dir.join("MANIFEST.tsv.zst"), &compress((MANIFEST_HEAD.to_owned() + "\n").as_bytes(), 3)?);
    }
    let mut target = NewFile::create(&dir.join(TAR))?;
    let mut table = CHUNKS_HEAD.to_owned() + "\n";
    let mut manifest = MANIFEST_HEAD.to_owned() + "\n";
    let mut at = 0u64;
    for (k, unit) in units.iter().enumerate() {
        let mut b = tar::Builder::new(Vec::new());
        for (id, content, dot) in unit {
            let mut h = tar::Header::new_ustar();
            h.set_size(dot.len() as u64);
            h.set_mode(0o644);
            h.set_mtime(0);
            h.set_cksum();
            b.append_data(&mut h, format!("{id}.dot"), &dot[..])?;
            manifest.push_str(&format!("{id}.dot\t3\t1\t1\t{content}\t{}\t{}\t{PART}\t{k}\n", sha256_hex(dot), dot.len()));
        }
        let f = append_frame(&mut target.file, &mut at, &b.into_inner()?)?;
        table.push_str(&format!("{k}\t{}\t{}\t{}\n", f.offset, f.length, unit.len()));
    }
    target.finish()?;
    write_atomic(&dir.join(format!("{PART}.chunks.tsv")), table.as_bytes())?;
    write_atomic(&dir.join("MANIFEST.tsv.zst"), &compress(manifest.as_bytes(), 3)?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::packed::seal::{ToSeal, write_seal};

    /// A seal of the folders as they are now, in a file of its own.
    fn sealed(root: &Path, b_b: (usize, usize)) -> SealInput {
        let dir = (0..).map(|n| root.join(format!("seal{n}"))).find(|d| !d.exists()).unwrap();
        std::fs::create_dir(&dir).unwrap();
        let row = |class: &str, (graphs, chunks)| ToSeal { class: class.into(), stage: "1".into(), ghost_number: 0, graphs, chunks };
        let all = [row("B_B", b_b), row("gh_B_src_B", (0, 0))];
        write_seal(&dir.join("seal.tsv"), &root.join("graphs"), "a test", None, "m", &all).unwrap()
    }

    fn index(root: &Path, threads: usize) -> Result<Index> {
        build_index(root, &sealed(root, (9, 3)), None, threads)
    }

    fn make(root: &Path) -> Vec<Vec<(String, String, Vec<u8>)>> {
        write_graph_files(&root.join("graphs/gh_B_src_B"), "gh_B_src_B", 0, "m", &[]).unwrap();
        let units: Vec<Vec<(String, String, Vec<u8>)>> = (0..3)
            .map(|k| {
                (0..(4 - k))
                    .map(|i| {
                        let id = format!("B_B-{k}{i}");
                        let dot = format!("digraph {id} {{}}\n").into_bytes();
                        (id.clone(), sha256_hex(id.as_bytes()), dot)
                    })
                    .collect()
            })
            .collect();
        write_graph_files(&root.join("graphs/B_B"), "B_B", 0, "m", &units).unwrap();
        units
    }

    #[test]
    fn the_control_sample_follows_from_the_ids_alone() {
        let ids: Vec<Vec<String>> = (0..3).map(|k| (0..1500).map(|g| format!("B_B-{k:05}{g:03}")).collect()).collect();
        let keys: Vec<Keys> = ids.iter().map(|u| Keys::of(u.iter().map(String::as_str))).collect();
        let smallest = ids.iter().flatten().map(|id| control_key(id)).min();
        let wanted = |u: &Vec<String>| -> Vec<usize> {
            let sampled = |id: &String| Some(control_key(id)) == smallest || control_key(id) % CONTROL_ONE_IN == 0;
            u.iter().enumerate().filter(|(_, id)| sampled(id)).map(|(place, _)| place).collect()
        };
        assert_eq!(control_places(&keys), ids.iter().map(wanted).collect::<Vec<_>>());
        assert!(control_places(&keys).iter().map(Vec::len).sum::<usize>() >= 2);
        assert_eq!(control_places(&[Keys::of([])]), [Vec::<usize>::new()]);
    }

    #[test]
    fn a_unit_reads_its_own_graphs() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path();
        let units = make(root);
        let index = index(root, 4).unwrap();
        assert_eq!((index.classes["B_B"].graphs, index.classes["B_B"].units), (9, 3));
        assert_eq!(index.empty["gh_B_src_B"].zero_reason, "a test");
        assert_eq!(index.classes["B_B"].external_space, ExternalSpace::DDimensional);
        for (k, unit) in units.iter().enumerate() {
            let got = index.graphs("B_B", k).unwrap();
            assert_eq!(got.iter().map(|g| (&g.id, &g.content_sha256, &g.dot)).collect::<Vec<_>>(), unit.iter().map(|g| (&g.0, &g.1, &g.2)).collect::<Vec<_>>());
        }
        let control: usize = index.units["B_B"].iter().map(|u| u.control.len()).sum();
        assert!(control >= 1, "every class is in the control sample");
        assert!(index.unit("B_B", 3).is_err() && index.unit("C", 0).is_err());
    }

    #[test]
    fn a_changed_frame_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path();
        make(root);
        let index = index(root, 1).unwrap();
        // one byte of unit 1's tar frame
        let tar = root.join("graphs/B_B/L3.tar.zst");
        let good = std::fs::read(&tar).unwrap();
        let mut bad = good.clone();
        bad[usize::try_from(index.units["B_B"][1].tar.offset).unwrap() + 20] ^= 1;
        std::fs::write(&tar, &bad).unwrap();
        assert!(index.graphs("B_B", 0).is_ok());
        assert!(format!("{:#}", index.graphs("B_B", 1).unwrap_err()).contains("FrameChanged"));
    }

    #[test]
    fn only_the_sealed_classes_as_they_were_sealed_make_an_index() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path();
        let units = make(root);
        let seal = sealed(root, (9, 3));
        let build = |seal: &SealInput| build_index(root, seal, None, 2).map_err(|e| format!("{e:#}"));
        let good = build(&seal).unwrap();
        assert_eq!(good.seal_sha256, seal.sha256);
        // another seal than the one asked for
        assert!(build(&SealInput { sha256: "0".repeat(64), ..seal.clone() }).unwrap_err().contains("NotTheSeal"));
        // one DOT file exchanged, with a manifest that agrees with it: only the seal knows
        let folder = root.join("graphs/B_B");
        let mut other = units.clone();
        other[1][0].2 = b"digraph other {}\n".to_vec();
        write_graph_files(&folder, "B_B", 0, "m", &other).unwrap();
        assert!(build(&seal).unwrap_err().contains("NotTheSealedClass"));
        build(&sealed(root, (9, 3))).unwrap();
        // a chunk too few, consistently, and with a seal of the same files but the right numbers
        write_graph_files(&folder, "B_B", 0, "m", &units[..2]).unwrap();
        assert!(build(&seal).unwrap_err().contains("NotTheSealedClass"));
        assert!(build(&sealed(root, (9, 3))).unwrap_err().contains("2 chunks with 7 graphs, the seal has 3 with 9"));
        // a file too few in a chunk whose table and manifest name it
        write_graph_files(&folder, "B_B", 0, "m", &units).unwrap();
        let (table, tar) = (chunk_table(&folder.join("L3.chunks.tsv")).unwrap(), std::fs::read(folder.join(TAR)).unwrap());
        write_graph_files(&folder, "B_B", 0, "m", &[units[0].clone(), units[1].clone(), units[2][..1].to_vec()]).unwrap();
        let short = std::fs::read(folder.join(TAR)).unwrap();
        write_graph_files(&folder, "B_B", 0, "m", &units).unwrap();
        assert_eq!(short[..table[2].0 as usize], tar[..table[2].0 as usize]);
        std::fs::write(folder.join(TAR), &short).unwrap();
        let head = format!("{CHUNKS_HEAD}\n");
        let lines: String = table
            .iter()
            .enumerate()
            .map(|(k, (o, n, g))| format!("{k}\t{o}\t{}\t{g}\n", if k == 2 { short.len() as u64 - o } else { *n }))
            .collect();
        std::fs::write(folder.join("L3.chunks.tsv"), format!("{head}{lines}")).unwrap();
        assert!(build(&sealed(root, (9, 3))).unwrap_err().contains("1 files, the manifest has 2 rows"));
        // a missing class: its folder, the folder of an empty one
        write_graph_files(&folder, "B_B", 0, "m", &units).unwrap();
        build(&seal).unwrap();
        let away = |from: &str| std::fs::rename(root.join(from), root.join("away")).unwrap();
        let back = |to: &str| std::fs::rename(root.join("away"), root.join(to)).unwrap();
        for c in ["graphs/B_B", "graphs/gh_B_src_B"] {
            away(c);
            let said = build(&seal).unwrap_err();
            assert!(said.contains("ClassMissing"), "{c}: {said}");
            back(c);
        }
        assert_eq!(build(&seal).unwrap(), good);
    }

    #[test]
    fn a_chunk_is_one_frame_with_one_archive_and_its_sealed_bytes() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path();
        make(root);
        let seal = Seal::read(&sealed(root, (9, 3))).unwrap();
        let first = &seal.chunks["B_B"][0];
        let tar = std::fs::read(root.join("graphs/B_B").join(TAR)).unwrap();
        let good = &tar[..usize::try_from(first.length).unwrap()];
        let raw = sealed_chunk(&seal, "B_B", 0, good).unwrap();
        assert_eq!(tar_files(&raw).unwrap().len(), first.graphs);
        // other bytes, also the good bytes in the place of another chunk
        assert!(sealed_chunk(&seal, "B_B", 1, good).unwrap_err().to_string().contains("NotTheSealedChunk"));
        // sealed bytes that are two frames, or a frame with a skippable one, are not a chunk
        let two = [good, good].concat();
        let skippable = [&[0x50, 0x2a, 0x4d, 0x18, 1, 0, 0, 0, 7][..], good].concat();
        for bytes in [two, skippable] {
            let mut own = seal.clone();
            own.chunks.get_mut("B_B").unwrap()[0].sha256 = sha256_hex(&bytes);
            assert!(sealed_chunk(&own, "B_B", 0, &bytes).unwrap_err().to_string().contains("NotOneFrame"));
        }
        // an archive with a second one behind it, one byte behind it, or without its end
        let end = raw.len();
        for bytes in [[&raw[..], &raw[..]].concat(), [&raw[..], &[1u8][..]].concat(), raw[..end - 1024].to_vec()] {
            assert!(tar_files(&bytes).unwrap_err().to_string().contains("BehindTheArchive"));
        }
    }

    #[test]
    fn an_index_with_another_space_total_or_order_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path();
        make(root);
        index(root, 1).unwrap();
        let path = root.join(INDEX_FILE);
        let text = std::fs::read_to_string(&path).unwrap();
        for (from, to) in [
            ("d_dimensional", "four_dimensional"),
            ("\"units\":3", "\"units\":4"),
            ("\"sealed_classes\":2", "\"sealed_classes\":3"),
            ("{\"empty\":{\"class\":\"gh_B_src_B\"", "{\"empty\":{\"class\":\"B_B\""),
            ("\"unit\":1,", "\"unit\":2,"),
            (INDEX_FORMAT, "gammaloop-renorm.packed-index/0"),
        ] {
            assert!(text.contains(from), "{from}");
            std::fs::write(&path, text.replacen(from, to, 1)).unwrap();
            assert!(Index::read(&path).is_err(), "{from} -> {to} accepted");
        }
        assert!(ExternalSpace::of_ghost_number(2).is_err());
    }
}
