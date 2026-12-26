//! The pack of one unit (`gammaloop-renorm.pack/1`): every file a unit leaves behind, in one file.
//!
//! A pack is a sequence of zstd frames: one per member ([`Member`]), then the index as JSON ([`PackIndex`]), then a zstd
//! SKIPPABLE frame ([`TRAILER_MAGIC`]) that holds the offset, the length and the sha256 of the index frame. Plain
//! `zstd -dc FILE` therefore reads every member and the index. The index names each member with the sha256 of its
//! compressed frame and of its bytes, and each graph with its state and its byte ranges in the members.
//!
//! Reading is strict: a pack whose trailer, index, frames, digests or byte ranges do not agree is refused with the
//! reason; bytes between the frames, a member twice and an unknown field are refused too.

use std::collections::BTreeMap;
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

use eyre::{Result, WrapErr, eyre};
use serde::{Deserialize, Serialize};

use crate::fsutil::sha256_hex;

/// The format named in the index and in the trailer.
pub const PACK_FORMAT: &str = "gammaloop-renorm.pack/1";
/// The magic number of the trailer (the first of zstd's skippable frames).
pub const TRAILER_MAGIC: u32 = 0x184D_2A50;
/// The compression level of the members.
pub const LEVEL: i32 = 9;
/// The trailer's text: the format, two numbers of 16 hex digits and a sha256, with three spaces.
const TRAILER_TEXT: usize = PACK_FORMAT.len() + 3 + 16 + 16 + 64;

/// The members of a pack in their order. A member is absent when it has no bytes, except those of [`REQUIRED`].
pub const MEMBERS: [&str; 6] = [
    "records",
    "journals",
    "receipts",
    "void",
    "session",
    "usage",
];
/// The members every pack holds.
pub const REQUIRED: [&str; 2] = ["session", "usage"];

/// One member: where its frame lies and what it holds.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Member {
    pub name: String,
    pub offset: u64,
    pub length: u64,
    /// sha256 of the compressed frame.
    pub sha256: String,
    pub raw_bytes: u64,
    /// sha256 of the member's bytes.
    pub raw_sha256: String,
}

/// A byte range `[offset, offset + length)` inside a member.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
pub struct Span(pub u64, pub u64);

/// How a graph of a unit ended.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
#[serde(rename_all = "snake_case")]
pub enum GraphState {
    /// A sealed record with a value.
    Ok,
    /// A sealed record: the engine refused the graph by name.
    Refused,
    /// A sealed record: the engine's evaluation failed.
    Failed,
    /// Cut at the wall limit of the last pass it ran in.
    TimedOut,
    /// Killed at the memory guard as the first graph of its process.
    Memory,
    /// The process ended without a seal, with the graph the first of its process.
    Crashed,
    /// The engine never began the graph (it cannot be imported); others began after it.
    NotStarted,
}

impl GraphState {
    /// Whether the graph still needs a result (every state but [`GraphState::Ok`]).
    pub fn is_open(self) -> bool {
        self != GraphState::Ok
    }

    /// Whether the engine left a sealed record.
    pub fn has_record(self) -> bool {
        matches!(self, GraphState::Ok | GraphState::Refused | GraphState::Failed)
    }
}

/// One graph of the unit.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct PackedGraph {
    pub id: String,
    pub content_sha256: String,
    pub state: GraphState,
    /// Why the graph is open; empty for `ok`.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub detail: String,
    /// Direct runs started for the graph, void ones included; 0: it was not to be computed here, and has no value.
    pub attempts: u32,
    /// The pass of the last attempt (1, or 2 at the second wall limit); 0 if the engine never began it.
    pub pass: u32,
    /// The engine process of the unit that made the last attempt, and the graph's place in it (from 0): the graphs before
    /// it are in the member `session`.
    pub process: u32,
    pub place: usize,
    /// Seconds of the last attempt, as the session saw it.
    pub seconds: f64,
    /// The largest resident memory of the process sampled while the graph ran, MB.
    pub peak_rss_mb: f64,
    /// The ranges of its sealed files; `None` without a sealed record.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub records: Option<Span>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub journal: Option<Span>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub receipts: Option<Span>,
}

/// The index of a pack.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct PackIndex {
    pub format: String,
    pub unit: String,
    pub class: String,
    pub chunk: usize,
    /// 0, or the number of the repair.
    pub repair: u32,
    /// What computed the unit (frozen identifiers, options, external space, digest of the graph list).
    pub identity: BTreeMap<String, String>,
    pub members: Vec<Member>,
    pub graphs: Vec<PackedGraph>,
}

/// One zstd frame with the content size and a checksum.
pub fn compress(bytes: &[u8], level: i32) -> Result<Vec<u8>> {
    let mut c = zstd::bulk::Compressor::new(level)?;
    c.include_checksum(true)?;
    c.include_contentsize(true)?;
    c.compress(bytes).wrap_err("zstd")
}

/// Refuses bytes that are not exactly one zstd frame with content.
fn one_frame(frame: &[u8]) -> Result<()> {
    if !frame.starts_with(&[0x28, 0xb5, 0x2f, 0xfd]) {
        return Err(eyre!("does not begin with a zstd frame"));
    }
    let size = zstd::zstd_safe::find_frame_compressed_size(frame)
        .map_err(|code| eyre!("not a zstd frame ({})", zstd::zstd_safe::get_error_name(code)))?;
    if size != frame.len() {
        return Err(eyre!("{} bytes after the frame's end", frame.len() - size));
    }
    Ok(())
}

/// The bytes of ONE zstd frame whose size nobody stated.
pub fn decompress_all(frame: &[u8]) -> Result<Vec<u8>> {
    one_frame(frame)?;
    zstd::decode_all(frame).wrap_err("zstd")
}

/// The bytes of ONE zstd frame of `raw_bytes` bytes: trailing bytes, another size or a damaged frame are refused.
pub fn decompress(frame: &[u8], raw_bytes: u64) -> Result<Vec<u8>> {
    one_frame(frame)?;
    let mut out = Vec::with_capacity(usize::try_from(raw_bytes)?);
    // one byte more than stated is read, so a longer content is seen and nothing larger is held
    zstd::stream::read::Decoder::new(frame)?
        .take(raw_bytes + 1)
        .read_to_end(&mut out)
        .wrap_err("zstd")?;
    if out.len() as u64 != raw_bytes {
        return Err(eyre!("the frame holds {} bytes or more, not {raw_bytes}", out.len()));
    }
    Ok(out)
}

/// The parts of a pack before it is written.
#[derive(Debug, Clone)]
pub struct PackParts {
    pub unit: String,
    pub class: String,
    pub chunk: usize,
    pub repair: u32,
    pub identity: BTreeMap<String, String>,
    /// Member name -> bytes; an empty member that is not required is left out.
    pub members: BTreeMap<String, Vec<u8>>,
    pub graphs: Vec<PackedGraph>,
}

/// The bytes of the pack of `parts`, and its index.
pub fn build(parts: &PackParts) -> Result<(Vec<u8>, PackIndex)> {
    if let Some(n) = parts.members.keys().find(|n| !MEMBERS.contains(&n.as_str())) {
        return Err(eyre!("no member {n:?} in a pack"));
    }
    let mut out = Vec::new();
    let mut members = Vec::new();
    for name in MEMBERS {
        let bytes: &[u8] = parts.members.get(name).map_or(&[], Vec::as_slice);
        if bytes.is_empty() && !REQUIRED.contains(&name) {
            continue;
        }
        let frame = compress(bytes, LEVEL)?;
        members.push(Member {
            name: name.to_owned(),
            offset: out.len() as u64,
            length: frame.len() as u64,
            sha256: sha256_hex(&frame),
            raw_bytes: bytes.len() as u64,
            raw_sha256: sha256_hex(bytes),
        });
        out.extend_from_slice(&frame);
    }
    let index = PackIndex {
        format: PACK_FORMAT.to_owned(),
        unit: parts.unit.clone(),
        class: parts.class.clone(),
        chunk: parts.chunk,
        repair: parts.repair,
        identity: parts.identity.clone(),
        members,
        graphs: parts.graphs.clone(),
    };
    check_index(&index, out.len() as u64)?;
    let text = serde_json::to_string(&index)? + "\n";
    let frame = compress(text.as_bytes(), LEVEL)?;
    let trailer = format!("{PACK_FORMAT} {:016x} {:016x} {}", out.len(), frame.len(), sha256_hex(&frame));
    debug_assert_eq!(trailer.len(), TRAILER_TEXT);
    out.extend_from_slice(&frame);
    out.extend_from_slice(&TRAILER_MAGIC.to_le_bytes());
    out.extend_from_slice(&u32::try_from(trailer.len())?.to_le_bytes());
    out.extend_from_slice(trailer.as_bytes());
    Ok((out, index))
}

/// The rules an index keeps by itself: the format, members in order without a gap from the first byte to `end` (the
/// index frame's offset), each once, the required ones there; graphs distinct, and their ranges inside the members and
/// following one another without a gap.
fn check_index(index: &PackIndex, end: u64) -> Result<()> {
    if index.format != PACK_FORMAT {
        return Err(eyre!("format {:?}, not {PACK_FORMAT}", index.format));
    }
    let mut at = 0u64;
    let mut last = None;
    for m in &index.members {
        let place = MEMBERS
            .iter()
            .position(|n| *n == m.name)
            .ok_or_else(|| eyre!("an unknown member {:?}", m.name))?;
        if last.is_some_and(|l| l >= place) {
            return Err(eyre!("member {:?} twice or out of order", m.name));
        }
        last = Some(place);
        if m.offset != at {
            return Err(eyre!("member {:?} starts at {}, not at {at}", m.name, m.offset));
        }
        at = at.checked_add(m.length).ok_or_else(|| eyre!("member {:?}: length", m.name))?;
    }
    if at != end {
        return Err(eyre!("the members end at {at}, the index starts at {end}"));
    }
    if let Some(n) = REQUIRED.iter().find(|n| !index.members.iter().any(|m| m.name == **n)) {
        return Err(eyre!("no member {n:?}"));
    }
    let raw = |name: &str| index.members.iter().find(|m| m.name == name).map_or(0, |m| m.raw_bytes);
    let mut ids = std::collections::BTreeSet::new();
    let mut next = [0u64; 3];
    for g in &index.graphs {
        if !ids.insert(g.id.as_str()) {
            return Err(eyre!("graph {} twice", g.id));
        }
        // no run gave this value: no session and no list of runs would tell of it
        if g.state == GraphState::Ok && g.attempts == 0 {
            return Err(eyre!("graph {}: ok with 0 attempts", g.id));
        }
        // a record and its journal go together, and receipts only with them; a graph without an attempt (of a control unit,
        // whose main unit has no value to compare with) repeats the state it has there and has no record of its own
        let sealed = g.state.has_record() && g.attempts > 0;
        let spans = (g.records.is_some(), g.journal.is_some(), g.receipts.is_some());
        if !matches!((sealed, spans), (true, (true, true, _)) | (false, (false, false, false))) {
            return Err(eyre!("graph {}: state {:?} and its record do not agree", g.id, g.state));
        }
        for (slot, (name, span)) in
            [("records", g.records), ("journals", g.journal), ("receipts", g.receipts)].into_iter().enumerate()
        {
            let Some(Span(offset, length)) = span else { continue };
            if offset != next[slot] {
                return Err(eyre!("graph {}: its {name} start at {offset}, not at {}", g.id, next[slot]));
            }
            next[slot] = offset.checked_add(length).ok_or_else(|| eyre!("graph {}: length", g.id))?;
        }
    }
    for (slot, name) in ["records", "journals", "receipts"].into_iter().enumerate() {
        if next[slot] != raw(name) {
            return Err(eyre!("the graphs hold {} bytes of {name}, the member {}", next[slot], raw(name)));
        }
    }
    Ok(())
}

/// A pack read and verified: its index, the sha256 and length of the file, and the bytes of the members read.
#[derive(Debug, Clone)]
pub struct Pack {
    pub index: PackIndex,
    pub sha256: String,
    pub len: u64,
    members: BTreeMap<String, Vec<u8>>,
}

impl Pack {
    /// Verifies the bytes of a whole pack: the trailer, the index, and every member's frame, size and digests.
    pub fn from_bytes(bytes: &[u8]) -> Result<Pack> {
        let (index, _) = index_of(&mut std::io::Cursor::new(bytes), bytes.len() as u64)?;
        let mut members = BTreeMap::new();
        for m in &index.members {
            let from = usize::try_from(m.offset)?;
            let frame = &bytes[from..from + usize::try_from(m.length)?];
            members.insert(m.name.clone(), member_bytes(m, frame)?);
        }
        Ok(Pack { index, sha256: sha256_hex(bytes), len: bytes.len() as u64, members })
    }

    /// Reads and verifies a pack file.
    pub fn read(path: &Path) -> Result<Pack> {
        let bytes = std::fs::read(path).wrap_err_with(|| format!("reading {}", path.display()))?;
        Pack::from_bytes(&bytes).wrap_err_with(|| format!("REFUSED [PackDamaged] {}", path.display()))
    }

    /// A member's bytes (empty if the pack has none of that name).
    pub fn member(&self, name: &str) -> &[u8] {
        self.members.get(name).map_or(&[], Vec::as_slice)
    }

    /// A range of a member.
    pub fn span(&self, name: &str, span: Span) -> Result<&[u8]> {
        let from = usize::try_from(span.0)?;
        let to = from.checked_add(usize::try_from(span.1)?).ok_or_else(|| eyre!("range"))?;
        self.member(name).get(from..to).ok_or_else(|| eyre!("a range outside the member {name}"))
    }

    /// The sha256 of a member's bytes, as the index states it (verified on reading).
    pub fn member_sha256(&self, name: &str) -> Option<&str> {
        self.index.members.iter().find(|m| m.name == name).map(|m| m.raw_sha256.as_str())
    }

    /// The graphs that still need a result.
    pub fn open_graphs(&self) -> impl Iterator<Item = &PackedGraph> {
        self.index.graphs.iter().filter(|g| g.state.is_open())
    }
}

fn member_bytes(m: &Member, frame: &[u8]) -> Result<Vec<u8>> {
    if sha256_hex(frame) != m.sha256 {
        return Err(eyre!("member {}: its frame has another sha256", m.name));
    }
    let raw = decompress(frame, m.raw_bytes).wrap_err_with(|| format!("member {}", m.name))?;
    if sha256_hex(&raw) != m.raw_sha256 {
        return Err(eyre!("member {}: its bytes have another sha256", m.name));
    }
    Ok(raw)
}

/// The index of a pack of `len` bytes and the offset of its frame, from the trailer (nothing else is read).
fn index_of<R: Read + Seek>(r: &mut R, len: u64) -> Result<(PackIndex, u64)> {
    let tail = 8 + TRAILER_TEXT as u64;
    if len < tail {
        return Err(eyre!("{len} bytes: no trailer"));
    }
    r.seek(SeekFrom::Start(len - tail))?;
    let mut t = vec![0u8; tail as usize];
    r.read_exact(&mut t)?;
    if t[..4] != TRAILER_MAGIC.to_le_bytes() || t[4..8] != u32::try_from(TRAILER_TEXT)?.to_le_bytes() {
        return Err(eyre!("no trailer (a cut or foreign file)"));
    }
    let text = std::str::from_utf8(&t[8..]).map_err(|_| eyre!("the trailer is not text"))?;
    let words: Vec<&str> = text.split(' ').collect();
    let [format, offset, length, sha] = words[..] else {
        return Err(eyre!("the trailer {text:?}"));
    };
    if format != PACK_FORMAT {
        return Err(eyre!("format {format:?}, not {PACK_FORMAT}"));
    }
    let (offset, length) = (u64::from_str_radix(offset, 16)?, u64::from_str_radix(length, 16)?);
    if offset.checked_add(length) != Some(len - tail) {
        return Err(eyre!("the index at {offset} of {length} bytes does not end at the trailer"));
    }
    r.seek(SeekFrom::Start(offset))?;
    let mut frame = vec![0u8; usize::try_from(length)?];
    r.read_exact(&mut frame)?;
    if sha256_hex(&frame) != sha {
        return Err(eyre!("the index has another sha256"));
    }
    let raw = zstd::zstd_safe::get_frame_content_size(&frame)
        .ok()
        .flatten()
        .ok_or_else(|| eyre!("the index frame states no size"))?;
    let index: PackIndex = serde_json::from_slice(&decompress(&frame, raw)?).wrap_err("the index")?;
    check_index(&index, offset)?;
    Ok((index, offset))
}

/// Reads a pack's index alone (no member): for a status or a selection, never for a verdict.
pub fn read_index(path: &Path) -> Result<PackIndex> {
    let mut f = std::fs::File::open(path).wrap_err_with(|| format!("reading {}", path.display()))?;
    let len = f.metadata()?.len();
    index_of(&mut f, len).map(|(i, _)| i).wrap_err_with(|| format!("REFUSED [PackDamaged] {}", path.display()))
}

/// Writes the pack of `parts` to `path` and proves it: temporary file, sync, rename, then the file is read back from
/// disk, compared with the bytes in memory and verified as any reader does. Returns the pack as read.
///
/// # Errors
///
/// An operating-system error (the host's), or a file that does not read back as written (`PackNotAsWritten`).
pub fn write_proven(path: &Path, parts: &PackParts) -> Result<Pack> {
    let (bytes, _) = build(parts)?;
    crate::fsutil::write_atomic(path, &bytes)?;
    let back = std::fs::read(path).wrap_err_with(|| format!("reading {} back", path.display()))?;
    if back != bytes {
        return Err(eyre!("REFUSED [PackNotAsWritten] {}: the file does not hold the bytes written", path.display()));
    }
    let pack = Pack::from_bytes(&back).wrap_err_with(|| format!("REFUSED [PackNotAsWritten] {}", path.display()))?;
    for (name, bytes) in &parts.members {
        if pack.member(name) != bytes.as_slice() {
            return Err(eyre!("REFUSED [PackNotAsWritten] {}: member {name}", path.display()));
        }
    }
    Ok(pack)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn graph(id: &str, state: GraphState, records: Option<Span>, journal: Option<Span>) -> PackedGraph {
        PackedGraph {
            id: id.into(),
            content_sha256: sha256_hex(id.as_bytes()),
            state,
            detail: String::new(),
            attempts: 1,
            pass: 1,
            process: 1,
            place: 0,
            seconds: 0.5,
            peak_rss_mb: 1.0,
            records,
            journal,
            receipts: None,
        }
    }

    fn parts() -> PackParts {
        PackParts {
            unit: "A#0".into(),
            class: "A".into(),
            chunk: 0,
            repair: 0,
            identity: [("engine_sha256".to_owned(), "e".to_owned())].into(),
            members: [
                ("records".to_owned(), b"r1\nr2\n".to_vec()),
                ("journals".to_owned(), b"j1\nj2\n".to_vec()),
                ("session".to_owned(), b"{}\n".to_vec()),
                ("usage".to_owned(), b"{}\n".to_vec()),
            ]
            .into(),
            graphs: vec![
                graph("g1", GraphState::Ok, Some(Span(0, 3)), Some(Span(0, 3))),
                graph("g2", GraphState::TimedOut, None, None),
                graph("g3", GraphState::Refused, Some(Span(3, 3)), Some(Span(3, 3))),
            ],
        }
    }

    #[test]
    fn a_pack_reads_back_member_by_member_and_graph_by_graph() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("u").join("c0.pack.zst");
        let p = write_proven(&path, &parts()).unwrap();
        assert_eq!(p.member("records"), b"r1\nr2\n");
        assert_eq!(p.span("records", p.index.graphs[2].records.unwrap()).unwrap(), b"r2\n");
        assert_eq!(p.member("void"), b"");
        assert_eq!(p.open_graphs().map(|g| g.id.as_str()).collect::<Vec<_>>(), ["g2", "g3"]);
        assert_eq!(read_index(&path).unwrap(), p.index);
        // plain zstd reads the members and the index and skips the trailer
        let all = zstd::decode_all(&std::fs::read(&path).unwrap()[..]).unwrap();
        let index = serde_json::to_string(&p.index).unwrap() + "\n";
        assert_eq!(all, [b"r1\nr2\nj1\nj2\n{}\n{}\n".as_slice(), index.as_bytes()].concat());
    }

    #[test]
    fn every_changed_byte_and_every_cut_is_refused() {
        let (bytes, _) = build(&parts()).unwrap();
        Pack::from_bytes(&bytes).unwrap();
        for i in 0..bytes.len() {
            let mut b = bytes.clone();
            b[i] ^= 0x01;
            assert!(Pack::from_bytes(&b).is_err(), "byte {i} of {} changed and accepted", bytes.len());
        }
        for n in 0..bytes.len() {
            assert!(Pack::from_bytes(&bytes[..n]).is_err(), "cut at {n} and accepted");
        }
        let mut longer = bytes.clone();
        longer.push(b'\n');
        assert!(Pack::from_bytes(&longer).is_err());
    }

    #[test]
    fn a_state_that_contradicts_its_record_and_a_gap_are_refused() {
        let mut p = parts();
        p.graphs[1].state = GraphState::Ok;
        assert!(build(&p).unwrap_err().to_string().contains("do not agree"));
        let mut p = parts();
        p.graphs[2].records = Some(Span(4, 2));
        assert!(build(&p).unwrap_err().to_string().contains("start at 4"));
        let mut p = parts();
        p.graphs.pop();
        assert!(build(&p).unwrap_err().to_string().contains("the graphs hold 3 bytes"));
        let mut p = parts();
        p.graphs[1].id = "g1".into();
        assert!(build(&p).unwrap_err().to_string().contains("twice"));
        // a graph that was not computed has no record, and no value either
        let mut p = parts();
        (p.graphs[1].state, p.graphs[1].attempts) = (GraphState::Refused, 0);
        build(&p).unwrap();
        p.graphs[1].state = GraphState::Ok;
        assert!(build(&p).unwrap_err().to_string().contains("graph g2: ok with 0 attempts"));
        let mut p = parts();
        p.graphs[2].attempts = 0;
        assert!(build(&p).unwrap_err().to_string().contains("do not agree"));
        // nor does a value with its record and journal come from no attempt
        let mut p = parts();
        p.graphs[0].attempts = 0;
        assert!(build(&p).unwrap_err().to_string().contains("graph g1: ok with 0 attempts"));
        // a record without its journal, a journal without its record, receipts without both
        for change in [
            |g: &mut [PackedGraph]| g[0].journal = None,
            |g: &mut [PackedGraph]| g[0].records = None,
            |g: &mut [PackedGraph]| g[1].receipts = Some(Span(0, 0)),
        ] {
            let mut p = parts();
            change(&mut p.graphs);
            assert!(build(&p).unwrap_err().to_string().contains("do not agree"));
        }
        let mut p = parts();
        p.members.insert("extra".into(), vec![1]);
        assert!(build(&p).unwrap_err().to_string().contains("no member"));
    }
}
