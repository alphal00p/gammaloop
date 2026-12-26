//! The Δ store of a run as the driver sees it.
//!
//! - Each worker appends to its own segment of the phase
//!   (`stores/<phase>/node<k>.w<i>.jsonl`); every line carries the item and
//!   the input hash it was written under.
//! - At the barrier, only lines of items whose result is current (verified,
//!   same input hash) are merged: the lines of an earlier attempt under other
//!   inputs, or of an item whose result was replaced, are dropped, so a re-run
//!   replaces its own earlier lines. Of a current item, only the entries its
//!   result DECLARES (key and value digest) are taken: a line of an evaluation
//!   that failed or died under the same inputs is no one's and is dropped,
//!   counted. Two taken lines with one key must hold equal values (compared by
//!   the back-end, as values); otherwise the merge stops.
//! - The merged store (`merged/<phase>/store.jsonl`) is the run input
//!   `"<phase>.store"`: a unit that reads it declares it, so its sha256 is in
//!   the unit's input hash. Workers see only the merged stores their item's
//!   units declare, plus their own segment of the current phase.
//! - A damaged line of a merged store is an error (the file is the driver's
//!   and is checksummed line by line); a damaged line of a segment (a worker
//!   killed while writing) is dropped and counted.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use eyre::{Result, eyre};
use serde::{Deserialize, Serialize};

use crate::backend::{Backend, DeltaStore};
use crate::fsutil::{append_line, read_checked_lines, write_atomic};

/// One line of a segment.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct SegmentLine {
    pub item: String,
    pub input_hash: String,
    pub key: String,
    pub value: String,
}

/// A worker's view: the declared merged stores plus its own segment.
pub struct SegmentStore {
    merged: BTreeMap<String, String>,
    own: BTreeMap<String, String>,
    segment: Option<PathBuf>,
    writer: Option<(String, String)>,
    /// What was put since the last [`SegmentStore::take_written`]: (key,
    /// sha256 of the value).
    written: Vec<(String, String)>,
    /// Number of `get` calls that found a value / did not.
    pub hits: u64,
    pub misses: u64,
}

/// The entries of a merged store file. A damaged line is an error naming
/// the file.
pub fn read_merged_store(path: &Path) -> Result<Vec<(String, String)>> {
    let (lines, bad) = read_checked_lines(path)?;
    if bad > 0 {
        return Err(eyre!(
            "the merged store {} has {bad} damaged line(s)",
            path.display()
        ));
    }
    lines
        .iter()
        .map(|l| Ok(serde_json::from_str::<(String, String)>(l)?))
        .collect()
}

/// A segment: its complete lines, the number of complete lines whose
/// checksum fails (damage: never dropped silently), and whether it ends in a
/// torn line (a worker killed while appending; harmless: that write's unit
/// had not finished).
pub struct Segment {
    pub lines: Vec<SegmentLine>,
    pub damaged: usize,
    pub torn_tail: bool,
}

/// Reads a segment file.
pub fn read_segment(path: &Path) -> Result<Segment> {
    let bytes = match std::fs::read(path) {
        Ok(b) => b,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            return Ok(Segment {
                lines: vec![],
                damaged: 0,
                torn_tail: false,
            });
        }
        Err(e) => return Err(eyre!("reading {}: {e}", path.display())),
    };
    let torn_tail = !bytes.is_empty() && bytes.last() != Some(&b'\n');
    let complete = match bytes.iter().rposition(|&b| b == b'\n') {
        Some(i) => &bytes[..=i],
        None => &bytes[..0],
    };
    let mut lines = Vec::new();
    let mut damaged = 0;
    for raw in complete.split(|&b| b == b'\n') {
        if raw.is_empty() {
            continue;
        }
        let ok = std::str::from_utf8(raw).ok().and_then(|t| {
            let (sum, payload) = t.split_once(' ')?;
            (sum == crate::fsutil::sha256_hex(payload.as_bytes()))
                .then(|| serde_json::from_str::<SegmentLine>(payload).ok())
                .flatten()
        });
        match ok {
            Some(l) => lines.push(l),
            None => damaged += 1,
        }
    }
    Ok(Segment {
        lines,
        damaged,
        torn_tail,
    })
}

/// Cuts a torn last line off a segment (its writer is dead: one writer per
/// segment, and the driver starts a slot's worker only after the last one
/// ended), so that the next line does not fuse with it.
pub fn truncate_torn_tail(path: &Path) -> Result<bool> {
    let Ok(bytes) = std::fs::read(path) else {
        return Ok(false);
    };
    if bytes.is_empty() || bytes.last() == Some(&b'\n') {
        return Ok(false);
    }
    let keep = bytes
        .iter()
        .rposition(|&b| b == b'\n')
        .map(|i| i + 1)
        .unwrap_or(0);
    let f = std::fs::OpenOptions::new().write(true).open(path)?;
    f.set_len(keep as u64)?;
    f.sync_all()?;
    Ok(true)
}

impl SegmentStore {
    /// Opens the view: `merged` files are read whole (strictly); the
    /// segment is appended to (its earlier lines are not read).
    pub fn open(merged: &[PathBuf], segment: Option<PathBuf>) -> Result<SegmentStore> {
        let mut entries = BTreeMap::new();
        for p in merged {
            for (k, v) in read_merged_store(p)? {
                entries.insert(k, v);
            }
        }
        // earlier lines of the segment are not read: they may have been
        // written under other inputs (a miss is computed again and appended);
        // a torn last line of a killed predecessor is cut off
        if let Some(s) = &segment {
            truncate_torn_tail(s)?;
        }
        Ok(SegmentStore {
            merged: entries,
            own: BTreeMap::new(),
            segment,
            writer: None,
            written: Vec::new(),
            hits: 0,
            misses: 0,
        })
    }

    /// The item and input hash the next `put`s are written under.
    pub fn set_writer(&mut self, item: &str, input_hash: &str) {
        self.writer = Some((item.to_owned(), input_hash.to_owned()));
    }

    /// The entries put since the last call (key, sha256 of the value): a
    /// unit's result lists them, and the merge checks them.
    pub fn take_written(&mut self) -> Vec<(String, String)> {
        std::mem::take(&mut self.written)
    }
}

impl DeltaStore for SegmentStore {
    fn get(&mut self, key: &str) -> Option<String> {
        let v = self.own.get(key).or_else(|| self.merged.get(key)).cloned();
        if v.is_some() {
            self.hits += 1;
        } else {
            self.misses += 1;
        }
        v
    }

    fn put(&mut self, key: &str, value: &str) -> Result<()> {
        let seg = self
            .segment
            .as_ref()
            .ok_or_else(|| eyre!("no segment to append {key} to"))?;
        let (item, input_hash) = self
            .writer
            .clone()
            .ok_or_else(|| eyre!("a store write ({key}) outside an item"))?;
        let line = SegmentLine {
            item,
            input_hash,
            key: key.to_owned(),
            value: value.to_owned(),
        };
        append_line(seg, &serde_json::to_string(&line)?)?;
        self.written
            .push((key.to_owned(), crate::fsutil::sha256_hex(value.as_bytes())));
        self.own.insert(key.to_owned(), value.to_owned());
        Ok(())
    }
}

/// What a merge did.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct MergeStats {
    pub entries: usize,
    /// Lines of items whose result is not current (other inputs, replaced).
    pub dropped_stale: usize,
    /// Lines of a current item that its result does not declare (a failed or dead evaluation of the item under
    /// the same inputs): no delivery, never merged.
    #[serde(default)]
    pub dropped_undeclared: usize,
    /// Torn last lines of segments (a worker killed while appending).
    pub torn_tails: usize,
    /// Entries written by current items, each found in the segments as
    /// written.
    #[serde(default)]
    pub accounted: usize,
}

/// Merges the segments of a phase into one store file (sorted by key, each line
/// checksummed). `current`: item id -> the input hash of its current, verified
/// result; only lines written under it count. `written`: item id -> the entries
/// its units wrote (key, sha256 of the value), from their results: every one
/// must be in a segment line of that item as written, and only those lines are
/// taken (a current item's other lines are dropped and counted). A line cut
/// short, without its newline (taken as a torn tail) or deleted stops the merge
/// by name.
pub fn merge_segments(
    backend: &dyn Backend,
    segments: &[PathBuf],
    current: &BTreeMap<String, String>,
    written: &BTreeMap<String, Vec<(String, String)>>,
    out: &Path,
) -> Result<MergeStats> {
    let mut merged: BTreeMap<String, String> = BTreeMap::new();
    let mut stats = MergeStats::default();
    // item -> key -> the value digests found in its current lines
    let mut found: BTreeMap<String, BTreeMap<String, BTreeSet<String>>> = BTreeMap::new();
    for s in segments {
        let seg = read_segment(s)?;
        if seg.damaged > 0 {
            // a damaged complete line: an entry of a current item may be
            // lost or wrong; never dropped
            return Err(eyre!(
                "store merge stopped: the segment {} has {} damaged line(s) (checksum or format); its entries cannot be trusted. Delete that segment and the phase's results (results/<phase>, units/<phase>, merged/<phase>) to recompute the phase",
                s.display(),
                seg.damaged
            ));
        }
        stats.torn_tails += seg.torn_tail as usize;
        for l in seg.lines {
            if current.get(&l.item) != Some(&l.input_hash) {
                stats.dropped_stale += 1;
                continue;
            }
            // only what a result declares is a delivery
            let sha = crate::fsutil::sha256_hex(l.value.as_bytes());
            if !written
                .get(&l.item)
                .is_some_and(|w| w.iter().any(|(k, s)| *k == l.key && *s == sha))
            {
                stats.dropped_undeclared += 1;
                continue;
            }
            found
                .entry(l.item.clone())
                .or_default()
                .entry(l.key.clone())
                .or_default()
                .insert(sha);
            match merged.get(&l.key) {
                Some(old) => {
                    if !backend.values_equal(old, &l.value)? {
                        return Err(eyre!(
                            "store merge stopped: key {:?} has two different values ({old} in an earlier segment, {} in {})",
                            l.key,
                            l.value,
                            s.display()
                        ));
                    }
                }
                None => {
                    merged.insert(l.key, l.value);
                }
            }
        }
    }
    // every entry a current item's units wrote, as written; no other line
    for (item, list) in written {
        if !current.contains_key(item) {
            continue;
        }
        let have = found.get(item);
        for (key, sha) in list {
            if !have
                .and_then(|h| h.get(key))
                .is_some_and(|s| s.contains(sha))
            {
                return Err(eyre!(
                    "store merge stopped: the entry {key:?} written by item {item} (its result lists it) is missing from the segments or differs from what was written (a line deleted, cut short or edited); delete the phase's segments and results (stores/<phase>, results/<phase>, units/<phase>, merged/<phase>) to recompute the phase"
                ));
            }
            stats.accounted += 1;
        }
    }
    let mut text = String::new();
    for (k, v) in &merged {
        text.push_str(&crate::fsutil::checked_line(&serde_json::to_string(&(
            k, v,
        ))?));
    }
    write_atomic(out, text.as_bytes())?;
    stats.entries = merged.len();
    Ok(stats)
}

/// The segment files of a directory, sorted.
pub fn list_segments(dir: &Path) -> Result<Vec<PathBuf>> {
    let mut v = Vec::new();
    if let Ok(rd) = std::fs::read_dir(dir) {
        for e in rd {
            let p = e?.path();
            if p.extension().is_some_and(|x| x == "jsonl") {
                v.push(p);
            }
        }
    }
    v.sort();
    Ok(v)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_damaged_line_of_a_merged_store_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("store.jsonl");
        crate::fsutil::append_line(&p, "[\"a\",\"1\"]").unwrap();
        assert_eq!(read_merged_store(&p).unwrap().len(), 1);
        let t = std::fs::read_to_string(&p)
            .unwrap()
            .replace("\"1\"", "\"2\"");
        std::fs::write(&p, t).unwrap();
        assert!(read_merged_store(&p).is_err());
    }

    #[test]
    fn a_damaged_segment_line_stops_the_merge_and_a_torn_tail_does_not() {
        let dir = tempfile::tempdir().unwrap();
        let seg = dir.path().join("node0.w0.jsonl");
        let mut s = SegmentStore::open(&[], Some(seg.clone())).unwrap();
        s.set_writer("c1", "h1");
        s.put("k1", "1").unwrap();
        s.put("k2", "2").unwrap();
        let cfg: toml::Table = toml::from_str(
            "name = \"synthetic\"\n[[phases]]\nid = \"p\"\norder = 1\n[[classes]]\nphase = \"p\"\nname = \"A\"\nunits = 1\n",
        )
        .unwrap();
        let b = <crate::synthetic::SyntheticFactory as crate::backend::BackendFactory>::create(
            &crate::synthetic::SyntheticFactory,
            &cfg,
            dir.path(),
        )
        .unwrap();
        let cur: BTreeMap<String, String> = [("c1".to_owned(), "h1".to_owned())].into();
        let mut written: BTreeMap<String, Vec<(String, String)>> =
            [("c1".to_owned(), s.take_written())].into();
        let out = dir.path().join("store.jsonl");
        // a torn tail (of a write whose unit never finished): merged without it, counted
        let mut f = std::fs::OpenOptions::new().append(true).open(&seg).unwrap();
        use std::io::Write;
        f.write_all(b"abc {\"item\":").unwrap();
        let st =
            merge_segments(b.as_ref(), std::slice::from_ref(&seg), &cur, &written, &out).unwrap();
        assert_eq!((st.entries, st.torn_tails, st.accounted), (2, 1, 2));
        // the next writer cuts the torn tail off
        let mut s2 = SegmentStore::open(&[], Some(seg.clone())).unwrap();
        s2.set_writer("c1", "h1");
        s2.put("k3", "3").unwrap();
        written.get_mut("c1").unwrap().extend(s2.take_written());
        let st =
            merge_segments(b.as_ref(), std::slice::from_ref(&seg), &cur, &written, &out).unwrap();
        assert_eq!((st.entries, st.torn_tails, st.accounted), (3, 0, 3));
        // one flipped byte in a complete line: a named stop
        let mut bytes = std::fs::read(&seg).unwrap();
        bytes[70] ^= 1;
        std::fs::write(&seg, bytes).unwrap();
        let e = merge_segments(b.as_ref(), std::slice::from_ref(&seg), &cur, &written, &out)
            .unwrap_err();
        assert!(format!("{e:#}").contains("damaged line"));
    }

    // A line of a finished item cut short, without its final newline or deleted is never dropped
    // silently: the item's result lists it
    #[test]
    fn a_missing_or_short_line_of_a_finished_item_stops_the_merge() {
        let dir = tempfile::tempdir().unwrap();
        let cfg: toml::Table = toml::from_str(
            "name = \"synthetic\"\n[[phases]]\nid = \"p\"\norder = 1\n[[classes]]\nphase = \"p\"\nname = \"A\"\nunits = 1\n",
        )
        .unwrap();
        let b = <crate::synthetic::SyntheticFactory as crate::backend::BackendFactory>::create(
            &crate::synthetic::SyntheticFactory,
            &cfg,
            dir.path(),
        )
        .unwrap();
        let cur: BTreeMap<String, String> = [("c1".to_owned(), "h1".to_owned())].into();
        let out = dir.path().join("store.jsonl");
        let fresh = |name: &str| {
            let seg = dir.path().join(name);
            let mut s = SegmentStore::open(&[], Some(seg.clone())).unwrap();
            s.set_writer("c1", "h1");
            s.put("k1", "1").unwrap();
            s.put("k2", "2").unwrap();
            let w: BTreeMap<String, Vec<(String, String)>> =
                [("c1".to_owned(), s.take_written())].into();
            (seg, w)
        };
        let text = |seg: &Path| std::fs::read_to_string(seg).unwrap();
        // intact: both accounted
        let (seg, w) = fresh("a.jsonl");
        let st = merge_segments(b.as_ref(), std::slice::from_ref(&seg), &cur, &w, &out).unwrap();
        assert_eq!(st.accounted, 2);
        // the final newline removed (taken as a torn tail before)
        let (seg, w) = fresh("b.jsonl");
        let t = text(&seg);
        std::fs::write(&seg, t.trim_end_matches('\n')).unwrap();
        let e = merge_segments(b.as_ref(), std::slice::from_ref(&seg), &cur, &w, &out).unwrap_err();
        assert!(format!("{e:#}").contains("\"k2\""), "{e:#}");
        // the last line cut by half
        let (seg, w) = fresh("c.jsonl");
        let t = text(&seg);
        let last = t.trim_end_matches('\n').rfind('\n').unwrap() + 1;
        std::fs::write(&seg, &t[..last + (t.len() - last) / 2]).unwrap();
        let e = merge_segments(b.as_ref(), std::slice::from_ref(&seg), &cur, &w, &out).unwrap_err();
        assert!(format!("{e:#}").contains("missing"), "{e:#}");
        // the first line deleted (a line begins with a newline)
        let (seg, w) = fresh("d.jsonl");
        let t = text(&seg);
        let body = t.trim_start_matches('\n');
        std::fs::write(&seg, &body[body.find('\n').unwrap() + 1..]).unwrap();
        let e = merge_segments(b.as_ref(), std::slice::from_ref(&seg), &cur, &w, &out).unwrap_err();
        assert!(format!("{e:#}").contains("\"k1\""), "{e:#}");
        // a line duplicated: harmless (the same entry twice)
        let (seg, w) = fresh("e.jsonl");
        let t = text(&seg);
        let body = t.trim_start_matches('\n');
        std::fs::write(
            &seg,
            format!("{t}{}", &body[..body.find('\n').unwrap() + 1]),
        )
        .unwrap();
        merge_segments(b.as_ref(), std::slice::from_ref(&seg), &cur, &w, &out).unwrap();
        // a line rewritten with another value and a valid checksum (verification 3, m1)
        let (seg, w) = fresh("g.jsonl");
        let other = dir.path().join("g2.jsonl");
        let mut s2 = SegmentStore::open(&[], Some(other.clone())).unwrap();
        s2.set_writer("c1", "h1");
        s2.put("k1", "9").unwrap();
        s2.put("k2", "2").unwrap();
        std::fs::rename(&other, &seg).unwrap();
        let e = merge_segments(b.as_ref(), std::slice::from_ref(&seg), &cur, &w, &out).unwrap_err();
        assert!(format!("{e:#}").contains("\"k1\""), "{e:#}");
        // a line of the item that its result does not declare (an evaluation that failed or died under the same
        // inputs): dropped and counted, never merged
        let (seg, mut w) = fresh("f.jsonl");
        w.get_mut("c1").unwrap().pop();
        let st = merge_segments(b.as_ref(), std::slice::from_ref(&seg), &cur, &w, &out).unwrap();
        assert_eq!((st.entries, st.accounted, st.dropped_undeclared), (1, 1, 1));
        assert_eq!(read_merged_store(&out).unwrap(), vec![("k1".to_owned(), "1".to_owned())]);
        // a current item whose result declares no entry: none of its lines is taken
        let (seg, _) = fresh("h.jsonl");
        let none: BTreeMap<String, Vec<(String, String)>> = [("c1".to_owned(), vec![])].into();
        let st = merge_segments(b.as_ref(), std::slice::from_ref(&seg), &cur, &none, &out).unwrap();
        assert_eq!((st.entries, st.dropped_undeclared), (0, 2));
    }

    // two current items that DECLARE one key with two values: the merge stops by name (only what no result
    // declares is dropped)
    #[test]
    fn two_declared_values_of_one_key_stop_the_merge() {
        let dir = tempfile::tempdir().unwrap();
        let cfg: toml::Table = toml::from_str(
            "name = \"synthetic\"\n[[phases]]\nid = \"p\"\norder = 1\n[[classes]]\nphase = \"p\"\nname = \"A\"\nunits = 1\n",
        )
        .unwrap();
        let b = <crate::synthetic::SyntheticFactory as crate::backend::BackendFactory>::create(
            &crate::synthetic::SyntheticFactory,
            &cfg,
            dir.path(),
        )
        .unwrap();
        let mut written: BTreeMap<String, Vec<(String, String)>> = BTreeMap::new();
        let mut segs = Vec::new();
        for (item, v) in [("c1", "1"), ("c2", "2")] {
            let seg = dir.path().join(format!("{item}.jsonl"));
            let mut s = SegmentStore::open(&[], Some(seg.clone())).unwrap();
            s.set_writer(item, "h");
            s.put("k", v).unwrap();
            written.insert(item.to_owned(), s.take_written());
            segs.push(seg);
        }
        let cur: BTreeMap<String, String> = [("c1".to_owned(), "h".to_owned()), ("c2".to_owned(), "h".to_owned())].into();
        let e = merge_segments(b.as_ref(), &segs, &cur, &written, &dir.path().join("out.jsonl")).unwrap_err();
        assert!(format!("{e:#}").contains("two different values"), "{e:#}");
    }

    #[test]
    fn a_put_outside_an_item_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let mut s = SegmentStore::open(&[], Some(dir.path().join("s.jsonl"))).unwrap();
        assert!(s.put("k", "1").is_err());
        s.set_writer("c1", "h1");
        s.put("k", "1").unwrap();
        assert_eq!(s.get("k").as_deref(), Some("1"));
    }
}
