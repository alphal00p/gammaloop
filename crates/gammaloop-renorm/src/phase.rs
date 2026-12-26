//! The state of a phase as the files of the run directory say it: which work
//! items remain, which results are valid, and the merged class sums.
//!
//! Work items:
//! - a **chunk** of the manifest, minus the units handed to the heavy lane or
//!   quarantined;
//! - a **part** of a bisected chunk (`<chunk>~0`, `<chunk>~01`, ...), after a
//!   chunk crashed twice without a known unit;
//! - a **heavy** unit (`<unit>` in the heavy lane: watchdog, RSS guard, a
//!   second crash, or predicted RSS above the normal lane's guard);
//! - a **diagnosis** of a unit whose checks failed (reference route against
//!   cache route).
//!
//! The state is recomputed from the files (markers created with `O_EXCL`,
//! result files renamed into place), so two drivers on two nodes and a driver
//! restarted after a kill see the same state.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use eyre::{Result, eyre};
use serde::{Deserialize, Serialize};

use crate::backend::{Backend, PhaseSums, UnitOutcome, UnitSpec};
use crate::chunkfile::{Invalid, Proof, ResultFile, UnitResult, read_result};
use crate::config::Layout;
use crate::fsutil::{create_exclusive, read_json, sha256_parts, utc_stamp};
use crate::manifest::{Chunk, Manifest, input_hash};

/// The lane an item runs in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Lane {
    Normal,
    Heavy,
}

/// What an item is.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ItemKind {
    Chunk,
    Part,
    Heavy,
    Diagnose,
}

/// A work item.
#[derive(Debug, Clone)]
pub struct Item {
    pub id: String,
    pub kind: ItemKind,
    pub lane: Lane,
    pub chunk: String,
    pub class: String,
    pub stratum: String,
    pub priority: u8,
    /// Units to evaluate.
    pub units: Vec<UnitSpec>,
    /// Units of the chunk handed elsewhere (heavy lane, quarantine).
    pub deferred: Vec<String>,
    pub input_hash: String,
    pub result_path: PathBuf,
    pub spill_path: Option<PathBuf>,
    pub predicted_s: f64,
    pub predicted_rss_mb: f64,
}

/// A lane marker (`marks/<phase>/<kind>/<unit>.json`). It holds for the
/// cause it records only: the build and the unit's input hash at the time.
/// Under another build or other inputs it is ignored (the unit is tried
/// again).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Mark {
    pub unit: String,
    pub chunk: String,
    pub reason: String,
    pub node: usize,
    pub utc: String,
    #[serde(default)]
    pub build: String,
    #[serde(default)]
    pub unit_hash: String,
}

/// A bisection marker (`marks/<phase>/split/<item>.json`).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct SplitMark {
    pub item: String,
    pub parts: Vec<Vec<String>>,
    pub reason: String,
    pub utc: String,
    #[serde(default)]
    pub build: String,
    #[serde(default)]
    pub item_hash: String,
}

/// Immutable context of a phase during one drive.
pub struct PhaseCtx<'a> {
    pub layout: &'a Layout,
    pub phase: &'a str,
    pub manifest: &'a Manifest,
    /// The build string of the input hashes: the back-end's build id and the
    /// sha256 of the worker executable.
    pub build: &'a str,
    /// `config::RunConfig::science_text` of the run.
    pub science_text: &'a str,
    pub shas: &'a BTreeMap<String, String>,
    pub rss_guard_mb: f64,
    /// What every result's proof must say (inputs filled per item).
    pub proof: &'a Proof,
    /// Delete a corrupted result file (a drive) or only report it (`merge`).
    pub delete_corrupt: bool,
}

impl PhaseCtx<'_> {
    /// The proof a result of these units must carry.
    pub fn expected_proof(&self, units: &[UnitSpec]) -> Proof {
        let mut p = self.proof.clone();
        for u in units {
            for n in &u.inputs {
                if let Some(sha) = self.shas.get(n) {
                    p.inputs.insert(n.clone(), sha.clone());
                }
            }
        }
        p
    }

    /// The input hash of the heavy-lane item of a unit.
    pub fn unit_hash(&self, u: &UnitSpec) -> Result<String> {
        self.hash_of(&format!("unit:{}", u.id), std::slice::from_ref(u))
    }

    /// The input hash of the units `units` of the item, chunk or part `id` under this phase's build, science and
    /// input files: [`item_hash`].
    pub fn hash_of(&self, id: &str, units: &[UnitSpec]) -> Result<String> {
        item_hash(self.build, self.science_text, self.shas, id, units)
    }
}

/// THE input hash of the units `units` of the item, chunk or part `id` under the build `build`, the science text
/// `science_text` and the input files' sha256 `shas` (`manifest::input_hash`): the one routine of the scan's unit,
/// chunk and part hashes and of the driver's marks (a copy of it in the driver could drift apart).
pub fn item_hash(
    build: &str,
    science_text: &str,
    shas: &BTreeMap<String, String>,
    id: &str,
    units: &[UnitSpec],
) -> Result<String> {
    input_hash(id, build, science_text, units, shas)
}

/// Creates a lane marker exclusively; `false` if it existed.
pub fn put_mark(layout: &Layout, phase: &str, kind: &str, m: &Mark) -> Result<bool> {
    let text = serde_json::to_string_pretty(m)? + "\n";
    let path = layout.mark(phase, kind, &m.unit);
    if create_exclusive(&path, text.as_bytes())? {
        return Ok(true);
    }
    // a marker of another cause (other build or inputs) is replaced
    match read_json::<Mark>(&path) {
        Ok(old) if old.build == m.build && old.unit_hash == m.unit_hash => Ok(false),
        _ => {
            crate::fsutil::write_atomic(&path, text.as_bytes())?;
            Ok(true)
        }
    }
}

fn read_marks(layout: &Layout, phase: &str, kind: &str) -> Result<BTreeMap<String, Mark>> {
    let mut out = BTreeMap::new();
    if let Ok(rd) = std::fs::read_dir(layout.marks_dir(phase, kind)) {
        for e in rd {
            let p = e?.path();
            if p.extension().is_some_and(|x| x == "json") {
                // a marker is written with O_EXCL then filled: tolerate a
                // marker caught between the two (retried at the next scan)
                if let Ok(m) = read_json::<Mark>(&p) {
                    out.insert(m.unit.clone(), m);
                }
            }
        }
    }
    Ok(out)
}

fn read_splits(layout: &Layout, phase: &str) -> Result<BTreeMap<String, SplitMark>> {
    let mut out = BTreeMap::new();
    if let Ok(rd) = std::fs::read_dir(layout.marks_dir(phase, "split")) {
        for e in rd {
            let p = e?.path();
            if p.extension().is_some_and(|x| x == "json")
                && let Ok(m) = read_json::<SplitMark>(&p)
            {
                out.insert(m.item.clone(), m);
            }
        }
    }
    Ok(out)
}

/// Creates a bisection marker for `item` (halves of `units`).
pub fn put_split(
    layout: &Layout,
    phase: &str,
    item: &str,
    units: &[String],
    reason: &str,
    build: &str,
) -> Result<bool> {
    let mid = units.len().div_ceil(2);
    let m = SplitMark {
        item: item.to_owned(),
        parts: vec![units[..mid].to_vec(), units[mid..].to_vec()],
        reason: reason.to_owned(),
        utc: utc_stamp(),
        build: build.to_owned(),
        item_hash: String::new(),
    };
    let text = serde_json::to_string_pretty(&m)? + "\n";
    let path = layout.mark(phase, "split", item);
    if create_exclusive(&path, text.as_bytes())? {
        return Ok(true);
    }
    match read_json::<SplitMark>(&path) {
        Ok(old) if old.build == build => Ok(false),
        _ => {
            crate::fsutil::write_atomic(&path, text.as_bytes())?;
            Ok(true)
        }
    }
}

/// The result of a scan.
#[derive(Debug, Default)]
pub struct Scan {
    /// Items still to do, in scheduling order.
    pub items: Vec<Item>,
    /// Every chunk is complete (its units all resolved).
    pub complete: bool,
    /// Verified result files used for the phase: item id -> (path, sha256).
    pub verified: BTreeMap<String, (PathBuf, String)>,
    /// Verified items: item id -> the input hash of its result (the store
    /// lines written under it are current).
    pub verified_hash: BTreeMap<String, String>,
    /// Verified items: item id -> the Δ-store entries its units wrote (key,
    /// sha256 of the value); every one must be in the segments.
    pub store_writes: BTreeMap<String, Vec<(String, String)>>,
    /// Result files found corrupted (deleted so they are recomputed).
    pub corrupt: Vec<PathBuf>,
    /// Units per stratum (planned).
    pub planned: BTreeMap<String, usize>,
    pub heavy_marks: usize,
    pub quarantined: BTreeMap<String, Mark>,
    pub stopped_strata: BTreeSet<String>,
}

/// The Δ-store entries the units of a result file wrote.
fn store_writes(f: &ResultFile) -> Vec<(String, String)> {
    f.units
        .iter()
        .flat_map(|u| u.store.iter().cloned())
        .collect()
}

/// A cache of verified result files (path -> (mtime, len, file)).
#[derive(Default)]
pub struct VerifyCache {
    seen: BTreeMap<PathBuf, (std::time::SystemTime, u64, ResultFile)>,
    /// Input hashes of items (fixed while the inputs are).
    hashes: BTreeMap<String, String>,
    /// Result files whose proof differed from the run's (reported once).
    pub foreign: BTreeSet<PathBuf>,
}

impl VerifyCache {
    fn get(
        &mut self,
        path: &PathBuf,
        hash: &str,
        ctx: &PhaseCtx,
        units: &[UnitSpec],
    ) -> std::result::Result<ResultFile, Invalid> {
        let meta = std::fs::metadata(path).map_err(|e| match e.kind() {
            std::io::ErrorKind::NotFound => Invalid::Missing,
            _ => Invalid::Unreadable(format!("{}: {e}", path.display())),
        })?;
        let modified = meta.modified().map_err(|e| Invalid::Unreadable(format!("{}: {e}", path.display())))?;
        let key = (modified, meta.len());
        let f = match self.seen.get(path) {
            Some((m, l, f)) if (*m, *l) == key => f.clone(),
            _ => {
                // a light copy only (no rows, no records): memory bounded by the number of units
                let f = read_result(path, None)?
                    .lite()
                    .map_err(|e| Invalid::Corrupt(format!("{e:#}")))?;
                self.seen.insert(path.clone(), (key.0, key.1, f.clone()));
                f
            }
        };
        if f.header.input_hash != hash {
            return Err(Invalid::Stale);
        }
        // the proof covers the inputs of the units the file holds
        let held: BTreeSet<&String> = f.header.units.iter().collect();
        let in_file: Vec<UnitSpec> = units
            .iter()
            .filter(|u| held.contains(&u.id))
            .cloned()
            .collect();
        if f.header.proof != ctx.expected_proof(&in_file) {
            // computed by another binary, configuration or input files than
            // the run's: not a result of this run
            self.foreign.insert(path.clone());
            return Err(Invalid::Stale);
        }
        Ok(f)
    }

    fn hash(&mut self, id: &str, f: impl FnOnce() -> Result<String>) -> Result<String> {
        if let Some(h) = self.hashes.get(id) {
            return Ok(h.clone());
        }
        let h = f()?;
        self.hashes.insert(id.to_owned(), h.clone());
        Ok(h)
    }
}

fn part_units(chunk: &Chunk, ids: &[String]) -> Vec<UnitSpec> {
    let set: BTreeSet<&String> = ids.iter().collect();
    chunk
        .units
        .iter()
        .filter(|u| set.contains(&u.id))
        .cloned()
        .collect()
}

/// The node (claim half) an item belongs to.
pub fn home_node(item: &str, nodes: usize) -> usize {
    let h = sha256_parts(&[item]);
    (u64::from_str_radix(&h[..12], 16).unwrap_or(0) % nodes.max(1) as u64) as usize
}

/// Unit outcomes of a phase gathered from the verified files.
#[derive(Debug, Default)]
pub struct Gathered {
    /// Unit -> (item, its result: a light copy when it has a source).
    pub units: BTreeMap<String, (String, UnitResult)>,
    /// Unit -> the verified result file it was read from and that file's
    /// sha256: the class sums read the unit's rows from it again.
    pub sources: BTreeMap<String, (PathBuf, String)>,
    /// Units delivered a second time with the same content (kept once).
    pub duplicates: usize,
    /// Units delivered twice whose content hashes differ: (unit, the first
    /// delivery's item and file, the second's). The class sums ask the
    /// back-end whether they are the same result (`Backend::same_delivery`).
    pub second_deliveries: Vec<SecondDelivery>,
}

/// A unit delivered a second time with other bytes than the first.
#[derive(Debug, Clone)]
pub struct SecondDelivery {
    pub unit: String,
    /// The items that delivered it, first and second.
    pub items: (String, String),
    /// Their result files (absent for a result given in memory).
    pub files: (Option<PathBuf>, Option<PathBuf>),
    /// The second delivery as given (complete when it has no file).
    pub second: UnitResult,
}

impl Gathered {
    /// Adds the result of a unit delivered by `item`. A second delivery of a
    /// unit is compared with the first by content hash: equal, it is kept
    /// once and counted; different, it is refused by name with both hashes
    /// (never "the last wins").
    pub fn add(&mut self, item: &str, r: &UnitResult) -> Result<()> {
        self.add_from(item, r, None)
    }

    /// [`Gathered::add`] of a unit read from the verified file `source`
    /// (path, the file's sha256).
    pub fn add_from(
        &mut self,
        item: &str,
        r: &UnitResult,
        source: Option<(&Path, &str)>,
    ) -> Result<()> {
        if let Some((first_item, first)) = self.units.get(&r.unit) {
            let a = first.content_sha256()?;
            let b = r.content_sha256()?;
            if a == b {
                self.duplicates += 1;
                return Ok(());
            }
            // decided on the content by the back-end when the sums are made
            self.second_deliveries.push(SecondDelivery {
                unit: r.unit.clone(),
                items: (first_item.clone(), item.to_owned()),
                files: (
                    self.sources.get(&r.unit).map(|(p, _)| p.clone()),
                    source.map(|(p, _)| p.to_path_buf()),
                ),
                second: r.clone(),
            });
            return Ok(());
        }
        self.units
            .insert(r.unit.clone(), (item.to_owned(), r.clone()));
        if let Some((p, sha)) = source {
            self.sources
                .insert(r.unit.clone(), (p.to_path_buf(), sha.to_owned()));
        }
        Ok(())
    }
}

/// Scans a phase.
pub fn scan(
    ctx: &PhaseCtx,
    cache: &mut VerifyCache,
    gathered: Option<&mut Gathered>,
) -> Result<Scan> {
    let layout = ctx.layout;
    let phase = ctx.phase;
    let by_id: BTreeMap<&str, &UnitSpec> = ctx
        .manifest
        .chunks
        .iter()
        .flat_map(|c| c.units.iter().map(|u| (u.id.as_str(), u)))
        .collect();
    // marks hold for the cause they record only (this build, these inputs)
    let mut keep_mark = |m: &Mark| -> Result<bool> {
        let Some(u) = by_id.get(m.unit.as_str()) else {
            return Ok(false);
        };
        let h = cache.hash(&format!("unit:{}", u.id), || ctx.unit_hash(u))?;
        Ok(m.build == ctx.build && m.unit_hash == h)
    };
    let mut heavy = BTreeMap::new();
    for (k, m) in read_marks(layout, phase, "heavy")? {
        if keep_mark(&m)? {
            heavy.insert(k, m);
        }
    }
    let mut quarantine = BTreeMap::new();
    for (k, m) in read_marks(layout, phase, "quarantine")? {
        if keep_mark(&m)? {
            quarantine.insert(k, m);
        }
    }
    let splits: BTreeMap<String, SplitMark> = read_splits(layout, phase)?
        .into_iter()
        .filter(|(_, m)| m.build == ctx.build)
        .collect();
    let mut stopped = BTreeSet::new();
    if let Ok(rd) = std::fs::read_dir(layout.stops_dir(phase)) {
        for e in rd {
            let p = e?.path();
            if let Ok(v) = read_json::<serde_json::Value>(&p)
                && let Some(s) = v.get("stratum").and_then(|s| s.as_str())
            {
                stopped.insert(s.to_owned());
            }
        }
    }
    let mut scan = Scan {
        heavy_marks: heavy.len(),
        quarantined: quarantine.clone(),
        stopped_strata: stopped,
        ..Default::default()
    };
    let mut gathered = gathered;
    let mut complete = true;
    let mut heavy_items = Vec::new();
    let mut diag_items = Vec::new();
    for chunk in &ctx.manifest.chunks {
        *scan.planned.entry(chunk.stratum.clone()).or_default() += chunk.units.len();
        let chash = cache.hash(&chunk.id, || ctx.hash_of(&chunk.id, &chunk.units))?;
        let mut resolved_heavy: Vec<String> = Vec::new();
        // the units of this chunk in the heavy lane / quarantine
        for u in &chunk.units {
            let in_q = quarantine.contains_key(&u.id);
            let in_h = heavy.contains_key(&u.id);
            if in_h && !in_q {
                let uhash = cache.hash(&format!("unit:{}", u.id), || ctx.unit_hash(u))?;
                let path = layout.unit_result(phase, &u.id);
                match cache.get(&path, &uhash, ctx, std::slice::from_ref(u)) {
                    Err(Invalid::Unreadable(why)) => return Err(eyre!("a result file cannot be read: {why}")),
                    Ok(f) => {
                        scan.verified.insert(
                            format!("unit:{}", u.id),
                            (path.clone(), f.file_sha256.clone()),
                        );
                        scan.verified_hash
                            .insert(format!("unit:{}", u.id), uhash.clone());
                        scan.store_writes
                            .insert(format!("unit:{}", u.id), store_writes(&f));
                        if let Some(g) = gathered.as_deref_mut() {
                            for r in &f.units {
                                g.add_from(
                                    &format!("unit:{}", u.id),
                                    r,
                                    Some((&path, &f.file_sha256)),
                                )?;
                            }
                        }
                        resolved_heavy.push(u.id.clone());
                        push_diag(ctx, chunk, &f, &mut diag_items)?;
                    }
                    Err(e) => {
                        if matches!(e, Invalid::Corrupt(_)) {
                            scan.corrupt.push(path.clone());
                            if ctx.delete_corrupt {
                                let _ = std::fs::remove_file(&path);
                            }
                        }
                        complete = false;
                        heavy_items.push(Item {
                            id: format!("unit:{}", u.id),
                            kind: ItemKind::Heavy,
                            lane: Lane::Heavy,
                            chunk: chunk.id.clone(),
                            class: chunk.class.clone(),
                            stratum: chunk.stratum.clone(),
                            priority: chunk.priority,
                            units: vec![u.clone()],
                            deferred: vec![],
                            input_hash: uhash,
                            result_path: path,
                            spill_path: None,
                            predicted_s: u.predicted_s,
                            predicted_rss_mb: u.predicted_rss_mb,
                        });
                    }
                }
            } else if in_q {
                resolved_heavy.push(u.id.clone());
            }
        }
        // the chunk's own result
        let cpath = layout.chunk_result(phase, &chunk.class, &chunk.id);
        let own_ok = match cache.get(&cpath, &chash, ctx, &chunk.units) {
            Err(Invalid::Unreadable(why)) => return Err(eyre!("a result file cannot be read: {why}")),
            Ok(f) => {
                let covered: BTreeSet<&String> =
                    f.header.units.iter().chain(&f.header.deferred).collect();
                let all: BTreeSet<&String> = chunk.units.iter().map(|u| &u.id).collect();
                let deferred_resolved =
                    f.header.deferred.iter().all(|d| resolved_heavy.contains(d));
                if covered == all {
                    scan.verified
                        .insert(chunk.id.clone(), (cpath.clone(), f.file_sha256.clone()));
                    scan.verified_hash.insert(chunk.id.clone(), chash.clone());
                    scan.store_writes.insert(chunk.id.clone(), store_writes(&f));
                    if let Some(g) = gathered.as_deref_mut() {
                        for r in &f.units {
                            g.add_from(&chunk.id, r, Some((&cpath, &f.file_sha256)))?;
                        }
                    }
                    push_diag(ctx, chunk, &f, &mut diag_items)?;
                    if !deferred_resolved {
                        complete = false;
                    }
                    true
                } else {
                    false
                }
            }
            Err(Invalid::Corrupt(_)) => {
                scan.corrupt.push(cpath.clone());
                if ctx.delete_corrupt {
                    let _ = std::fs::remove_file(&cpath);
                }
                false
            }
            Err(_) => false,
        };
        if own_ok {
            continue;
        }
        // bisected chunk: its parts
        if splits.contains_key(&chunk.id) {
            let mut stack: Vec<(String, Vec<String>)> = Vec::new();
            let s = &splits[&chunk.id];
            for (i, p) in s.parts.iter().enumerate() {
                stack.push((format!("{}~{i}", chunk.id), p.clone()));
            }
            while let Some((pid, ids)) = stack.pop() {
                if let Some(sp) = splits.get(&pid) {
                    for (i, p) in sp.parts.iter().enumerate() {
                        stack.push((format!("{pid}{i}"), p.clone()));
                    }
                    continue;
                }
                let punits = part_units(chunk, &ids);
                let phash = cache.hash(&pid, || ctx.hash_of(&pid, &punits))?;
                let ppath = layout.chunk_result(phase, &chunk.class, &pid);
                let (todo, deferred): (Vec<UnitSpec>, Vec<String>) = {
                    let mut t = Vec::new();
                    let mut d = Vec::new();
                    for u in punits.iter() {
                        if heavy.contains_key(&u.id) || quarantine.contains_key(&u.id) {
                            d.push(u.id.clone());
                        } else {
                            t.push(u.clone());
                        }
                    }
                    (t, d)
                };
                match cache.get(&ppath, &phash, ctx, &punits) {
                    Err(Invalid::Unreadable(why)) => return Err(eyre!("a result file cannot be read: {why}")),
                    Ok(f) => {
                        scan.verified
                            .insert(pid.clone(), (ppath.clone(), f.file_sha256.clone()));
                        scan.verified_hash.insert(pid.clone(), phash.clone());
                        scan.store_writes.insert(pid.clone(), store_writes(&f));
                        if let Some(g) = gathered.as_deref_mut() {
                            for r in &f.units {
                                g.add_from(&pid, r, Some((&ppath, &f.file_sha256)))?;
                            }
                        }
                        push_diag(ctx, chunk, &f, &mut diag_items)?;
                        if !f.header.deferred.iter().all(|d| resolved_heavy.contains(d)) {
                            complete = false;
                        }
                    }
                    Err(e) => {
                        if matches!(e, Invalid::Corrupt(_)) {
                            scan.corrupt.push(ppath.clone());
                            if ctx.delete_corrupt {
                                let _ = std::fs::remove_file(&ppath);
                            }
                        }
                        complete = false;
                        if todo.is_empty() {
                            // every unit went to the heavy lane: an empty part file
                            scan.items.push(make_item(
                                ctx,
                                chunk,
                                &pid,
                                ItemKind::Part,
                                vec![],
                                deferred,
                                phash,
                                ppath,
                            ));
                        } else {
                            scan.items.push(make_item(
                                ctx,
                                chunk,
                                &pid,
                                ItemKind::Part,
                                todo,
                                deferred,
                                phash,
                                ppath,
                            ));
                        }
                    }
                }
            }
            continue;
        }
        complete = false;
        let mut todo = Vec::new();
        let mut deferred = Vec::new();
        for u in &chunk.units {
            if heavy.contains_key(&u.id) || quarantine.contains_key(&u.id) {
                deferred.push(u.id.clone());
            } else if u.rss_ceiling_mb.is_none() && u.predicted_rss_mb > ctx.rss_guard_mb {
                // above the normal lane's guard: the heavy lane from the start (a unit with a
                // ceiling of its own, measured or the unmeasured one, is guarded by that)
                put_mark(
                    layout,
                    phase,
                    "heavy",
                    &Mark {
                        unit: u.id.clone(),
                        chunk: chunk.id.clone(),
                        reason: format!(
                            "predicted RSS {:.0} MB above the normal lane's guard {:.0} MB",
                            u.predicted_rss_mb, ctx.rss_guard_mb
                        ),
                        node: usize::MAX,
                        utc: utc_stamp(),
                        build: ctx.build.to_owned(),
                        unit_hash: cache.hash(&format!("unit:{}", u.id), || ctx.unit_hash(u))?,
                    },
                )?;
                deferred.push(u.id.clone());
            } else {
                todo.push(u.clone());
            }
        }
        scan.items.push(make_item(
            ctx,
            chunk,
            &chunk.id.clone(),
            ItemKind::Chunk,
            todo,
            deferred,
            chash,
            cpath,
        ));
    }
    // the heavy lane's items: their admission (and its refusal) is the driver's alone, after it read the records
    scan.items.extend(heavy_items);
    // diagnoses first (a phase waits for them), then by priority (samples
    // first), then manifest order
    if !diag_items.is_empty() {
        complete = false;
    }
    let mut items = diag_items;
    let order: BTreeMap<&str, usize> = ctx
        .manifest
        .chunks
        .iter()
        .enumerate()
        .map(|(i, c)| (c.id.as_str(), i))
        .collect();
    let mut rest = std::mem::take(&mut scan.items);
    rest.sort_by_key(|i| {
        (
            i.priority,
            order.get(i.chunk.as_str()).copied().unwrap_or(usize::MAX),
            i.id.clone(),
        )
    });
    items.extend(rest);
    scan.items = items;
    scan.complete = complete;
    Ok(scan)
}

#[allow(clippy::too_many_arguments)]
fn make_item(
    ctx: &PhaseCtx,
    chunk: &Chunk,
    id: &str,
    kind: ItemKind,
    todo: Vec<UnitSpec>,
    deferred: Vec<String>,
    hash: String,
    path: PathBuf,
) -> Item {
    Item {
        id: id.to_owned(),
        kind,
        lane: Lane::Normal,
        chunk: chunk.id.clone(),
        class: chunk.class.clone(),
        stratum: chunk.stratum.clone(),
        priority: chunk.priority,
        predicted_s: todo.iter().map(|u| u.predicted_s).sum(),
        predicted_rss_mb: todo.iter().map(|u| u.predicted_rss_mb).fold(0.0, f64::max),
        units: todo,
        deferred,
        input_hash: hash,
        spill_path: Some(ctx.layout.spill(ctx.phase, id)),
        result_path: path,
    }
}

fn push_diag(ctx: &PhaseCtx, chunk: &Chunk, f: &ResultFile, out: &mut Vec<Item>) -> Result<()> {
    for r in &f.units {
        if !r.outcome.checks_pass() {
            let path = ctx.layout.mark(ctx.phase, "diagnosis", &r.unit);
            if path.exists() {
                continue;
            }
            let u = chunk
                .units
                .iter()
                .find(|u| u.id == r.unit)
                .ok_or_else(|| eyre!("unit {} not in chunk {}", r.unit, chunk.id))?;
            out.push(Item {
                id: format!("diag:{}", r.unit),
                kind: ItemKind::Diagnose,
                lane: Lane::Normal,
                chunk: chunk.id.clone(),
                class: chunk.class.clone(),
                stratum: chunk.stratum.clone(),
                priority: 0,
                units: vec![u.clone()],
                deferred: vec![],
                input_hash: String::new(),
                result_path: path,
                spill_path: None,
                predicted_s: u.predicted_s,
                predicted_rss_mb: u.predicted_rss_mb,
            });
        }
    }
    Ok(())
}

/// The class sums of a complete phase, per loop stratum, and the classes
/// without a sum (failed checks, quarantine, no result).
///
/// Memory: the gathered results are light copies (no rows, no records); the
/// rows are read again from the verified result files one file at a time,
/// each checked against the sha256 it had when it was verified, and every
/// unit against its content hash. So the barrier holds the sums and one
/// result file, whatever the number of units or the size of their records.
pub fn class_sums(
    backend: &dyn Backend,
    manifest: &Manifest,
    gathered: &Gathered,
    quarantined: &BTreeMap<String, Mark>,
) -> Result<PhaseSums> {
    type K = ((i32, i32), String, String, String);
    let mut sums = PhaseSums::default();
    // a unit delivered twice with different bytes: the same result by content, or refused
    for sd in &gathered.second_deliveries {
        let unit = &sd.unit;
        // the complete outcome: from its file, else the copy given in memory
        let outcome = |p: &Option<PathBuf>, given: &UnitResult| -> Result<UnitOutcome> {
            match p {
                Some(p) => {
                    let f = read_result(p, None)
                        .map_err(|e| eyre!("{}: cannot be read again: {e:?}", p.display()))?;
                    f.units
                        .into_iter()
                        .find(|x| &x.unit == unit)
                        .map(|x| x.outcome)
                        .ok_or_else(|| eyre!("{}: unit {unit} is not in it", p.display()))
                }
                None => Ok(given.outcome.clone()),
            }
        };
        let first = &gathered.units[unit].1;
        let (a, b) = (
            outcome(&sd.files.0, first)?,
            outcome(&sd.files.1, &sd.second)?,
        );
        if !backend.same_delivery(&a, &b)? {
            return Err(eyre!(
                "unit {unit} delivered twice with different results (by {} and by {}, compared on their content): refused",
                sd.items.0,
                sd.items.1
            ));
        }
    }
    let mut classes: BTreeMap<String, Vec<&UnitSpec>> = BTreeMap::new();
    for c in &manifest.header.classes {
        classes.entry(c.clone()).or_default();
    }
    for c in &manifest.chunks {
        classes
            .entry(c.class.clone())
            .or_default()
            .extend(c.units.iter());
    }
    let add_rows = |acc: &mut BTreeMap<u32, BTreeMap<K, String>>,
                    rows: &[crate::backend::Row]|
     -> Result<()> {
        for row in rows {
            let k = (
                row.key,
                row.channel.clone(),
                row.invariant.clone(),
                row.coupling.clone(),
            );
            let e = acc.entry(row.loops).or_default();
            let v = match e.get(&k) {
                Some(old) => backend.add_values(old, &row.value)?,
                None => row.value.clone(),
            };
            e.insert(k, v);
        }
        Ok(())
    };
    for (class, units) in classes {
        let mut reasons = Vec::new();
        if units.is_empty() {
            reasons.push(format!(
                "class {class} has no unit (no diagram generated): refused, no sum"
            ));
        }
        let mut acc: BTreeMap<u32, BTreeMap<K, String>> = BTreeMap::new();
        // pass 1, on the light copies: the reasons, and the units whose rows count, by file
        let mut by_file: BTreeMap<PathBuf, (String, Vec<&str>)> = BTreeMap::new();
        // units that keep their rows in files of their own: no sum from rows is made of them, and none is zero
        let mut in_files: Vec<(String, serde_json::Value)> = Vec::new();
        let mut with_rows = 0usize;
        let mut take = |id: &str, outcome: &UnitOutcome| -> Result<()> {
            let UnitOutcome::Values { rows, record, .. } = outcome;
            match record.get(crate::backend::ROWS_IN_PACK) {
                Some(v) if rows.is_empty() => in_files.push((id.to_owned(), v.clone())),
                Some(_) => return Err(eyre!("unit {id}: rows in its result and in a file: refused")),
                None => with_rows += 1,
            }
            add_rows(&mut acc, rows)
        };
        for u in units {
            if let Some(m) = quarantined.get(&u.id) {
                reasons.push(format!("{}: quarantined ({})", u.id, m.reason));
                continue;
            }
            let Some((_, r)) = gathered.units.get(&u.id) else {
                reasons.push(format!("{}: no result", u.id));
                continue;
            };
            // a result is VALUES (a negative outcome is never a result)
            let failed = r.outcome.failed_checks();
            if !failed.is_empty() {
                reasons.push(format!("{}: failed check(s) {}", u.id, failed.join(", ")));
                continue;
            }
            match gathered.sources.get(&u.id) {
                Some((p, sha)) => by_file
                    .entry(p.clone())
                    .or_insert_with(|| (sha.clone(), Vec::new()))
                    .1
                    .push(u.id.as_str()),
                // a complete copy (no source file): its own rows
                None => take(&u.id, &r.outcome)?,
            }
        }
        // pass 2: the rows, one verified file at a time
        if reasons.is_empty() {
            for (p, (sha, ids)) in by_file {
                let f = read_result(&p, None).map_err(|e| {
                    eyre!(
                        "{}: the verified result file cannot be read again: {e:?}",
                        p.display()
                    )
                })?;
                if f.file_sha256 != sha {
                    return Err(eyre!(
                        "{}: changed since it was verified (sha256 {} now, {sha} then): refused",
                        p.display(),
                        f.file_sha256
                    ));
                }
                for id in ids {
                    let full =
                        f.units.iter().find(|x| x.unit == id).ok_or_else(|| {
                            eyre!("{}: unit {id} is not in it any more", p.display())
                        })?;
                    let light = &gathered.units[id].1;
                    if full.content_sha256()? != light.content_sha256()? {
                        return Err(eyre!(
                            "unit {id}: its result changed since it was verified: refused"
                        ));
                    }
                    take(id, &full.outcome)?;
                }
            }
        }
        if reasons.is_empty() && !in_files.is_empty() {
            if with_rows > 0 {
                return Err(eyre!("class {class}: {with_rows} units with rows in their results beside {} with rows in files: refused", in_files.len()));
            }
            in_files.sort_by(|a, b| a.0.cmp(&b.0));
            sums.in_files.insert(class, in_files);
            continue;
        }
        if reasons.is_empty() {
            let rows = acc
                .into_iter()
                .map(|(l, m)| {
                    let v: Vec<crate::backend::SumRow> = m
                        .into_iter()
                        .map(|((key, channel, invariant, coupling), value)| {
                            crate::backend::SumRow {
                                key,
                                channel,
                                invariant,
                                coupling,
                                value,
                            }
                        })
                        .collect();
                    (l, v)
                })
                .collect();
            sums.classes.insert(class, rows);
        } else {
            sums.incomplete.insert(class, reasons);
        }
    }
    Ok(sums)
}

/// The state hash of a phase: the plan and every verified result file.
pub fn state_hash(manifest: &Manifest, scan: &Scan) -> String {
    let mut parts = vec![
        "phase-state/1".to_owned(),
        manifest.header.plan_hash.clone(),
        manifest.header.body_sha256.clone(),
    ];
    for (id, (_, sha)) in &scan.verified {
        parts.push(format!("{id}={sha}"));
    }
    for (u, m) in &scan.quarantined {
        parts.push(format!("quarantine:{u}={}", m.reason));
    }
    sha256_parts(&parts)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::backend::{BackendFactory, Row};
    use crate::manifest::{ChunkParams, make_chunks};

    fn unit(id: &str, class: &str) -> UnitSpec {
        UnitSpec {
            id: id.into(),
            class: class.into(),
            stratum: "s".into(),
            loops: 1,
            sort_key: id.into(),
            predicted_s: 1.0,
            predicted_rss_mb: 1.0,
            sample: false,
            last: false,
            inputs: vec![],
            payload: serde_json::Value::Null,
            assumed: false,
            alone: false,
            rss_ceiling_mb: None,
            schedule: None,
            after: Vec::new(),
            start_check: None,
        }
    }

    fn values(id: &str, v: &str) -> (String, (String, UnitResult)) {
        (
            id.into(),
            (
                "c".into(),
                UnitResult {
                    unit: id.into(),
                    stratum: "s".into(),
                    loops: 1,
                    store: Vec::new(),
                    content_sha: None,
                    outcome: UnitOutcome::Values {
                        rows: vec![Row {
                            key: (0, 1),
                            loops: 1,
                            channel: String::new(),
                            invariant: String::new(),
                            coupling: String::new(),
                            value: v.into(),
                        }],
                        checks: BTreeMap::new(),
                        record: serde_json::Value::Null,
                    },
                },
            ),
        )
    }

    #[test]
    fn a_unit_without_a_result_and_a_class_without_a_unit_have_no_sum() {
        let cfg: toml::Table = toml::from_str(
            "name = \"synthetic\"\n[[phases]]\nid = \"p\"\norder = 1\n[[classes]]\nphase = \"p\"\nname = \"A\"\nunits = 1\n",
        )
        .unwrap();
        let backend = crate::synthetic::SyntheticFactory
            .create(&cfg, std::path::Path::new("/nonexistent"))
            .unwrap();
        let chunks = make_chunks(
            "p",
            vec![unit("a0", "A"), unit("a1", "A"), unit("b0", "B")],
            ChunkParams {
                target_chunk_s: 10.0,
                max_units: 10,
            },
        )
        .unwrap();
        let m =
            Manifest::build("p", "h", vec!["A".into(), "B".into(), "C".into()], chunks).unwrap();
        let mut g = Gathered::default();
        g.units.extend([values("a0", "1/2"), values("b0", "1/3")]);
        let sums = class_sums(backend.as_ref(), &m, &g, &BTreeMap::new()).unwrap();
        assert_eq!(sums.incomplete["A"], vec!["a1: no result".to_owned()]);
        assert!(sums.incomplete["C"][0].contains("has no unit"));
        assert_eq!(sums.classes["B"][&1][0].value, "1/3");
        assert!(!sums.classes.contains_key("A"));
    }

    // a unit delivered twice (two hosts, a resume, a re-cut chunk): equal
    // content kept once and counted, different content refused with both hashes
    #[test]
    fn a_second_delivery_of_a_unit_is_compared_never_kept_last() {
        let mut g = Gathered::default();
        let (_, (_, a)) = values("a0", "1/2");
        g.add("c1", &a).unwrap();
        g.add("c2", &a).unwrap();
        assert_eq!((g.units.len(), g.duplicates), (1, 1));
        // other content: recorded, then decided by the back-end on the content (here the
        // synthetic default, exact equality): refused with both items named, the first kept
        let (_, (_, b)) = values("a0", "1/3");
        g.add("c3", &b).unwrap();
        assert_eq!(g.second_deliveries.len(), 1);
        assert!(format!("{:?}", g.units["a0"].1).contains("1/2"));
        let cfg: toml::Table = toml::from_str(
            "name = \"synthetic\"\n[[phases]]\nid = \"p\"\norder = 1\n[[classes]]\nphase = \"p\"\nname = \"A\"\nunits = 1\n",
        )
        .unwrap();
        let dir = tempfile::tempdir().unwrap();
        let backend =
            <crate::synthetic::SyntheticFactory as crate::backend::BackendFactory>::create(
                &crate::synthetic::SyntheticFactory,
                &cfg,
                dir.path(),
            )
            .unwrap();
        let m = Manifest::build("p", "h", vec!["A".into()], vec![]).unwrap();
        let e = class_sums(backend.as_ref(), &m, &g, &BTreeMap::new())
            .unwrap_err()
            .to_string();
        assert!(
            e.contains("delivered twice") && e.contains("c1") && e.contains("c3"),
            "{e}"
        );
    }
}
