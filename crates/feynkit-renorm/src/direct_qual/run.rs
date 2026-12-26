//! The run layer of the qualification ([`super`]): the pairing of the two runs' graphs by content, the data of one
//! class of a run (its class record, bound by the run's pinned gate verdict; its contracted lines and raw records,
//! bound to that record by the SUM IDENTITY on samples), the per-graph fits, and the rows of the ghost-one classes.
//!
//! **Binding of the per-graph data.** A gate verdict states the digest of every class record, not of the contracted
//! lines. The per-graph lines are compared (as KEY TEXTS, [`super::keytext`]) only through [`BoundGraphs`], made only
//! by [`bind_graphs`] after it has checked, on samples in two primes and two dimensions, that the graphs' weighted data
//! SUM EXACTLY to the bound class record's (`ClassRecordSource::laurent_of` of each one-graph record against the
//! record's: the same reader, the same samples; the outcome only). A class whose lines do not sum to its record is
//! refused (`GraphsNotTheRecord`). No fit is made of a class (the share is read on the class records' key texts,
//! `keytext::class_text_share`); a single graph of a class with identical legs is not Bose symmetric and has no fit on
//! the class basis.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use serde_json::{Value, json};

use super::{QualError, Res, layer};
use crate::direct::DataForm;
use crate::forest_keys::class_records::ClassRecordSource;
use crate::functional::LocalFunctional;
use crate::laurent_data::{LaurentData, ParametricLaurent};
use crate::matching::OrderContext;
use crate::networks::formats::ContractedLine;
use crate::spec::Model;

// ============================================================================================ pairing

/// The pairing of one class's graphs.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ClassPairing {
    /// The class id.
    pub class: String,
    /// `(B* id, direct id, source pair)`.
    pub pairs: Vec<(String, String, bool)>,
    /// B\*'s graphs with a B\*-only rule.
    pub bstar_only: Vec<String>,
    /// The direct graphs without a B\* partner.
    pub direct_only: Vec<String>,
    /// Pairs whose two ids are the same.
    pub ids_equal: usize,
}

impl ClassPairing {
    /// The JSON.
    #[must_use]
    pub fn to_json(&self) -> Value {
        json!({"class": self.class, "pairs": self.pairs.iter().map(|(b, d, s)| json!([b, d, s])).collect::<Vec<_>>(),
               "bstar_only": self.bstar_only, "direct_only": self.direct_only, "ids_equal": self.ids_equal})
    }

    /// The pairing is a one-to-one partition of the class: its class is `class`, no B\* id and no direct id occurs
    /// twice (in the pairs or the one-sided lists), and there is no direct-only graph.
    ///
    /// # Errors
    ///
    /// `RecordMalformed` naming the defect.
    pub fn check_partition(&self, class: &str) -> Res<()> {
        let bad = |d: String| QualError::RecordMalformed { what: format!("the pairing of class {class}"), detail: d };
        if self.class != class {
            return Err(bad(format!("it is the pairing of class {}", self.class)));
        }
        let mut b = BTreeSet::new();
        let mut d = BTreeSet::new();
        for (x, y, _) in &self.pairs {
            if !b.insert(x) || !d.insert(y) {
                return Err(bad(format!("PairingNotOneToOne: the pair ({x}, {y}) repeats a graph")));
            }
        }
        for x in &self.bstar_only {
            if !b.insert(x) {
                return Err(bad(format!("PairingNotOneToOne: the B* graph {x} is paired and one-sided")));
            }
        }
        for y in &self.direct_only {
            if !d.insert(y) {
                return Err(bad(format!("PairingNotOneToOne: the direct graph {y} is paired and one-sided")));
            }
        }
        if !self.direct_only.is_empty() {
            return Err(bad(format!("DirectGraphWithoutPartner: {} direct graph(s) without a B* partner", self.direct_only.len())));
        }
        Ok(())
    }

    /// Reads [`ClassPairing::to_json`].
    ///
    /// # Errors
    ///
    /// `RecordMalformed`.
    pub fn read(v: &Value) -> Res<Self> {
        let bad = |d: &str| QualError::RecordMalformed { what: "a pairing".into(), detail: d.to_owned() };
        let strs = |x: &Value| -> Res<Vec<String>> {
            x.as_array()
                .ok_or_else(|| bad("not a list"))?
                .iter()
                .map(|s| s.as_str().map(str::to_owned).ok_or_else(|| bad("not a string")))
                .collect()
        };
        let mut pairs = Vec::new();
        for p in v["pairs"].as_array().ok_or_else(|| bad("no pairs"))? {
            let (Some(b), Some(d), Some(s)) = (p[0].as_str(), p[1].as_str(), p[2].as_bool()) else {
                return Err(bad("a pair is not [B* id, direct id, source]"));
            };
            pairs.push((b.to_owned(), d.to_owned(), s));
        }
        Ok(Self {
            class: v["class"].as_str().ok_or_else(|| bad("no class"))?.to_owned(),
            pairs,
            bstar_only: strs(&v["bstar_only"])?,
            direct_only: strs(&v["direct_only"])?,
            ids_equal: v["ids_equal"].as_u64().unwrap_or(0) as usize,
        })
    }
}

// ============================================================================================ run data

/// The per-graph files of one class of a run (the runner's layout `RUN/work/<class>/<chunk>/{contracted,records}.jsonl`):
/// contracted lines and raw records by graph id, and the sha256 of every file read.
#[derive(Clone, Debug, Default)]
pub struct ClassFiles {
    /// Contracted lines by graph id (as read).
    pub lines: BTreeMap<String, Value>,
    /// Raw engine records by graph id.
    pub raw: BTreeMap<String, Value>,
    /// `(path, sha256)` of each file read.
    pub read: Vec<(String, String)>,
    /// The chunk directories (sorted).
    pub chunks: Vec<PathBuf>,
}

/// The binding of a run's result files to its gate verdict: the verdict (its bytes pinned by the caller) names
/// `barrier_sha256`, the sha256 of `merged/<phase>/barrier.json`; the barrier names the phase's `state_hash`,
/// `phase::state_hash` over the manifest (`phases/<phase>/manifest.jsonl`) and every result file of the phase (a
/// chunk's `results/<phase>/<class>/<chunk>.jsonl` by the chunk's id, else its heavy units'
/// `units/<phase>/<unit>.jsonl` by `unit:<id>`), RECOMPUTED here from the files as they are. Only the result files so
/// bound are read for the chunks' digests.
#[derive(Clone, Debug, Default)]
pub struct RunBinding {
    /// The phase of the barrier.
    pub phase: String,
    /// The bound result files: path -> sha256 of their bytes.
    pub results: BTreeMap<PathBuf, String>,
}

/// Binds run `run` to its gate verdict `verdict` (the verdict's bytes, verified against their pin by the caller).
///
/// # Errors
///
/// `RecordMalformed` by name: `BarrierNotTheVerdicts` (no barrier record of the run has the verdict's
/// `barrier_sha256`), `StateHashMismatch` (the barrier's state hash is not that of the manifest and the result files as
/// they are, or a chunk has no result), an unreadable manifest.
pub fn bind_run(run: &Path, verdict: &[u8]) -> Res<RunBinding> {
    use gammaloop_renorm::config::safe_name;
    let bad = |d: String| QualError::RecordMalformed { what: format!("the run {}", run.display()), detail: d };
    let sha = |b: &[u8]| crate::group_graphs::sha256_hex(b);
    let v: Value = serde_json::from_slice(verdict).map_err(|e| bad(format!("the verdict: {e}")))?;
    let want = v["barrier_sha256"].as_str().ok_or_else(|| bad("the verdict names no barrier_sha256 (refused)".into()))?;
    let merged = run.join("merged");
    let mut found: Option<(String, Vec<u8>)> = None;
    for e in std::fs::read_dir(&merged).map_err(|e| bad(format!("{}: {e}", merged.display())))? {
        let e = e.map_err(|e| bad(format!("{}: {e}", merged.display())))?;
        if let Ok(b) = std::fs::read(e.path().join("barrier.json"))
            && sha(&b) == want
        {
            found = Some((e.file_name().to_string_lossy().into_owned(), b));
        }
    }
    let (phase, bytes) = found.ok_or_else(|| bad(format!("BarrierNotTheVerdicts: no merged/<phase>/barrier.json of the run has the verdict's barrier_sha256 {want} (refused)")))?;
    let barrier: Value = serde_json::from_slice(&bytes).map_err(|e| bad(format!("the barrier: {e}")))?;
    let mpath = run.join("phases").join(&phase).join("manifest.jsonl");
    let manifest = gammaloop_renorm::manifest::Manifest::read(&mpath).map_err(|e| bad(format!("the manifest {}: {e}", mpath.display())))?;
    let mut scan = gammaloop_renorm::phase::Scan::default();
    let mut results = BTreeMap::new();
    for chunk in &manifest.chunks {
        let p = run.join("results").join(safe_name(&phase)).join(safe_name(&chunk.class)).join(format!("{}.jsonl", safe_name(&chunk.id)));
        if let Ok(b) = std::fs::read(&p) {
            let h = sha(&b);
            scan.verified.insert(chunk.id.clone(), (p.clone(), h.clone()));
            results.insert(p, h);
            continue;
        }
        for u in &chunk.units {
            let p = run.join("units").join(safe_name(&phase)).join(format!("{}.jsonl", safe_name(&u.id)));
            let b = std::fs::read(&p).map_err(|e| bad(format!("StateHashMismatch: the chunk {} has neither its result nor its unit {}'s ({e}) (refused)", chunk.id, u.id)))?;
            let h = sha(&b);
            scan.verified.insert(format!("unit:{}", u.id), (p.clone(), h.clone()));
            results.insert(p, h);
        }
    }
    let sh = gammaloop_renorm::phase::state_hash(&manifest, &scan);
    if barrier["state_hash"].as_str() != Some(sh.as_str()) {
        return Err(bad(format!(
            "StateHashMismatch: the barrier's state_hash {} is not that of the run's manifest and result files as they are ({sh}) (refused)",
            barrier["state_hash"]
        )));
    }
    Ok(RunBinding { phase, results })
}

/// Reads the per-graph files of `class` in run directory `run`, bound to the run's gate verdict by `binding`
/// ([`bind_run`]); each contracted line's copied status and flagged-group fields equal to its raw record's.
///
/// # Errors
///
/// `InputUnreadable`; a graph twice (`RecordMalformed`); `LineNotItsRecord`.
pub fn read_class_files(run: &Path, class: &str, binding: &RunBinding) -> Res<ClassFiles> {
    let dir = run.join("work").join(class);
    let mut out = ClassFiles::default();
    // every entry read, every entry a chunk directory: an I/O error or a stray file is refused by name
    let unreadable = |e: std::io::Error| QualError::InputUnreadable { what: dir.display().to_string(), detail: e.to_string() };
    let mut chunks: Vec<PathBuf> = Vec::new();
    for e in std::fs::read_dir(&dir).map_err(unreadable)? {
        let e = e.map_err(unreadable)?;
        if !e.file_type().map_err(unreadable)?.is_dir() {
            return Err(QualError::UnexpectedEntry { dir: dir.display().to_string(), entry: e.file_name().to_string_lossy().into_owned() });
        }
        chunks.push(e.path());
    }
    chunks.sort();
    out.chunks = chunks.clone();
    let receipts = chunk_receipts(run, class, binding)?;
    for c in chunks {
        let rel = format!("work/{class}/{}", c.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default());
        let want = receipts.get(&rel).ok_or_else(|| QualError::RecordMalformed {
            what: rel.clone(),
            detail: "ReceiptMissing: the run's results hold no receipt of this chunk (its files are bound to nothing; refused)".into(),
        })?;
        for (name, into_lines, pinned) in [("contracted.jsonl", true, &want.1), ("records.jsonl", false, &want.0)] {
            let p = c.join(name);
            let what = p.display().to_string();
            let unreadable = |e: String| QualError::InputUnreadable { what: what.clone(), detail: e };
            use sha2::Digest;
            let mut hasher = sha2::Sha256::new();
            // one parsed line kept: a contracted line as read, a raw record reduced to the fields the gate reads (its
            // census of source children computed here)
            let mut keep = |text: &str| -> Res<()> {
                if text.trim().is_empty() {
                    return Ok(());
                }
                let v: Value = serde_json::from_str(text.trim_end()).map_err(|e| unreadable(e.to_string()))?;
                let id = v["id"].as_str().unwrap_or("?").to_owned();
                let (m, kept) = if into_lines { (&mut out.lines, v) } else { (&mut out.raw, reduced_raw(&v)) };
                if m.insert(id.clone(), kept).is_some() {
                    return Err(QualError::RecordMalformed { what: what.clone(), detail: format!("graph {id} twice") });
                }
                Ok(())
            };
            if into_lines {
                // streamed line by line: the digest over the bytes, one parsed line at a time
                use std::io::BufRead;
                let mut reader =
                    std::io::BufReader::new(std::fs::File::open(&p).map_err(|e| unreadable(e.to_string()))?);
                let mut line = String::new();
                loop {
                    line.clear();
                    let n = reader.read_line(&mut line).map_err(|e| unreadable(e.to_string()))?;
                    if n == 0 {
                        break;
                    }
                    hasher.update(line.as_bytes());
                    keep(&line)?;
                }
            } else {
                // THE reader of raw records (the `records_read`): the journal's scheme first (a file without a
                // journal is `SchemeUndeclared`), a direct file's completion check on the bytes read, every record
                // against its journal; the digest over THOSE bytes. One records file is held as text at a time (not
                // streamed: the records' reader checks the whole file before any line)
                let (_, text) = crate::records_read::read_records_text(&p)
                    .map_err(|e| QualError::RecordMalformed { what: what.clone(), detail: e.to_string() })?;
                hasher.update(text.as_bytes());
                for line in text.split_inclusive('\n') {
                    keep(line)?;
                }
            }
            let got = format!("{:x}", hasher.finalize());
            // bound to the run: the digest the chunk's result receipt states, which was checked for the run
            // (RecordsChanged)
            if &got != pinned {
                return Err(QualError::RecordMalformed { what, detail: format!("RecordsChanged: sha256 {got}, the run's receipt says {pinned} (refused)") });
            }
            out.read.push((p.display().to_string(), got));
        }
    }
    // a contracted line copies its raw record's status, stamp and flagged-group fields
    for (id, line) in &out.lines {
        if let Some(raw) = out.raw.get(id) {
            for k in ["status", "constant", "direct_option", "coloured_elements_clean", "constant_flagged_groups", "retained_constant_groups"] {
                if line.get(k) != raw.get(k) {
                    return Err(QualError::RecordMalformed { what: format!("class {class}, graph {id}"), detail: format!("LineNotItsRecord: the contracted line's {k} is not its raw record's (refused)") });
                }
            }
        }
    }
    Ok(out)
}

/// The chunk receipts of class `class` in run `run` (`<run>/results/<phase>/<class>/<item>.jsonl` of the bound phase,
/// the driver's result lines, each `outcome.record` with `work_dir`, `records_sha256`, `contracted_sha256`): work dir
/// -> (records sha256, contracted sha256). Every result file read is one `binding` binds, by its bytes; an unreadable
/// line is refused; a work dir with two different receipts is refused.
///
/// # Errors
///
/// `InputUnreadable`, `RecordMalformed`.
pub fn chunk_receipts(run: &Path, class: &str, binding: &RunBinding) -> Res<BTreeMap<String, (String, String)>> {
    let mut out: BTreeMap<String, (String, String)> = BTreeMap::new();
    let dir = run.join("results").join(gammaloop_renorm::config::safe_name(&binding.phase)).join(gammaloop_renorm::config::safe_name(class));
    let unreadable = |w: &Path, e: String| QualError::InputUnreadable { what: w.display().to_string(), detail: e };
    let Ok(items) = std::fs::read_dir(&dir) else { return Ok(out) };
    for item in items {
        let p = item.map_err(|e| unreadable(&dir, e.to_string()))?.path();
        let bytes = std::fs::read(&p).map_err(|e| unreadable(&p, e.to_string()))?;
        if binding.results.get(&p).map(String::as_str) != Some(crate::group_graphs::sha256_hex(&bytes).as_str()) {
            return Err(QualError::RecordMalformed { what: p.display().to_string(), detail: "ResultNotBound: a result file the run's barrier does not bind as it is (refused)".into() });
        }
        let text = String::from_utf8(bytes).map_err(|e| unreadable(&p, e.to_string()))?;
        for l in text.lines().filter(|l| !l.trim().is_empty()) {
            let v: Value = serde_json::from_str(l).map_err(|e| unreadable(&p, format!("an unreadable result line: {e}")))?;
            let r = &v["outcome"]["record"];
            let (Some(w), Some(rs), Some(cs)) = (r["work_dir"].as_str(), r["records_sha256"].as_str(), r["contracted_sha256"].as_str()) else {
                continue;
            };
            let entry = (rs.to_owned(), cs.to_owned());
            if out.get(w).is_some_and(|e| *e != entry) {
                return Err(QualError::RecordMalformed { what: w.to_owned(), detail: "two different receipts of one chunk".into() });
            }
            out.insert(w.to_owned(), entry);
        }
    }
    Ok(out)
}

/// A raw record reduced to what the gate reads: its identity and status, the direct stamp and the fields, the
/// checks, and the census of its source children (`census_flagged`, computed here on the full record).
fn reduced_raw(v: &Value) -> Value {
    let mut o = serde_json::Map::new();
    for k in ["id", "status", "constant", "key_form", "direct_option", "checks", "coloured_elements_clean", "constant_flagged_groups", "retained_constant_groups"] {
        if let Some(x) = v.get(k) {
            o.insert(k.to_owned(), x.clone());
        }
    }
    if v.get("elements").is_some() {
        o.insert("census_flagged".into(), match super::census_flagged(v) {
            Ok(b) => json!(b),
            Err(e) => json!({"error": e.to_string()}),
        });
    }
    Value::Object(o)
}

/// Every graph of `ids` has exactly its raw record in `files` (and no raw record of another graph): a missing raw row
/// never reads as a clean, unflagged constant.
///
/// # Errors
///
/// `RecordMalformed` naming the missing and the extra graphs.
pub fn require_raw_coverage(files: &ClassFiles, ids: &BTreeSet<String>, class: &str) -> Res<()> {
    let raw: BTreeSet<&String> = files.raw.keys().collect();
    let missing: Vec<&String> = ids.iter().filter(|i| !raw.contains(i)).collect();
    let extra: Vec<&&String> = raw.iter().filter(|i| !ids.contains(**i)).collect();
    if missing.is_empty() && extra.is_empty() {
        return Ok(());
    }
    Err(QualError::RecordMalformed {
        what: format!("class {class}: the raw records"),
        detail: format!("RawRecordCoverage: {} graph(s) of the class record without a raw record ({:?}), {} raw record(s) of no graph of it ({:?})",
            missing.len(), missing.iter().take(5).collect::<Vec<_>>(), extra.len(), extra.iter().take(5).collect::<Vec<_>>()),
    })
}

fn weighted(value: &str, weight: i64) -> String {
    if weight == 1 { value.to_owned() } else { format!("-({value})") }
}

/// The class record's order (`header.order`), read by name (exact integers, targeted port, guard 5: a missing order
/// was read as 0, which made every graph's weight refuse under another name or pass for an order-0 record).
fn record_order(record: &Value) -> Res<u64> {
    record["header"]["order"].as_u64().ok_or_else(|| QualError::RecordMalformed {
        what: "the class record".into(),
        detail: format!("no integer order in its header: {}", record["header"]["order"]),
    })
}

/// The weight of a graph entry of a class record: `(-1)^(order - loops)`, so `1` or `-1` and nothing else. A graph's
/// weight in its class sum: `(-1)^(order - loops)` of the record's order and the graph's own loops (a flipped sign
/// is refused by name here, not only later by the share and the rows).
///
/// # Errors
///
/// `RecordMalformed` (`WeightNotOfTheLoops`).
pub fn graph_weight(graph: &Value, order: u64) -> Res<i64> {
    let id = graph["id"].as_str().unwrap_or("?");
    let loops = graph["loops"].as_u64().ok_or_else(|| QualError::RecordMalformed { what: format!("graph {id}"), detail: "no loops".into() })?;
    let want = if order.checked_sub(loops).ok_or_else(|| QualError::RecordMalformed { what: format!("graph {id}"), detail: format!("{loops} loops beyond the order {order}") })? % 2 == 0 { 1 } else { -1 };
    match graph["weight"].as_i64() {
        Some(w) if w == want => Ok(w),
        other => Err(QualError::RecordMalformed { what: format!("graph {id}"), detail: format!("WeightNotOfTheLoops: the weight {other:?} is not (-1)^(order - loops) = {want} (order {order}, {loops} loops)") }),
    }
}

/// The class-sum identity EXACTLY on the texts: per key `(r, k)` and invariant `(j, dimension factor)`, the weighted
/// sum of the graphs' contracted values equals the class record's value (absent: zero) after expansion and the
/// canonical renaming of summed labels. `Ok(true)`: exact; `Ok(false)`: the texts do not show it ([`bind_graphs`]
/// refuses the class).
fn exact_sum_identity(record: &Value, lines: &[(ContractedLine, i64)]) -> Res<bool> {
    use symbolica::atom::Atom;
    type Inv = (u32, u32, usize, String);
    let parse = |t: &str| crate::summed_labels::parse(t).map_err(|e| QualError::RecordMalformed { what: "a value".into(), detail: e.to_string() });
    let mut sums: BTreeMap<Inv, Atom> = BTreeMap::new();
    for (line, w) in lines {
        for key in &line.keys {
            for v in &key.by_invariant {
                let a = parse(&v.value)? * Atom::num(*w);
                let slot = sums.entry((key.r, key.k, v.j, serde_json::to_string(&v.dimension_factor).unwrap_or_default())).or_insert(Atom::Zero);
                *slot = &*slot + &a;
            }
        }
    }
    let mut want: BTreeMap<Inv, Atom> = BTreeMap::new();
    // exact integers (targeted port, guard 5): the class record's key list, each key's invariants and dimension factor
    // are read by name (a missing or mistyped one was read as empty, i.e. as zero), each coordinate through THE key
    // reader (`direct_admission::key_coordinate`; `as u32` read r = 2^32 as 0), j narrowed by name
    let malformed = |detail: String| QualError::RecordMalformed { what: "the class record".into(), detail };
    let keys = record["keys"]
        .as_array()
        .ok_or_else(|| malformed(format!("NotAList: `keys` is not a list: {}", record["keys"])))?;
    for key in keys {
        let Some((r, k)) = crate::direct_admission::key_coordinate(key) else { return Ok(false) };
        let invariants = key["by_invariant"]
            .as_array()
            .ok_or_else(|| malformed(format!("NotAList: the key (r {r}, k {k}) has no list `by_invariant`")))?;
        for v in invariants {
            let (Some(j), Some(t)) = (v["j"].as_u64(), v["value"].as_str()) else { return Ok(false) };
            let j: usize = crate::exact_int::narrow("direct_qual::exact_sum_identity", "an invariant j", j).map_err(layer)?;
            let df: BTreeMap<String, u32> = serde_json::from_value(v["dimension_factor"].clone()).map_err(|e| {
                malformed(format!("the key (r {r}, k {k}) invariant {j}: a dimension factor that is not read: {e}"))
            })?;
            want.insert((r, k, j, serde_json::to_string(&df).map_err(layer)?), parse(t)?);
        }
    }
    let all: BTreeSet<&Inv> = sums.keys().chain(want.keys()).collect();
    for i in all {
        let (a, b) = (sums.get(i).cloned().unwrap_or(Atom::Zero), want.get(i).cloned().unwrap_or(Atom::Zero));
        if !crate::summed_labels::equal(&a, &b).unwrap_or(false) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The one-graph class record of graph `graph` (its entry of the class record's `graphs`) from its contracted line
/// `line` of form `form`: the class record `record` with the line's keys, each value times the graph's weight
/// `(-1)^(order - loops)` (as the class sum weights it), `terms` 1, no key zero in the sum, the one graph, an empty
/// `c12`.
///
/// # Errors
///
/// A form other than the record's; a value with an unbound dimension factor (`RecordMalformed`).
pub fn one_graph_record(record: &Value, line: &ContractedLine, form: DataForm, graph: &Value) -> Res<String> {
    let id = graph["id"].as_str().unwrap_or("?");
    let weight = graph_weight(graph, record_order(record)?)?;
    let record_form = if record["header"]["value_form"] == crate::direct::DIRECT_KEY_FORM {
        crate::direct::stamp_of(|f| record["header"].get(f).cloned()).map_err(layer)?
    } else {
        DataForm::Tagged
    };
    crate::direct::same_run(record_form, form).map_err(|e| QualError::RecordMalformed { what: format!("graph {id}"), detail: e.to_string() })?;
    let mut keys = Vec::new();
    for k in &line.keys {
        let mut by = Vec::new();
        for v in &k.by_invariant {
            if !v.dimension_factor.is_empty() {
                return Err(QualError::RecordMalformed {
                    what: format!("graph {id} key ({}, {}) j {}", k.r, k.k, v.j),
                    detail: format!("an unbound dimension factor {:?} in a contracted value (the one-graph record does not bind it)", v.dimension_factor),
                });
            }
            by.push(json!({"j": v.j, "dimension_factor": {}, "value": weighted(&v.value, weight), "terms": 1}));
        }
        keys.push(json!({"r": k.r, "k": k.k, "by_invariant": by}));
    }
    let mut doc = record.clone();
    // the graph's OWN certificate: a class record's header says `complete` when any member is
    if let DataForm::Direct { constant, .. } = form {
        doc["header"][crate::direct::CONSTANT_FIELD] = json!(constant.label());
    }
    doc["keys"] = json!(keys);
    doc["keys_zero_in_sum"] = json!([]);
    doc["graphs"] = json!([graph]);
    doc["c12"] = json!({"cleaned": 0, "summary": null, "unclean": 0});
    serde_json::to_string(&doc).map_err(layer)
}

// ============================================================================================ bound graphs and fits

/// The per-graph lines of a class, bound to its class record by the sum identity: made only by [`bind_graphs`].
pub struct BoundGraphs<'m> {
    fields: Vec<String>,
    form: DataForm,
    record: ClassRecordSource<'m>,
    loops: BTreeMap<String, u32>,
    check: Value,
}

fn negated(lau: &crate::readout::Laurent, p: u64) -> crate::readout::Laurent {
    lau.multiply(p - 1)
}

/// The one-graph data of the class whose record (bytes `record_text`, verified against the run's gate verdict by the
/// caller) is `record`, from the contracted lines `lines` (by graph id): every graph of the record with its line, each
/// line stating the record's loops for its graph, no line of another graph, each one-graph record admitted by a copy
/// of `template` (the run model's reader), and the SUM IDENTITY: on samples in the standard and the second prime, in
/// `D = 6` and `D = 8`, the graphs' data sum exactly to the record's.
///
/// # Errors
///
/// `GraphsNotTheRecord`, `RecordMalformed`, the reader's refusals.
pub fn bind_graphs<'m>(
    ctx: &OrderContext<'m>,
    template: &ClassRecordSource<'m>,
    record_text: &str,
    lines: &BTreeMap<String, Value>,
) -> Res<BoundGraphs<'m>> {
    let record: Value = serde_json::from_str(record_text).map_err(layer)?;
    let class = record["header"]["class"].as_str().unwrap_or("?").to_owned();
    let mut rsrc = template.without_records();
    let fields = rsrc.add(record_text).map_err(layer)?;
    let form = rsrc.run_form();
    let graphs = record["graphs"].as_array().ok_or_else(|| QualError::RecordMalformed { what: format!("class {class}"), detail: "no graphs".into() })?;
    let named: BTreeSet<&str> = graphs.iter().filter_map(|g| g["id"].as_str()).collect();
    if let Some(extra) = lines.keys().find(|k| !named.contains(k.as_str())) {
        return Err(QualError::Layer(format!("GraphsNotTheRecord: class {class}: a contracted line of graph {extra}, which the class record does not list (refused)")));
    }
    let mut sources = BTreeMap::new();
    let mut loops = BTreeMap::new();
    let mut weighted_lines = Vec::new();
    for g in graphs {
        let id = g["id"].as_str().unwrap_or("?").to_owned();
        if sources.contains_key(&id) {
            return Err(QualError::RecordMalformed { what: format!("class {class}"), detail: format!("the graph {id} twice in the record's graphs") });
        }
        let v = lines.get(&id).ok_or_else(|| QualError::Layer(format!("GraphsNotTheRecord: class {class}: the record's graph {id} has no contracted line (refused)")))?;
        let (line, lform) = ContractedLine::read_any(v, crate::networks::formats::ValueForm::Plain).map_err(|e| QualError::RecordMalformed { what: format!("graph {id}"), detail: e.0 })?;
        let text = one_graph_record(&record, &line, lform, g)?;
        weighted_lines.push((line, graph_weight(g, record_order(&record)?)?));
        // exact integers (targeted port, guard 5): graph_weight above refused a graph without loops; the count is
        // narrowed by name (it was cast `as u32`)
        let graph_loops = g["loops"].as_u64().ok_or_else(|| QualError::RecordMalformed {
            what: format!("graph {id}"),
            detail: "no loops".into(),
        })?;
        let graph_loops: u32 = crate::exact_int::narrow("direct_qual::bind_graphs", "a loop count", graph_loops).map_err(layer)?;
        // The contracted line states the graph's loops itself (its key window is read under them) and must state the
        // roster's: a line without them, or with others, is not the record's graph. The class writer copies the line's
        // count into the roster (contract_networks::class_sum), so a writer-made pair is unchanged.
        match v.get("loops").and_then(Value::as_u64) {
            Some(l) if l == u64::from(graph_loops) => {}
            other => {
                return Err(QualError::Layer(format!(
                    "GraphsNotTheRecord: class {class}: the contracted line of graph {id} states loops {}, the record's roster {graph_loops} (refused)",
                    other.map_or_else(|| "(none)".to_owned(), |l| l.to_string())
                )));
            }
        }
        // The one-graph record is read under the GRAPH's own loop count (THE raw rule on every translated value:
        // through the substitution, native and linear), never the class order it is written in
        let mut src = template.for_one_graph(graph_loops);
        src.add(&text).map_err(|e| QualError::Layer(format!("graph {id}: the one-graph record: {e}")))?;
        loops.insert(id.clone(), graph_loops);
        sources.insert(id, src);
    }
    // the sum identity: exactly on the texts where they show it, and on samples in EVERY field of
    // exact::decision_fields
    let exact = exact_sum_identity(&record, &weighted_lines)?;
    // the identity must hold EXACTLY on the texts: the samples at two dimensions alone do not bind a line whose
    // difference vanishes there (the canonical class sums are text-exact: 51/51 restoring classes)
    if !exact {
        return Err(QualError::Layer(format!(
            "GraphsNotTheRecord: class {class}: the graphs' weighted texts do not sum to the class record's exactly (expansion and the canonical renaming of summed labels); samples alone do not bind them (refused)"
        )));
    }
    let names = ctx.space.names().to_vec();
    let mut checked = Vec::new();
    for field in crate::exact::decision_fields().iter().map(|f| f.field.clone()) {
        for dim in [6usize, 8] {
            let fp = ctx.fingerprinter(&field, dim, crate::fingerprint::ISign::Plus).map_err(layer)?;
            let samples = fp.samples(&fields, 3, 7).map_err(layer)?;
            let want = rsrc.laurent_of(&fields, &fp, &names, &samples).map_err(layer)?;
            let mut acc = ParametricLaurent::zero_of(form, want.loops(), field.clone(), want.n());
            for (e, lau) in want.terms() {
                acc.add_term(e.clone(), negated(lau, field.p())).map_err(layer)?;
            }
            for src in sources.values() {
                let got = src.laurent_of(&fields, &fp, &names, &samples).map_err(layer)?;
                for (e, lau) in got.terms() {
                    acc.add_term(e.clone(), lau.clone()).map_err(layer)?;
                }
            }
            if !acc.is_zero() {
                return Err(QualError::Layer(format!(
                    "GraphsNotTheRecord: class {class}: the {} graphs' weighted data do not sum to the class record on samples (p = {}, D = {dim}) (refused)",
                    sources.len(),
                    field.p()
                )));
            }
            checked.push(json!({"p": field.p(), "D": dim, "samples": 3}));
        }
    }
    Ok(BoundGraphs {
        fields,
        form,
        record: rsrc,
        loops,
        check: json!({"rule": "the graphs' weighted one-graph data sum to the bound class record: exactly on the texts (expansion and the canonical renaming of summed labels) where they show it, and on samples in every field of exact::decision_fields", "exact_on_texts": exact, "checked": checked,
                      "certificate": {"schema": super::CERTIFICATE_SCHEMA, "boundary": "direct_qual::sum_identity", "identity": {"class": class},
                                      "kind": "exact", "fields": crate::exact::decision_fields_text(),
                                      "outcome": {"verdict": "zero"}, "refusal": Value::Null}}),
    })
}

impl BoundGraphs<'_> {
    /// The graphs (ids).
    #[must_use]
    pub fn ids(&self) -> Vec<String> {
        self.loops.keys().cloned().collect()
    }

    /// The class fields (class leg order).
    #[must_use]
    pub fn fields(&self) -> &[String] {
        &self.fields
    }

    /// The data's form.
    #[must_use]
    pub fn form(&self) -> DataForm {
        self.form
    }

    /// The loops of a graph.
    #[must_use]
    pub fn loops(&self, id: &str) -> u32 {
        self.loops.get(id).copied().unwrap_or(0)
    }

    /// The record of the sum identity.
    #[must_use]
    pub fn check(&self) -> &Value {
        &self.check
    }

    /// The reader holding the bound class record (the run model's).
    #[must_use]
    pub fn record(&self) -> &ClassRecordSource<'_> {
        &self.record
    }
}

/// `f` restricted to the class `class`.
///
/// # Errors
///
/// The functional layer's.
pub fn restrict(f: &LocalFunctional, class: &[String]) -> Res<LocalFunctional> {
    LocalFunctional::integrate(f.density().restricted(class).map_err(layer)?).map_err(layer)
}

// ============================================================================================ rows

/// One run's side of the rows: per ghost-one class the loop part and the tree part, each restricted to the class.
/// Direct side: `calX_L = c1[0, 0]` and `P[T^(L)]_0`, both from `direct_closing::restoring_input`, the module's ONE
/// `X_L` constructor. B\* (tagged) side: its own diagonal readout `sum_k c1[k, k]` and `[T^(L)]_0` without `b_d
/// DeltaS^(L)`, unprojected.
#[derive(Clone, Debug, Default)]
pub struct RowsSide {
    /// The data's form.
    pub form: DataForm,
    /// Per ghost-one class (class leg order as given): `(loop part, tree part)`.
    pub classes: BTreeMap<Vec<String>, (LocalFunctional, LocalFunctional)>,
    /// What was fitted: the record classes and the proved-empty classes read as zero data.
    pub fitted: Value,
}

/// The rows' side of one run, through `direct_closing::diagnostic`, with the fits on the NAMED classes in the run's own
/// form:
/// - the class records of `ids`, read and bound by the run's pinned gate verdict (`binding`);
/// - the classes `empty` (proved empty by that verdict) as zero data, stamped by ghost number (on a direct run the
///   ghost-one space is the verdict's VERIFIED declaration);
/// - the subset fits of both ghost numbers, with `deltaS^(L)` read off the ghost-zero fits;
/// - per ghost-one class of `ghost_one`, the loop and the tree part. Direct side: from `direct_closing::restoring_input`
///   over `lower`. Tagged side: its own diagonal readout and tree side of order `L` over `lower`.
///
/// # Errors
///
/// The binding's, the reader's, the fits' and the tree side's refusals; on the direct side the module's (by name, e.g.
/// `ConstantNotFitted`).
#[allow(clippy::too_many_arguments)]
pub fn rows_side(
    ctx: &OrderContext<'_>,
    model: &Model,
    model_text: &str,
    binding: crate::mu_ladder::binding::BindingInput<'_>,
    classes_dir: &Path,
    ids: &[String],
    empty: &[Vec<String>],
    ghost_one: &[Vec<String>],
    lower: &crate::store::OrderStore,
) -> Res<RowsSide> {
    let order = ctx.order;
    let vb = crate::mu_ladder::binding::VerifiedBinding::admit(&binding, order).map_err(QualError::Layer)?;
    let records = vb.read_records(classes_dir, Some(ids)).map_err(QualError::Layer)?;
    let bound = vb.bind_records(model, model_text, &records).map_err(QualError::Layer)?;
    let form = bound.source().run_form();
    let record_classes: Vec<Vec<String>> = bound.classes_in_given_order().to_vec();
    let dc = |e: crate::direct_closing::DirectClosingError| QualError::Layer(format!("direct_closing::diagnostic: {e}"));
    // the proved-empty classes stamped by ghost number; a direct run's ghost-one space is its VERIFIED declaration
    let stamp = match form {
        DataForm::Tagged => crate::direct_closing::EmptyStamp::Tagged,
        DataForm::Direct { option, .. } => {
            let ev = vb.run_evidence().map_err(QualError::Layer)?;
            let mut ones = Vec::new();
            for c in &record_classes {
                if crate::matching::ghost_number(model, c).map_err(layer)? == 1 {
                    ones.push((c.clone(), bound.header(c).map(|h| h.form()).and_then(DataForm::space)));
                }
            }
            crate::direct_closing::EmptyStamp::Direct {
                option,
                ghost_one: crate::direct_closing::read_ghost_one_space(&ev, &ones).map_err(dc)?,
            }
        }
    };
    let space = match stamp {
        crate::direct_closing::EmptyStamp::Direct { ghost_one, .. } => ghost_one,
        crate::direct_closing::EmptyStamp::Tagged => crate::direct::ExternalSpace::DDimensional,
    };
    let with_empty = crate::direct_closing::WithProvedEmpty::new(model, &bound, empty, order, stamp).map_err(dc)?;
    let bare = LaurentData::new(&with_empty, order, &ctx.space).map_err(layer)?;
    let (mut kt, _) = crate::mu_ladder::order1::class_key_text_bound(model, bound.source(), &record_classes, "the class records (key text)")
        .map_err(QualError::Layer)?;
    for e in empty {
        let mut c = e.clone();
        c.sort();
        kt.classes.insert(c, crate::orders::ClassKeyBound { bounds: crate::orders::BoundSet::default(), keys: 0 });
    }
    let data = crate::orders::KeyTextData { data: &bare, bound: kt };
    let mut by_ghost: [Vec<Vec<String>>; 2] = [Vec::new(), Vec::new()];
    for c in record_classes.iter().chain(empty) {
        let g = crate::matching::ghost_number(model, c).map_err(layer)?;
        by_ghost[usize::from(g == 1)].push(c.clone());
    }
    let reason = "the qualification's rows on named classes";
    let fits = crate::direct_closing::subset_fit(ctx, &data, [&by_ghost[0], &by_ghost[1]], reason, space).map_err(dc)?;
    let ro = crate::direct_closing::subset_readouts(ctx, &fits).map_err(dc)?;
    let singular = &ro.singular;
    let chans = &ro.channels[1];
    // every channel but the rational one must vanish on the named classes: never dropped silently
    for (name, per) in chans {
        if name != crate::readout::RATIONAL && per.values().any(|f| !f.is_zero()) {
            return Err(QualError::Layer(format!("NamedConstantInRows: the channel {name:?} of the ghost-one fits is not zero (the rows read the rational channel; refused)")));
        }
    }
    let c1 = chans.get(crate::readout::RATIONAL).cloned().unwrap_or_default();
    let zero = LocalFunctional::default();
    let mut out = RowsSide {
        form,
        fitted: json!({"records": record_classes.iter().map(|c| c.join(" ")).collect::<Vec<_>>(),
                       "proved_empty_zero_data": empty.iter().map(|c| c.join(" ")).collect::<Vec<_>>(),
                       "diagnostic": {"marks": ro.marks, "external_space": space.as_str()}}),
        ..Default::default()
    };
    if form.is_direct() {
        // the module's ONE X_L: the qualification's per-class rows on the module's own loop and tree parts
        let x = crate::direct_closing::restoring_input(ctx, lower, &c1, singular).map_err(dc)?;
        out.fitted["restoring_input"] = x.report();
        for c in ghost_one {
            out.classes.insert(c.clone(), (restrict(&x.calx, c)?, restrict(&x.tree0, c)?));
        }
    } else {
        // the tagged control keeps its own diagonal readout and tree side
        let tree = crate::tree_side::tree_series(model, &ctx.brst, order, lower, Some(singular), None, 0).map_err(layer)?;
        let t0 = tree.get(0).unwrap_or_default();
        for c in ghost_one {
            let parts: Vec<LocalFunctional> = (1..=order).map(|k| restrict(c1.get(&(k, k)).unwrap_or(&zero), c)).collect::<Res<_>>()?;
            out.classes.insert(c.clone(), (super::sum(&parts.iter().collect::<Vec<_>>())?, restrict(&t0, c)?));
        }
    }
    Ok(out)
}

/// `b DeltaS` in `D = 4` (the four-dimensional BRST operator of the restoring solve), restricted to `class`.
///
/// # Errors
///
/// The operator's and the functional layer's.
pub fn b_image(ctx: &OrderContext<'_>, delta: &LocalFunctional, class: &[String]) -> Res<LocalFunctional> {
    let fields = ctx.model.fields();
    let b = ctx.brst.b().map_err(layer)?;
    let img = LocalFunctional::integrate(b.apply(fields, delta.density()).map_err(layer)?).map_err(layer)?;
    restrict(&img, class)
}

/// The rows: per ghost-one class `C` of `bstar` (and of `direct`, when given), with `P` the four-dimensional limit:
/// (i) `P X_dir(C) = P X_B*(C)`, the loop parts and the tree parts apart (localisation); (ii) the closure `P X(C) + b
/// DeltaS2|_C = 0` with the `DeltaS2` of the reference store (without its loop factor), for the direct side
/// (required) and for B\* (the CONTROL: a store solved from the B\* side has to satisfy it on every ghost-one class).
///
/// # Errors
///
/// `FieldsDisagree`; the functional layer's.
pub fn rows(
    ctx: &OrderContext<'_>,
    decider: &dyn super::Decider,
    bstar: &RowsSide,
    direct: Option<&RowsSide>,
    accepted_delta: &LocalFunctional,
) -> Res<Value> {
    let model = ctx.model;
    // the sides: B*'s tagged, the direct one direct
    if bstar.form.is_direct() {
        return Err(QualError::RecordMalformed { what: "the rows".into(), detail: "RowsWrongForm: the B* side is direct".into() });
    }
    if let Some(d) = direct
        && !d.form.is_direct()
    {
        return Err(QualError::RecordMalformed { what: "the rows".into(), detail: "RowsWrongForm: the direct side is tagged (B* compared with itself?)".into() });
    }
    let p = |f: &LocalFunctional| super::projected(model, f);
    let zero = LocalFunctional::default();
    let mut out = serde_json::Map::new();
    let mut pass = true;
    // one certificate line per comparison of the rows (the format)
    let mut certificates: Vec<Value> = Vec::new();
    for (c, (lb, tb)) in &bstar.classes {
        // the plan's class id (fields joined by `_`), the key the class reports and the verdict use
        let name = c.join("_");
        let xb = p(&super::sum(&[lb, tb])?)?;
        let bd = b_image(ctx, accepted_delta, c)?;
        let control = super::compare(model, decider, &super::sum(&[&xb, &bd])?, &zero, &format!("{name}: closure (control, B*): P X_B* + b DeltaS2_acc = 0"))?;
        let mut row = json!({"closure_bstar_control": control.to_json()});
        certificates.push(control.certificate("direct_qual::rows", json!({"class": name, "readout": "closure_bstar_control"})));
        let mut ok = control.outcome == super::Outcome::Equal;
        if let Some(d) = direct {
            match d.classes.get(c) {
                None => {
                    ok = false;
                    row["direct"] = json!("MissingDirectRow: the direct side has no row of this class (refused)");
                }
                Some((ld, td)) => {
                    let xd = p(&super::sum(&[ld, td])?)?;
                    let i = super::compare(model, decider, &xd, &xb, &format!("{name}: (i) P X_dir = P X_B*"))?;
                    let lpart = super::compare(model, decider, &p(ld)?, &p(lb)?, &format!("{name}: loop parts P calX_dir = P sum_k c1[k, k]"))?;
                    let tpart = super::compare(model, decider, &p(td)?, &p(tb)?, &format!("{name}: tree parts P T_D = P T_B"))?;
                    let ii = super::compare(model, decider, &super::sum(&[&xd, &bd])?, &zero, &format!("{name}: (ii) closure P X_dir + b DeltaS2_acc = 0"))?;
                    // the direct loop part is the projected constant already: P must not change it
                    let projected_already = super::compare(model, decider, ld, &p(ld)?, &format!("{name}: calX_dir = P calX_dir"))?;
                    ok &= [&i, &ii, &lpart, &tpart, &projected_already].iter().all(|x| x.outcome == super::Outcome::Equal);
                    for (what, x) in [("i", &i), ("ii", &ii), ("loop_parts", &lpart), ("tree_parts", &tpart), ("loop_part_projected", &projected_already)] {
                        certificates.push(x.certificate("direct_qual::rows", json!({"class": name, "readout": what})));
                    }
                    row["loop_part_projected"] = projected_already.to_json();
                    row["i"] = i.to_json();
                    row["ii"] = ii.to_json();
                    row["loop_parts"] = lpart.to_json();
                    row["tree_parts"] = tpart.to_json();
                }
            }
        }
        row["pass"] = json!(ok);
        pass &= ok;
        out.insert(name, row);
    }
    Ok(json!({"schema": super::REPORT_SCHEMA, "kind": "rows", "order": ctx.order, "direct": direct.is_some(),
              "fitted": {"bstar": bstar.fitted, "direct": direct.map(|d| d.fitted.clone())},
              "rows": out, "pass": pass, "certificates": certificates,
              "decider": {"independent_fields": decider.independent_fields(), "gap": decider.fields_gap(),
                          "fields": crate::exact::decision_fields_text(), "scope": super::D18_SCOPE}}))
}

// ============================================================================================ one class, both runs

/// The kinds of the pairs of a class: a pair whose B\* graph is two-loop and flagged by the census rule on its raw
/// record is [`super::Kind::Flagged`]; a source pair [`super::Kind::SourcePair`]; every other pair
/// [`super::Kind::Unchanged`].
///
/// # Errors
///
/// A B\* graph of a pair without its raw record; the census rule's refusals.
pub fn kinds(pairing: &ClassPairing, bstar_raw: &BTreeMap<String, Value>) -> Res<Vec<(String, String, super::Kind)>> {
    let mut out = Vec::new();
    for (b, d, source) in &pairing.pairs {
        let kind = if *source {
            super::Kind::SourcePair
        } else {
            let raw = bstar_raw.get(b).ok_or_else(|| QualError::GraphWithoutData { class: pairing.class.clone(), side: "B* raw record".into(), id: b.clone() })?;
            // the census computed when the record was streamed (reduced_raw), else on the full record
            let flagged = match raw.get("census_flagged") {
                Some(Value::Bool(f)) => *f,
                Some(e) => return Err(QualError::RecordMalformed { what: format!("record {b}"), detail: format!("the census refused: {e}") }),
                None => super::census_flagged(raw)?,
            };
            if flagged { super::Kind::Flagged } else { super::Kind::Unchanged }
        };
        out.push((b.clone(), d.clone(), kind));
    }
    Ok(out)
}

/// The inputs of option C against option A: per graph the flagged groups of BOTH options' raw records
/// (together: a group unresolved on either option refuses the graph's constant; ghost one only), and the graphs
/// whose raw record on either option is not `coloured_elements_clean: true` (named `A <id>`, `C <id>`).
///
/// # Errors
///
/// [`direct_flagged`]'s.
#[allow(clippy::type_complexity)]
pub fn options_d21(
    a_raw: &BTreeMap<String, Value>,
    c_raw: &BTreeMap<String, Value>,
    ghost_one: bool,
) -> Res<(BTreeMap<String, Vec<super::FlaggedGroup>>, Vec<String>)> {
    let mut flagged: BTreeMap<String, Vec<super::FlaggedGroup>> = BTreeMap::new();
    let mut unclean = Vec::new();
    for (name, raw) in [("A", a_raw), ("C", c_raw)] {
        if ghost_one {
            for (id, gs) in direct_flagged(raw)? {
                flagged.entry(id).or_default().extend(gs);
            }
        }
        unclean.extend(raw.iter().filter(|(_, r)| r["coloured_elements_clean"] != json!(true)).map(|(i, _)| format!("{name} {i}")));
    }
    Ok((flagged, unclean))
}

/// The retained flagged groups of the direct run's constants, per direct graph of a ghost-one class.
///
/// # Errors
///
/// [`super::flagged_constant_groups`]' refusals.
pub fn direct_flagged(direct_raw: &BTreeMap<String, Value>) -> Res<BTreeMap<String, Vec<super::FlaggedGroup>>> {
    let mut out = BTreeMap::new();
    for (id, raw) in direct_raw {
        let g = super::flagged_constant_groups(raw)?;
        if !g.is_empty() {
            out.insert(id.clone(), g);
        }
    }
    Ok(out)
}
