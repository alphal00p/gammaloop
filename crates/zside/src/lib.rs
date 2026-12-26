//! zside: the side file of the second, independent zero decider of the retained constant groups of direct records.
//!
//! For every retained group of a raw direct record (the record's `retained_constant_groups` and every element's, both
//! mass states) it writes ONE verdict line, keyed by the group's content: graph, location (`record` or `element:<i>`),
//! `(r, k)`, mass state, factor and the sha256 of the group's `terms` text. The verdict is that of
//! [`second_decider::decide`] on the `terms` text: exact Gaussian rationals with checked `i128` arithmetic, no prime
//! field, no sampling, no Symbolica, no code shared with the exact reduction. A refusal or a non-zero is never a zero.
//! Raw records are only read.
//!
//! The record's own `reader_outcome` (the exact reduction) is NOT read here: the contraction joins the two deciders.
//!
//! Every line names the text of the decider by its sha256 ([`decider_sha256`]): side files made by another build of the
//! decider are refused by the programs that read them.
//!
//! [`decide_files`] writes the side file in a stream: inputs read record by record, verdict lines written as they
//! come, the same bytes as the one-shot path ([`records_of_file`], [`verdicts_of_record`]).

pub mod second_decider;
pub mod sha256;

use std::fs;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};

use serde_json::{json, Value};

use crate::second_decider::{decide, SecondDecision};
use crate::sha256::Sha256;

/// The schema of a verdict line and of the header line.
pub const SCHEMA: &str = "zside/1";

/// The decider's name, as `erased_groups` names it.
pub const DECIDER: &str = "second_decider";

/// The decider's source as compiled in: its sha256 names the decider in every line.
pub const DECIDER_SOURCE: &str = include_str!("second_decider.rs");

/// The sha256 of [`DECIDER_SOURCE`].
pub fn decider_sha256() -> String {
    sha256::sha256_hex(DECIDER_SOURCE.as_bytes())
}

/// One retained group of a record, as read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Group {
    /// The record's graph id.
    pub graph: String,
    /// `record` or `element:<i>`.
    pub location: String,
    /// The key `(r, k)`.
    pub r: u64,
    pub k: u64,
    /// `identified` or `before_mass_identification`.
    pub mass_state: String,
    /// The group's non-local factor (canonical text).
    pub factor: String,
    /// The group's terms (canonical text of their sum).
    pub terms: String,
}

/// One verdict.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Verdict {
    pub group: Group,
    /// The sha256 of `group.terms`.
    pub terms_sha256: String,
    /// `zero`, `nonzero` or `refused`.
    pub outcome: &'static str,
    /// The witness of a non-zero (starting `admitted; ` or `not_shown_zero; `, the second decider's label), the
    /// named refusal; empty for a zero.
    pub detail: String,
}

/// The mass states a group may name.
const MASS_STATES: [&str; 2] = ["identified", "before_mass_identification"];

fn field_str<'a>(g: &'a Value, name: &str, at: &str) -> Result<&'a str, String> {
    g.get(name).and_then(Value::as_str).ok_or_else(|| format!("{at}: no text field {name}"))
}

fn field_u64(g: &Value, name: &str, at: &str) -> Result<u64, String> {
    g.get(name).and_then(Value::as_u64).ok_or_else(|| format!("{at}: no non-negative integer field {name}"))
}

fn read_groups(list: &Value, graph: &str, location: &str, out: &mut Vec<Group>) -> Result<(), String> {
    let list = list.as_array().ok_or_else(|| format!("{graph} {location}: retained_constant_groups is not a list"))?;
    for (i, g) in list.iter().enumerate() {
        let at = format!("{graph} {location} retained_constant_groups[{i}]");
        if !g.is_object() {
            return Err(format!("{at}: not an object"));
        }
        let named = field_str(g, "graph", &at)?;
        if named != graph {
            return Err(format!("{at}: names the graph {named}, the record is {graph}"));
        }
        let mass_state = field_str(g, "mass_state", &at)?;
        if !MASS_STATES.contains(&mass_state) {
            return Err(format!("{at}: unknown mass_state {mass_state}"));
        }
        let terms = field_str(g, "terms", &at)?;
        if terms.is_empty() {
            return Err(format!("{at}: empty terms"));
        }
        out.push(Group {
            graph: graph.to_owned(),
            location: location.to_owned(),
            r: field_u64(g, "r", &at)?,
            k: field_u64(g, "k", &at)?,
            mass_state: mass_state.to_owned(),
            factor: field_str(g, "factor", &at)?.to_owned(),
            terms: terms.to_owned(),
        });
    }
    Ok(())
}

/// Every retained group of one raw direct record: the record's list (required) and each element's (when present).
pub fn groups_of_record(record: &Value) -> Result<Vec<Group>, String> {
    let graph = record.get("id").and_then(Value::as_str).ok_or("a record without a text id")?;
    let mut out = Vec::new();
    let top = record
        .get("retained_constant_groups")
        .ok_or_else(|| format!("{graph}: no retained_constant_groups (not a direct record)"))?;
    read_groups(top, graph, "record", &mut out)?;
    if let Some(elements) = record.get("elements") {
        let elements = elements.as_array().ok_or_else(|| format!("{graph}: elements is not a list"))?;
        for (i, element) in elements.iter().enumerate() {
            if let Some(list) = element.get("retained_constant_groups") {
                read_groups(list, graph, &format!("element:{i}"), &mut out)?;
            }
        }
    }
    Ok(out)
}

/// The second decider's verdict on one group.
pub fn verdict(group: Group) -> Verdict {
    let terms_sha256 = sha256::sha256_hex(group.terms.as_bytes());
    let (outcome, detail) = match decide(&group.terms) {
        SecondDecision::Zero => ("zero", String::new()),
        SecondDecision::NonZero(w) => ("nonzero", w.to_string()),
        SecondDecision::Refused(r) => ("refused", r.to_string()),
    };
    Verdict { group, terms_sha256, outcome, detail }
}

/// The verdicts of every retained group of one record.
pub fn verdicts_of_record(record: &Value) -> Result<Vec<Verdict>, String> {
    Ok(groups_of_record(record)?.into_iter().map(verdict).collect())
}

impl Verdict {
    /// The verdict line (the group's terms are named by their sha256, not copied).
    pub fn json(&self, decider_sha256: &str) -> Value {
        let g = &self.group;
        json!({
            "schema": SCHEMA, "graph": g.graph, "location": g.location, "r": g.r, "k": g.k,
            "mass_state": g.mass_state, "factor": g.factor, "terms_sha256": self.terms_sha256,
            "decider": DECIDER, "decider_sha256": decider_sha256, "outcome": self.outcome, "detail": self.detail,
        })
    }
}

/// The records of one input file: a `.jsonl` file holds one record per non-empty line, any other file one record.
pub fn records_of_file(name: &str, text: &str) -> Result<Vec<Value>, String> {
    if name.ends_with(".jsonl") {
        text.lines()
            .enumerate()
            .filter(|(_, l)| !l.trim().is_empty())
            .map(|(i, l)| serde_json::from_str(l).map_err(|e| format!("{name} line {}: {e}", i + 1)))
            .collect()
    } else {
        Ok(vec![serde_json::from_str(text).map_err(|e| format!("{name}: {e}"))?])
    }
}

/// What [`decide_files`] wrote.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RunSummary {
    /// The records read, over all inputs.
    pub records: usize,
    /// The verdict lines written (one per retained group).
    pub groups: usize,
    pub zero: usize,
    pub nonzero: usize,
    pub refused: usize,
    /// The sha256 of the decider (every line names it).
    pub decider_sha256: String,
    /// The sha256 of the side file written.
    pub out_sha256: String,
}

fn io_error(path: &str, e: io::Error) -> String {
    format!("{path}: {}", e.kind())
}

/// Writes the side file `out` of every retained group of every record of `inputs`, in input order: the header line
/// (schema, tool, decider, each input's path, sha256 and record count), then one verdict line per group, the same
/// bytes as the one-shot path. A `.jsonl` input is read line by line (one record per non-empty line; a line that is
/// not UTF-8 is refused by its number), any other input whole as one record; each input is hashed as it is read.
///
/// The verdict lines go to `<out>.body.partial` (created new, for reading and writing; its handle is kept) as they
/// come, counted and hashed. At the end `<out>.partial` (created new) receives the header line and then the body,
/// copied in a stream from the same handle rewound to its start; the copy's byte count and sha256 must equal those of
/// the write, else the run is refused naming the body (the body is never reopened by name). `<out>.partial` is synced,
/// the body's name is removed, and `<out>` is published as a hard link to `<out>.partial`, never by a rename: the link
/// fails if `<out>` exists in any form (a dangling symlink included), and that is a refusal naming `<out>`. The link
/// IS the publication; removing `<out>.partial` after it is cleanup, and if that fails the run still succeeds with one
/// warning line on stderr naming the left-over partial.
///
/// An existing `<out>` (by lstat: a dangling symlink too) is refused up front, never overwritten. On any error the
/// staging files this run still owns are removed: the body's name is released as soon as it is removed (a body that
/// another run creates there later is never touched), and a partial this run did not create is never touched; a
/// cleanup error other than a file already gone is appended to the error. No `<out>` is written then. The rule of use:
/// a fresh output path, one writer, and exclusive control of its staging paths.
pub fn decide_files(out: &str, inputs: &[String]) -> Result<RunSummary, String> {
    decide_files_with(out, inputs, &mut || {})
}

/// A staging file this run created, and whether this run still owns its name (armed: removed on an error).
struct Staged {
    path: String,
    armed: bool,
}

/// [`decide_files`] with a hook run just before the link, after the body's name is released (the tests' handle on
/// the publication sequence).
fn decide_files_with(out: &str, inputs: &[String], before_publish: &mut dyn FnMut()) -> Result<RunSummary, String> {
    // the early refusal (the link below is the guard)
    if fs::symlink_metadata(out).is_ok() {
        return Err(format!("{out} exists (refused: never overwritten)"));
    }
    let mut staged: Vec<Staged> = Vec::new();
    let result = write_side_file(out, inputs, &mut staged, before_publish);
    result.map_err(|mut e| {
        for s in staged.iter().filter(|s| s.armed) {
            match fs::remove_file(&s.path) {
                Ok(()) => {}
                Err(c) if c.kind() == io::ErrorKind::NotFound => {}
                Err(c) => e.push_str(&format!("; its cleanup failed: {}", io_error(&s.path, c))),
            }
        }
        e
    })
}

fn write_side_file(
    out: &str,
    inputs: &[String],
    staged: &mut Vec<Staged>,
    before_publish: &mut dyn FnMut(),
) -> Result<RunSummary, String> {
    let decider = decider_sha256();
    let body_path = format!("{out}.body.partial");
    let partial_path = format!("{out}.partial");
    // the body, as the verdicts come; its handle is kept for the copy
    let mut body_file = fs::OpenOptions::new()
        .read(true)
        .write(true)
        .create_new(true)
        .open(&body_path)
        .map_err(|e| io_error(&body_path, e))?;
    staged.push(Staged { path: body_path.clone(), armed: true });
    let body_at = staged.len() - 1;
    let mut body = BufWriter::new(&body_file);
    let (mut body_bytes, mut body_hash) = (0u64, Sha256::new());
    let mut summary = RunSummary {
        records: 0,
        groups: 0,
        zero: 0,
        nonzero: 0,
        refused: 0,
        decider_sha256: decider.clone(),
        out_sha256: String::new(),
    };
    let mut header_inputs = Vec::new();
    for input in inputs {
        let mut hasher = Sha256::new();
        let records = for_each_record(input, &mut hasher, |record| {
            for v in verdicts_of_record(&record)? {
                match v.outcome {
                    "zero" => summary.zero += 1,
                    "nonzero" => summary.nonzero += 1,
                    _ => summary.refused += 1,
                }
                summary.groups += 1;
                let line = format!("{}\n", v.json(&decider));
                body_hash.update(line.as_bytes());
                body_bytes += line.len() as u64;
                body.write_all(line.as_bytes()).map_err(|e| io_error(&body_path, e))?;
            }
            Ok(())
        })?;
        summary.records += records;
        header_inputs.push(json!({"path": input, "sha256": hasher.finalize_hex(), "records": records}));
    }
    body.into_inner().map_err(|e| io_error(&body_path, e.into_error()))?;
    // the side file: the header line, then the body copied in a stream
    let header = json!({
        "schema": SCHEMA, "header": true, "tool": "zside", "tool_version": env!("CARGO_PKG_VERSION"),
        "decider": DECIDER, "decider_sha256": decider, "inputs": header_inputs,
    });
    let file = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&partial_path)
        .map_err(|e| io_error(&partial_path, e))?;
    staged.push(Staged { path: partial_path.clone(), armed: true });
    let partial_at = staged.len() - 1;
    let mut partial = BufWriter::new(file);
    let mut out_hash = Sha256::new();
    let mut put = |bytes: &[u8]| -> Result<(), String> {
        out_hash.update(bytes);
        partial.write_all(bytes).map_err(|e| io_error(&partial_path, e))
    };
    put(header.to_string().as_bytes())?;
    put(b"\n")?;
    // the body from its kept handle, rewound: counted and hashed again
    body_file.seek(SeekFrom::Start(0)).map_err(|e| io_error(&body_path, e))?;
    let (mut copied, mut copy_hash) = (0u64, Sha256::new());
    let mut buffer = vec![0u8; 1 << 16];
    loop {
        let n = match body_file.read(&mut buffer) {
            Ok(0) => break,
            Ok(n) => n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(io_error(&body_path, e)),
        };
        copied += n as u64;
        copy_hash.update(&buffer[..n]);
        put(&buffer[..n])?;
    }
    drop(body_file);
    let (written, read) = (body_hash.finalize_hex(), copy_hash.finalize_hex());
    if copied != body_bytes || read != written {
        return Err(format!(
            "{body_path}: changed between its write and its copy (written {body_bytes} bytes, sha256 {written}; \
             copied {copied} bytes, sha256 {read})"
        ));
    }
    let file = partial.into_inner().map_err(|e| io_error(&partial_path, e.into_error()))?;
    file.sync_all().map_err(|e| io_error(&partial_path, e))?;
    drop(file);
    // the body's name is released: a body at that name from now on is another run's, never removed by this one
    fs::remove_file(&body_path).map_err(|e| io_error(&body_path, e))?;
    staged[body_at].armed = false;
    before_publish();
    // the publication: a hard link fails if `out` exists in any form (a rename would replace it)
    fs::hard_link(&partial_path, out)
        .map_err(|e| format!("{} (refused: never overwritten; nothing published)", io_error(out, e)))?;
    staged[partial_at].armed = false;
    // cleanup only: `out` is complete and published
    if let Err(e) = fs::remove_file(&partial_path) {
        eprintln!("zside: WARNING: {out} is published; its partial {partial_path} is left behind ({})", e.kind());
    }
    summary.out_sha256 = out_hash.finalize_hex();
    Ok(summary)
}

/// Feeds every record of the input file `input` to `each`, in order, and the file's bytes to `hasher`; the number of
/// records. A `.jsonl` file holds one record per non-empty line, read line by line (a line ends at a newline, a
/// carriage return before it is dropped; each line must be UTF-8 on its own); any other file is one record, read
/// whole. The records are those of [`records_of_file`].
fn for_each_record(
    input: &str,
    hasher: &mut Sha256,
    mut each: impl FnMut(Value) -> Result<(), String>,
) -> Result<usize, String> {
    let file = fs::File::open(input).map_err(|e| io_error(input, e))?;
    let mut reader = BufReader::new(file);
    if !input.ends_with(".jsonl") {
        let mut bytes = Vec::new();
        reader.read_to_end(&mut bytes).map_err(|e| io_error(input, e))?;
        hasher.update(&bytes);
        let text = std::str::from_utf8(&bytes).map_err(|_| format!("{input}: not UTF-8"))?;
        each(serde_json::from_str::<Value>(text).map_err(|e| format!("{input}: {e}"))?)?;
        return Ok(1);
    }
    let (mut records, mut number) = (0usize, 0usize);
    let mut line = Vec::new();
    loop {
        line.clear();
        if reader.read_until(b'\n', &mut line).map_err(|e| io_error(input, e))? == 0 {
            return Ok(records);
        }
        number += 1;
        hasher.update(&line);
        let text = std::str::from_utf8(&line).map_err(|_| format!("{input} line {number}: not UTF-8"))?;
        let text = text.strip_suffix('\n').unwrap_or(text);
        let text = text.strip_suffix('\r').unwrap_or(text);
        if text.trim().is_empty() {
            continue;
        }
        each(serde_json::from_str::<Value>(text).map_err(|e| format!("{input} line {number}: {e}"))?)?;
        records += 1;
    }
}

#[cfg(test)]
mod tests {
    //! The publication sequence, driven through the hook of [`decide_files_with`], which runs after the
    //! body's name is released and just before the link.

    use super::*;
    use std::path::{Path, PathBuf};

    const VECTOR: &str = include_str!("../tests/vectors/record_zero.json");

    fn text(path: &Path) -> String {
        path.to_str().expect("a UTF-8 path").to_owned()
    }

    /// A new scratch directory of this test under the system temporary directory (removed at the test's end), and
    /// its one input, a record of the test vectors.
    fn scratch(name: &str) -> (PathBuf, Vec<String>) {
        let dir = std::env::temp_dir().join(format!("zside_publish_{}_{name}", std::process::id()));
        fs::create_dir(&dir).expect("a new scratch directory");
        let input = dir.join("record.json");
        fs::write(&input, VECTOR).unwrap();
        (dir, vec![text(&input)])
    }

    /// `<out>.partial` and `<out>.body.partial`.
    fn staging(out: &str) -> [String; 2] {
        [format!("{out}.partial"), format!("{out}.body.partial")]
    }

    fn gone(path: &str) -> bool {
        fs::symlink_metadata(path).is_err()
    }

    /// (a) A destination that appears after staging began: refused, the foreign `<out>` byte-unchanged, this run's
    /// partials gone.
    #[test]
    fn a_destination_created_after_staging_began_is_refused_and_kept() {
        let (dir, inputs) = scratch("late_out");
        let out = text(&dir.join("verdicts.jsonl"));
        let mut calls = 0;
        let e = decide_files_with(&out, &inputs, &mut || {
            calls += 1;
            fs::write(&out, "foreign\n").unwrap();
        })
        .unwrap_err();
        assert_eq!(calls, 1, "{e}");
        assert!(e.starts_with(&format!("{out}: ")), "{e}");
        assert!(e.contains("(refused: never overwritten; nothing published)"), "{e}");
        assert_eq!(fs::read_to_string(&out).unwrap(), "foreign\n");
        for path in staging(&out) {
            assert!(gone(&path), "{path} is left behind: {e}");
        }
        fs::remove_dir_all(&dir).unwrap();
    }

    /// (b) Another run's body at the released name, then a destination so that the link fails: refused, and the
    /// other run's body still exists with its bytes (this run released the name when it removed its own body).
    #[test]
    fn a_failed_publication_never_removes_another_runs_body() {
        let (dir, inputs) = scratch("other_body");
        let out = text(&dir.join("verdicts.jsonl"));
        let [partial, body] = staging(&out);
        let e = decide_files_with(&out, &inputs, &mut || {
            let mut other = fs::OpenOptions::new().write(true).create_new(true).open(&body).unwrap();
            other.write_all(b"another run's body\n").unwrap();
            fs::write(&out, "foreign\n").unwrap();
        })
        .unwrap_err();
        assert!(e.contains("(refused: never overwritten; nothing published)"), "{e}");
        assert_eq!(fs::read_to_string(&body).unwrap(), "another run's body\n");
        assert_eq!(fs::read_to_string(&out).unwrap(), "foreign\n");
        assert!(gone(&partial), "{partial} is left behind: {e}");
        fs::remove_dir_all(&dir).unwrap();
    }

    /// (c) A dangling symlink at `<out>` before the run: refused up front (lstat), the symlink untouched, nothing
    /// staged.
    #[cfg(unix)]
    #[test]
    fn a_dangling_symlink_at_the_output_is_refused_up_front() {
        let (dir, inputs) = scratch("dangling");
        let target = dir.join("nowhere");
        let link = dir.join("verdicts.jsonl");
        std::os::unix::fs::symlink(&target, &link).unwrap();
        let out = text(&link);
        let mut calls = 0;
        let e = decide_files_with(&out, &inputs, &mut || calls += 1).unwrap_err();
        assert_eq!(e, format!("{out} exists (refused: never overwritten)"));
        assert_eq!(calls, 0, "{e}");
        assert!(fs::symlink_metadata(&link).unwrap().file_type().is_symlink());
        assert_eq!(fs::read_link(&link).unwrap(), target);
        assert!(gone(&text(&target)), "the symlink's target was created");
        for path in staging(&out) {
            assert!(gone(&path), "{path} was staged: {e}");
        }
        fs::remove_dir_all(&dir).unwrap();
    }
}
