//! The byte comparison of replayed records against reference records: B\* stays byte-identical. Fail-closed: both
//! files must be readable and non-empty, every line an object with an `id`, no id twice in a file, the two id sets
//! equal; each line is compared BYTE BY BYTE after cutting the field `"gammaloop_id":"<hex>",` (the binary's own
//! identity; it must occur exactly once in each line) and the elapsed-time value of the exact reduction
//! (`"exact_reduction":{..., "seconds":<number>}`, a measured duration). Nothing else is normalized: every other byte,
//! the exact reduction's other fields included, is compared.

use std::{collections::BTreeMap, fs, path::Path};

use eyre::{eyre, Result, WrapErr};
use serde_json::{json, Value};

/// The outcome of [`compare_files`]: one entry per id, `equal` or `different` (with the two normalized lines' sha256).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ByteComparison {
    /// Per id: whether the normalized lines are equal, and their sha256 (reference, candidate).
    pub lines: BTreeMap<String, (bool, String, String)>,
}

impl ByteComparison {
    /// Every line equal.
    pub fn all_equal(&self) -> bool {
        self.lines.values().all(|(equal, _, _)| *equal)
    }

    /// The JSON summary.
    pub fn to_json(&self) -> Value {
        json!({
            "all_equal": self.all_equal(),
            "lines": self.lines.iter().map(|(id, (equal, reference, candidate))| {
                json!({"id": id, "equal": equal, "reference_sha256": reference, "candidate_sha256": candidate})
            }).collect::<Vec<_>>(),
        })
    }
}

/// A line with its field `"gammaloop_id":"<hex>",` cut out (exactly one occurrence required).
pub fn normalized(line: &str) -> Result<String> {
    const FIELD: &str = "\"gammaloop_id\":\"";
    let starts: Vec<usize> = line.match_indices(FIELD).map(|(i, _)| i).collect();
    if starts.len() != 1 {
        return Err(eyre!("a line with {} occurrences of the field gammaloop_id (one wanted)", starts.len()));
    }
    let start = starts[0];
    let value_start = start + FIELD.len();
    let value_end = value_start
        + line[value_start..]
            .find('"')
            .ok_or_else(|| eyre!("an unterminated gammaloop_id"))?;
    // a commit's hexadecimal identity, not empty
    if value_start == value_end || !line[value_start..value_end].chars().all(|c| c.is_ascii_hexdigit()) {
        return Err(eyre!("a gammaloop_id that is empty or not hexadecimal"));
    }
    let mut end = value_end + 1;
    if line[end..].starts_with(',') {
        end += 1;
    } else {
        return Err(eyre!("the field gammaloop_id is not followed by a comma (the last field?)"));
    }
    cut_exact_reduction_seconds(&format!("{}{}", &line[..start], &line[end..]))
}

/// `line` with the number of each `"seconds":` field directly inside an `"exact_reduction":{...}` object cut out (the
/// key and its delimiters kept), reading the JSON text with its strings and nesting; every other byte kept.
fn cut_exact_reduction_seconds(line: &str) -> Result<String> {
    const OBJECT: &str = "\"exact_reduction\":{";
    const KEY: &str = "\"seconds\":";
    let bytes = line.as_bytes();
    let mut out = String::with_capacity(line.len());
    let mut copied = 0;
    let mut search = 0;
    while let Some(found) = line[search..].find(OBJECT) {
        let open = search + found + OBJECT.len() - 1;
        // the object's own fields: depth 1 from its brace, outside strings
        let (mut depth, mut in_string, mut escaped, mut i) = (0usize, false, false, open);
        let mut close = None;
        while i < bytes.len() {
            let c = bytes[i];
            if in_string {
                if escaped {
                    escaped = false;
                } else if c == b'\\' {
                    escaped = true;
                } else if c == b'"' {
                    in_string = false;
                }
            } else if c == b'"' {
                if depth == 1 && line[i..].starts_with(KEY) {
                    let value = i + KEY.len();
                    let end = value
                        + line[value..]
                            .find([',', '}'])
                            .ok_or_else(|| eyre!("an unterminated exact_reduction.seconds"))?;
                    if line[value..end].parse::<f64>().is_err() {
                        return Err(eyre!("exact_reduction.seconds is not a number: {}", &line[value..end]));
                    }
                    out.push_str(&line[copied..value]);
                    copied = end;
                    i = end;
                    continue;
                }
                in_string = true;
            } else if c == b'{' || c == b'[' {
                depth += 1;
            } else if c == b'}' || c == b']' {
                depth -= 1;
                if depth == 0 {
                    close = Some(i);
                    break;
                }
            }
            i += 1;
        }
        let close = close.ok_or_else(|| eyre!("an unterminated exact_reduction object"))?;
        search = close + 1;
    }
    out.push_str(&line[copied..]);
    Ok(out)
}

/// The lines of a records file by id (fail-closed: readable, non-empty, objects with an id, no id twice).
pub fn lines_by_id(path: &Path) -> Result<BTreeMap<String, String>> {
    let text = fs::read_to_string(path).wrap_err_with(|| format!("could not read '{}'", path.display()))?;
    let mut lines = BTreeMap::new();
    for line in text.lines() {
        let value: Value =
            serde_json::from_str(line).wrap_err_with(|| format!("{}: a line that is not JSON", path.display()))?;
        let id = value["id"]
            .as_str()
            .ok_or_else(|| eyre!("{}: a line without an id", path.display()))?
            .to_owned();
        if lines.insert(id.clone(), line.to_owned()).is_some() {
            return Err(eyre!("{}: the id {id} twice", path.display()));
        }
    }
    if lines.is_empty() {
        return Err(eyre!("{}: no record (an empty reference or candidate is a failure)", path.display()));
    }
    Ok(lines)
}

/// The byte comparison of `candidate` against `reference` (both records files). Errors (nothing decided): an
/// unreadable or empty file, a malformed line, an id twice, different id sets.
pub fn compare_files(reference: &Path, candidate: &Path) -> Result<ByteComparison> {
    let reference_lines = lines_by_id(reference)?;
    let candidate_lines = lines_by_id(candidate)?;
    if reference_lines.keys().ne(candidate_lines.keys()) {
        return Err(eyre!(
            "the id sets differ: reference {:?}, candidate {:?}",
            reference_lines.keys().collect::<Vec<_>>(),
            candidate_lines.keys().collect::<Vec<_>>()
        ));
    }
    let sha = |text: &str| feynkit_renorm::group_graphs::sha256_hex(text.as_bytes());
    let mut lines = BTreeMap::new();
    for (id, reference_line) in &reference_lines {
        let a = normalized(reference_line).wrap_err_with(|| format!("reference {id}"))?;
        let b = normalized(&candidate_lines[id]).wrap_err_with(|| format!("candidate {id}"))?;
        lines.insert(id.clone(), (a == b, sha(&a), sha(&b)));
    }
    Ok(ByteComparison { lines })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn file(dir: &Path, name: &str, text: &str) -> std::path::PathBuf {
        let path = dir.join(name);
        fs::write(&path, text).unwrap();
        path
    }

    #[test]
    fn the_comparison_is_fail_closed() {
        let dir = tempfile::tempdir().unwrap();
        let d = dir.path();
        let a = r#"{"schema":"s","gammaloop_id":"abc123","id":"g1","keys":[1]}"#;
        let b = r#"{"schema":"s","gammaloop_id":"def456","id":"g1","keys":[1]}"#;
        let c = r#"{"schema":"s","gammaloop_id":"def456","id":"g1","keys":[2]}"#;
        let reference = file(d, "a.jsonl", &format!("{a}\n"));
        assert!(compare_files(&reference, &file(d, "b.jsonl", &format!("{b}\n"))).unwrap().all_equal());
        // one byte changed: different
        assert!(!compare_files(&reference, &file(d, "c.jsonl", &format!("{c}\n"))).unwrap().all_equal());
        // an empty candidate, an empty reference, a missing file: errors, never equal
        assert!(compare_files(&reference, &file(d, "e.jsonl", "")).is_err());
        assert!(compare_files(&file(d, "f.jsonl", ""), &reference).is_err());
        assert!(compare_files(&reference, &d.join("missing.jsonl")).is_err());
        // an extra id, an id twice: errors
        let extra = r#"{"schema":"s","gammaloop_id":"def456","id":"g2","keys":[1]}"#;
        assert!(compare_files(&reference, &file(d, "g.jsonl", &format!("{b}\n{extra}\n"))).is_err());
        assert!(compare_files(&reference, &file(d, "h.jsonl", &format!("{b}\n{b}\n"))).is_err());
        // no gammaloop_id or two: errors
        let none = r#"{"schema":"s","id":"g1","keys":[1]}"#;
        assert!(compare_files(&reference, &file(d, "i.jsonl", &format!("{none}\n"))).is_err());
        // The exact reduction's elapsed time is not a result byte; its other fields are
        let timed = |seconds: &str, tested: u32| {
            format!(
                r#"{{"schema":"s","gammaloop_id":"abc123","id":"g1","exact_reduction":{{"groups_tested":{tested},"refused":[],"rule":"r, \"seconds\": 1","seconds":{seconds}}},"keys":[1]}}"#
            )
        };
        let slow = file(d, "k.jsonl", &format!("{}\n", timed("0.000364321", 1)));
        assert!(compare_files(&slow, &file(d, "l.jsonl", &format!("{}\n", timed("2.5e-4", 1)))).unwrap().all_equal());
        assert!(!compare_files(&slow, &file(d, "m.jsonl", &format!("{}\n", timed("0.000364321", 2)))).unwrap().all_equal());
        assert!(normalized(&timed("x", 1)).is_err(), "a timing value that is not a number");
        // an empty gammaloop_id: refused (before: accepted)
        let empty = r#"{"schema":"s","gammaloop_id":"","id":"g1","keys":[1]}"#;
        assert!(normalized(empty).is_err());
        assert!(compare_files(&reference, &file(d, "j.jsonl", &format!("{empty}\n"))).is_err());
    }
}
