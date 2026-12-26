//! Result files of chunks and units, and the per-unit spill of a running
//! chunk.
//!
//! A result file is written whole into a temporary name and renamed into
//! place. Its text: a header line (schema, phase, item, chunk, class, input
//! hash, build, the unit ids it covers and the ids deferred to the heavy
//! lane), one line per unit (`{"unit", "stratum", "loops", "outcome"}` in the
//! chunk's unit order), and a trailer line `{"sha256": <of all bytes before
//! the trailer>, "lines": n}`. A file whose trailer does not match is
//! corrupted and is never used: the driver recomputes the item. No time stamp
//! or host-dependent datum is written into a result file, so the same inputs
//! give the same bytes.

use std::path::Path;

use eyre::{Result, eyre};
use serde::{Deserialize, Serialize};

use crate::backend::UnitOutcome;
use crate::fsutil::{append_line, read_checked_lines, sha256_hex, write_atomic};

/// Schema of a result file's header.
pub const RESULT_SCHEMA: &str = "gammaloop-renorm.result/2";

/// What a worker proves it computed with: the back-end's build id, the
/// sha256 of its own executable (the site's worker program), of the science
/// of the configuration it loaded (`config::RunConfig::science_sha256`: no
/// operations value) and of every declared input file it read. Written by the
/// worker from its own view, compared by the driver with the run's.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct Proof {
    pub build: String,
    pub exe_sha256: String,
    pub science_sha256: String,
    pub inputs: std::collections::BTreeMap<String, String>,
}

/// Header of a result file.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ResultHeader {
    pub schema: String,
    pub phase: String,
    /// The work item (a chunk id, a bisection part `chunk~01`, or a unit id
    /// in the heavy lane).
    pub item: String,
    pub chunk: String,
    pub class: String,
    pub input_hash: String,
    pub build: String,
    /// Units whose outcome follows, in order.
    pub units: Vec<String>,
    /// Units of the item handed to the heavy lane (their results are unit
    /// files).
    pub deferred: Vec<String>,
    /// The worker's proof of what it computed with.
    pub proof: Proof,
}

/// The result of one unit.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct UnitResult {
    pub unit: String,
    pub stratum: String,
    pub loops: u32,
    pub outcome: UnitOutcome,
    /// The Δ-store entries the unit wrote: (key, sha256 of the value). The
    /// merge checks that every one is in the segments as written.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub store: Vec<(String, String)>,
    /// In memory only: the sha256 of the complete result (rows, checks,
    /// record) when this copy is a light one ([`ResultFile::lite`]).
    #[serde(skip)]
    pub content_sha: Option<String>,
}

impl UnitResult {
    /// The sha256 of the result (of the complete one for a light copy).
    pub fn content_sha256(&self) -> Result<String> {
        match &self.content_sha {
            Some(s) => Ok(s.clone()),
            None => Ok(sha256_hex(serde_json::to_string(self)?.as_bytes())),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
struct Trailer {
    sha256: String,
    lines: usize,
}

/// A verified result file.
#[derive(Debug, Clone, PartialEq)]
pub struct ResultFile {
    pub header: ResultHeader,
    pub units: Vec<UnitResult>,
    /// sha256 of the whole file (for barrier state hashes).
    pub file_sha256: String,
}

impl ResultFile {
    /// A light copy: every unit's rows and record dropped (their content hash
    /// kept), its outcome kind, checks and store entries kept. What a scan
    /// holds in memory; the class sums read the rows from the file again.
    pub fn lite(&self) -> Result<ResultFile> {
        let mut out = self.clone();
        for u in &mut out.units {
            u.content_sha = Some(u.content_sha256()?);
            let UnitOutcome::Values { rows, record, .. } = &mut u.outcome;
            rows.clear();
            *record = serde_json::Value::Null;
        }
        Ok(out)
    }
}

/// Why a result file cannot be used.
#[derive(Debug, Clone, PartialEq)]
pub enum Invalid {
    Missing,
    /// Checksum, parse or coverage failure: the file is corrupted.
    Corrupt(String),
    /// Computed under other inputs.
    Stale,
    /// The file could not be read (an operating-system error other than its absence): never absence, never corruption.
    Unreadable(String),
}

/// The text of a result file.
pub fn result_text(header: &ResultHeader, units: &[UnitResult]) -> Result<String> {
    let mut text = serde_json::to_string(header)?;
    text.push('\n');
    for u in units {
        text.push_str(&serde_json::to_string(u)?);
        text.push('\n');
    }
    let trailer = Trailer {
        sha256: sha256_hex(text.as_bytes()),
        lines: units.len() + 1,
    };
    text.push_str(&serde_json::to_string(&trailer)?);
    text.push('\n');
    Ok(text)
}

/// Writes a result file atomically.
pub fn write_result(path: &Path, header: &ResultHeader, units: &[UnitResult]) -> Result<()> {
    if header.units.len() != units.len()
        || header.units.iter().zip(units).any(|(a, b)| a != &b.unit)
    {
        return Err(eyre!("result header does not list the units written"));
    }
    write_atomic(path, result_text(header, units)?.as_bytes())
}

/// Reads and verifies a result file. `expected_hash`: the input hash it must
/// have been computed under.
pub fn read_result(
    path: &Path,
    expected_hash: Option<&str>,
) -> std::result::Result<ResultFile, Invalid> {
    let bytes = match std::fs::read(path) {
        Ok(b) => b,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Err(Invalid::Missing),
        Err(e) => return Err(Invalid::Unreadable(format!("{}: {e}", path.display()))),
    };
    let text = String::from_utf8(bytes).map_err(|_| Invalid::Corrupt("not UTF-8".into()))?;
    let body_end = text
        .trim_end_matches('\n')
        .rfind('\n')
        .map(|i| i + 1)
        .ok_or_else(|| Invalid::Corrupt("no trailer".into()))?;
    let (body, trailer_line) = text.split_at(body_end);
    let trailer: Trailer = serde_json::from_str(trailer_line.trim_end())
        .map_err(|e| Invalid::Corrupt(format!("trailer: {e}")))?;
    if trailer.sha256 != sha256_hex(body.as_bytes()) {
        return Err(Invalid::Corrupt("checksum mismatch".into()));
    }
    let mut lines = body.lines();
    let header: ResultHeader = serde_json::from_str(lines.next().unwrap_or(""))
        .map_err(|e| Invalid::Corrupt(format!("header: {e}")))?;
    if header.schema != RESULT_SCHEMA {
        return Err(Invalid::Corrupt(format!("schema {:?}", header.schema)));
    }
    let units = lines
        .map(serde_json::from_str::<UnitResult>)
        .collect::<std::result::Result<Vec<_>, _>>()
        .map_err(|e| Invalid::Corrupt(format!("unit line: {e}")))?;
    if units.len() + 1 != trailer.lines
        || units.len() != header.units.len()
        || header.units.iter().zip(&units).any(|(a, b)| a != &b.unit)
    {
        return Err(Invalid::Corrupt(
            "unit lines do not match the header".into(),
        ));
    }
    if let Some(h) = expected_hash
        && header.input_hash != h
    {
        return Err(Invalid::Stale);
    }
    Ok(ResultFile {
        header,
        units,
        file_sha256: sha256_hex(text.as_bytes()),
    })
}

/// One line of a spill file.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct SpillLine {
    pub input_hash: String,
    pub result: UnitResult,
}

/// Appends a finished unit to the spill of its chunk.
pub fn spill_append(path: &Path, input_hash: &str, result: &UnitResult) -> Result<()> {
    let line = SpillLine {
        input_hash: input_hash.into(),
        result: result.clone(),
    };
    append_line(path, &serde_json::to_string(&line)?)
}

/// The finished units in a spill file under `input_hash` (torn, corrupted or
/// stale lines are ignored). A line that is not a VALUES result (an older
/// format's refusal or error) is no delivery: ignored too, so its unit is
/// evaluated.
pub fn spill_read(path: &Path, input_hash: &str) -> Result<Vec<UnitResult>> {
    let (lines, _bad) = read_checked_lines(path)?;
    let mut out = Vec::new();
    for l in lines {
        let Ok(s) = serde_json::from_str::<SpillLine>(&l) else {
            continue;
        };
        if s.input_hash == input_hash {
            out.push(s.result);
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    fn header(units: &[&str]) -> ResultHeader {
        ResultHeader {
            schema: RESULT_SCHEMA.into(),
            phase: "p".into(),
            item: "c1".into(),
            chunk: "c1".into(),
            class: "A".into(),
            input_hash: "h".into(),
            build: "b".into(),
            units: units.iter().map(|s| s.to_string()).collect(),
            deferred: vec![],
            proof: Proof::default(),
        }
    }

    fn ur(id: &str) -> UnitResult {
        UnitResult {
            unit: id.into(),
            stratum: "s".into(),
            loops: 1,
            store: Vec::new(),
            content_sha: None,
            outcome: UnitOutcome::Values {
                rows: vec![crate::backend::Row {
                    key: (0, 1),
                    loops: 1,
                    channel: String::new(),
                    invariant: String::new(),
                    coupling: String::new(),
                    value: "1/2".into(),
                }],
                checks: BTreeMap::new(),
                record: serde_json::Value::Null,
            },
        }
    }

    #[test]
    fn a_result_file_round_trips_and_detects_every_kind_of_damage() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("r.jsonl");
        write_result(&p, &header(&["a", "b"]), &[ur("a"), ur("b")]).unwrap();
        let r = read_result(&p, Some("h")).unwrap();
        assert_eq!(r.units.len(), 2);
        assert_eq!(read_result(&p, Some("other")), Err(Invalid::Stale));
        let good = std::fs::read_to_string(&p).unwrap();
        // a changed value
        std::fs::write(&p, good.replace("1/2", "1/3")).unwrap();
        assert!(matches!(
            read_result(&p, Some("h")),
            Err(Invalid::Corrupt(_))
        ));
        // a truncated file
        std::fs::write(&p, &good[..good.len() / 2]).unwrap();
        assert!(matches!(
            read_result(&p, Some("h")),
            Err(Invalid::Corrupt(_))
        ));
        // a dropped unit line with a recomputed trailer still fails coverage
        let mut lines: Vec<&str> = good.lines().collect();
        lines.remove(2);
        lines.pop();
        let mut body = lines.join("\n");
        body.push('\n');
        let t = format!(
            "{{\"sha256\":\"{}\",\"lines\":2}}\n",
            sha256_hex(body.as_bytes())
        );
        body.push_str(&t);
        std::fs::write(&p, body).unwrap();
        assert!(matches!(
            read_result(&p, Some("h")),
            Err(Invalid::Corrupt(_))
        ));
        assert_eq!(
            read_result(&dir.path().join("none"), None),
            Err(Invalid::Missing)
        );
        // A file that exists and cannot be read is neither missing nor corrupt; the error names it
        use std::os::unix::fs::PermissionsExt;
        std::fs::set_permissions(&p, std::fs::Permissions::from_mode(0o000)).unwrap();
        let root = std::fs::read(&p).is_ok(); // run as root, nothing is unreadable
        let r = read_result(&p, Some("h"));
        std::fs::set_permissions(&p, std::fs::Permissions::from_mode(0o644)).unwrap();
        assert!(
            root ||
                matches!(&r, Err(Invalid::Unreadable(w)) if w.contains(&p.display().to_string()) && w.contains("ermission denied")),
            "{r:?}"
        );
    }

    #[test]
    fn spill_keeps_only_lines_of_the_current_inputs() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("s.jsonl");
        spill_append(&p, "h1", &ur("a")).unwrap();
        spill_append(&p, "h2", &ur("b")).unwrap();
        assert_eq!(spill_read(&p, "h2").unwrap(), vec![ur("b")]);
    }
}
