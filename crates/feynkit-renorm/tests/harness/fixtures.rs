//! Reading the exported fixtures and checking their provenance.

use std::{collections::BTreeMap, fs, io::Read, path::PathBuf};

use flate2::read::GzDecoder;
use serde::Deserialize;
use serde_json::Value;
use sha2::{Digest, Sha256};

/// The frozen oracle: the short name and the commit that every fixture must come from. A
/// new oracle is named here and exported again, in one commit.
pub const ORACLE: (&str, &str) = ("85a68ac6a", "85a68ac6a23a2f1fc876abdd58de06b9f195a136");

/// The export script, relative to the repository.
const TOOL: &str = "python/hepkit_renorm/tools/export_fixtures.py";

/// The directory of the exported fixtures.
pub fn directory() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures")
}

/// One record of `provenance.json`.
#[derive(Debug, Deserialize)]
pub struct FileRecord {
    pub sha256: String,
    pub content_sha256: String,
    pub bytes: usize,
    pub origin: String,
}

/// `provenance.json`: where every fixture comes from.
#[derive(Debug, Deserialize)]
pub struct Provenance {
    pub oracle: String,
    pub oracle_commit: String,
    pub package_trees: BTreeMap<String, String>,
    pub command: String,
    pub tool_sha256: String,
    pub files: BTreeMap<String, FileRecord>,
}

impl Provenance {
    /// Refuses a record that does not identify the oracle or the export script.
    pub fn check_identity(&self) -> Result<(), String> {
        let (tag, commit) = ORACLE;
        if (self.oracle.as_str(), self.oracle_commit.as_str()) != (tag, commit) {
            return Err(format!(
                "exported from {} = {}, the oracle is {tag} = {commit}",
                self.oracle, self.oracle_commit
            ));
        }
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../..")
            .join(TOOL);
        let tool = fs::read(&path).map_err(|error| format!("{}: {error}", path.display()))?;
        if hex(&tool) != self.tool_sha256 {
            return Err(format!("{TOOL} is not the script that exported"));
        }
        Ok(())
    }

    /// Refuses the record of a run of the oracle (`runs/*`) that was not made at the oracle commit.
    pub fn check_run(&self, name: &str, run: &Value) -> Result<(), String> {
        let text = |key: &str| run[key].as_str().unwrap_or_default().to_owned();
        if text("oracle_commit") != self.oracle_commit {
            return Err(format!(
                "{name}: made at {:?}, the oracle is {}",
                text("oracle_commit"),
                self.oracle_commit
            ));
        }
        let trees: BTreeMap<String, String> = serde_json::from_value(run["package_trees"].clone())
            .map_err(|error| format!("{name}: package trees: {error}"))?;
        if trees.is_empty() || trees != self.package_trees {
            return Err(format!("{name}: made from another package"));
        }
        let origin = format!("run of the oracle at {}, ", self.oracle_commit);
        let record = self.files.get(name).ok_or(format!("{name}: no record"))?;
        if !record.origin.starts_with(&origin)
            || !record.origin.ends_with(&text("run_report_sha256"))
            || text("run_report_sha256").len() != 64
        {
            return Err(format!("{name}: origin {:?}", record.origin));
        }
        Ok(())
    }
}

pub fn provenance() -> Provenance {
    let text = fs::read_to_string(directory().join("provenance.json")).expect("provenance.json");
    serde_json::from_str(&text).expect("provenance.json is valid")
}

fn hex(data: &[u8]) -> String {
    Sha256::digest(data)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

/// The decompressed content of a fixture.
pub fn bytes(name: &str) -> Vec<u8> {
    let raw = fs::read(directory().join(name)).unwrap_or_else(|error| panic!("{name}: {error}"));
    if name.ends_with(".gz") {
        let mut content = Vec::new();
        GzDecoder::new(raw.as_slice())
            .read_to_end(&mut content)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        content
    } else {
        raw
    }
}

pub fn json(name: &str) -> Value {
    serde_json::from_slice(&bytes(name)).unwrap_or_else(|error| panic!("{name}: {error}"))
}

/// Compares every file of the directory with its provenance record, in both directions.
pub fn check_provenance() -> Provenance {
    let record = provenance();
    let mut present = Vec::new();
    let mut stack = vec![directory()];
    while let Some(path) = stack.pop() {
        for entry in fs::read_dir(path).expect("fixture directory") {
            let path = entry.expect("fixture entry").path();
            if path.is_dir() {
                stack.push(path);
            } else {
                let name = path
                    .strip_prefix(directory())
                    .expect("below the fixture directory")
                    .to_string_lossy()
                    .into_owned();
                if name != "provenance.json" {
                    present.push(name);
                }
            }
        }
    }
    present.sort();
    let recorded: Vec<_> = record.files.keys().cloned().collect();
    assert_eq!(present, recorded, "files and provenance records differ");
    for (name, file) in &record.files {
        let raw = fs::read(directory().join(name)).expect("fixture");
        assert_eq!(raw.len(), file.bytes, "{name}");
        assert_eq!(hex(&raw), file.sha256, "{name}");
        assert_eq!(hex(&bytes(name)), file.content_sha256, "{name}");
    }
    record
}
