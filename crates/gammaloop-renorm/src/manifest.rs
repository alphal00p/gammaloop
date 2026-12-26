//! The plan of a phase: units grouped into chunks, written as a deterministic,
//! content-addressed manifest.
//!
//! - One unit is one scheduling item; a chunk holds units of one class and
//!   one stratum, sorted by the back-end's sort key (root vacuum-family set,
//!   then certificate), filled up to the target predicted time (chunk size by
//!   measured time).
//! - Order of the manifest = order of scheduling: check samples first, then
//!   longest predicted first, the units marked `last` (the five-leg check
//!   class) at the end.
//! - A chunk's id is a hash of its phase, class, stratum and unit ids; its
//!   input hash ([`input_hash`]) adds the build, the science of the run
//!   (`config::RunConfig::science_text`: no operations value), the units'
//!   payloads and the sha256 of every input file its units declare. A result
//!   is valid only under the input hash it was computed with.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use serde::{Deserialize, Serialize};

use crate::backend::UnitSpec;
use crate::fsutil::{sha256_file, sha256_hex, sha256_parts, write_atomic};

/// Schema name of a manifest's header line.
pub const MANIFEST_SCHEMA: &str = "gammaloop-renorm.manifest/1";

/// A chunk of the plan.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Chunk {
    pub id: String,
    pub phase: String,
    pub class: String,
    pub stratum: String,
    /// 0: check sample, 1: normal, 2: last.
    pub priority: u8,
    pub predicted_s: f64,
    /// The largest predicted RSS of its units (a worker runs one at a time).
    pub predicted_rss_mb: f64,
    /// The union of the units' declared inputs, sorted.
    pub inputs: Vec<String>,
    pub units: Vec<UnitSpec>,
}

/// Header line of a manifest.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ManifestHeader {
    pub schema: String,
    pub phase: String,
    /// Hash of what the plan was made from (back-end, build, model).
    pub plan_hash: String,
    /// sha256 of the chunk lines that follow.
    pub body_sha256: String,
    pub chunks: usize,
    pub units: usize,
    /// The classes the phase must produce (a class without a unit is
    /// reported as refused).
    pub classes: Vec<String>,
    /// sha256 over the fields above.
    pub header_sha256: String,
}

impl ManifestHeader {
    fn digest(&self) -> String {
        let mut parts = vec![
            self.schema.clone(),
            self.phase.clone(),
            self.plan_hash.clone(),
            self.body_sha256.clone(),
            self.chunks.to_string(),
            self.units.to_string(),
        ];
        parts.extend(self.classes.iter().cloned());
        sha256_parts(&parts)
    }
}

/// A parsed manifest.
#[derive(Debug, Clone, PartialEq)]
pub struct Manifest {
    pub header: ManifestHeader,
    pub chunks: Vec<Chunk>,
}

/// Chunking parameters.
#[derive(Debug, Clone, Copy)]
pub struct ChunkParams {
    pub target_chunk_s: f64,
    pub max_units: usize,
}

/// Groups units into chunks and orders them for scheduling.
pub fn make_chunks(phase: &str, mut units: Vec<UnitSpec>, p: ChunkParams) -> Result<Vec<Chunk>> {
    let mut seen = std::collections::BTreeSet::new();
    for u in &units {
        if !seen.insert(u.id.clone()) {
            return Err(eyre!("unit id {:?} appears twice in phase {phase}", u.id));
        }
    }
    let prio = |u: &UnitSpec| -> u8 {
        if u.sample {
            0
        } else if u.last {
            2
        } else {
            1
        }
    };
    units.sort_by(|a, b| {
        (prio(a), &a.class, &a.stratum, &a.sort_key, &a.id).cmp(&(
            prio(b),
            &b.class,
            &b.stratum,
            &b.sort_key,
            &b.id,
        ))
    });
    let mut chunks: Vec<Chunk> = Vec::new();
    let mut cur: Vec<UnitSpec> = Vec::new();
    let flush = |cur: &mut Vec<UnitSpec>, chunks: &mut Vec<Chunk>| {
        if cur.is_empty() {
            return;
        }
        let units = std::mem::take(cur);
        let mut parts: Vec<String> = vec![
            "chunk/1".into(),
            phase.into(),
            units[0].class.clone(),
            units[0].stratum.clone(),
        ];
        parts.extend(units.iter().map(|u| u.id.clone()));
        let id = format!("c{}", &sha256_parts(&parts)[..16]);
        let mut inputs: Vec<String> = units.iter().flat_map(|u| u.inputs.clone()).collect();
        inputs.sort();
        inputs.dedup();
        chunks.push(Chunk {
            id,
            phase: phase.to_owned(),
            class: units[0].class.clone(),
            stratum: units[0].stratum.clone(),
            priority: prio(&units[0]),
            predicted_s: units.iter().map(|u| u.predicted_s).sum(),
            predicted_rss_mb: units.iter().map(|u| u.predicted_rss_mb).fold(0.0, f64::max),
            inputs,
            units,
        });
    };
    for u in units {
        // a unit without a measurement runs alone (`predict`)
        let same_group = cur.last().is_some_and(|l| {
            l.class == u.class
                && l.stratum == u.stratum
                && prio(l) == prio(&u)
                && !l.alone
                && !u.alone
        });
        let cur_s: f64 = cur.iter().map(|x| x.predicted_s).sum();
        let fits = cur.len() < p.max_units.max(1) && cur_s + u.predicted_s <= p.target_chunk_s;
        if !cur.is_empty() && !(same_group && fits) {
            flush(&mut cur, &mut chunks);
        }
        cur.push(u);
    }
    flush(&mut cur, &mut chunks);
    // samples first, then longest predicted first, `last` at the end
    // a back-end's schedule rank next (absent: after the ranked chunks)
    let rank = |c: &Chunk| c.units.first().and_then(|u| u.schedule.clone());
    chunks.sort_by(|a, b| {
        a.priority
            .cmp(&b.priority)
            .then_with(|| match (rank(a), rank(b)) {
                (Some(x), Some(y)) => x.cmp(&y),
                (Some(_), None) => std::cmp::Ordering::Less,
                (None, Some(_)) => std::cmp::Ordering::Greater,
                (None, None) => std::cmp::Ordering::Equal,
            })
            .then(b.predicted_s.total_cmp(&a.predicted_s))
            .then(a.id.cmp(&b.id))
    });
    Ok(chunks)
}

impl Manifest {
    /// Builds the manifest text: a header line, then one chunk per line.
    pub fn build(
        phase: &str,
        plan_hash: &str,
        classes: Vec<String>,
        chunks: Vec<Chunk>,
    ) -> Result<Manifest> {
        let known: std::collections::BTreeSet<&String> = classes.iter().collect();
        for c in &chunks {
            if !known.contains(&c.class) {
                return Err(eyre!(
                    "phase {phase}: units of class {:?}, which is not among the phase's classes",
                    c.class
                ));
            }
        }
        let mut body = String::new();
        for c in &chunks {
            body.push_str(&serde_json::to_string(c)?);
            body.push('\n');
        }
        let header = ManifestHeader {
            schema: MANIFEST_SCHEMA.into(),
            phase: phase.into(),
            plan_hash: plan_hash.into(),
            body_sha256: sha256_hex(body.as_bytes()),
            chunks: chunks.len(),
            units: chunks.iter().map(|c| c.units.len()).sum(),
            classes,
            header_sha256: String::new(),
        };
        let mut header = header;
        header.header_sha256 = header.digest();
        Ok(Manifest { header, chunks })
    }

    /// The file text.
    pub fn to_text(&self) -> Result<String> {
        let mut text = serde_json::to_string(&self.header)?;
        text.push('\n');
        for c in &self.chunks {
            text.push_str(&serde_json::to_string(c)?);
            text.push('\n');
        }
        Ok(text)
    }

    /// Writes the manifest atomically.
    pub fn write(&self, path: &Path) -> Result<()> {
        write_atomic(path, self.to_text()?.as_bytes())
    }

    /// Reads and verifies a manifest (its body checksum).
    pub fn read(path: &Path) -> Result<Manifest> {
        let text = std::fs::read_to_string(path)
            .wrap_err_with(|| format!("reading {}", path.display()))?;
        let (first, body) = text
            .split_once('\n')
            .ok_or_else(|| eyre!("{}: no header line", path.display()))?;
        let header: ManifestHeader = serde_json::from_str(first)?;
        if header.schema != MANIFEST_SCHEMA {
            return Err(eyre!("{}: schema {:?}", path.display(), header.schema));
        }
        if header.header_sha256 != header.digest() {
            return Err(eyre!("{}: header checksum mismatch", path.display()));
        }
        if sha256_hex(body.as_bytes()) != header.body_sha256 {
            return Err(eyre!("{}: body checksum mismatch", path.display()));
        }
        let chunks = body
            .lines()
            .map(serde_json::from_str::<Chunk>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        if chunks.len() != header.chunks {
            return Err(eyre!("{}: chunk count mismatch", path.display()));
        }
        Ok(Manifest { header, chunks })
    }
}

/// The sha256 of every input file, by name (missing files are an error: a
/// unit may not read an input that does not exist).
pub fn input_shas(inputs: &BTreeMap<String, PathBuf>) -> Result<BTreeMap<String, String>> {
    inputs
        .iter()
        .map(|(k, p)| {
            Ok((
                k.clone(),
                sha256_file(p).wrap_err_with(|| format!("input {k}"))?,
            ))
        })
        .collect()
}

/// The input hash of a set of units: a result computed under another input hash
/// is stale. Depends on the chunk id, the build, the science of the run
/// (`science_text`: `config::RunConfig::science_text`), the units (with their
/// payloads) and the sha256 of each declared input, and on nothing else: no
/// operations value enters it.
pub fn input_hash(
    item_id: &str,
    build: &str,
    science_text: &str,
    units: &[UnitSpec],
    shas: &BTreeMap<String, String>,
) -> Result<String> {
    let mut parts: Vec<String> = vec![
        "inputs/2".into(),
        item_id.into(),
        build.into(),
        science_text.into(),
    ];
    let mut names: Vec<&String> = units.iter().flat_map(|u| u.inputs.iter()).collect();
    names.sort();
    names.dedup();
    for u in units {
        // predictions change no result: they are left out
        let u = &UnitSpec {
            predicted_s: 0.0,
            predicted_rss_mb: 0.0,
            assumed: false,
            alone: false,
            rss_ceiling_mb: None,
            schedule: None,
            start_check: None,
            ..u.clone()
        };
        parts.push(serde_json::to_string(u)?);
    }
    for n in names {
        let sha = shas
            .get(n)
            .ok_or_else(|| eyre!("unit input {n:?} is not a run input"))?;
        parts.push(format!("{n}={sha}"));
    }
    Ok(sha256_parts(&parts))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit(id: &str, class: &str, s: f64) -> UnitSpec {
        UnitSpec {
            id: id.into(),
            class: class.into(),
            stratum: "s".into(),
            loops: 2,
            sort_key: id.into(),
            predicted_s: s,
            predicted_rss_mb: 10.0,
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

    #[test]
    fn chunks_follow_the_target_time_and_stay_in_one_class() {
        let mut us: Vec<UnitSpec> = (0..10).map(|i| unit(&format!("a{i}"), "A", 10.0)).collect();
        us.extend((0..3).map(|i| unit(&format!("b{i}"), "B", 100.0)));
        let mut s = unit("z", "A", 1.0);
        s.sample = true;
        us.push(s);
        let cs = make_chunks(
            "p",
            us,
            ChunkParams {
                target_chunk_s: 40.0,
                max_units: 100,
            },
        )
        .unwrap();
        assert_eq!(cs[0].units[0].id, "z", "samples first");
        for c in &cs {
            assert!(c.units.iter().all(|u| u.class == c.class));
            assert!(c.units.len() == 1 || c.predicted_s <= 40.0);
        }
        // a unit longer than the target fills a chunk alone
        assert_eq!(cs.iter().filter(|c| c.class == "B").count(), 3);
        assert_eq!(cs.iter().map(|c| c.units.len()).sum::<usize>(), 14);
        // longest first after the samples
        assert_eq!(cs[1].class, "B");
    }

    #[test]
    fn the_manifest_is_deterministic_and_checked() {
        let us: Vec<UnitSpec> = (0..5).map(|i| unit(&format!("a{i}"), "A", 1.0)).collect();
        let p = ChunkParams {
            target_chunk_s: 2.0,
            max_units: 10,
        };
        let m1 = Manifest::build(
            "p",
            "h",
            vec!["A".into()],
            make_chunks("p", us.clone(), p).unwrap(),
        )
        .unwrap();
        let mut rev = us;
        rev.reverse();
        let m2 = Manifest::build(
            "p",
            "h",
            vec!["A".into()],
            make_chunks("p", rev, p).unwrap(),
        )
        .unwrap();
        assert_eq!(m1.to_text().unwrap(), m2.to_text().unwrap());
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("m.jsonl");
        m1.write(&path).unwrap();
        assert_eq!(Manifest::read(&path).unwrap(), m1);
        let text = std::fs::read_to_string(&path)
            .unwrap()
            .replace("\"a1\"", "\"a9\"");
        std::fs::write(&path, text).unwrap();
        assert!(Manifest::read(&path).is_err());
    }

    #[test]
    fn duplicate_unit_ids_are_refused() {
        let us = vec![unit("a", "A", 1.0), unit("a", "A", 1.0)];
        assert!(
            make_chunks(
                "p",
                us,
                ChunkParams {
                    target_chunk_s: 1.0,
                    max_units: 1
                }
            )
            .is_err()
        );
    }
}
