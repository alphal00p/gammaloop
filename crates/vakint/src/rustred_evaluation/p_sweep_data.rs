//! Stored data and the lasting cache of the tangent-field sweep
//! ([`crate::RustRedPSweepSettings::data`], [`crate::RustRedPSweepSettings::cache`];
//! `docs/p_integrals.md`, "Stored sweep data").
//!
//! External data may ship, next to the p library their `p_integral/` area
//! lists, a directory of sweep data (RustRed's `rustred.p-sweep-data.v1`:
//! per topology the independent terminals with the exact relations among
//! them, the terminals on the library's masters, exact results keyed by the
//! digest of their demand), listed in the area manifest under `sweep_data`:
//!
//! ```text
//! p_integral/manifest.json   ... + "sweep_data": [{"directory": "p-sweep-<a>-<b>",
//!                                   "schema": "rustred.p-sweep-data.v1", "library": "p-library-<a>-<b>",
//!                                   "identity": <the library's identity>, "files": {<path>: {"sha256", "bytes"}}}]
//! p_integral/p-sweep-<a>-<b>/ INDEX.json, <family>/basis.json, <family>/masters.json, <family>/results/*.json
//! ```
//!
//! An entry is used only for the library whose identity it records and only
//! while the sweep's policy is not `Off`; its files must be exactly the listed
//! ones with their sha256 and size, otherwise the evaluation fails (broken
//! data). An entry of another schema or of another library is ignored with one
//! stderr line per process. vakint builds that do not know the key ignore it.
//! Everything is read when a sweep first needs it, never at default settings.
//! With [`crate::RustRedPSweepSettings::require_data`], none found is an error naming the reason.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, PoisonError};

use rustred::propagator::sweep_data::{PSweepData, SWEEP_DATA_SCHEMA};
use serde::Deserialize;
use sha2::{Digest, Sha256};

use super::RustRedEvaluationError;
use super::data::{FileDigest, relative_path};
use super::p_data::PLibraryHandle;
use super::p_relations::default_cache_directory;
use super::p_shipped_cache::AREA_DIRECTORY;
use crate::{RustRedPSweepCache, RustRedPSweepData, VakintSettings};

/// The key of the area manifest that lists sweep data.
pub(crate) const SWEEP_DATA_KEY: &str = "sweep_data";
/// The directory of the lasting cache inside vakint's cache directory.
pub const P_SWEEP_CACHE_DIRECTORY: &str = "p_sweep";

/// One entry of `sweep_data`.
#[derive(Deserialize)]
struct Entry {
    directory: String,
    schema: String,
    identity: String,
    files: BTreeMap<String, FileDigest>,
}

fn failure(message: impl Into<String>) -> RustRedEvaluationError {
    super::data::failure(format!("sweep data: {}", message.into()))
}

/// Data opened in this process, by directory.
fn opened() -> &'static Mutex<BTreeMap<PathBuf, Arc<PSweepData>>> {
    static OPENED: Mutex<BTreeMap<PathBuf, Arc<PSweepData>>> = Mutex::new(BTreeMap::new());
    &OPENED
}

/// Notes printed in this process.
fn note_once(note: String) {
    static NOTES: Mutex<BTreeSet<String>> = Mutex::new(BTreeSet::new());
    if NOTES
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .insert(note.clone())
    {
        eprintln!("vakint: {note}");
    }
}

/// The directory of a sweep-data entry of the area of `library_directory`
/// (`<area>/p-library-<a>-<b>`) for the library `identity`, its files
/// checked; `None` without an area manifest or without such an entry.
pub(crate) fn listed_sweep_data(
    library_directory: &Path,
    identity: &str,
) -> Result<Option<PathBuf>, RustRedEvaluationError> {
    let Some(area) = library_directory.parent() else {
        return Ok(None);
    };
    if area.file_name().and_then(|name| name.to_str()) != Some(AREA_DIRECTORY) {
        return Ok(None);
    }
    let manifest_path = area.join("manifest.json");
    let bytes = match fs::read(&manifest_path) {
        Ok(bytes) => bytes,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(error) => return Err(failure(format!("{}: {error}", manifest_path.display()))),
    };
    let manifest: serde_json::Value = serde_json::from_slice(&bytes)
        .map_err(|error| failure(format!("{}: {error}", manifest_path.display())))?;
    let Some(entries) = manifest.get(SWEEP_DATA_KEY) else {
        return Ok(None);
    };
    let entries = entries.as_array().ok_or_else(|| {
        failure(format!(
            "{}: {SWEEP_DATA_KEY} is not a list",
            manifest_path.display()
        ))
    })?;
    let mut chosen = None;
    for value in entries {
        let entry: Entry = serde_json::from_value(value.clone()).map_err(|error| {
            failure(format!(
                "{}: an entry of {SWEEP_DATA_KEY}: {error}",
                manifest_path.display()
            ))
        })?;
        if entry.schema != SWEEP_DATA_SCHEMA {
            note_once(format!(
                "{}/{} has the schema {:?}; this vakint reads {SWEEP_DATA_SCHEMA:?}; ignored",
                area.display(),
                entry.directory,
                entry.schema
            ));
            continue;
        }
        if entry.identity != identity {
            note_once(format!(
                "{}/{} is bound to another p library; ignored",
                area.display(),
                entry.directory
            ));
            continue;
        }
        if chosen.is_some() {
            return Err(failure(format!(
                "{} lists two sweep-data directories for the library in use",
                manifest_path.display()
            )));
        }
        chosen = Some(entry);
    }
    let Some(entry) = chosen else {
        return Ok(None);
    };
    relative_path(&entry.directory).map_err(|error| failure(error.to_string()))?;
    let directory = area.join(&entry.directory);
    verify_files(&directory, &entry.files)?;
    Ok(Some(directory))
}

/// The files below `directory` are exactly `files`, each with its sha256 and
/// size; no symlink.
fn verify_files(
    directory: &Path,
    files: &BTreeMap<String, FileDigest>,
) -> Result<(), RustRedEvaluationError> {
    fn visit(root: &Path, directory: &Path, found: &mut BTreeSet<String>) -> Result<(), String> {
        for entry in
            fs::read_dir(directory).map_err(|error| format!("{}: {error}", directory.display()))?
        {
            let path = entry.map_err(|error| error.to_string())?.path();
            let metadata = fs::symlink_metadata(&path).map_err(|error| error.to_string())?;
            if metadata.is_dir() {
                visit(root, &path, found)?;
            } else if metadata.is_file() {
                let relative = path.strip_prefix(root).map_err(|error| error.to_string())?;
                found.insert(relative.to_string_lossy().replace('\\', "/"));
            } else {
                return Err(format!(
                    "{} is not a plain file (symlinks are refused)",
                    path.display()
                ));
            }
        }
        Ok(())
    }
    if !fs::symlink_metadata(directory).is_ok_and(|metadata| metadata.is_dir()) || files.is_empty()
    {
        return Err(failure(format!(
            "the listed directory {} is missing or lists no files",
            directory.display()
        )));
    }
    let mut found = BTreeSet::new();
    visit(directory, directory, &mut found).map_err(failure)?;
    let listed: BTreeSet<String> = files.keys().cloned().collect();
    if found != listed {
        return Err(failure(format!(
            "{}: the files differ from its entry (unlisted {:?}, missing {:?})",
            directory.display(),
            found.difference(&listed).take(3).collect::<Vec<_>>(),
            listed.difference(&found).take(3).collect::<Vec<_>>()
        )));
    }
    for (name, digest) in files {
        relative_path(name).map_err(|error| failure(error.to_string()))?;
        let bytes =
            fs::read(directory.join(name)).map_err(|error| failure(format!("{name}: {error}")))?;
        let sha256: String = Sha256::digest(&bytes)
            .iter()
            .map(|byte| format!("{byte:02x}"))
            .collect();
        if bytes.len() as u64 != digest.bytes || sha256 != digest.sha256 {
            return Err(failure(format!(
                "{}/{name} does not match its sha256 and size",
                directory.display()
            )));
        }
    }
    Ok(())
}

/// The stored data these settings use with `handle`'s library, opened once per
/// directory; `None` without any. Called only while the sweep is on.
pub(crate) fn stored_data(
    settings: &VakintSettings,
    handle: &PLibraryHandle,
) -> Result<Option<Arc<PSweepData>>, RustRedEvaluationError> {
    let directory = match &settings.rustred_p_sweep.data {
        RustRedPSweepData::Disabled => return Ok(None),
        RustRedPSweepData::Directory(directory) => directory.clone(),
        RustRedPSweepData::FromExternalData => {
            let Some(library) = &handle.package_directory else {
                return not_found(settings, handle, || {
                    format!(
                        "it was not loaded from a directory ({:?} library)",
                        handle.origin
                    )
                });
            };
            if let Some(known) = opened()
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .iter()
                .find(|(directory, data)| {
                    directory.parent() == library.parent()
                        && data.library_identity() == handle.library.identity()
                })
                .map(|(_, data)| data.clone())
            {
                return Ok(Some(known));
            }
            match listed_sweep_data(library, &handle.library.identity())? {
                Some(directory) => directory,
                None => {
                    return not_found(settings, handle, || {
                        missing_reason(library, &handle.library.identity())
                    });
                }
            }
        }
    };
    if let Some(known) = opened()
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .get(&directory)
    {
        return Ok(Some(known.clone()));
    }
    let data = Arc::new(PSweepData::open(&directory).map_err(|error| failure(error.to_string()))?);
    if data.library_identity() != handle.library.identity() {
        note_once(format!(
            "the sweep data {} are bound to another p library; their rows to the masters are not used",
            directory.display()
        ));
    }
    opened()
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .insert(directory, data.clone());
    Ok(Some(data))
}

/// `Ok(None)` (no stored data, silent), or with `require_data` the error
/// naming why; `reason` runs only for the error.
fn not_found(
    settings: &VakintSettings,
    handle: &PLibraryHandle,
    reason: impl FnOnce() -> String,
) -> Result<Option<Arc<PSweepData>>, RustRedEvaluationError> {
    if !settings.rustred_p_sweep.require_data {
        return Ok(None);
    }
    Err(RustRedEvaluationError::PSweepDataNotFound {
        library: handle.package_directory.as_ref().map_or_else(
            || format!("({:?}, no directory)", handle.origin),
            |directory| directory.display().to_string(),
        ),
        reason: reason(),
    })
}

/// Why [`listed_sweep_data`] found nothing beside `library_directory` (only
/// for the error of `require_data`; the manifest is read again).
fn missing_reason(library_directory: &Path, identity: &str) -> String {
    let Some(area) = library_directory.parent() else {
        return format!("{} has no parent directory", library_directory.display());
    };
    if area.file_name().and_then(|name| name.to_str()) != Some(AREA_DIRECTORY) {
        return format!(
            "its parent directory {:?} is not named {AREA_DIRECTORY}",
            area.display().to_string()
        );
    }
    let manifest_path = area.join("manifest.json");
    let Ok(bytes) = fs::read(&manifest_path) else {
        return format!("{} is absent", manifest_path.display());
    };
    let entries = serde_json::from_slice::<serde_json::Value>(&bytes)
        .ok()
        .and_then(|manifest| manifest.get(SWEEP_DATA_KEY).cloned());
    match entries.as_ref().and_then(serde_json::Value::as_array) {
        None => format!("{} has no key {SWEEP_DATA_KEY}", manifest_path.display()),
        Some(list) if list.is_empty() => {
            format!(
                "{}: {SWEEP_DATA_KEY} is an empty list",
                manifest_path.display()
            )
        }
        Some(list) => format!(
            "{}: none of its {} {SWEEP_DATA_KEY} entries has the schema {SWEEP_DATA_SCHEMA:?} and the identity {identity:?}",
            manifest_path.display(),
            list.len()
        ),
    }
}

impl crate::Vakint {
    /// The directory of the stored sweep data that a sweep of this engine
    /// would use under `settings.rustred_p_sweep` (the lookup of the sweep,
    /// files checked): `Some` when found, `None` without any. With
    /// [`crate::RustRedPSweepSettings::require_data`], none found under
    /// `FromExternalData` is `RustRedEvaluationError::PSweepDataNotFound`. A
    /// caller calls it once at start-up to refuse a run before its first
    /// evaluation; data found are kept for the run (the first call checks the
    /// sha256 of every listed file). Call it on the engine the run evaluates
    /// with, AFTER its library is set (`load_p_library_directory`,
    /// `inject_p_library`): on an engine without one it loads the library an
    /// evaluation would (`VAKINT_P_LIBRARY`, the external data, the built-in
    /// library) and answers for that one, and a later
    /// `load_p_library_directory` replaces it. It consults neither the policy
    /// nor `node_policy` nor `min_loops`: with `require_data` set it
    /// refuses even under the policy `Off` with no map, so call it with the
    /// settings of a swept run.
    pub fn p_sweep_data_directory(
        &self,
        settings: &VakintSettings,
    ) -> Result<Option<PathBuf>, crate::VakintError> {
        let handle = self.p_library()?;
        Ok(stored_data(settings, &handle)?.map(|data| data.directory().to_owned()))
    }
}

/// The root of the lasting cache under these settings.
pub(crate) fn cache_root(settings: &VakintSettings) -> Option<PathBuf> {
    match &settings.rustred_p_sweep.cache {
        RustRedPSweepCache::Disabled => None,
        RustRedPSweepCache::Directory(directory) => Some(directory.clone()),
        RustRedPSweepCache::Default => {
            default_cache_directory(settings.ordered_cache.directory.as_deref())
                .map(|directory| directory.join(P_SWEEP_CACHE_DIRECTORY))
        }
    }
}

#[cfg(test)]
#[path = "p_sweep_data_tests.rs"]
mod tests;
