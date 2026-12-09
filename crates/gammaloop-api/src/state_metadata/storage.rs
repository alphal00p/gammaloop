//! Publication and read leases for the existing state layout.

use super::{ArtifactMetadata, MetadataError, ProcessKind, StateMetadata, METADATA_SCHEMA_VERSION};
use crate::{DEFAULT_RUNTIME_SETTINGS_FILENAME, GLOBAL_SETTINGS_FILENAME};
use blake3::Hasher;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File, OpenOptions};
use std::io::{ErrorKind, Read, Write};
use std::mem;
use std::path::{Component, Path, PathBuf};
use walkdir::{DirEntry, Error as WalkError, WalkDir};

const METADATA: &str = "state_metadata.json";
const LOCK: &str = "state_metadata.lock";
const PENDING: &str = "state_metadata.pending";
const MANIFEST: &str = "state_manifest.toml";

#[derive(Deserialize)]
struct MetadataHeader {
    schema_version: u32,
}

fn reject_symlink(path: &Path) -> Result<(), MetadataError> {
    match fs::symlink_metadata(path) {
        Ok(metadata) if metadata.file_type().is_symlink() => {
            Err(MetadataError::ArtifactPath(path.display().to_string()))
        }
        Ok(_) => Ok(()),
        Err(error) if error.kind() == ErrorKind::NotFound => Ok(()),
        Err(error) => Err(error.into()),
    }
}

fn managed_entries(root: &Path) -> impl Iterator<Item = Result<DirEntry, WalkError>> {
    WalkDir::new(root)
        .follow_links(false)
        .into_iter()
        .filter_entry(|entry| {
            entry.depth() != 1
                || matches!(
                    entry.file_name().to_str(),
                    Some(
                        "processes"
                            | MANIFEST
                            | "state_manifest.toml.tmp"
                            | "symbolica_state.bin"
                            | "model.json"
                            | "model_parameters.json"
                            | "run.toml"
                            | METADATA
                            | LOCK
                            | PENDING
                            | "state_metadata.json.tmp"
                            | DEFAULT_RUNTIME_SETTINGS_FILENAME
                            | GLOBAL_SETTINGS_FILENAME
                    )
                )
        })
}

fn validate_control_paths(root: &Path) -> Result<(), MetadataError> {
    for name in [LOCK, PENDING, METADATA, MANIFEST] {
        reject_symlink(&root.join(name))?;
    }
    Ok(())
}

pub(super) fn identity(value: &impl Serialize) -> Result<String, MetadataError> {
    let mut value = serde_json::to_value(value)?;
    value.sort_all_objects();
    Ok(blake3::hash(&serde_json::to_vec(&value)?)
        .to_hex()
        .to_string())
}

fn file_identity(path: &Path) -> Result<String, MetadataError> {
    let mut file = File::open(path)?;
    let mut hash = Hasher::new();
    let mut buffer = [0u8; 64 * 1024];
    loop {
        let count = file.read(&mut buffer)?;
        if count == 0 {
            break;
        }
        hash.update(&buffer[..count]);
    }
    Ok(hash.finalize().to_hex().to_string())
}

pub(crate) struct StateReadGuard {
    root: PathBuf,
    _lock: Option<File>,
    #[cfg(unix)]
    _directory: File,
}

impl StateReadGuard {
    pub(crate) fn root(&self) -> &Path {
        &self.root
    }

    pub(crate) fn acquire(root: &Path) -> Result<Self, MetadataError> {
        let root = root.canonicalize()?;
        validate_control_paths(&root)?;
        #[cfg(unix)]
        let directory = {
            let directory = File::open(&root)?;
            directory.lock_shared()?;
            directory
        };
        let lock = match File::open(root.join(LOCK)) {
            Ok(file) => {
                file.lock_shared()?;
                Some(file)
            }
            Err(error) if error.kind() == ErrorKind::NotFound => None,
            Err(error) => return Err(error.into()),
        };
        #[cfg(not(unix))]
        if lock.is_none() {
            return Err(MetadataError::ReadLeaseUnavailable);
        }
        if root.join(PENDING).exists() {
            return Err(MetadataError::IncompleteSave);
        }
        Ok(Self {
            root,
            _lock: lock,
            #[cfg(unix)]
            _directory: directory,
        })
    }
}

pub(crate) struct StateWriteGuard {
    root: PathBuf,
    mutating: bool,
    _lock: File,
    #[cfg(unix)]
    _directory: File,
}

impl StateWriteGuard {
    /// Takes the exclusive lease before looking for a published state manifest, so a
    /// concurrent first save either finishes before the check or waits for the caller.
    /// Only a published state is marked as mutating; [`Self::invalidate`] then withdraws it.
    ///
    /// # Errors
    /// Rejects symlinked control paths, and a published state with an interrupted save.
    pub(crate) fn begin_if_published(root: &Path) -> Result<Self, MetadataError> {
        let mut guard = Self::acquire(root)?;
        if guard.root.join(MANIFEST).try_exists()? {
            if guard.root.join(PENDING).try_exists()? {
                return Err(MetadataError::IncompleteSave);
            }
            guard.start_mutation()?;
        }
        Ok(guard)
    }

    pub(crate) fn acquire(root: &Path) -> Result<Self, MetadataError> {
        Self::validate_paths(root)?;
        let root = root.canonicalize()?;
        #[cfg(unix)]
        let directory = {
            let directory = File::open(&root)?;
            directory.lock()?;
            directory
        };
        let lock = OpenOptions::new()
            .read(true)
            .write(true)
            .create(true)
            .truncate(false)
            .open(root.join(LOCK))?;
        lock.lock()?;
        Ok(Self {
            root,
            mutating: false,
            _lock: lock,
            #[cfg(unix)]
            _directory: directory,
        })
    }

    pub(crate) fn validate_paths(root: &Path) -> Result<(), MetadataError> {
        reject_symlink(root)?;
        if !root.exists() {
            return Ok(());
        }
        for entry in managed_entries(root) {
            let entry = entry.map_err(|error| MetadataError::Io(error.into()))?;
            if entry.file_type().is_symlink() {
                return Err(MetadataError::ArtifactPath(
                    entry.path().display().to_string(),
                ));
            }
        }
        Ok(())
    }

    pub(crate) fn start_mutation(&mut self) -> Result<(), MetadataError> {
        Self::validate_paths(&self.root)?;
        File::create(self.root.join(PENDING))?.sync_all()?;
        Self::sync_directory(&self.root)?;
        self.mutating = true;
        Ok(())
    }

    pub(crate) fn publish(self, mut metadata: StateMetadata) -> Result<(), MetadataError> {
        Self::validate_paths(&self.root)?;
        self.prune_obsolete(&metadata)?;
        metadata.artifacts = ArtifactMetadata::inventory(&self.root)?;
        let root = self.root.canonicalize()?;
        for integrand in metadata
            .processes
            .iter()
            .flat_map(|process| &process.integrands)
        {
            for path in integrand.external_artifact_paths.iter().flatten() {
                let recorded = Path::new(path);
                let recorded_absolute = recorded.canonicalize().ok();
                let inventoried = recorded_absolute
                    .as_ref()
                    .and_then(|path| path.strip_prefix(&root).ok())
                    .and_then(|path| path.to_str())
                    .is_some_and(|path| metadata.artifacts.contains_key(path));
                if recorded.is_file() && !inventoried {
                    metadata.external_artifacts.insert(
                        path.clone(),
                        ArtifactMetadata {
                            content_id: file_identity(recorded)?,
                            bytes: recorded.metadata()?.len(),
                            kind: "external_library".into(),
                        },
                    );
                }
            }
        }
        for process in &mut metadata.processes {
            for integrand in &mut process.integrands {
                let program = metadata
                    .artifacts
                    .get(&integrand.program_file)
                    .ok_or_else(|| {
                        MetadataError::ArtifactChanged(integrand.program_file.clone())
                    })?;
                integrand.integrand_id = identity(&(
                    process.id,
                    &process.name,
                    &integrand.name,
                    &program.content_id,
                ))?;
                integrand.physics_id = identity(&(
                    &program.content_id,
                    &metadata.model.structure_id,
                    metadata.artifacts.get(&metadata.model.definition),
                    metadata.artifacts.get(&metadata.model.parameters),
                    &integrand.physical_context,
                    &integrand.generation_constraint,
                ))?;
            }
        }
        for path in metadata.artifacts.keys() {
            File::open(self.root.join(path))?.sync_all()?;
        }
        let mut directories = BTreeSet::from([self.root.clone()]);
        for path in metadata.artifacts.keys() {
            let path = self.root.join(path);
            directories.extend(
                path.ancestors()
                    .skip(1)
                    .take_while(|parent| parent.starts_with(&self.root))
                    .map(Path::to_path_buf),
            );
        }
        for directory in directories {
            Self::sync_directory(&directory)?;
        }
        metadata.revision.clear();
        let mut document = serde_json::to_value(&metadata)?;
        document["revision"] = Value::String(identity(&document)?);
        Self::write_atomic_file(&self.root, METADATA, &serde_json::to_vec_pretty(&document)?)?;
        fs::remove_file(self.root.join(PENDING))?;
        Self::sync_directory(&self.root)?;
        Ok(())
    }

    pub(crate) fn write_atomic_file(
        root: &Path,
        name: &str,
        bytes: &[u8],
    ) -> Result<(), MetadataError> {
        reject_symlink(root)?;
        let root = root.canonicalize()?;
        let temporary = root.join(format!("{name}.tmp"));
        match fs::remove_file(&temporary) {
            Ok(()) => (),
            Err(error) if error.kind() == ErrorKind::NotFound => (),
            Err(error) => return Err(error.into()),
        }
        let result = (|| {
            let mut file = File::create_new(&temporary)?;
            file.write_all(bytes)?;
            file.sync_all()?;
            fs::rename(&temporary, root.join(name))?;
            Self::sync_directory(&root)
        })();
        if result.is_err() {
            let _ = fs::remove_file(&temporary);
        }
        result
    }

    /// Withdraws the published revision this lease is mutating. A lease that never started a
    /// mutation leaves the state untouched and is simply released.
    pub(crate) fn invalidate(self) -> Result<(), MetadataError> {
        if !self.mutating {
            return Ok(());
        }
        match fs::remove_file(self.root.join(METADATA)) {
            Ok(()) => (),
            Err(error) if error.kind() == ErrorKind::NotFound => (),
            Err(error) => return Err(error.into()),
        }
        Self::sync_directory(&self.root)?;
        fs::remove_file(self.root.join(PENDING))?;
        Self::sync_directory(&self.root)
    }

    fn sync_directory(path: &Path) -> Result<(), MetadataError> {
        #[cfg(unix)]
        File::open(path)?.sync_all()?;
        #[cfg(not(unix))]
        let _ = path;
        Ok(())
    }

    fn prune_obsolete(&self, metadata: &StateMetadata) -> Result<(), MetadataError> {
        for (kind, directory, record) in [
            (ProcessKind::Amplitude, "amplitudes", "amp.bin"),
            (ProcessKind::CrossSection, "cross_sections", "cs.bin"),
        ] {
            let path = self.root.join("processes").join(directory);
            if !path.is_dir() {
                continue;
            }
            for entry in fs::read_dir(path)? {
                let entry = entry?;
                if !entry.file_type()?.is_dir() || !entry.path().join("def.bin").is_file() {
                    continue;
                }
                let process = metadata.processes.iter().find(|process| {
                    process.kind == kind
                        && entry.file_name().to_str() == Some(process.name.as_str())
                });
                let Some(process) = process else {
                    fs::remove_dir_all(entry.path())?;
                    continue;
                };
                for child in fs::read_dir(entry.path())? {
                    let child = child?;
                    if !child.file_type()?.is_dir() || !child.path().join(record).is_file() {
                        continue;
                    }
                    match process.integrands.iter().find(|integrand| {
                        child.file_name().to_str() == Some(integrand.name.as_str())
                    }) {
                        None => fs::remove_dir_all(child.path())?,
                        Some(integrand)
                            if !integrand.generated && child.path().join("integrand").is_dir() =>
                        {
                            fs::remove_dir_all(child.path().join("integrand"))?
                        }
                        Some(_) => (),
                    }
                }
            }
        }
        Ok(())
    }
}

impl ArtifactMetadata {
    fn inventory(root: &Path) -> Result<BTreeMap<String, ArtifactMetadata>, MetadataError> {
        let mut artifacts = BTreeMap::new();
        for entry in managed_entries(root) {
            let entry = entry.map_err(|error| MetadataError::Io(error.into()))?;
            if entry.file_type().is_symlink() {
                return Err(MetadataError::ArtifactPath(
                    entry.path().display().to_string(),
                ));
            }
            if !entry.file_type().is_file() {
                continue;
            }
            let name = entry
                .path()
                .strip_prefix(root)
                .map_err(|_| MetadataError::ArtifactPath(entry.path().display().to_string()))?
                .to_string_lossy()
                .replace('\\', "/");
            if matches!(
                name.as_str(),
                METADATA | LOCK | PENDING | "state_metadata.json.tmp" | "state_manifest.toml.tmp"
            ) {
                continue;
            }
            let extension = entry
                .path()
                .extension()
                .and_then(|value| value.to_str())
                .unwrap_or("");
            if !matches!(
                extension,
                "bin"
                    | "json"
                    | "toml"
                    | "so"
                    | "dylib"
                    | "dll"
                    | "cpp"
                    | "h"
                    | "c"
                    | "dot"
                    | "wasm"
            ) {
                continue;
            }
            artifacts.insert(
                name,
                ArtifactMetadata {
                    content_id: file_identity(entry.path())?,
                    bytes: entry
                        .metadata()
                        .map_err(|error| MetadataError::Io(error.into()))?
                        .len(),
                    kind: extension.into(),
                },
            );
        }
        Ok(artifacts)
    }
}

/// A cheap, owned snapshot of one committed metadata revision. Opening and describing
/// never construct a State or mutate files. Official writers cooperate through a lock;
/// external edits require [`Self::verify_integrity`].
/// Unix readers additionally lease the state directory, so a copied read-only state
/// does not need a lockfile. Other platforms require the copied lockfile to be retained.
/// Readers may open a root-directory alias. Writers require a non-symlink root entry,
/// resolve its parent aliases once, and reject symlinks in managed descendants.
///
/// ```no_run
/// use gammaloop_api::state_metadata::{DescribeRequest, MetadataError, StateMetadataReader};
/// let reader = StateMetadataReader::open("saved_state")?;
/// let description = reader.describe_integrand(&DescribeRequest::default())?;
/// println!("{}", description.domain_id);
/// # Ok::<(), MetadataError>(())
/// ```
#[derive(Debug, Clone)]
pub struct StateMetadataReader {
    root: PathBuf,
    pub(super) metadata: StateMetadata,
}

impl StateMetadataReader {
    /// Read and validate a committed metadata document, without hashing large artifacts.
    /// # Errors
    /// Rejects missing metadata, incomplete saves, unsupported schemas, and invalid revisions.
    pub fn open(root: impl AsRef<Path>) -> Result<Self, MetadataError> {
        let root = root.as_ref();
        if !root.is_dir() {
            return Err(MetadataError::Missing);
        }
        let guard = StateReadGuard::acquire(root)?;
        Self::read_under_lease(&guard)
    }

    pub(crate) fn read_under_lease(guard: &StateReadGuard) -> Result<Self, MetadataError> {
        let document = Self::read_verified_document(guard)?;
        let metadata = serde_json::from_value(document)?;
        Ok(Self {
            root: guard.root.clone(),
            metadata,
        })
    }

    fn read_verified_document(guard: &StateReadGuard) -> Result<Value, MetadataError> {
        let root = &guard.root;
        if !root.join(MANIFEST).is_file() || !root.join(METADATA).is_file() {
            return Err(MetadataError::Missing);
        }
        let document = fs::read(root.join(METADATA))?;
        let MetadataHeader { schema_version } = serde_json::from_slice(&document)?;
        if schema_version != METADATA_SCHEMA_VERSION {
            return Err(MetadataError::UnsupportedSchema(schema_version));
        }
        let mut document: Value = serde_json::from_slice(&document)?;
        let revision = mem::replace(&mut document["revision"], Value::String(String::new()));
        if revision.as_str() != Some(identity(&document)?.as_str()) {
            return Err(MetadataError::RevisionMismatch);
        }
        document["revision"] = revision;
        Ok(document)
    }

    /// Inspect the saved catalogue. See the type-level example.
    pub fn metadata(&self) -> &StateMetadata {
        &self.metadata
    }

    /// Require the saved revision still to be current. Does not verify unmanaged file edits.
    /// # Errors
    /// Returns a revision mismatch or a read/publication error.
    pub fn ensure_current(&self) -> Result<(), MetadataError> {
        let guard = StateReadGuard::acquire(&self.root)?;
        self.ensure_current_under_lease(&guard)
    }

    fn ensure_current_under_lease(&self, guard: &StateReadGuard) -> Result<(), MetadataError> {
        if Self::read_verified_document(guard)?["revision"].as_str()
            != Some(self.metadata.revision.as_str())
        {
            return Err(MetadataError::RevisionMismatch);
        }
        Ok(())
    }

    /// Explicitly hash every recorded artifact, for externally edited or untrusted copies.
    /// # Errors
    /// Reports missing, modified, or escaping artifacts, or revision changes.
    pub fn verify_integrity(&self) -> Result<(), MetadataError> {
        let guard = StateReadGuard::acquire(&self.root)?;
        self.ensure_current_under_lease(&guard)?;
        let inventory = ArtifactMetadata::inventory(&self.root)?;
        for (path, artifact) in &self.metadata.artifacts {
            self.artifact_path(path)?;
            if inventory.get(path) != Some(artifact) {
                return Err(MetadataError::ArtifactChanged(path.clone()));
            }
        }
        if inventory.len() != self.metadata.artifacts.len() {
            return Err(MetadataError::ArtifactChanged("artifact inventory".into()));
        }
        for (path, artifact) in &self.metadata.external_artifacts {
            if file_identity(Path::new(path))? != artifact.content_id {
                return Err(MetadataError::ArtifactChanged(path.clone()));
            }
        }
        Ok(())
    }

    /// Read only a referenced JSON artifact, validating its content under a read lease.
    /// This returns raw data, not a symbolic Model. See [`Self::metadata`] for model references.
    /// # Errors
    /// Rejects unknown/changed artifacts and changed revisions.
    pub fn read_json_artifact(&self, path: &str) -> Result<Value, MetadataError> {
        let guard = StateReadGuard::acquire(&self.root)?;
        self.ensure_current_under_lease(&guard)?;
        let artifact = self
            .metadata
            .artifacts
            .get(path)
            .ok_or_else(|| MetadataError::ArtifactChanged(path.into()))?;
        let bytes = fs::read(self.artifact_path(path)?)?;
        if blake3::hash(&bytes).to_hex().as_str() != artifact.content_id {
            return Err(MetadataError::ArtifactChanged(path.into()));
        }
        Ok(serde_json::from_slice(&bytes)?)
    }

    fn artifact_path(&self, path: &str) -> Result<PathBuf, MetadataError> {
        if Path::new(path)
            .components()
            .any(|part| !matches!(part, Component::Normal(_)))
        {
            return Err(MetadataError::ArtifactPath(path.into()));
        }
        let root = self.root.canonicalize()?;
        let target = root.join(path).canonicalize()?;
        if !target.starts_with(root) {
            return Err(MetadataError::ArtifactPath(path.into()));
        }
        Ok(target)
    }
}
