//! Validated immutable data snapshots shared by one Vakint engine.

use std::ffi::OsStr;
use std::fs::File;
use std::io::{Error as IoError, Read};
use std::{
    collections::BTreeMap,
    fs,
    path::{Component, Path, PathBuf},
    sync::Arc,
};

use once_cell::sync::OnceCell;
use rustred::resources;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use symbolica::atom::AtomCore;

use super::cache::MAX_APPLICATION_MANIFEST_BYTES;
use super::{
    RustRedEvaluationError,
    artifact::{ArtifactFamily, ArtifactSnapshot},
};
use crate::{Vakint, VakintError, VakintSettings};

/// Asset-name prefix of the vendored one- to three-loop vacuum data.
const VENDORED_PREFIX: &str = "vakint/rustred/vacuum/";

/// A vendored data file: path relative to the release root, bytes.
type VendoredFile = (&'static str, Arc<[u8]>);

/// The vendored 1L-3L data files (path relative to the release root, bytes),
/// read once from the `symbolica-data` assets. A missing or corrupt asset is
/// an error of this call and of every later call until it is supplied.
pub(super) fn vendored_files() -> Result<&'static [VendoredFile], RustRedEvaluationError> {
    static FILES: OnceCell<Vec<VendoredFile>> = OnceCell::new();
    FILES
        .get_or_try_init(|| {
            crate::data_assets::ALL
                .iter()
                .filter_map(|asset| {
                    let relative = asset.name.strip_prefix(VENDORED_PREFIX)?;
                    Some(
                        asset
                            .bytes()
                            .map(|bytes| (relative, bytes))
                            .map_err(failure),
                    )
                })
                .collect()
        })
        .map(Vec::as_slice)
}

pub(super) const RELEASE_SCHEMA: &str = "vakint.external-data.v1";
const LOOP_SCHEMA: &str = "vakint.external-data.loop.v1";

/// Largest release or loop manifest read: no verified manifest records their
/// sizes. RustRed's metadata bound, as for a saved-application manifest.
const MAX_MANIFEST_BYTES: u64 = MAX_APPLICATION_MANIFEST_BYTES;

/// The size a read of a data file accepts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FileSize {
    /// Exactly the size a verified manifest records.
    Exact(u64),
    /// At most this many bytes, for a file no verified manifest records.
    AtMost(u64),
}

impl FileSize {
    /// Whether a file of `bytes` bytes has an accepted size; `shown` names
    /// the file in the error.
    fn check(self, shown: &str, bytes: u64) -> Result<(), RustRedEvaluationError> {
        match self {
            Self::Exact(expected) if bytes != expected => {
                Err(failure(format!("incorrect size of {shown}")))
            }
            Self::AtMost(limit) if bytes > limit => Err(failure(format!(
                "{shown} of {bytes} bytes exceeds {limit} bytes"
            ))),
            _ => Ok(()),
        }
    }
}

/// The bytes of the file at `path` (`shown` names it in errors), of an
/// accepted `size`. The size is checked from the file's metadata before the
/// file is opened, so a replaced file of another size is refused without
/// being read. The read itself stops one byte beyond the metadata size: a
/// file that grows meanwhile, or a special file whose content exceeds its
/// metadata size, never allocates more than that and is refused.
fn read_file(path: &Path, shown: &str, size: FileSize) -> Result<Vec<u8>, RustRedEvaluationError> {
    let io_failure = |error: IoError| failure(format!("{}: {error}", path.display()));
    let bytes = fs::metadata(path).map_err(io_failure)?.len();
    size.check(shown, bytes)?;
    resources::check_allocation(bytes)?;
    let capacity = usize::try_from(bytes.saturating_add(1)).map_err(failure)?;
    let mut contents = Vec::with_capacity(capacity);
    File::open(path)
        .map_err(io_failure)?
        .take(bytes.saturating_add(1))
        .read_to_end(&mut contents)
        .map_err(io_failure)?;
    if contents.len() as u64 != bytes {
        return Err(failure(format!("{shown} changed while it was read")));
    }
    Ok(contents)
}

#[derive(Clone, Debug, Deserialize, Serialize)]
pub(super) struct ReleaseManifest {
    pub schema: String,
    pub version: String,
    pub loop_packs: Vec<LoopPack>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
pub(super) struct LoopPack {
    pub loop_count: usize,
    pub manifest: String,
    pub manifest_sha256: String,
    pub archive: String,
    pub archive_sha256: Option<String>,
    pub archive_bytes: Option<u64>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
pub(crate) struct FileDigest {
    pub sha256: String,
    pub bytes: u64,
}

#[derive(Clone, Debug, Deserialize)]
pub(crate) struct FileReference {
    pub path: String,
    pub sha256: String,
}

#[derive(Clone, Debug, Deserialize)]
pub(crate) struct LoopManifest {
    pub schema: String,
    pub version: String,
    pub loop_count: usize,
    pub normalization: String,
    pub dimension: String,
    pub families: Vec<serde_json::Value>,
    pub masters: Vec<serde_json::Value>,
    #[serde(default)]
    pub constant_bindings: Option<FileReference>,
    #[serde(default)]
    pub cache: CacheManifest,
    /// Optional saved route preparation add-on of the 5L saved application.
    #[serde(default)]
    pub route_preparation: Option<RoutePreparationManifest>,
    /// Shipped Ordered step caches (`ordered-cache/`, `ordered-cache.json`;
    /// see `shipped_cache`).
    #[serde(default)]
    pub ordered_cache: Option<super::shipped_cache::OrderedCacheSection>,
    pub coverage: String,
    pub files: BTreeMap<String, FileDigest>,
}

/// A RustRed route preparation add-on: the verified momentum routes of the
/// pack's saved application, recorded once so that loading does not verify
/// them again (`rustred_app::write_saved_application_route_addon`). It is
/// derived from the unchanged `ibps/` artifact and listed in `files`; like a
/// shipped Ordered cache it is checked (sha256) when the five-loop
/// application loads, not with the data, so a missing or corrupt add-on
/// never fails the data load. RustRed accepts it only when its format,
/// verified-map semantics version and application identity match. Otherwise
/// one line on stderr says why and the load verifies every route, as
/// without it.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq, Eq)]
pub(crate) struct RoutePreparationManifest {
    /// Pack-relative path of the add-on file.
    pub path: String,
    /// RustRed file schema, `rustred.saved-application.route-preparation.v1`.
    pub format: String,
}

/// A pack's prepared depth-first result cache, published by releases up to
/// v0.1.2. Vakint reduces only with the ordered scheduler and never reads it.
#[derive(Clone, Debug, Default, Deserialize)]
pub(crate) struct CacheManifest {
    /// Cache metadata file, e.g. `cache.json`, next to the `cache/` directory.
    #[serde(default)]
    pub metadata: Option<String>,
}

impl LoopManifest {
    /// The largest recorded size that a read of the listed file `path`
    /// accepts: [`MAX_MANIFEST_BYTES`] for the JSON documents that are parsed
    /// whole (the coverage manifest and `ibps/application.json`, RustRed's
    /// saved-application manifest), unbounded for every other file.
    fn size_limit(&self, path: &str) -> u64 {
        if path == self.coverage || path == "ibps/application.json" {
            MAX_MANIFEST_BYTES
        } else {
            u64::MAX
        }
    }

    /// Files that Vakint does not read when loading: the prepared
    /// depth-first cache with its metadata (releases up to v0.1.2), the
    /// benchmark inputs, and the optional derived files that only speed up
    /// later work: the shipped Ordered step caches (verified when a program
    /// uses them) and the route preparation add-on (verified when the
    /// five-loop application loads). Loading skips their checksums; any
    /// later read still verifies them like every other file, and a derived
    /// file that fails is rejected loudly instead of failing the data.
    fn is_unused_at_runtime(&self, path: &str) -> bool {
        path.starts_with("cache/")
            || path.starts_with("benchmarks/")
            || self.cache.metadata.as_deref() == Some(path)
            || self.ordered_cache.as_ref().is_some_and(|section| {
                path == section.metadata
                    || path
                        .strip_prefix(section.path.as_str())
                        .is_some_and(|rest| rest.starts_with('/'))
            })
            || self
                .route_preparation
                .as_ref()
                .is_some_and(|addon| addon.path == path)
    }
}

#[derive(Clone, Debug)]
enum Source {
    Vendored,
    Directory(PathBuf),
    Override {
        original: Arc<Source>,
        path: String,
        bytes: Arc<[u8]>,
    },
}

#[derive(Clone, Debug)]
pub(crate) struct LoopData {
    pub manifest: LoopManifest,
    source: Source,
    manifest_sha256: String,
}

pub(super) fn failure(detail: impl std::fmt::Display) -> RustRedEvaluationError {
    RustRedEvaluationError::ExternalData {
        detail: detail.to_string(),
    }
}

/// `path` as a canonical package-relative POSIX path: `/`-separated normal
/// components, without an empty component (an empty path, or a leading,
/// trailing or doubled `/`), a `.` or `..` component, or a backslash.
/// Manifest keys are compared as strings (the size limit of
/// `ibps/application.json` and of the coverage manifest, the files that
/// loading skips), so each file has exactly one accepted spelling:
/// `ibps//application.json` or `ibps/./application.json` would name the same
/// file under another key.
pub(super) fn relative_path(path: &str) -> Result<&Path, RustRedEvaluationError> {
    let value = Path::new(path);
    if path.contains('\\')
        || path.split('/').any(|part| matches!(part, "" | "." | ".."))
        || !value
            .components()
            .all(|p| matches!(p, Component::Normal(_)))
    {
        return Err(failure(format!("invalid package-relative path {path:?}")));
    }
    Ok(value)
}

/// `root/relative`, refused when any existing component below `root` is a
/// symlink (one could point outside `root`) or cannot be inspected. `relative`
/// is a [`relative_path`]; `root` itself may be a symlink.
pub(super) fn path_without_symlinks(
    root: &Path,
    relative: &Path,
) -> Result<PathBuf, RustRedEvaluationError> {
    let mut current = root.to_path_buf();
    for part in relative.components() {
        current.push(part.as_os_str());
        if fs::symlink_metadata(&current)
            .map_err(|error| failure(format!("{}: {error}", current.display())))?
            .file_type()
            .is_symlink()
        {
            return Err(failure(format!(
                "symlink in package path {}",
                current.display()
            )));
        }
    }
    Ok(current)
}

pub(super) fn checked_bytes(bytes: &[u8], expected: &str) -> Result<(), RustRedEvaluationError> {
    let actual = format!("{:x}", Sha256::digest(bytes));
    if actual != expected {
        return Err(failure(format!(
            "SHA256 mismatch: expected {expected}, found {actual}"
        )));
    }
    Ok(())
}

impl Source {
    /// The bytes of the release-relative `path`, of an accepted `size`
    /// ([`read_file`] for a directory).
    fn read(&self, path: &str, size: FileSize) -> Result<Vec<u8>, RustRedEvaluationError> {
        crate::execution::checkpoint()?;
        let relative = relative_path(path)?;
        let copy = |bytes: &[u8]| {
            let length = bytes.len().try_into().map_err(failure)?;
            size.check(path, length)?;
            resources::check_allocation(length)?;
            Ok(bytes.to_vec())
        };
        match self {
            Self::Override {
                original,
                path: overridden,
                bytes,
            } => {
                if path == overridden {
                    copy(bytes)
                } else {
                    original.read(path, size)
                }
            }
            Self::Vendored => {
                let (_, bytes) = vendored_files()?
                    .iter()
                    .find(|(name, _)| *name == path)
                    .ok_or_else(|| failure(format!("missing vendored data file {path}")))?;
                copy(bytes)
            }
            Self::Directory(root) => {
                // Symlinks would allow a developer checkout to escape the same
                // file boundary that the release extractor enforces.
                read_file(&path_without_symlinks(root, relative)?, path, size)
            }
        }
    }

    /// A release or loop manifest, of at most [`MAX_MANIFEST_BYTES`].
    fn read_manifest(&self, path: &str) -> Result<Vec<u8>, RustRedEvaluationError> {
        self.read(path, FileSize::AtMost(MAX_MANIFEST_BYTES))
    }
}

impl LoopData {
    fn load(
        source: Source,
        pack: &LoopPack,
        version: &str,
    ) -> Result<Self, RustRedEvaluationError> {
        let bytes = source.read_manifest(&pack.manifest)?;
        checked_bytes(&bytes, &pack.manifest_sha256)?;
        let manifest: LoopManifest = serde_json::from_slice(&bytes).map_err(failure)?;
        if manifest.schema != LOOP_SCHEMA
            || manifest.loop_count != pack.loop_count
            || manifest.version != version
        {
            return Err(failure(format!(
                "inconsistent {}L package manifest",
                pack.loop_count
            )));
        }
        if manifest.normalization != "FMFTandMATAD" || manifest.dimension != "4-2*epsilon" {
            return Err(failure(
                "unsupported master-data normalization or dimension",
            ));
        }
        let data = Self {
            manifest,
            source,
            manifest_sha256: pack.manifest_sha256.clone(),
        };
        // Every key is canonical before any file is read: the size limits
        // and the skipped files match keys by string.
        for path in data
            .manifest
            .files
            .keys()
            .chain(std::iter::once(&data.manifest.coverage))
        {
            relative_path(path)?;
        }
        for path in data.manifest.files.keys() {
            if data.manifest.is_unused_at_runtime(path) {
                continue;
            }
            crate::execution::checkpoint()?;
            data.read(path)?;
        }
        let coverage: serde_json::Value =
            serde_json::from_slice(&data.read(&data.manifest.coverage)?).map_err(failure)?;
        if coverage["schema"].as_str() != Some("vakint.external-data.coverage.v1")
            || coverage["loop_count"].as_u64() != Some(pack.loop_count as u64)
        {
            return Err(failure("incompatible coverage manifest"));
        }
        Ok(data)
    }

    /// The verified bytes of the listed pack file `path`: it must have the
    /// size and sha256 that the manifest records. A file of another size is
    /// refused before it is read ([`read_file`]), and so is a record above
    /// the file's size limit ([`LoopManifest::size_limit`]): pack loading and
    /// every later read of such a manifest share that bound.
    pub(crate) fn read(&self, path: &str) -> Result<Vec<u8>, RustRedEvaluationError> {
        relative_path(path)?;
        let digest = self.manifest.files.get(path).ok_or_else(|| {
            failure(format!(
                "unlisted {}L data file {path}",
                self.manifest.loop_count
            ))
        })?;
        let shown = format!("{}L/{path}", self.manifest.loop_count);
        FileSize::AtMost(self.manifest.size_limit(path)).check(&shown, digest.bytes)?;
        resources::check_allocation(digest.bytes)?;
        let bytes = self.source.read(&shown, FileSize::Exact(digest.bytes))?;
        checked_bytes(&bytes, &digest.sha256)?;
        Ok(bytes)
    }

    /// The sha256 of the loop manifest (as declared by the release manifest).
    pub(crate) fn manifest_sha256(&self) -> &str {
        &self.manifest_sha256
    }

    pub(crate) fn path(&self, relative: &str) -> Result<Option<PathBuf>, RustRedEvaluationError> {
        let relative = relative_path(relative)?;
        Ok(match &self.source {
            Source::Vendored => None,
            Source::Directory(root) => Some(
                root.join(format!("{}L", self.manifest.loop_count))
                    .join(relative),
            ),
            Source::Override { .. } => None,
        })
    }
}

/// One 1L-3L closed vacuum program of a loaded pack, decoded on first use.
///
/// Loading a pack verifies the sha256 of every listed file and keeps the
/// verified bytes of `ibps/rules.rrbin` (the snapshot does not depend on
/// later changes of a mutable checkout); their structural decode, which
/// dominates a vacuum pack load, waits until a vacuum reduction or an
/// Ordered step-cache identity needs the program. The cell is shared by every clone of the
/// snapshot and by external data that inherit a vendored lower-loop pack, so
/// one process decodes each pack at most once. A failed decode (resource
/// limit, incompatible family) is reported to that caller and stays
/// retryable.
#[derive(Clone)]
pub(super) struct LowerProgram {
    family: ArtifactFamily,
    data: Arc<LoopData>,
    /// The verified rule bytes until the program is decoded.
    bytes: Option<Arc<[u8]>>,
    snapshot: Arc<OnceCell<ArtifactSnapshot>>,
}

impl LowerProgram {
    fn new(family: ArtifactFamily, data: Arc<LoopData>) -> Result<Self, RustRedEvaluationError> {
        let bytes = data.read("ibps/rules.rrbin")?;
        Ok(Self {
            family,
            data,
            bytes: Some(bytes.into()),
            snapshot: Arc::default(),
        })
    }

    fn loaded(family: ArtifactFamily, data: Arc<LoopData>, snapshot: ArtifactSnapshot) -> Self {
        Self {
            family,
            data,
            bytes: None,
            snapshot: Arc::new(OnceCell::with_value(snapshot)),
        }
    }

    /// The decoded program (decoding it now if this is its first use).
    pub(super) fn snapshot(&self) -> Result<&ArtifactSnapshot, RustRedEvaluationError> {
        self.snapshot.get_or_try_init(|| {
            crate::execution::checkpoint()?;
            let bytes = self
                .bytes
                .as_ref()
                .ok_or_else(|| failure("lower-loop program without rule bytes"))?;
            self.family.load_snapshot(bytes)
        })
    }

    /// Whether the program has been decoded in this process.
    pub(super) fn is_decoded(&self) -> bool {
        self.snapshot.get().is_some()
    }

    /// The sha256 of the rule bytes as the verified manifest declares it
    /// (equal to the decoded snapshot's source digest), without decoding.
    pub(super) fn declared_source_digest(&self) -> Option<[u8; 32]> {
        let declared = &self.data.manifest.files.get("ibps/rules.rrbin")?.sha256;
        let mut digest = [0u8; 32];
        if declared.len() != 64 {
            return None;
        }
        for (index, byte) in digest.iter_mut().enumerate() {
            *byte = u8::from_str_radix(declared.get(2 * index..2 * index + 2)?, 16).ok()?;
        }
        Some(digest)
    }
}

#[derive(Clone)]
pub(crate) struct RustRedData {
    pub(super) version: String,
    pub(super) loops: BTreeMap<usize, Arc<LoopData>>,
    lower: BTreeMap<usize, LowerProgram>,
    pub(super) four_loop: Option<Arc<super::four_loop::FourLoopPrograms>>,
    pub(crate) masters: Arc<super::masters::MasterCatalog>,
}

impl std::fmt::Debug for RustRedData {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RustRedData")
            .field("version", &self.version)
            .field("loops", &self.loops.keys())
            .finish_non_exhaustive()
    }
}

impl RustRedData {
    /// Recognize a checkout or an installed pack before considering a bare IBP path.
    /// A candidate release manifest is read only up to [`MAX_MANIFEST_BYTES`].
    pub(super) fn release_root(path: &Path) -> Result<Option<PathBuf>, RustRedEvaluationError> {
        for root in path.ancestors().take(4) {
            let manifest = root.join("manifest.json");
            if manifest.is_file() {
                let shown = manifest.display().to_string();
                let bytes = read_file(&manifest, &shown, FileSize::AtMost(MAX_MANIFEST_BYTES))?;
                if serde_json::from_slice::<ReleaseManifest>(&bytes).is_ok() {
                    return Ok(Some(root.to_owned()));
                }
            }
        }
        Ok(None)
    }

    fn load_loops(
        source: &Source,
        manifest: &ReleaseManifest,
        max_loop_count: usize,
    ) -> Result<BTreeMap<usize, Arc<LoopData>>, RustRedEvaluationError> {
        crate::execution::checkpoint()?;
        if manifest.schema != RELEASE_SCHEMA || !(1..=5).contains(&max_loop_count) {
            return Err(failure(
                "unsupported external-data schema or loop count (expected 1 through 5)",
            ));
        }
        let mut loops = BTreeMap::new();
        for count in 1..=max_loop_count {
            let mut matches = manifest
                .loop_packs
                .iter()
                .filter(|pack| pack.loop_count == count);
            let pack = matches.next().ok_or_else(|| {
                failure(format!("release {} has no {count}L pack", manifest.version))
            })?;
            if matches.next().is_some() || pack.manifest != format!("{count}L/manifest.json") {
                return Err(failure(format!("ambiguous {count}L pack manifest")));
            }
            // A pack the release lists but the local data lacks is named
            // (six-loop readiness: an L6 ladder needs the 5L pack).
            let data = LoopData::load(source.clone(), pack, &manifest.version).map_err(|error| match error {
                RustRedEvaluationError::ExternalData { detail } => failure(format!(
                    "the {count}L pack ({}) of release {} (vacuum data through {max_loop_count} loops requested): {detail}",
                    pack.manifest, manifest.version
                )),
                other => other,
            })?;
            loops.insert(count, Arc::new(data));
        }
        // Vendored lower-loop defaults remain available after a 1L/2L load.
        if max_loop_count < 3 {
            for (&count, data) in &Self::vendored()?.loops {
                loops.entry(count).or_insert_with(|| Arc::clone(data));
            }
        }
        Ok(loops)
    }

    fn load(
        source: Source,
        manifest: ReleaseManifest,
        max_loop_count: usize,
    ) -> Result<Arc<Self>, RustRedEvaluationError> {
        let loops = Self::load_loops(&source, &manifest, max_loop_count)?;
        // Lower-loop packs inherited from the vendored data (a 1L/2L external
        // load) share the vendored programs, decoded at most once per process.
        let vendored = if max_loop_count < 3 && !matches!(source, Source::Vendored) {
            Some(Self::vendored()?)
        } else {
            None
        };
        let mut lower = BTreeMap::new();
        for (&count, data) in loops.range(..=3) {
            let family = super::artifact::shipped_family_for_loop_count(count).unwrap();
            let inherited = vendored.as_ref().and_then(|vendored| {
                vendored
                    .lower
                    .get(&count)
                    .filter(|program| Arc::ptr_eq(&program.data, data))
                    .cloned()
            });
            let program = match inherited {
                Some(program) => program,
                None => LowerProgram::new(family, Arc::clone(data))?,
            };
            lower.insert(count, program);
        }
        let four_loop = loops
            .get(&4)
            .map(|data| {
                super::four_loop::FourLoopPrograms::load(data, &manifest.version).map(Arc::new)
            })
            .transpose()?;
        let masters = Arc::new(super::masters::MasterCatalog::load(
            &loops,
            &manifest.version,
        )?);
        let data = Arc::new(Self {
            version: manifest.version,
            loops,
            lower,
            four_loop,
            masters,
        });
        crate::execution::checkpoint()?;
        Ok(data)
    }

    pub(super) fn from_directory(
        path: &Path,
        version: &str,
        max_loop_count: usize,
    ) -> Result<Arc<Self>, RustRedEvaluationError> {
        let source = Source::Directory(path.canonicalize().map_err(failure)?);
        let manifest: ReleaseManifest =
            serde_json::from_slice(&source.read_manifest("manifest.json")?).map_err(failure)?;
        if version != "latest" && manifest.version != version {
            return Err(failure(format!(
                "requested version {version}, but local data declares {}",
                manifest.version
            )));
        }
        Self::load(source, manifest, max_loop_count)
    }

    /// The saved-application directory that `path` names: a package directory
    /// or its `application.json`. This is a rule on names alone: a replaced
    /// `application.json` symlink still names the package it lies in.
    pub(super) fn application_directory(path: &Path) -> &Path {
        match path.parent() {
            Some(parent) if path.file_name() == Some(OsStr::new("application.json")) => {
                if parent.as_os_str().is_empty() {
                    Path::new(".")
                } else {
                    parent
                }
            }
            _ => path,
        }
    }

    /// Recognize only the already authenticated pack's exact IBP path.
    pub(super) fn directory_root_for_ibps(
        &self,
        loop_count: usize,
        path: &Path,
    ) -> Option<PathBuf> {
        let pack = self.loops.get(&loop_count)?;
        let Source::Directory(root) = &pack.source else {
            return None;
        };
        let expected = root.join(format!("{loop_count}L/ibps"));
        if path == expected {
            return Some(root.clone());
        }
        // Resolve parent aliases without following a replaced terminal symlink.
        // The ordinary pack validator must reject that symlink, not classify
        // its target as an unrelated bare application.
        let parent = path
            .parent()
            .filter(|parent| !parent.as_os_str().is_empty());
        let candidate = parent
            .unwrap_or_else(|| Path::new("."))
            .canonicalize()
            .ok()?
            .join(path.file_name()?);
        (candidate == expected).then(|| root.clone())
    }

    /// Authenticate a mutable checkout before preserving this snapshot's native owners.
    pub(super) fn matches_directory(
        &self,
        path: &Path,
        max_loop_count: usize,
    ) -> Result<bool, RustRedEvaluationError> {
        let root = path.canonicalize().map_err(failure)?;
        if self.loops.len() != max_loop_count
            || self.loops.values().any(
                |pack| !matches!(&pack.source, Source::Directory(directory) if directory == &root),
            )
        {
            return Ok(false);
        }
        let source = Source::Directory(root);
        let manifest: ReleaseManifest =
            serde_json::from_slice(&source.read_manifest("manifest.json")?).map_err(failure)?;
        // This is the same complete schema/checksum/coverage validation used by
        // ordinary loading. It deliberately precedes an identity reuse decision.
        let loops = Self::load_loops(&source, &manifest, max_loop_count)?;
        Ok(self.version == manifest.version
            && loops.iter().all(|(count, pack)| {
                self.loops
                    .get(count)
                    .is_some_and(|current| current.manifest_sha256 == pack.manifest_sha256)
            }))
    }

    pub(super) fn vendored() -> Result<Arc<Self>, RustRedEvaluationError> {
        static DATA: OnceCell<Arc<RustRedData>> = OnceCell::new();
        Self::initialize_vendored(&DATA)
    }

    fn initialize_vendored(
        cell: &OnceCell<Arc<Self>>,
    ) -> Result<Arc<Self>, RustRedEvaluationError> {
        // A constrained first caller must not poison offline construction for
        // every later engine. Only a fully validated snapshot is shared.
        crate::execution::checkpoint()?;
        let data = cell.get_or_try_init(|| {
            let source = Source::Vendored;
            let manifest =
                serde_json::from_slice(&source.read_manifest("manifest.json")?).map_err(failure)?;
            Self::load(source, manifest, 3)
        })?;
        crate::execution::checkpoint()?;
        Ok(Arc::clone(data))
    }

    /// Ordered step-cache identities of every loaded lower-loop and
    /// four-loop program.
    pub(super) fn ordered_cache_programs(
        &self,
    ) -> Result<Vec<super::cache::OrderedCacheProgram>, RustRedEvaluationError> {
        let mut programs = Vec::new();
        for (loop_count, program) in &self.lower {
            let family = super::artifact::shipped_family_for_loop_count(*loop_count)
                .ok_or_else(|| failure("lower-loop program without a registered family"))?;
            programs.push(program.snapshot()?.ordered_cache_program(
                *loop_count,
                family.name(),
                &self.version,
            ));
        }
        if let Some(four_loop) = &self.four_loop {
            programs.extend(four_loop.ordered_cache_programs());
        }
        Ok(programs)
    }

    pub(super) fn artifact(
        &self,
        family: ArtifactFamily,
    ) -> Result<ArtifactSnapshot, RustRedEvaluationError> {
        self.lower
            .get(&family.loop_count())
            .ok_or_else(|| failure("missing lower-loop IBP program"))?
            .snapshot()
            .cloned()
    }

    /// The lower-loop programs not decoded yet, as (cache label, declared
    /// rule-table digest): no cache can have been attached through them, but
    /// a cache of byte-identical rules attached before a reload must be kept.
    pub(super) fn undecoded_lower_programs(&self) -> Vec<(String, [u8; 32])> {
        self.lower
            .iter()
            .filter(|(_, program)| !program.is_decoded())
            .filter_map(|(&loop_count, program)| {
                Some((
                    super::cache::OrderedCacheProgram::label_for(loop_count, program.family.name()),
                    program.declared_source_digest()?,
                ))
            })
            .collect()
    }

    /// [`Self::ordered_cache_programs`] of the decoded lower-loop programs and
    /// the four-loop programs only (nothing is decoded).
    pub(super) fn decoded_ordered_cache_programs(&self) -> Vec<super::cache::OrderedCacheProgram> {
        let mut programs = Vec::new();
        for (loop_count, program) in &self.lower {
            if let Some(snapshot) = program.snapshot.get() {
                programs.push(snapshot.ordered_cache_program(
                    *loop_count,
                    program.family.name(),
                    &self.version,
                ));
            }
        }
        if let Some(four_loop) = &self.four_loop {
            programs.extend(four_loop.ordered_cache_programs());
        }
        programs
    }
}

impl Vakint {
    pub(crate) fn resolve_rustred_numerical(
        &self,
        expression: symbolica::atom::Atom,
        settings: &crate::VakintSettings,
    ) -> Result<symbolica::atom::Atom, VakintError> {
        let _timing = crate::timing::reduce();
        let _step = crate::timing::finalize();
        self.require_bare_master_coefficients(&expression)?;
        let data = self.rustred_data()?;
        crate::precision::materialize(
            expression.as_view(),
            settings,
            &std::collections::HashMap::new(),
            Some(&data.masters),
        )
    }

    /// Whether external RustRed data for `count` loops are loaded (the shipped
    /// data cover one to three loops and are not reported here).
    ///
    /// ```no_run
    /// let vakint = vakint::Vakint::new()?;
    /// assert!(!vakint.has_rustred_loop(4), "no external data loaded");
    /// # Ok::<(), vakint::VakintError>(())
    /// ```
    pub fn has_rustred_loop(&self, count: usize) -> bool {
        self.rustred_data
            .as_ref()
            .is_some_and(|data| data.loops.contains_key(&count))
    }

    /// The highest loop count of a vacuum topology whose RustRed data this
    /// engine reads: the loaded external data, otherwise the shipped data;
    /// four loops count only with their programs (as the reduction requires
    /// them). `None` when this engine forbids vacuum data or cannot read them.
    /// A configured application package (`rustred_artifact_path`) adds five
    /// loops at evaluation and is not counted here.
    ///
    /// ```no_run
    /// let vakint = vakint::Vakint::new()?;
    /// assert_eq!(vakint.rustred_max_vacuum_loops(), Some(3), "the shipped data");
    /// # Ok::<(), vakint::VakintError>(())
    /// ```
    pub fn rustred_max_vacuum_loops(&self) -> Option<usize> {
        let data = self.rustred_data().ok()?;
        data.loops
            .keys()
            .copied()
            .filter(|loops| *loops != 4 || data.four_loop.is_some())
            .max()
    }

    pub(crate) fn rustred_data(&self) -> Result<Arc<RustRedData>, RustRedEvaluationError> {
        self.rustred_data
            .clone()
            .map(Ok)
            .unwrap_or_else(RustRedData::vendored)
    }

    /// Cryptographic/structural identity of this engine's admitted vacuum data
    /// and RustRed reduction policy. Validates admission first via the active
    /// RustRed data loader, so an engine with forbidden vacuum data fails
    /// immediately before any outer process-wide scalar memo lookup.
    ///
    /// A request with a five-loop application (a configured
    /// `rustred_artifact_path`, or loaded five-loop data) also identifies the
    /// package it evaluates with, loaded or not: its authenticated content
    /// digest, prepared options and frontend limits. The identity does not
    /// depend on [`VakintSettings::n_cores`] or on whether the package is
    /// already loaded.
    ///
    /// # Errors
    ///
    /// Forbidden or unreadable vacuum data, an unavailable or unreadable
    /// five-loop application, or a poisoned application lock.
    pub fn scalar_memo_identity(&self, settings: &VakintSettings) -> Result<String, VakintError> {
        let data = self.rustred_data()?;
        let mut hasher = Sha256::new();
        hasher.update(data.version.as_bytes());
        hasher.update(b"|");
        hasher.update(
            data.masters
                .coefficient_snapshot_tag()
                .to_canonical_string()
                .as_bytes(),
        );
        hasher.update(b"|");
        hasher.update(if data.four_loop.is_some() {
            b"4L:1|"
        } else {
            b"4L:0|"
        });
        for (loop_count, pack) in &data.loops {
            hasher.update(format!("L{loop_count}:{}:", pack.manifest_sha256).as_bytes());
            for (file, digest) in &pack.manifest.files {
                hasher.update(format!("{file}={}({});", digest.sha256, digest.bytes).as_bytes());
            }
            hasher.update(b"|");
        }
        hasher.update(
            format!(
                "{:?}|{:?}",
                settings.rustred_application_options.reduction_limits,
                // The selection, not its resolution on `n_cores` workers.
                settings.ordered_weight_arithmetic
            )
            .as_bytes(),
        );
        if let Some(application) = self.five_loop_application_identity(&data, settings)? {
            hasher.update(b"|5L:");
            hasher.update(application);
        }
        Ok(format!("{:x}", hasher.finalize()))
    }

    /// Load all loop packs up to the requested maximum from an existing checkout.
    /// Validation finishes before this engine is replaced.
    pub fn load_external_data(
        &mut self,
        path: impl AsRef<Path>,
        max_loop_count: usize,
    ) -> Result<(), VakintError> {
        self.load_external_data_on(path, max_loop_count, &default_activation())
    }

    /// [`Self::load_external_data`] with a five-loop application prepared as
    /// a request under `settings` would use it.
    pub(crate) fn load_external_data_on(
        &mut self,
        path: impl AsRef<Path>,
        max_loop_count: usize,
        settings: &VakintSettings,
    ) -> Result<(), VakintError> {
        let data = RustRedData::from_directory(path.as_ref(), "latest", max_loop_count)?;
        self.activate_external_data(data, settings)
    }

    /// Load native IBPs from a local pack or a sealed 1L–3L rules file. A bare
    /// closed program retains the active master catalog.
    pub fn load_rustred_artifacts(
        &mut self,
        loop_count: usize,
        path: impl AsRef<Path>,
    ) -> Result<(), VakintError> {
        self.load_rustred_artifacts_on(loop_count, path, &default_activation())
    }

    /// [`Self::load_rustred_artifacts`] with a five-loop application prepared
    /// as a request under `settings` would use it.
    pub(crate) fn load_rustred_artifacts_on(
        &mut self,
        loop_count: usize,
        path: impl AsRef<Path>,
        settings: &VakintSettings,
    ) -> Result<(), VakintError> {
        let path = path.as_ref();
        if let Some(root) = RustRedData::release_root(path)? {
            return self.load_external_data_on(root, loop_count, settings);
        }
        let family = super::artifact::shipped_family_for_loop_count(loop_count)
            .ok_or_else(|| failure("4L/5L IBPs require a local external-data pack; the explicit saved-application API also accepts a bare 5L application"))?;
        let path = if path.is_dir() {
            path.join("rules.rrbin")
        } else {
            path.to_owned()
        };
        let bytes = fs::read(&path).map_err(failure)?;
        let snapshot = family.load_snapshot(&bytes)?;
        let mut data = (*self.rustred_data()?).clone();
        let mut pack = (*data.loops[&loop_count]).clone();
        let digest = format!("{:x}", Sha256::digest(&bytes));
        pack.manifest.files.insert(
            "ibps/rules.rrbin".into(),
            FileDigest {
                sha256: digest.clone(),
                bytes: bytes.len() as u64,
            },
        );
        let original = match pack.source {
            Source::Override { original, .. } => original,
            source => Arc::new(source),
        };
        pack.source = Source::Override {
            original,
            path: format!("{loop_count}L/ibps/rules.rrbin"),
            bytes: bytes.into(),
        };
        let pack = Arc::new(pack);
        data.loops.insert(loop_count, Arc::clone(&pack));
        data.lower
            .insert(loop_count, LowerProgram::loaded(family, pack, snapshot));
        data.version = format!("local-{}", &digest[..16]);
        self.activate_external_data(Arc::new(data), settings)
    }

    /// Validate and activate loaded packs. A five-loop application is
    /// prepared as a request under `settings` would use it (the caller runs
    /// this under their resource budget), so that request does not load it
    /// again.
    pub(super) fn activate_external_data(
        &mut self,
        data: Arc<RustRedData>,
        settings: &VakintSettings,
    ) -> Result<(), VakintError> {
        let mut staged = self.clone();
        staged.rustred_data = Some(Arc::clone(&data));
        staged.rustred_application = Arc::default();
        staged.rustred_application_loader = Arc::default();
        if data.loops.contains_key(&5) {
            staged.saved_application(settings)?;
        }
        crate::execution::checkpoint()?;
        *self = staged;
        // Programs whose rule tables changed are no longer reachable.
        self.detach_superseded_ordered_caches();
        Ok(())
    }
}

/// The settings the public loaders prepare a five-loop application with:
/// the defaults, with routes verified on the default worker count.
fn default_activation() -> VakintSettings {
    VakintSettings {
        n_cores: crate::default_n_cores(),
        ..Default::default()
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;
    #[cfg(unix)]
    use std::fs::Permissions;
    #[cfg(unix)]
    use std::os::unix::fs::PermissionsExt;
    use std::sync::atomic::{AtomicUsize, Ordering};

    use resources::{ResourceBudget, ResourceLimitError, ResourceLimits};
    use serde_json::json;

    use super::*;
    use crate::{RustRedMasterMode, VakintSettings, vakint_parse};

    impl RustRedData {
        /// These data with an official 5L pack at `root` that records only the
        /// current `5L/ibps/application.json`; the pack has no masters or
        /// native payloads and is not validated as a release.
        pub(crate) fn with_five_loop_manifest_pack(&self, root: &Path) -> Self {
            let root = root.canonicalize().unwrap();
            let manifest = loop_manifest(&root, &self.version, 5, &["ibps/application.json"]);
            let manifest = serde_json::from_value(manifest).unwrap();
            let mut data = self.clone();
            data.loops.insert(
                5,
                Arc::new(LoopData {
                    manifest,
                    source: Source::Directory(root),
                    manifest_sha256: String::new(),
                }),
            );
            data
        }

        /// These data with the loop packs of a 1L-5L release written to
        /// `root` ([`write_synthetic_five_loop_release`]), whose manifests,
        /// checksums and coverage validate.
        #[cfg(unix)]
        pub(crate) fn with_synthetic_five_loop_release(&self, root: &Path) -> Self {
            let release = write_synthetic_five_loop_release(root, |application| {
                fs::write(application, "{}").unwrap();
            });
            let source = Source::Directory(root.canonicalize().unwrap());
            let mut data = self.clone();
            data.loops = Self::load_loops(&source, &release, 5).unwrap();
            data.version = release.version;
            data
        }
    }

    /// Write a 1L-5L release to `root`: the vendored 1L-3L packs, and 4L and
    /// 5L packs without native payloads whose `ibps` holds only
    /// `application.json` (the 5L one written by `application`, and recorded
    /// with its content then). Returns the release manifest.
    #[cfg(unix)]
    fn write_synthetic_five_loop_release(
        root: &Path,
        application: impl Fn(&Path),
    ) -> ReleaseManifest {
        write_vendored_files(root);
        let release_path = root.join("manifest.json");
        let mut release: ReleaseManifest =
            serde_json::from_slice(&fs::read(&release_path).unwrap()).unwrap();
        for (loop_count, files) in [
            (4, &["coverage.json"][..]),
            (5, &["coverage.json", "ibps/application.json"][..]),
        ] {
            let pack = root.join(format!("{loop_count}L"));
            fs::create_dir_all(pack.join("ibps")).unwrap();
            let coverage = json!({
                "schema": "vakint.external-data.coverage.v1",
                "loop_count": loop_count,
            });
            fs::write(pack.join("coverage.json"), coverage.to_string()).unwrap();
            if loop_count == 5 {
                application(&pack.join("ibps/application.json"));
            } else {
                fs::write(pack.join("ibps/application.json"), "{}").unwrap();
            }
            let manifest = loop_manifest(root, &release.version, loop_count, files).to_string();
            fs::write(pack.join("manifest.json"), &manifest).unwrap();
            release.loop_packs.push(LoopPack {
                loop_count,
                manifest: format!("{loop_count}L/manifest.json"),
                manifest_sha256: format!("{:x}", Sha256::digest(&manifest)),
                archive: String::new(),
                archive_sha256: None,
                archive_bytes: None,
            });
        }
        fs::write(&release_path, serde_json::to_vec(&release).unwrap()).unwrap();
        release
    }

    /// The manifest of a pack at `root` without families or masters that
    /// records the current content of `files`.
    fn loop_manifest(
        root: &Path,
        version: &str,
        loop_count: usize,
        files: &[&str],
    ) -> serde_json::Value {
        let files: BTreeMap<_, _> = files
            .iter()
            .map(|&file| {
                let recorded = fs::read(root.join(format!("{loop_count}L/{file}"))).unwrap();
                let digest = FileDigest {
                    sha256: format!("{:x}", Sha256::digest(&recorded)),
                    bytes: recorded.len() as u64,
                };
                (file, digest)
            })
            .collect();
        json!({
            "schema": LOOP_SCHEMA,
            "version": version,
            "loop_count": loop_count,
            "normalization": "FMFTandMATAD",
            "dimension": "4-2*epsilon",
            "families": [],
            "masters": [],
            "coverage": "coverage.json",
            "files": files,
        })
    }

    fn write_vendored_files(root: &Path) {
        for (relative, bytes) in vendored_files().unwrap() {
            let path = root.join(relative);
            fs::create_dir_all(path.parent().unwrap()).unwrap();
            fs::write(path, bytes).unwrap();
        }
    }

    fn vendored_directory() -> tempfile::TempDir {
        let directory = tempfile::tempdir().unwrap();
        write_vendored_files(directory.path());
        directory
    }

    /// Six-loop readiness: a pack the release lists but the local
    /// data lacks (an L6 ladder needs the 5L vacuum pack; the ladder's master
    /// cache had 1L-4L only, and the error was a bare "No such file or
    /// directory") is refused naming the pack, the release and the path.
    #[test]
    fn a_listed_but_missing_pack_is_named() {
        let directory = vendored_directory();
        let path = directory.path().join("manifest.json");
        let mut manifest: serde_json::Value =
            serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
        let top = manifest["loop_packs"]
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|p| p["loop_count"].as_u64())
            .max()
            .unwrap();
        let mut extra = manifest["loop_packs"][0].clone();
        extra["loop_count"] = serde_json::json!(top + 1);
        extra["manifest"] = serde_json::json!(format!("{}L/manifest.json", top + 1));
        manifest["loop_packs"].as_array_mut().unwrap().push(extra);
        fs::write(&path, serde_json::to_vec(&manifest).unwrap()).unwrap();
        let error = RustRedData::from_directory(directory.path(), "latest", top as usize + 1)
            .unwrap_err()
            .to_string();
        let pack = format!("the {}L pack ({}L/manifest.json)", top + 1, top + 1);
        assert!(
            error.contains(&pack) && error.contains("No such file"),
            "{error}"
        );
        // the first missing path component is named (here the pack directory)
        assert!(error.contains(&format!("/{}L: ", top + 1)), "{error}");
    }

    /// A release manifest above [`MAX_MANIFEST_BYTES`] is refused from its
    /// metadata, before it is opened (here it is unreadable), both when the
    /// release is loaded and when one is recognized.
    #[cfg(unix)]
    #[test]
    fn oversized_release_manifest_is_refused_before_reading() {
        let directory = vendored_directory();
        let manifest = File::create(directory.path().join("manifest.json")).unwrap();
        manifest.set_len(MAX_MANIFEST_BYTES + 1).unwrap();
        manifest
            .set_permissions(Permissions::from_mode(0o000))
            .unwrap();
        let expected = format!(
            "manifest.json of {} bytes exceeds {MAX_MANIFEST_BYTES} bytes",
            MAX_MANIFEST_BYTES + 1
        );
        let error = RustRedData::from_directory(directory.path(), "latest", 3)
            .unwrap_err()
            .to_string();
        assert!(error.contains(&expected), "{error}");
        let error = RustRedData::release_root(directory.path())
            .unwrap_err()
            .to_string();
        assert!(error.contains(&expected), "{error}");
    }

    /// Initial pack validation bounds the JSON manifests it parses whole: a
    /// 5L pack whose manifest records an `ibps/application.json` above
    /// [`MAX_MANIFEST_BYTES`] is refused from that record, before the file
    /// (here sparse and unreadable) is opened, exactly as a later
    /// saved-application read refuses it.
    #[cfg(unix)]
    #[test]
    fn oversized_recorded_application_manifest_is_refused_when_a_pack_loads() {
        let directory = tempfile::tempdir().unwrap();
        write_synthetic_five_loop_release(directory.path(), |application| {
            File::create(application)
                .unwrap()
                .set_len(MAX_MANIFEST_BYTES + 1)
                .unwrap();
        });
        let application = directory.path().join("5L/ibps/application.json");
        fs::set_permissions(&application, Permissions::from_mode(0o000)).unwrap();
        let error = RustRedData::from_directory(directory.path(), "latest", 5)
            .unwrap_err()
            .to_string();
        let expected = format!(
            "5L/ibps/application.json of {} bytes exceeds {MAX_MANIFEST_BYTES} bytes",
            MAX_MANIFEST_BYTES + 1
        );
        assert!(
            error.contains("the 5L pack") && error.contains(&expected),
            "{error}"
        );
    }

    /// A non-canonical spelling of a manifest key (`ibps//application.json`,
    /// `./ibps/application.json`, ...) that names `ibps/application.json`
    /// on disk cannot escape its size limit: the pack is refused for the key
    /// before the recorded file (here above [`MAX_MANIFEST_BYTES`], sparse
    /// and unreadable) is opened. The coverage manifest is checked alike.
    #[cfg(unix)]
    #[test]
    fn non_canonical_manifest_keys_are_refused_when_a_pack_loads() {
        for (field, spelling) in [
            ("files", "ibps//application.json"),
            ("files", "./ibps/application.json"),
            ("files", "ibps/./application.json"),
            ("files", "ibps/application.json/"),
            ("coverage", "./coverage.json"),
            ("coverage", "coverage.json/"),
        ] {
            let directory = tempfile::tempdir().unwrap();
            let mut release = write_synthetic_five_loop_release(directory.path(), |application| {
                File::create(application)
                    .unwrap()
                    .set_len(MAX_MANIFEST_BYTES + 1)
                    .unwrap();
            });
            let pack = directory.path().join("5L");
            fs::set_permissions(
                pack.join("ibps/application.json"),
                Permissions::from_mode(0o000),
            )
            .unwrap();
            let manifest_path = pack.join("manifest.json");
            let mut manifest: serde_json::Value =
                serde_json::from_slice(&fs::read(&manifest_path).unwrap()).unwrap();
            if field == "files" {
                let files = manifest["files"].as_object_mut().unwrap();
                let digest = files.remove("ibps/application.json").unwrap();
                files.insert(spelling.to_owned(), digest);
            } else {
                manifest["coverage"] = json!(spelling);
            }
            let manifest = manifest.to_string();
            fs::write(&manifest_path, &manifest).unwrap();
            let entry = release
                .loop_packs
                .iter_mut()
                .find(|pack| pack.loop_count == 5)
                .unwrap();
            entry.manifest_sha256 = format!("{:x}", Sha256::digest(&manifest));
            fs::write(
                directory.path().join("manifest.json"),
                serde_json::to_vec(&release).unwrap(),
            )
            .unwrap();
            let error = RustRedData::from_directory(directory.path(), "latest", 5)
                .unwrap_err()
                .to_string();
            assert!(
                error.contains("the 5L pack")
                    && error.contains(&format!("invalid package-relative path {spelling:?}")),
                "{spelling}: {error}"
            );
        }
    }

    /// A read stops one byte beyond the size it accepts, and fails when the
    /// file yields more than its metadata size: here a special file whose
    /// metadata size is zero.
    #[cfg(target_os = "linux")]
    #[test]
    fn a_file_longer_than_its_metadata_size_is_refused() {
        let status = Path::new("/proc/self/status");
        // Without a mounted procfs (some sandboxes) there is no such file.
        if !fs::metadata(status).is_ok_and(|metadata| metadata.len() == 0) {
            return;
        }
        let error = read_file(status, "status", FileSize::AtMost(MAX_MANIFEST_BYTES))
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("status changed while it was read"),
            "{error}"
        );
        let error = read_file(status, "status", FileSize::Exact(1))
            .unwrap_err()
            .to_string();
        assert!(error.contains("incorrect size of status"), "{error}");
    }

    #[test]
    fn route_preparation_entry_is_optional_and_typed() {
        let mut manifest = serde_json::json!({
            "schema": LOOP_SCHEMA, "version": "v0", "loop_count": 5,
            "normalization": "FMFTandMATAD", "dimension": "4-2*epsilon",
            "families": [], "masters": [], "coverage": "coverage.json", "files": {}
        });
        let plain: LoopManifest = serde_json::from_value(manifest.clone()).unwrap();
        assert_eq!(plain.route_preparation, None);
        manifest["route_preparation"] = serde_json::json!({
            "path": "route-preparation.rrbin",
            "format": rustred_app::SAVED_ROUTE_PREPARATION_SCHEMA,
        });
        let declared: LoopManifest = serde_json::from_value(manifest).unwrap();
        assert_eq!(
            declared.route_preparation,
            Some(RoutePreparationManifest {
                path: "route-preparation.rrbin".into(),
                format: "rustred.saved-application.route-preparation.v1".into(),
            })
        );
    }

    /// A declared route preparation add-on is a derived file like a shipped
    /// Ordered cache: a missing or corrupt one never fails the data load, and
    /// reading it (as the five-loop load does before using it) still checks
    /// it against the manifest.
    #[test]
    fn missing_or_corrupt_route_preparation_addon_never_fails_the_data_load() {
        let directory = vendored_directory();
        let pack = directory.path().join("3L");
        let addon = b"route preparation";
        let manifest_path = pack.join("manifest.json");
        let mut manifest: serde_json::Value =
            serde_json::from_slice(&fs::read(&manifest_path).unwrap()).unwrap();
        manifest["route_preparation"] = serde_json::json!({
            "path": "route-preparation.rrbin",
            "format": rustred_app::SAVED_ROUTE_PREPARATION_SCHEMA,
        });
        manifest["files"]["route-preparation.rrbin"] = serde_json::json!({
            "sha256": format!("{:x}", Sha256::digest(addon)), "bytes": addon.len(),
        });
        let bytes = serde_json::to_vec_pretty(&manifest).unwrap();
        fs::write(&manifest_path, &bytes).unwrap();
        let root_path = directory.path().join("manifest.json");
        let mut root: serde_json::Value =
            serde_json::from_slice(&fs::read(&root_path).unwrap()).unwrap();
        for entry in root["loop_packs"].as_array_mut().unwrap() {
            if entry["loop_count"] == 3 {
                entry["manifest_sha256"] = format!("{:x}", Sha256::digest(&bytes)).into();
            }
        }
        fs::write(&root_path, serde_json::to_vec_pretty(&root).unwrap()).unwrap();
        let read = || {
            RustRedData::from_directory(directory.path(), "latest", 3)
                .unwrap()
                .loops[&3]
                .read("route-preparation.rrbin")
        };
        // Missing.
        assert!(read().is_err());
        // Corrupt (same size).
        fs::write(pack.join("route-preparation.rrbin"), b"route preparatioN").unwrap();
        assert!(read().unwrap_err().to_string().contains("SHA256 mismatch"));
        fs::write(pack.join("route-preparation.rrbin"), addon).unwrap();
        assert_eq!(read().unwrap(), addon);
    }

    #[test]
    fn known_directory_ibps_path_still_requires_valid_root_manifest() {
        let directory = vendored_directory();
        let data = RustRedData::from_directory(directory.path(), "latest", 3).unwrap();
        let ibps = directory.path().join("3L/ibps").canonicalize().unwrap();
        let root = data.directory_root_for_ibps(3, &ibps).unwrap();
        #[cfg(unix)]
        let root_manifest = fs::read(root.join("manifest.json")).unwrap();
        assert_eq!(root, directory.path().canonicalize().unwrap());
        assert!(
            data.directory_root_for_ibps(3, &directory.path().join("1L/masters"))
                .is_none()
        );
        assert!(
            RustRedData::vendored()
                .unwrap()
                .directory_root_for_ibps(3, &ibps)
                .is_none()
        );
        fs::remove_file(root.join("manifest.json")).unwrap();
        assert_eq!(data.directory_root_for_ibps(3, &ibps), Some(root.clone()));
        assert!(data.matches_directory(&root, 3).is_err());
        #[cfg(unix)]
        {
            fs::write(root.join("manifest.json"), &root_manifest).unwrap();
            let outside = tempfile::tempdir().unwrap();
            fs::rename(&ibps, directory.path().join("3L/original-ibps")).unwrap();
            std::os::unix::fs::symlink(outside.path(), &ibps).unwrap();
            assert_eq!(
                RustRedData::release_root(&ibps).unwrap(),
                Some(root.clone())
            );
            assert_eq!(data.directory_root_for_ibps(3, &ibps), Some(root.clone()));
            let parent_alias = directory.path().join("three-loop-alias");
            std::os::unix::fs::symlink(ibps.parent().unwrap(), &parent_alias).unwrap();
            let relative_terminal = parent_alias.join("ibps");
            assert_eq!(
                data.directory_root_for_ibps(3, &relative_terminal),
                Some(root.clone())
            );
            assert!(
                data.directory_root_for_ibps(3, &ibps.canonicalize().unwrap())
                    .is_none()
            );
            assert!(
                data.matches_directory(&root, 3)
                    .unwrap_err()
                    .to_string()
                    .contains("symlink")
            );
            fs::remove_file(root.join("manifest.json")).unwrap();
            assert!(RustRedData::release_root(&ibps).unwrap().is_none());
            assert_eq!(data.directory_root_for_ibps(3, &ibps), Some(root.clone()));
            assert!(data.matches_directory(&root, 3).is_err());
        }
        fs::write(root.join("manifest.json"), b"{broken-json").unwrap();
        assert_eq!(data.directory_root_for_ibps(3, &ibps), Some(root.clone()));
        assert!(data.matches_directory(&root, 3).is_err());
    }

    #[test]
    fn directory_reuse_checks_content_identity_and_rejects_corruption() {
        let directory = vendored_directory();
        let data = RustRedData::from_directory(directory.path(), "latest", 3).unwrap();
        let mut engine = Vakint::new().unwrap();
        engine.rustred_data = Some(Arc::clone(&data));
        let application = Arc::clone(&engine.rustred_application);
        assert!(data.matches_directory(directory.path(), 3).unwrap());
        assert!(
            !RustRedData::vendored()
                .unwrap()
                .matches_directory(directory.path(), 3)
                .unwrap()
        );
        let different_directory = tempfile::tempdir().unwrap();
        assert!(
            !data
                .matches_directory(different_directory.path(), 3)
                .unwrap()
        );

        let coverage_path = directory
            .path()
            .join("1L")
            .join(&data.loops[&1].manifest.coverage);
        let coverage = fs::read(&coverage_path).unwrap();
        fs::write(&coverage_path, b"corrupt payload").unwrap();
        assert!(data.matches_directory(directory.path(), 3).is_err());
        assert!(engine.load_external_data(directory.path(), 3).is_err());
        assert!(Arc::ptr_eq(&data, &engine.rustred_data().unwrap()));
        assert!(Arc::ptr_eq(&application, &engine.rustred_application));
        fs::write(&coverage_path, &coverage).unwrap();
        assert!(data.matches_directory(directory.path(), 3).unwrap());
        #[cfg(unix)]
        {
            let outside = tempfile::tempdir().unwrap();
            let outside_path = outside.path().join("coverage.json");
            fs::write(&outside_path, &coverage).unwrap();
            fs::remove_file(&coverage_path).unwrap();
            std::os::unix::fs::symlink(&outside_path, &coverage_path).unwrap();
            assert!(data.matches_directory(directory.path(), 3).is_err());
            fs::remove_file(&coverage_path).unwrap();
            fs::write(&coverage_path, &coverage).unwrap();
        }

        let manifest_path = directory.path().join("1L/manifest.json");
        let mut manifest = fs::read(&manifest_path).unwrap();
        manifest.push(b'\n');
        fs::write(&manifest_path, &manifest).unwrap();
        let release_path = directory.path().join("manifest.json");
        let mut release: ReleaseManifest =
            serde_json::from_slice(&fs::read(&release_path).unwrap()).unwrap();
        release
            .loop_packs
            .iter_mut()
            .find(|pack| pack.loop_count == 1)
            .unwrap()
            .manifest_sha256 = format!("{:x}", Sha256::digest(&manifest));
        fs::write(&release_path, serde_json::to_vec(&release).unwrap()).unwrap();
        // A valid new raw manifest is a different snapshot even when its parsed
        // mathematical payload happens to be unchanged.
        assert!(!data.matches_directory(directory.path(), 3).unwrap());

        let mut overridden = (*data).clone();
        let mut pack = (*overridden.loops[&1]).clone();
        pack.source = Source::Override {
            original: Arc::new(pack.source),
            path: format!("1L/{}", pack.manifest.coverage),
            bytes: coverage.into(),
        };
        overridden.loops.insert(1, Arc::new(pack));
        assert!(!overridden.matches_directory(directory.path(), 3).unwrap());
    }

    #[test]
    fn failed_vendored_initialization_remains_retryable_and_warm_hits_check_resources() {
        let cell = OnceCell::new();
        let calls = AtomicUsize::new(0);
        let budget = ResourceBudget::with_memory_monitor(
            ResourceLimits {
                max_process_rss_bytes: Some(1),
                ..Default::default()
            },
            move || {
                Ok(if calls.fetch_add(1, Ordering::Relaxed) == 0 {
                    0
                } else {
                    2
                })
            },
        );
        assert!(matches!(
            budget.run(|| RustRedData::initialize_vendored(&cell)),
            Err(RustRedEvaluationError::ResourceLimit(
                ResourceLimitError::Memory { .. }
            ))
        ));
        assert!(cell.get().is_none());

        let first = RustRedData::initialize_vendored(&cell).unwrap();
        let second = RustRedData::initialize_vendored(&cell).unwrap();
        assert!(Arc::ptr_eq(&first, &second));
        assert_eq!(first.loops.keys().copied().collect::<Vec<_>>(), [1, 2, 3]);

        let expired = ResourceBudget::new(ResourceLimits {
            max_elapsed: Some(std::time::Duration::ZERO),
            ..Default::default()
        });
        assert!(matches!(
            expired.run(|| RustRedData::initialize_vendored(&cell)),
            Err(RustRedEvaluationError::ResourceLimit(
                ResourceLimitError::Elapsed { .. }
            ))
        ));
        assert!(Arc::ptr_eq(cell.get().unwrap(), &first));
    }

    #[test]
    fn finite_constant_payloads_are_validated_and_participate_in_snapshot_identity() {
        let original = RustRedData::vendored().unwrap();
        let valid = serde_json::json!({
            "symbol": "vakint::K5Moment(1)", "value": "1.25",
            "significant_digits": 30, "absolute_error": "1e-31", "error_quality": "bounded",
            "definition": "certified test moment", "provenance": {"certificate": "test-proof"}
        });
        let load = |rows: Vec<serde_json::Value>, tamper: bool| {
            let bytes = serde_json::to_vec(&rows).unwrap();
            let digest = format!("{:x}", Sha256::digest(&bytes));
            let mut pack = (*original.loops[&1]).clone();
            pack.manifest.constant_bindings = Some(FileReference {
                path: "constants.json".into(),
                sha256: if tamper {
                    "0".repeat(64)
                } else {
                    digest.clone()
                },
            });
            pack.manifest.files.insert(
                "constants.json".into(),
                FileDigest {
                    sha256: digest,
                    bytes: bytes.len() as u64,
                },
            );
            pack.source = Source::Override {
                original: Arc::new(pack.source),
                path: "1L/constants.json".into(),
                bytes: bytes.into(),
            };
            super::super::masters::MasterCatalog::load(
                &BTreeMap::from([(1, Arc::new(pack))]),
                "test-constants",
            )
        };
        let first = load(vec![valid.clone()], false).unwrap();
        let symbol = vakint_parse!("K5Moment(1)").unwrap();
        assert_eq!(first.constants[&symbol].significant_digits, 30);
        let mut changed = valid.clone();
        changed["value"] = "1.5".into();
        let second = load(vec![changed], false).unwrap();
        assert_ne!(
            first.coefficient_snapshot_tag(),
            second.coefficient_snapshot_tag()
        );
        let retained = first.prepare_evaluation(symbol).unwrap().expression;
        assert!(retained.contains_symbol(crate::vakint_symbol!("RustRedConstant")));
        assert!(
            second
                .prepare_evaluation(retained)
                .unwrap_err()
                .to_string()
                .contains("another data snapshot")
        );
        assert!(load(vec![valid.clone()], true).is_err());
        assert!(load(vec![valid.clone(), valid.clone()], false).is_err());
        for (field, value) in [
            ("significant_digits", serde_json::json!(0)),
            ("absolute_error", serde_json::json!("-1")),
            ("value", serde_json::json!("NaN")),
            ("definition", serde_json::json!("")),
            ("provenance", serde_json::json!({})),
            ("symbol", serde_json::json!("z3")),
            ("symbol", serde_json::json!("PR4fin")),
            ("symbol", serde_json::json!("ep")),
            ("symbol", serde_json::json!("p(1)")),
            ("symbol", serde_json::json!("NumericalSource()")),
            ("symbol", serde_json::json!("symbolica::log(2)")),
        ] {
            let mut invalid = valid.clone();
            invalid[field] = value;
            assert!(load(vec![invalid], false).is_err(), "{field}");
        }
    }

    #[test]
    fn finite_constant_symbolic_definitions_are_validated_and_checked_against_metadata() {
        let original = RustRedData::vendored().unwrap();
        let load = |rows: Vec<serde_json::Value>| {
            let bytes = serde_json::to_vec(&rows).unwrap();
            let digest = format!("{:x}", Sha256::digest(&bytes));
            let mut pack = (*original.loops[&1]).clone();
            pack.manifest.constant_bindings = Some(FileReference {
                path: "constants.json".into(),
                sha256: digest.clone(),
            });
            pack.manifest.files.insert(
                "constants.json".into(),
                FileDigest {
                    sha256: digest,
                    bytes: bytes.len() as u64,
                },
            );
            pack.source = Source::Override {
                original: Arc::new(pack.source),
                path: "1L/constants.json".into(),
                bytes: bytes.into(),
            };
            super::super::masters::MasterCatalog::load(
                &BTreeMap::from([(1, Arc::new(pack))]),
                "test-definitions",
            )
        };
        let record = |symbol: &str, definition: Option<&str>| {
            let mut value = serde_json::json!({
                "symbol": symbol, "value": "1.25",
                "significant_digits": 30, "absolute_error": "1e-31", "error_quality": "bounded",
                "definition": "certified test constant", "provenance": {"certificate": "test-proof"}
            });
            if let Some(definition) = definition {
                value["symbolic_definition"] = definition.into();
            }
            value
        };
        let moment = vakint_parse!("K5Moment(1)").unwrap();
        let expected = crate::inspection::definitions::external_fallback(
            &moment,
            &serde_json::Value::Null,
            &[],
        )
        .unwrap()
        .unwrap();

        // Absent: the legacy reconstruction applies. Present: it must agree.
        let absent = load(vec![record("vakint::K5Moment(1)", None)]).unwrap();
        assert_eq!(absent.constant_definitions[&moment], expected);
        let text = expected.to_canonical_string();
        let present = load(vec![record("vakint::K5Moment(1)", Some(&text))]).unwrap();
        assert_eq!(present.constant_definitions[&moment], expected);
        // The legacy reconstruction is recorded at load and used when the
        // definition is asked for.
        assert!(absent.legacy_constant_definitions.contains(&moment));
        assert!(present.legacy_constant_definitions.is_empty());
        assert_eq!(
            absent.constant_definition(moment.as_view()).unwrap(),
            expected
        );
        assert_eq!(
            present.constant_definition(moment.as_view()).unwrap(),
            expected
        );
        assert_ne!(
            absent.coefficient_snapshot_tag(),
            present.coefficient_snapshot_tag()
        );

        // A new name without metadata is defined only by its record.
        let custom = "vakint::Integral(vakint::t^2,vakint::Interval(vakint::t,0,1))";
        let catalog = load(vec![record("vakint::new_period", Some(custom))]).unwrap();
        assert_eq!(
            catalog.constant_definitions[&vakint_parse!("new_period").unwrap()],
            vakint_parse!(custom).unwrap()
        );
        let undefined = load(vec![record("vakint::new_period", None)]).unwrap();
        assert!(undefined.constant_definitions.is_empty());

        for (symbol, definition, reason) in [
            ("vakint::new_period", "vakint::Integral(", "unparseable"),
            (
                "vakint::new_period",
                "vakint::Integral(vakint::t*vakint::mass,vakint::Interval(vakint::t,0,1))",
                "free symbol",
            ),
            (
                "vakint::new_period",
                "vakint::Integral(vakint::K5Moment(1),vakint::Interval(vakint::t,0,1))",
                "not admitted",
            ),
            ("vakint::new_period", "2.5`30", "exact"),
            // An explicit definition never refers to another named constant.
            (
                "vakint::new_period",
                "4/27*3^(1/2)*vakint::cl2",
                "must not reference another named constant",
            ),
            (
                "vakint::new_period",
                "vakint::Integral(symbolica::zeta(3)*vakint::t,vakint::Interval(vakint::t,0,1))",
                "must not reference another named constant",
            ),
            (
                "vakint::new_period",
                "vakint::SeriesCoefficient(vakint::HR(1,0,vakint::om1)*vakint::ep,vakint::ep,0,1)",
                "must not reference another named constant",
            ),
            // Built-in constants cannot be redefined by data.
            (
                "vakint::D6bar1",
                "vakint::Integral(vakint::t^2,vakint::Interval(vakint::t,0,1))",
                "invalid finite constant identity",
            ),
            (
                "vakint::cl4",
                "vakint::Integral(vakint::t^2,vakint::Interval(vakint::t,0,1))",
                "invalid finite constant identity",
            ),
            (
                "vakint::s6",
                "vakint::Integral(vakint::t^2,vakint::Interval(vakint::t,0,1))",
                "invalid finite constant identity",
            ),
            (
                "vakint::K5Moment(1)",
                "vakint::Integral(vakint::t^3*symbolica::bessel_k(0,vakint::t)^5,vakint::Interval(vakint::t,0,∞))",
                "contradicts",
            ),
        ] {
            let error = load(vec![record(symbol, Some(definition))])
                .unwrap_err()
                .to_string();
            assert!(error.contains(reason), "{definition}: {error}");
        }
        let mut contradicting = record("vakint::K5Moment(1)", None);
        contradicting["provenance"]["definition_metadata"] = serde_json::json!({"power": 3});
        assert!(
            load(vec![contradicting])
                .unwrap_err()
                .to_string()
                .contains("inconsistent definition metadata")
        );
        let reserved = record("vakint::Integral(1)", None);
        assert!(load(vec![reserved]).is_err());
    }

    /// Every vendored DOT payload, master and family graphs alike, names the
    /// structural fingerprint that the pinned FeynKit computes for its loop's
    /// model and reads back through FeynKit's authenticated DOT import.
    #[test]
    fn vendored_graphs_carry_their_model_structure_fingerprint() {
        let engine = Vakint::new().unwrap();
        let data = engine.rustred_data().unwrap();
        let text = |loop_data: &LoopData, path: &str| {
            String::from_utf8(loop_data.read(path).unwrap()).unwrap()
        };
        let (mut masters, mut graphs) = (0, 0);
        let mut mismatches = Vec::new();
        for (loops, loop_data) in &data.loops {
            let models = loop_data
                .manifest
                .masters
                .iter()
                .map(|metadata| metadata["model"].as_str().unwrap())
                .collect::<std::collections::BTreeSet<_>>();
            assert_eq!(models.len(), 1, "{loops}L masters share one model");
            let model = *models.first().unwrap();
            let model = std::sync::Arc::new(
                feynkit_model::Model::from_json(&text(loop_data, model)).unwrap(),
            );
            let fingerprint = model.structure_fingerprint().to_string();
            let dots = loop_data
                .manifest
                .files
                .keys()
                .filter(|path| path.ends_with(".dot"))
                .collect::<std::collections::BTreeSet<_>>();
            for metadata in &loop_data.manifest.masters {
                let graph = metadata["files"]["graph.dot"]["path"].as_str().unwrap();
                assert!(dots.contains(&graph.to_owned()), "{loops}L {graph}");
                masters += 1;
            }
            for family in &loop_data.manifest.families {
                let graph = family["graph"].as_str().unwrap();
                assert!(dots.contains(&graph.to_owned()), "{loops}L {graph}");
            }
            for graph in dots {
                graphs += 1;
                let payload = text(loop_data, graph);
                if payload.matches("model_fingerprint").count() != 1
                    || payload.matches(&fingerprint).count() != 1
                {
                    mismatches.push(format!("{loops}L {graph}: {fingerprint}"));
                }
                if let Err(error) = feynkit_graph::FeynmanDiagram::from_dot(model.clone(), &payload)
                {
                    mismatches.push(format!("{loops}L {graph}: {error}"));
                }
            }
        }
        assert_eq!(masters, 41, "the vendored one- to three-loop masters");
        assert_eq!(graphs, 44, "41 master and 3 family graphs");
        assert!(mismatches.is_empty(), "{mismatches:#?}");
    }

    #[test]
    fn vendored_master_inspection_returns_native_graph_and_all_orders() {
        let engine = Vakint::new().unwrap();
        let data = engine.rustred_data().unwrap();
        let metadata = &data.loops[&1].manifest.masters[0];
        let symbol = metadata["master_id"].as_str().unwrap().parse().unwrap();
        let master = engine.get_master(&symbol, 20).unwrap();
        assert_eq!(master.loop_count(), 1);
        // Every Laurent order the vendored manifest lists for the tadpole: -1..4
        // up to data v0.2.0, -1..5 from v0.2.1 on (read off the snapshot, so
        // re-vendoring a release needs no test change). The orders are
        // contiguous from the leading pole and cover at least those of v0.2.0.
        let listed: Vec<i64> =
            serde_json::from_value(metadata["available_epsilon_powers"].clone()).unwrap();
        assert!(
            listed.starts_with(&[-1, 0, 1, 2, 3, 4])
                && listed.windows(2).all(|pair| pair[1] == pair[0] + 1),
            "vendored tadpole orders {listed:?}"
        );
        assert_eq!(
            metadata["epsilon_range"],
            serde_json::json!([listed[0], *listed.last().unwrap()])
        );
        assert_eq!(
            master.coefficients().keys().copied().collect::<Vec<_>>(),
            listed
        );
        assert_eq!(master.requested_decimal_precision(), 20);
        master.graph().validate().unwrap();
        let dot = master.graph().to_dot().unwrap();
        assert!(dot.contains("loop_momentum_edges = \"0\""), "{dot}");
        let restored =
            feynkit_graph::FeynmanDiagram::from_dot(master.graph().model_arc(), &dot).unwrap();
        assert_eq!(restored.to_dot().unwrap(), dot);
        assert!(master.coefficients().values().all(|coefficient| matches!(
            coefficient.symbolic_expression(),
            crate::inspection::MasterSymbolicExpression::Expression(_)
        )));
    }

    #[test]
    #[ignore = "needs VAKINT_TEST_EXTERNAL_DATA (external 4L/5L data)"]
    fn external_inspection_preserves_dots_and_uncomputed_numerators() {
        Vakint::initialize_vakint_symbols();
        let source = Source::Directory(super::super::test_data::external_path_through(5));
        let release: ReleaseManifest =
            serde_json::from_slice(&source.read_manifest("manifest.json").unwrap()).unwrap();
        // Graph lookup does not need to construct a reduction application or
        // attach its caches. Authenticate the same pack boundary directly.
        for (loop_count, name) in [(4, "P9"), (5, "P1")] {
            let pack = release
                .loop_packs
                .iter()
                .find(|pack| pack.loop_count == loop_count)
                .unwrap();
            let data = Arc::new(LoopData::load(source.clone(), pack, &release.version).unwrap());
            let metadata = data
                .manifest
                .masters
                .iter()
                .find(|master| master["name"] == name)
                .unwrap();
            let symbol = metadata["master_id"].as_str().unwrap().parse().unwrap();
            let catalog = Arc::new(
                super::super::masters::MasterCatalog::load(
                    &BTreeMap::from([(loop_count, Arc::clone(&data))]),
                    &release.version,
                )
                .unwrap(),
            );
            let master = catalog.get_master(symbol, 16).unwrap();
            master.graph().validate().unwrap();
            let dot = master.graph().to_dot().unwrap();
            let restored =
                feynkit_graph::FeynmanDiagram::from_dot(master.graph().model_arc(), &dot).unwrap();
            assert_eq!(restored.to_dot().unwrap(), dot);
            if loop_count == 4 {
                assert!(master.is_computed());
            } else {
                assert!(!master.graph().numerator().unwrap().expression().is_one());
                // Up to v0.2.0 the five-loop masters are uncomputed terminals; from
                // v0.2.1 on the manifest entry lists the master's Laurent orders.
                // Either way the inspected master carries exactly the orders its
                // loaded manifest entry lists.
                let listed: Vec<i64> = metadata["available_epsilon_powers"]
                    .as_array()
                    .map_or_else(Vec::new, |orders| {
                        orders.iter().map(|order| order.as_i64().unwrap()).collect()
                    });
                let computed = !listed.is_empty();
                assert_eq!(master.is_computed(), computed);
                assert_eq!(master.coefficients().is_empty(), !computed);
                assert_eq!(
                    master.coefficients().keys().copied().collect::<Vec<_>>(),
                    listed
                );
                #[cfg(feature = "feynkit-ingress")]
                {
                    let dimension = symbolica::atom::Atom::var(feynkit_graph::symbols::dimension());
                    let kinematics =
                        feynkit_kinematics::Kinematics::in_dimension(&dimension).unwrap();
                    let family = master.graph().integral_family(&kinematics, &[]).unwrap();
                    let integral = crate::VakintExpression::from_diagram(
                        master.graph(),
                        &family,
                        master.graph().numerator().unwrap().expression(),
                        &crate::diagram_integral::DiagramIntegralOptions::default(),
                    )
                    .unwrap();
                    let integral = symbolica::atom::Atom::from(integral);
                    assert!(!integral.is_zero());
                    assert!(integral.get_all_symbols(true).iter().all(|symbol| {
                        !symbol.get_name().starts_with("spenso::")
                            && symbol != &feynkit_kinematics::symbols::loop_momentum()
                            && symbol != &feynkit_kinematics::symbols::external_momentum()
                    }));
                }
            }
        }
    }

    #[test]
    #[ignore = "requires an authenticated 5L external-data pack; no IBP application is loaded"]
    fn authentic_five_loop_declared_terminals_remain_uncomputed() {
        Vakint::initialize_vakint_symbols();
        let source = Source::Directory(
            super::super::test_data::external_path_through(5)
                .canonicalize()
                .unwrap(),
        );
        let release: ReleaseManifest =
            serde_json::from_slice(&source.read_manifest("manifest.json").unwrap()).unwrap();
        assert_eq!(release.schema, RELEASE_SCHEMA);
        let pack = release
            .loop_packs
            .iter()
            .find(|pack| pack.loop_count == 5)
            .unwrap();
        // Authenticate the real 5L pack and its payloads without constructing
        // an IBP application, attaching caches, or loading lower-loop packs.
        let data = Arc::new(LoopData::load(source, pack, &release.version).unwrap());
        // Every declared terminal is either uncomputed (the 640 terminals of
        // the v0.2.0 release) or a known master with published coefficients.
        assert!(!data.manifest.masters.is_empty());
        for terminal in &data.manifest.masters {
            let uncomputed = terminal["status"] == "not_computed";
            if uncomputed {
                assert_eq!(terminal["kind"], "uncomputed-terminal");
            } else {
                assert_eq!(terminal["status"], "accepted");
                assert_eq!(terminal["kind"], "known-master");
            }
            assert_eq!(
                terminal["coefficients"].as_array().unwrap().is_empty(),
                uncomputed
            );
            assert_eq!(
                terminal["available_epsilon_powers"]
                    .as_array()
                    .unwrap()
                    .is_empty(),
                uncomputed
            );
        }
        // The first uncomputed terminal, else the first declared one; the
        // declared-terminal errors below need an uncomputed terminal.
        let uncomputed = data
            .manifest
            .masters
            .iter()
            .find(|terminal| terminal["status"] == "not_computed");
        let terminal = uncomputed.unwrap_or(&data.manifest.masters[0]);
        let identity = terminal["master_id"].as_str().unwrap();
        let powers: Vec<i64> = serde_json::from_value(terminal["powers"].clone()).unwrap();
        // The signed-index identity encodes the indices (m = minus, p = plus).
        let indices = powers
            .iter()
            .map(|power| {
                if *power < 0 {
                    format!("m{}", -power)
                } else {
                    format!("p{power}")
                }
            })
            .collect::<Vec<_>>()
            .join("_");
        assert!(identity.starts_with("L5_"), "{identity}");
        assert!(identity.ends_with(&format!("_{indices}")), "{identity}");
        let family = data
            .manifest
            .families
            .iter()
            .find(|family| family["sha256"] == terminal["family_sha256"])
            .unwrap();
        let graph = data
            .path(terminal["parent_graph"].as_str().unwrap())
            .unwrap()
            .unwrap();
        assert!(graph.is_file());
        assert_eq!(graph.extension().unwrap(), "dot");
        let loops = BTreeMap::from([(5, Arc::clone(&data))]);
        let catalog = super::super::masters::MasterCatalog::load(&loops, &release.version).unwrap();
        let master = catalog.symbol(family["fingerprint"].as_str().unwrap(), &powers);
        let settings = VakintSettings {
            epsilon_symbol: "ep".into(),
            number_of_terms_in_epsilon_expansion: 6,
            run_time_decimal_precision: 32,
            ..Default::default()
        };
        let retained = catalog
            .finalize(master.clone(), &settings, 5, RustRedMasterMode::Retain)
            .unwrap();
        assert_eq!(retained, master);
        let mut direct_error = String::new();
        let mut retained_error = String::new();
        if uncomputed.is_some() {
            direct_error = catalog
                .finalize(master.clone(), &settings, 5, RustRedMasterMode::Numerical)
                .unwrap_err()
                .to_string();
            let symbolic_error = catalog
                .finalize(master.clone(), &settings, 5, RustRedMasterMode::Symbolic)
                .unwrap_err()
                .to_string();
            retained_error = catalog
                .resolve_numerical(retained, &settings)
                .unwrap_err()
                .to_string();
            for error in [&direct_error, &symbolic_error, &retained_error] {
                assert!(error.contains(identity), "{error}");
                assert!(
                    error.contains("declared terminal has no computed coefficients"),
                    "{error}"
                );
                assert!(error.contains(&release.version), "{error}");
                assert!(error.contains(graph.to_str().unwrap()), "{error}");
                assert!(!error.contains("undeclared residual master"), "{error}");
            }
        }
        // The common-family graph is a powered representative (P640 of the
        // v0.2.0 release), not a certified parent for an arbitrary residual
        // in that family. Reuse the
        // authenticated metadata's maximal-parent references without inferring
        // another routing from positive slots alone.
        let parent_references = data
            .manifest
            .masters
            .iter()
            .map(|master| {
                let relative = master["parent_graph"].as_str().unwrap();
                data.read(relative).unwrap();
                data.path(relative).unwrap().unwrap()
            })
            .collect::<BTreeSet<_>>();
        let expected_parents = [30527, 30699, 31740, 32745]
            .map(|sector| {
                data.path(&format!("graphs/parent-{sector}.dot"))
                    .unwrap()
                    .unwrap()
            })
            .into_iter()
            .collect::<BTreeSet<_>>();
        assert_eq!(parent_references, expected_parents);
        let family_graph = data
            .path(family["graph"].as_str().unwrap())
            .unwrap()
            .unwrap();
        let family_bytes = fs::read(&family_graph).unwrap();
        assert!(data.manifest.masters.iter().any(|declared| {
            data.read(&format!(
                "{}/graph.dot",
                declared["directory"].as_str().unwrap()
            ))
            .unwrap()
                == family_bytes
        }));
        let mut dotted_powers = powers.clone();
        dotted_powers[1] += 1;
        let unknown = catalog.symbol(family["fingerprint"].as_str().unwrap(), &dotted_powers);
        assert!(!catalog.masters.contains_key(&unknown));
        for mode in [RustRedMasterMode::Symbolic, RustRedMasterMode::Numerical] {
            let error = catalog
                .finalize(unknown.clone(), &settings, 5, mode)
                .unwrap_err()
                .to_string();
            assert!(error.contains("undeclared residual master"), "{error}");
            assert!(error.contains("no unique parent inferred"), "{error}");
            for parent in &parent_references {
                assert_eq!(
                    error.matches(parent.to_str().unwrap()).count(),
                    1,
                    "{error}"
                );
            }
            let positions = parent_references
                .iter()
                .map(|parent| error.find(parent.to_str().unwrap()).unwrap())
                .collect::<Vec<_>>();
            assert!(
                positions.windows(2).all(|pair| pair[0] < pair[1]),
                "{error}"
            );
            assert!(!error.contains(family_graph.to_str().unwrap()), "{error}");
            let cancel_unknown =
                vakint_parse!("ep^-2*((1-ep)^-1-1-ep)-(1-ep)^-1").unwrap() * &unknown;
            assert!(
                catalog
                    .finalize(cancel_unknown, &settings, 5, mode)
                    .unwrap()
                    .is_zero()
            );
        }
        // The cancellation is meromorphic and requires exact combination of
        // rational epsilon coefficients before inspecting the unavailable data.
        let prefactor = vakint_parse!("ep^-2*((1-ep)^-1-1-ep)-(1-ep)^-1").unwrap();
        let cancelling = prefactor * master;
        assert!(!cancelling.is_zero());
        assert!(
            catalog
                .finalize(
                    cancelling.clone(),
                    &settings,
                    5,
                    RustRedMasterMode::Numerical
                )
                .unwrap()
                .is_zero()
        );
        assert!(
            catalog
                .resolve_numerical(cancelling, &settings)
                .unwrap()
                .is_zero()
        );
        eprintln!(
            "Authenticated {} declared/uncomputed terminals in {}; selected {identity}, powers {powers:?}, graph {}; Retain and both exact-cancellation routes passed. Direct error: {direct_error}; retained-catalog error: {retained_error}",
            data.manifest.masters.len(),
            release.version,
            graph.display(),
        );
    }

    /// The five-loop part of the scalar memo identity names the package a
    /// request evaluates with before it is loaded: two packages never share
    /// it, switching between them is stable, replacing a package's content
    /// changes it, the worker count does not, and an absent package is an
    /// error rather than an identity without one.
    #[test]
    fn scalar_memo_identity_names_the_requested_unloaded_five_loop_application() {
        let engine = Vakint::new().unwrap();
        let package = |content: &str| {
            let directory = tempfile::tempdir().unwrap();
            fs::write(directory.path().join("application.json"), content).unwrap();
            directory
        };
        let (a, b) = (package(r#"{"package":"a"}"#), package(r#"{"package":"b"}"#));
        let request = |path: &Path, n_cores: usize| VakintSettings {
            rustred_artifact_path: Some(path.to_owned()),
            n_cores,
            ..Default::default()
        };
        let identity = |settings: &VakintSettings| engine.scalar_memo_identity(settings).unwrap();
        let without = identity(&VakintSettings::default());
        let first = identity(&request(a.path(), 1));
        assert_ne!(first, without);
        let second = identity(&request(b.path(), 1));
        assert_ne!(first, second);
        assert_eq!(identity(&request(a.path(), 1)), first);
        assert_eq!(identity(&request(b.path(), 1)), second);
        assert_eq!(identity(&request(a.path(), 4)), first);
        assert_eq!(
            identity(&VakintSettings {
                n_cores: 4,
                ..Default::default()
            }),
            without
        );
        fs::write(a.path().join("application.json"), r#"{"package":"a2"}"#).unwrap();
        let replaced = identity(&request(a.path(), 1));
        assert_ne!(replaced, first);
        assert_ne!(replaced, second);
        assert!(
            engine
                .scalar_memo_identity(&request(&a.path().join("missing"), 1))
                .is_err()
        );
    }
}
