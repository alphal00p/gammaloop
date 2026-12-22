//! Persistent Ordered step cache.
//!
//! RustRed's ordered scheduler expands every operational identity with one
//! checked step: the ordered children with their exact step coefficients, the
//! emitted terminal coefficients and the step's nonzero conditions. That step
//! is a deterministic function of the identity and the immutable program, so
//! RustRed's `OrderedStepCache` records it once and replays it on every later
//! expansion of the same identity. A replayed step is identical to the checked
//! one, so the scheduler performs the same merges, cancellations and guard
//! interning as without a cache, in every weight arithmetic and every scheduler
//! pass. The cache never stores frontier or terminal weights, zero decisions or
//! final answers.
//!
//! Vakint keeps one cache per reduction program (the closed one- to three-loop
//! artifacts, the four four-loop candidate programs and the five-loop saved
//! application). [`OrderedCacheSettings`] selects how evaluations use them:
//! off, read-only or read-write (live population), in memory or backed by a
//! directory, with a resident-byte ceiling and an autosave policy.
//!
//! Validity is decided by versions and cheap identities only, never by digests
//! of engine sources. RustRed's binding stamp covers its cache schema version,
//! its hand-bumped step-semantics version and cheap identity fields (adapter,
//! family fingerprint, coefficient variables, unresolved policy). Vakint adds
//! the identity of the program's rule tables, read from digests the loader has
//! already verified (see [`OrderedCacheProgram::rule_tables`]); no data file is
//! hashed for the cache. External-data checkouts change their tables without
//! changing their release version, so the release version is reported but
//! never part of the key. A cache directory holds one subdirectory per
//! program, rule tables and stamp, `<loops>L-<program>.<tables>.<stamp>`: new
//! rule tables (a data update or a local override) or a RustRed semantics
//! bump use a new subdirectory, and RustRed rejects a file whose stamp
//! differs. A data update that leaves a program's tables unchanged keeps its
//! records.
//!
//! External data may ship the cache of a program in that same layout (see
//! [`super::shipped_cache`]). It is used under the same versioning rule (its
//! stamp and rule tables must be this program's, its files must match the loop
//! manifest's sha256; otherwise one stderr line and a cold program): opened in
//! place, read-only on disk, without a cache directory (and in read-only mode,
//! which never writes), and copied into the program's directory of a
//! read-write cache directory that holds no cache for it yet.
//!
//! The depth-first completed-result caches (prepared bundles, running caches
//! and their transport) were removed together with depth-first reduction: a
//! completed terminal image replaces a frontier key and would skip every
//! grouping and cancellation below it.
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::fs::{self, File};
use std::io::{self, Read};
use std::path::{self, Path, PathBuf};
use std::str::FromStr;
use std::sync::{Arc, Mutex, MutexGuard};
use std::time::Instant;

use rustred::reduction::{OrderedStepCache, OrderedStepCacheBinding, OrderedStepCacheOptions};
use sha2::{Digest, Sha256};
use symbolica::atom::AtomView;

use super::{
    RustRedEvaluationError, RustRedEvaluationOptions, RustRedMasterMode,
    data::RustRedData,
    shipped_cache::{self, ShippedOrderedCache, ShippedOrderedCacheStatus, ShippedOrderedCacheUse},
};
use crate::execution;
use crate::{EvaluationMethod, EvaluationOrder, Vakint, VakintError, VakintSettings};

pub use rustred::reduction::{
    OrderedStepCacheSaveReport as RustRedOrderedStepCacheSaveReport,
    OrderedStepCacheShardStatistics as RustRedOrderedStepCacheShardStatistics,
    OrderedStepCacheStatistics as RustRedOrderedStepCacheStatistics,
};

/// Default ceiling on the estimated resident bytes of each program's Ordered
/// step cache. The complete five-loop zero-momentum and quadratic records are
/// estimated at about 2.5 GB; records beyond the ceiling are recomputed.
pub const DEFAULT_ORDERED_CACHE_MAX_RESIDENT_BYTES: usize = 8 << 30;

/// How evaluations use the Ordered step cache.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum OrderedCacheMode {
    /// No cache: every expanded identity runs its checked step.
    Off,
    /// Replay the records of the cache directory; record nothing new.
    ReadOnly,
    /// Replay existing records and record the step of every other expanded
    /// identity (live population).
    #[default]
    ReadWrite,
}

impl OrderedCacheMode {
    /// The canonical text: `off`, `read-only` or `read-write`.
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Off => "off",
            Self::ReadOnly => "read-only",
            Self::ReadWrite => "read-write",
        }
    }
}

impl fmt::Display for OrderedCacheMode {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

impl FromStr for OrderedCacheMode {
    type Err = VakintError;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value.trim().to_ascii_lowercase().replace('_', "-").as_str() {
            "off" => Ok(Self::Off),
            "read-only" | "readonly" => Ok(Self::ReadOnly),
            "read-write" | "readwrite" => Ok(Self::ReadWrite),
            _ => Err(invalid_setting(format!(
                "unknown Ordered cache mode {value:?}; expected 'off', 'read-only' or 'read-write'"
            ))),
        }
    }
}

/// When recorded steps of a directory-backed read-write cache are written.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum OrderedCacheAutosave {
    /// Only [`Vakint::save_ordered_cache`] writes records.
    Never,
    /// At the end of every public evaluation call that recorded new steps,
    /// including a failed one (its records are valid steps).
    #[default]
    AfterEvaluation,
    /// When the last handle of the engine (all its clones) is dropped.
    OnDrop,
}

impl OrderedCacheAutosave {
    /// The canonical text: `never`, `after-evaluation` or `on-drop`.
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Never => "never",
            Self::AfterEvaluation => "after-evaluation",
            Self::OnDrop => "on-drop",
        }
    }
}

impl fmt::Display for OrderedCacheAutosave {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

impl FromStr for OrderedCacheAutosave {
    type Err = VakintError;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value.trim().to_ascii_lowercase().replace('_', "-").as_str() {
            "never" => Ok(Self::Never),
            "after-evaluation" => Ok(Self::AfterEvaluation),
            "on-drop" => Ok(Self::OnDrop),
            _ => Err(invalid_setting(format!(
                "unknown Ordered cache autosave policy {value:?}; expected 'never', 'after-evaluation' or 'on-drop'"
            ))),
        }
    }
}

/// Use of the persistent Ordered step cache by the evaluations of one engine.
///
/// The default records steps in memory for the lifetime of the engine (and its
/// clones), so later channels and requests replay the steps of earlier ones.
/// With a `directory`, caches are read from it lazily (one shard file at a
/// time) and, in read-write mode, written back according to `autosave`. A
/// directory has a single writer: do not let two engines or processes write
/// the same directory concurrently (records of one of them would be lost,
/// never mixed). Changing these settings between calls reopens the caches;
/// unsaved records of the previous configuration are saved first unless its
/// autosave policy is [`OrderedCacheAutosave::Never`], in which case they are
/// dropped. Caches shipped with the loaded external data seed both the
/// in-memory and the directory-backed caches (see `shipped`). Results never
/// depend on these settings.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct OrderedCacheSettings {
    pub mode: OrderedCacheMode,
    /// Root directory; `None` keeps records in memory only. Read-only mode
    /// replays saved records, so without a directory it replays only the
    /// shipped caches (and uses no cache when there are none).
    pub directory: Option<PathBuf>,
    /// Ceiling on the estimated resident bytes of each program's cache;
    /// records and shards beyond it are not kept (their steps are
    /// recomputed). `None` is bounded only by
    /// [`VakintSettings::rustred_resources`].
    pub max_resident_bytes: Option<usize>,
    pub autosave: OrderedCacheAutosave,
    /// Use the caches the loaded external data ship (default). Without a
    /// `directory` a program's accepted shipped cache is opened in place
    /// (replayed, never written); with one, read-write mode copies it into
    /// the program's directory there if that holds no cache yet, and
    /// read-only mode (which never writes) opens it in place instead. A
    /// shipped cache of another version or rule tables, or with files that
    /// fail the loop manifest's sha256, is reported on stderr and not used.
    /// `false` ignores them (cold preparation of new shipped caches).
    pub shipped: bool,
}

impl Default for OrderedCacheSettings {
    fn default() -> Self {
        Self {
            mode: OrderedCacheMode::ReadWrite,
            directory: None,
            max_resident_bytes: Some(DEFAULT_ORDERED_CACHE_MAX_RESIDENT_BYTES),
            autosave: OrderedCacheAutosave::AfterEvaluation,
            shipped: true,
        }
    }
}

impl OrderedCacheSettings {
    /// No Ordered step cache.
    pub fn off() -> Self {
        Self {
            mode: OrderedCacheMode::Off,
            ..Self::default()
        }
    }

    /// A read-write cache in `directory`, saved after every evaluation.
    pub fn read_write(directory: impl Into<PathBuf>) -> Self {
        Self {
            directory: Some(directory.into()),
            ..Self::default()
        }
    }

    /// Replay the records saved in `directory` without recording new ones.
    pub fn read_only(directory: impl Into<PathBuf>) -> Self {
        Self {
            mode: OrderedCacheMode::ReadOnly,
            directory: Some(directory.into()),
            ..Self::default()
        }
    }
}

/// Counters of one program's attached cache.
#[derive(Clone, Debug, PartialEq)]
pub struct OrderedCacheProgramStatistics {
    pub loop_count: usize,
    /// Program label, e.g. `3L-unit-mass-vacuum-k6` or `4L-four-loop-h`.
    pub program: String,
    /// Version of the data the program was loaded from (file-name safe;
    /// reported only, not part of the cache identity).
    pub data_version: String,
    /// Hexadecimal identity of the program's rule tables (part of the cache
    /// identity, see the module documentation).
    pub rule_tables: String,
    /// Hexadecimal binding stamp of the cache.
    pub stamp: String,
    /// The program's cache directory, if the cache is backed by one.
    pub directory: Option<PathBuf>,
    pub mode: OrderedCacheMode,
    pub autosave: OrderedCacheAutosave,
    /// The cache the data ship for the program and how it was used (`None`:
    /// none shipped, or shipped caches are disabled).
    pub shipped: Option<ShippedOrderedCacheUse>,
    /// Cumulative native counters (hits, misses, inserts, records, bytes,
    /// per-shard states) since the cache was attached.
    pub native: RustRedOrderedStepCacheStatistics,
}

/// Counters of every attached cache of an engine.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct OrderedCacheStatistics {
    /// One entry per attached program cache, sorted by loop count and label.
    pub programs: Vec<OrderedCacheProgramStatistics>,
    pub records: usize,
    pub hits: u64,
    pub misses: u64,
    pub inserts: u64,
    pub resident_bytes: usize,
    pub file_bytes: u64,
    /// The last failed automatic save, if any (automatic saves never fail an
    /// evaluation; an explicit save reports its error).
    pub last_autosave_error: Option<String>,
}

/// Result of one program's save.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrderedCacheProgramSaveReport {
    pub loop_count: usize,
    pub program: String,
    pub native: RustRedOrderedStepCacheSaveReport,
}

/// Result of [`Vakint::save_ordered_cache`]: only directory-backed read-write
/// caches with unsaved records are written.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct OrderedCacheSaveReport {
    pub programs: Vec<OrderedCacheProgramSaveReport>,
    pub shards_written: usize,
    pub records_written: usize,
    pub bytes_written: u64,
}

/// Result of [`Vakint::warm_ordered_cache`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct OrderedCacheWarmReport {
    pub integrals: usize,
    pub seconds: f64,
    /// Replayed and recorded steps of the warming evaluations.
    pub hits: u64,
    pub misses: u64,
    pub inserts: u64,
    /// Present when the warmed caches have a directory.
    pub save: Option<OrderedCacheSaveReport>,
    pub statistics: OrderedCacheStatistics,
}

/// One program whose Ordered steps a cache records.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct OrderedCacheProgram {
    pub loop_count: usize,
    /// File-name safe label, unique per program within a loop count.
    pub label: String,
    /// File-name safe version of the data the program was loaded from
    /// (reported only: checkouts do not bump it when their tables change).
    pub data_version: String,
    /// Identity of the program's rule tables, from digests verified on load:
    /// the sha256 of a closed program's `rules.rrbin`, a digest of the pack
    /// manifest's declared sha256 of a four-loop program's inputs, and the
    /// saved-application identity of a five-loop package (its
    /// `application.json`, which pins every payload, with the pack's families
    /// and masters).
    pub rule_tables: [u8; 32],
    pub binding: OrderedStepCacheBinding,
}

/// Registry key: program label, rule tables and binding stamp.
type ProgramKey = (String, [u8; 32], [u8; 32]);
/// A program key with the sha256 of the loop manifest whose shipped cache
/// was resolved for it and the pack's shipped-cache directory (`None` for
/// data without one): byte-identical data loaded from another directory are
/// verified again and their cache is opened from there.
type ShippedKey = (ProgramKey, String, Option<PathBuf>);

/// The rule-table identity of a program read from several data files: a
/// digest of their paths and declared (verified) sha256 values, in order.
pub(super) fn declared_rule_tables(
    files: impl IntoIterator<Item = (impl AsRef<str>, impl AsRef<str>)>,
) -> [u8; 32] {
    let mut digest = Sha256::new();
    digest.update(b"vakint-ordered-cache-rule-tables-v1\0");
    for (path, sha256) in files {
        for field in [path.as_ref(), sha256.as_ref()] {
            digest.update((field.len() as u64).to_le_bytes());
            digest.update(field.as_bytes());
        }
    }
    digest.finalize().into()
}

/// At most 64 ASCII letters, digits, `-`, `.` and `_` (others become `-`).
fn file_name_safe(text: &str, lowercase: bool) -> String {
    text.chars()
        .map(|character| {
            if character.is_ascii_alphanumeric() || matches!(character, '-' | '.' | '_') {
                if lowercase {
                    character.to_ascii_lowercase()
                } else {
                    character
                }
            } else {
                '-'
            }
        })
        .take(64)
        .collect()
}

impl OrderedCacheProgram {
    pub(crate) fn new(
        loop_count: usize,
        name: &str,
        data_version: &str,
        rule_tables: [u8; 32],
        binding: OrderedStepCacheBinding,
    ) -> Self {
        Self {
            loop_count,
            label: Self::label_for(loop_count, name),
            data_version: file_name_safe(data_version, false),
            rule_tables,
            binding,
        }
    }

    /// The label [`Self::new`] gives the program `name` of `loop_count` loops.
    pub(crate) fn label_for(loop_count: usize, name: &str) -> String {
        format!(
            "{loop_count}L-{}",
            file_name_safe(&name.replace(['.', '_'], "-"), true)
        )
    }

    /// Registry key: one cache per program, rule tables and binding stamp.
    fn key(&self) -> ProgramKey {
        (self.label.clone(), self.rule_tables, self.binding.stamp())
    }
}

/// How a program cache was opened. Changing any of these reopens it.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Configuration {
    directory: Option<PathBuf>,
    /// Without a directory: the accepted shipped cache opened in place.
    seed: Option<PathBuf>,
    populate: bool,
    max_resident_bytes: Option<usize>,
}

#[derive(Clone)]
struct Attached {
    loop_count: usize,
    label: String,
    data_version: String,
    rule_tables: [u8; 32],
    stamp: [u8; 32],
    configuration: Configuration,
    autosave: OrderedCacheAutosave,
    shipped: Option<ShippedOrderedCacheUse>,
    cache: Arc<OrderedStepCache>,
}

impl Attached {
    fn mode(&self) -> OrderedCacheMode {
        if self.configuration.populate {
            OrderedCacheMode::ReadWrite
        } else {
            OrderedCacheMode::ReadOnly
        }
    }

    /// Whether a save would write anything.
    fn has_unsaved_records(&self) -> bool {
        self.configuration.populate
            && self.configuration.directory.is_some()
            && self
                .cache
                .statistics()
                .shards
                .iter()
                .any(|shard| shard.dirty)
    }

    fn save(&self) -> Result<Option<OrderedCacheProgramSaveReport>, RustRedEvaluationError> {
        if !self.has_unsaved_records() {
            return Ok(None);
        }
        let native = self
            .cache
            .save()
            .map_err(|error| ordered_cache_failure(format!("{}: {error}", self.label)))?;
        Ok(Some(OrderedCacheProgramSaveReport {
            loop_count: self.loop_count,
            program: self.label.clone(),
            native,
        }))
    }

    fn statistics(&self) -> OrderedCacheProgramStatistics {
        OrderedCacheProgramStatistics {
            loop_count: self.loop_count,
            program: self.label.clone(),
            data_version: self.data_version.clone(),
            rule_tables: hex(&self.rule_tables),
            stamp: hex(&self.stamp),
            directory: self.configuration.directory.clone(),
            mode: self.mode(),
            autosave: self.autosave,
            shipped: self.shipped.clone(),
            native: self.cache.statistics(),
        }
    }
}

/// The Ordered step caches of one engine, shared by its clones. Caches are
/// keyed by program, rule tables and binding stamp, so one program has one
/// cache.
///
/// The `attached` and `shipped` maps are locked only to read or update them;
/// saves, verifications, installs and opens run outside those locks. Opening
/// (and installing) is serialized by `opening`, so two requests never copy
/// into, or open, the same directory at once.
///
/// RustRed allows one writer per cache directory. Every operation that reads
/// or writes a directory (install, open, save) holds that directory's lock
/// from `directories`, and a save first checks, under that lock, that its
/// handle is still the one attached for its program: a handle replaced by a
/// reopen of the same directory never saves over its successor's manifest
/// and shards. Lock order: `opening`, then a directory lock, then `attached`
/// (held only for a lookup or swap); a directory lock is never taken while
/// `attached` is held, and at most one directory lock is held at a time. A
/// poisoned lock fails the operation with
/// [`RustRedEvaluationError::CacheLockPoisoned`].
#[derive(Default)]
pub(crate) struct OrderedCacheRegistry {
    attached: Mutex<BTreeMap<ProgramKey, Attached>>,
    last_autosave_error: Mutex<Option<String>>,
    /// Verified shipped caches, resolved (and reported) once per program,
    /// loop manifest and data directory. Only verdicts about the data are
    /// kept; a verification stopped by a request's resource limits is not.
    shipped: Mutex<BTreeMap<ShippedKey, ShippedOrderedCache>>,
    /// Held while a cache is saved for replacement, installed and opened.
    opening: Mutex<()>,
    /// The I/O lock of each cache directory, by [`normalized_directory`].
    /// The map itself is locked only to look a lock up.
    directories: Mutex<BTreeMap<PathBuf, Arc<Mutex<()>>>>,
}

/// What a save does with a cache that is still attached.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum AfterSave {
    /// It stays attached.
    Keep,
    /// It is detached (under the directory lock) before it is saved.
    Detach,
}

/// `directory` with its deepest existing ancestor canonicalized, so that the
/// key of a directory is the same before and after it is created and
/// whichever spelling (relative, through symlinks) reaches it.
fn normalized_directory(directory: &Path) -> PathBuf {
    let absolute = path::absolute(directory).unwrap_or_else(|_| directory.to_path_buf());
    let mut existing = absolute.as_path();
    let mut missing = Vec::new();
    loop {
        if let Ok(canonical) = fs::canonicalize(existing) {
            return missing
                .iter()
                .rev()
                .fold(canonical, |path, name| path.join(name));
        }
        match (existing.parent(), existing.file_name()) {
            (Some(parent), Some(name)) => {
                missing.push(name.to_owned());
                existing = parent;
            }
            _ => return absolute,
        }
    }
}

impl fmt::Debug for OrderedCacheRegistry {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut debug = f.debug_struct("OrderedCacheRegistry");
        match self.lock() {
            Ok(attached) => debug.field("attached", &attached.len()),
            Err(error) => debug.field("attached", &error),
        };
        debug.finish()
    }
}

fn lock<T>(mutex: &Mutex<T>) -> Result<MutexGuard<'_, T>, RustRedEvaluationError> {
    mutex
        .lock()
        .map_err(|_| RustRedEvaluationError::CacheLockPoisoned)
}

pub(super) fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}

pub(super) fn ordered_cache_failure(detail: impl Into<String>) -> RustRedEvaluationError {
    RustRedEvaluationError::OrderedStepCache {
        detail: detail.into(),
    }
}

fn invalid_setting(detail: String) -> VakintError {
    ordered_cache_failure(detail).into()
}

#[cfg(test)]
#[path = "ordered_cache_tests.rs"]
mod tests;

impl OrderedCacheRegistry {
    fn lock(
        &self,
    ) -> Result<MutexGuard<'_, BTreeMap<ProgramKey, Attached>>, RustRedEvaluationError> {
        lock(&self.attached)
    }

    /// The I/O lock of `directory` (created on first use). Only the map is
    /// locked here; the caller locks the returned mutex.
    fn directory_lock(&self, directory: &Path) -> Result<Arc<Mutex<()>>, RustRedEvaluationError> {
        let key = normalized_directory(directory);
        Ok(Arc::clone(lock(&self.directories)?.entry(key).or_default()))
    }

    /// Save `snapshot` (taken from `attached` under `key`) when its handle is
    /// still the attached one, under its directory's lock; `None` when it was
    /// replaced, detached or cleared meanwhile, or has nothing to save. With
    /// [`AfterSave::Detach`] it is removed from `attached` before the save.
    fn save_current(
        &self,
        key: &ProgramKey,
        snapshot: &Attached,
        after: AfterSave,
    ) -> Result<Option<OrderedCacheProgramSaveReport>, RustRedEvaluationError> {
        let directory = snapshot
            .configuration
            .directory
            .as_deref()
            .map(|directory| self.directory_lock(directory))
            .transpose()?;
        let _io = directory.as_deref().map(lock).transpose()?;
        {
            let mut attached = self.lock()?;
            let current = attached
                .get(key)
                .is_some_and(|current| Arc::ptr_eq(&current.cache, &snapshot.cache));
            if !current {
                return Ok(None);
            }
            if after == AfterSave::Detach {
                attached.remove(key);
            }
        }
        snapshot.save()
    }

    /// The verified shipped cache of `program` in `data`, resolved once per
    /// program, loop manifest and data directory (a refusal prints its stderr
    /// line once). A verification stopped by the request's resource limits
    /// is that request's error and is not kept: a constrained caller must not
    /// disable a valid shipped cache for every later request of the engine.
    fn shipped(
        &self,
        data: &RustRedData,
        program: &OrderedCacheProgram,
    ) -> Result<ShippedOrderedCache, RustRedEvaluationError> {
        let Some(pack) = data.loops.get(&program.loop_count) else {
            return Ok(ShippedOrderedCache::None);
        };
        let key = (
            program.key(),
            pack.manifest_sha256().to_owned(),
            pack.path(shipped_cache::PACK_DIRECTORY).ok().flatten(),
        );
        if let Some(known) = lock(&self.shipped)?.get(&key) {
            return Ok(known.clone());
        }
        // Verified without the lock; a concurrent first use may verify too,
        // and the first verdict stored is the one every caller keeps.
        let resolved = ShippedOrderedCache::resolve(data, program)?;
        Ok(lock(&self.shipped)?.entry(key).or_insert(resolved).clone())
    }

    /// The program's cache under `settings`, opened (or reopened after a
    /// settings change) on first use. `None` when the cache is off, or
    /// read-only without a directory and without a shipped cache.
    pub(crate) fn cache(
        &self,
        settings: &OrderedCacheSettings,
        program: &OrderedCacheProgram,
        data: Option<&RustRedData>,
    ) -> Result<Option<Arc<OrderedStepCache>>, RustRedEvaluationError> {
        if settings.mode == OrderedCacheMode::Off {
            return Ok(None);
        }
        let shipped = match data {
            Some(data) if settings.shipped => self.shipped(data, program)?,
            _ => ShippedOrderedCache::None,
        };
        let key = program.key();
        let stamp = key.2;
        let mut directory = settings
            .directory
            .as_ref()
            .map(|root| program_directory(root, program, &stamp));
        // An accepted shipped cache is opened in place without a directory,
        // and in read-only mode (which never writes) when the directory holds
        // no cache of the program; read-write copies it into the directory.
        let in_place = directory.as_ref().is_none_or(|directory| {
            settings.mode == OrderedCacheMode::ReadOnly
                && !directory.join(shipped_cache::RUSTRED_MANIFEST).exists()
        });
        let seed = match &shipped {
            ShippedOrderedCache::Accepted(accepted) if in_place => {
                directory = None;
                Some(accepted.source.clone())
            }
            _ => None,
        };
        // Read-only replay needs records saved in a directory or shipped.
        if settings.mode == OrderedCacheMode::ReadOnly && directory.is_none() && seed.is_none() {
            return Ok(None);
        }
        let configuration = Configuration {
            directory,
            seed,
            populate: settings.mode == OrderedCacheMode::ReadWrite,
            max_resident_bytes: settings.max_resident_bytes,
        };
        let reuse = || -> Result<Option<Arc<OrderedStepCache>>, RustRedEvaluationError> {
            let mut attached = self.lock()?;
            Ok(attached
                .get_mut(&key)
                .filter(|current| current.configuration == configuration)
                .map(|current| {
                    current.autosave = settings.autosave;
                    current.data_version.clone_from(&program.data_version);
                    Arc::clone(&current.cache)
                }))
        };
        if let Some(cache) = reuse()? {
            return Ok(Some(cache));
        }
        let _opening = lock(&self.opening)?;
        // Another request may have opened this configuration meanwhile.
        if let Some(cache) = reuse()? {
            return Ok(Some(cache));
        }
        // The replaced cache is saved before its successor opens: both may
        // use the same directory. An automatic save: a failure is reported,
        // not raised.
        let replaced = self.lock()?.get(&key).cloned();
        if let Some(current) = replaced
            && current.autosave != OrderedCacheAutosave::Never
            && let Err(error) = self.save_current(&key, &current, AfterSave::Keep)
        {
            self.autosave_failed(error);
        }
        // Installed into, opened and attached under the directory's lock: a
        // save of the replaced handle either completes before the open or
        // finds it replaced.
        let directory_lock = configuration
            .directory
            .as_deref()
            .map(|directory| self.directory_lock(directory))
            .transpose()?;
        let _io = directory_lock.as_deref().map(lock).transpose()?;
        let options = OrderedStepCacheOptions {
            populate: configuration.populate,
            max_resident_bytes: configuration.max_resident_bytes,
            ..OrderedStepCacheOptions::default()
        };
        let mut shipped_use = match (&shipped, &configuration.directory) {
            (ShippedOrderedCache::None, _) => None,
            (ShippedOrderedCache::Rejected(report), _) => Some(report.clone()),
            (ShippedOrderedCache::Accepted(accepted), Some(directory)) => {
                Some(accepted.install(directory))
            }
            (ShippedOrderedCache::Accepted(accepted), None) => {
                Some(accepted.report(ShippedOrderedCacheStatus::InPlace, None))
            }
        };
        let cache = match (&configuration.directory, &configuration.seed) {
            (Some(directory), _) => {
                OrderedStepCache::open(directory, program.binding.clone(), options).map_err(
                    |error| {
                        ordered_cache_failure(format!(
                            "{}: {error}; remove the directory to rebuild it",
                            program.label
                        ))
                    },
                )?
            }
            // The data are never written: the registry saves only caches
            // with a configured directory.
            (None, Some(seed)) => {
                match OrderedStepCache::open(seed, program.binding.clone(), options) {
                    Ok(cache) => cache,
                    Err(error) => {
                        let detail = error.to_string();
                        eprintln!(
                            "vakint: shipped Ordered step cache {} not used ({detail}); {} runs \
                             without it",
                            seed.display(),
                            program.label
                        );
                        if let Some(report) = &mut shipped_use {
                            report.status = ShippedOrderedCacheStatus::Rejected;
                            report.detail = Some(detail);
                        }
                        OrderedStepCache::in_memory(program.binding.clone(), options)
                    }
                }
            }
            (None, None) => OrderedStepCache::in_memory(program.binding.clone(), options),
        };
        self.lock()?.insert(
            key,
            Attached {
                loop_count: program.loop_count,
                label: program.label.clone(),
                data_version: program.data_version.clone(),
                rule_tables: program.rule_tables,
                stamp,
                configuration,
                autosave: settings.autosave,
                shipped: shipped_use,
                cache: Arc::clone(&cache),
            },
        );
        Ok(Some(cache))
    }

    /// The statistics of every attached cache. A poisoned registry lists no
    /// program and reports the poisoning as `last_autosave_error`.
    pub(crate) fn statistics(&self) -> OrderedCacheStatistics {
        let attached: Vec<Attached> = match self.lock() {
            Ok(attached) => attached.values().cloned().collect(),
            Err(error) => {
                return OrderedCacheStatistics {
                    last_autosave_error: Some(error.to_string()),
                    ..Default::default()
                };
            }
        };
        let mut programs: Vec<_> = attached.iter().map(Attached::statistics).collect();
        programs.sort_by(|left, right| {
            (
                left.loop_count,
                &left.program,
                &left.rule_tables,
                &left.stamp,
            )
                .cmp(&(
                    right.loop_count,
                    &right.program,
                    &right.rule_tables,
                    &right.stamp,
                ))
        });
        let mut statistics = OrderedCacheStatistics {
            last_autosave_error: match lock(&self.last_autosave_error) {
                Ok(last) => last.clone(),
                Err(error) => Some(error.to_string()),
            },
            ..Default::default()
        };
        for program in &programs {
            statistics.records += program.native.records;
            statistics.hits += program.native.hits;
            statistics.misses += program.native.misses;
            statistics.inserts += program.native.inserts;
            statistics.resident_bytes += program.native.resident_bytes;
            statistics.file_bytes += program.native.file_bytes;
        }
        statistics.programs = programs;
        statistics
    }

    /// Save every directory-backed read-write cache with unsaved records
    /// (optionally only those with the given autosave policy).
    fn save(
        &self,
        policy: Option<OrderedCacheAutosave>,
    ) -> Result<OrderedCacheSaveReport, RustRedEvaluationError> {
        // Saved outside the lock; each `Attached` shares its cache's handle.
        let attached: Vec<(ProgramKey, Attached)> = self
            .lock()?
            .iter()
            .filter(|(_, program)| policy.is_none_or(|policy| program.autosave == policy))
            .map(|(key, program)| (key.clone(), program.clone()))
            .collect();
        let mut report = OrderedCacheSaveReport::default();
        for (key, program) in &attached {
            if let Some(saved) = self.save_current(key, program, AfterSave::Keep)? {
                report.shards_written += saved.native.shards_written;
                report.records_written += saved.native.records_written;
                report.bytes_written += saved.native.bytes_written;
                report.programs.push(saved);
            }
        }
        Ok(report)
    }

    /// The automatic save at the end of a public evaluation call. A failure
    /// is logged and kept for the statistics; it never fails the evaluation.
    pub(crate) fn after_evaluation(&self) {
        if let Err(error) = self.save(Some(OrderedCacheAutosave::AfterEvaluation)) {
            self.autosave_failed(error);
        }
    }

    fn autosave_failed(&self, error: RustRedEvaluationError) {
        log::warn!("Vakint could not save its Ordered step cache: {error}");
        match lock(&self.last_autosave_error) {
            Ok(mut last) => *last = Some(error.to_string()),
            Err(poisoned) => log::warn!("Vakint could not record the autosave error: {poisoned}"),
        }
    }

    /// Drop every attached cache and shipped verdict. A poisoned map is
    /// discarded whole (never read) and its poisoning cleared.
    fn clear(&self) {
        fn discard<T: Default>(mutex: &Mutex<T>) {
            match mutex.lock() {
                Ok(mut value) => *value = T::default(),
                Err(poisoned) => {
                    *poisoned.into_inner() = T::default();
                    mutex.clear_poison();
                }
            }
        }
        discard(&self.attached);
        discard(&self.shipped);
    }

    /// Detach the caches of every program not in `programs` (superseded by a
    /// data or five-loop application change), so their resident records are
    /// released. Records of a directory-backed cache are saved first unless
    /// its autosave policy is `Never`; a failed save is reported, not raised.
    ///
    /// `tables` keeps, in addition, every cache with one of these (label,
    /// rule tables): programs not decoded yet, whose binding stamp is fixed
    /// by their (verified) rule bytes.
    pub(crate) fn detach_except(
        &self,
        programs: &[OrderedCacheProgram],
        tables: &[(String, [u8; 32])],
    ) {
        let keep: BTreeSet<ProgramKey> = programs.iter().map(OrderedCacheProgram::key).collect();
        // Caches that are not saved are detached at once; the others are
        // detached and saved under their directory's lock.
        let to_save: Vec<(ProgramKey, Attached)> = {
            let mut attached = match self.lock() {
                Ok(attached) => attached,
                Err(error) => {
                    self.autosave_failed(error);
                    return;
                }
            };
            let superseded: Vec<ProgramKey> = attached
                .keys()
                .filter(|key| {
                    !keep.contains(*key)
                        && !tables
                            .iter()
                            .any(|(label, digest)| key.0 == *label && key.1 == *digest)
                })
                .cloned()
                .collect();
            let mut to_save = Vec::new();
            for key in superseded {
                match attached.get(&key) {
                    Some(program) if program.autosave != OrderedCacheAutosave::Never => {
                        to_save.push((key, program.clone()));
                    }
                    _ => {
                        attached.remove(&key);
                    }
                }
            }
            to_save
        };
        for (key, program) in &to_save {
            if let Err(error) = self.save_current(key, program, AfterSave::Detach) {
                self.autosave_failed(error);
            }
        }
    }
}

impl Drop for OrderedCacheRegistry {
    fn drop(&mut self) {
        // A poisoned registry may hold half-updated state: it is not saved.
        let Ok(attached) = self.attached.get_mut() else {
            log::warn!(
                "Vakint did not save its Ordered step cache on drop: the cache registry lock is \
                 poisoned"
            );
            return;
        };
        for program in attached.values() {
            if program.autosave == OrderedCacheAutosave::Never {
                continue;
            }
            if let Err(error) = program.save() {
                log::warn!("Vakint could not save its Ordered step cache on drop: {error}");
            }
        }
    }
}

/// `<label>.<first 16 hex digits of the rule tables>.<first 16 hex digits of
/// the stamp>`: the program's directory in a cache directory and in a loop
/// pack's shipped `ordered-cache/`.
pub(super) fn program_directory_name(program: &OrderedCacheProgram) -> String {
    format!(
        "{}.{}.{}",
        program.label,
        hex(&program.rule_tables[..8]),
        hex(&program.binding.stamp()[..8])
    )
}

/// `<root>/<label>.<tables>.<stamp>` (see [`program_directory_name`]).
fn program_directory(root: &Path, program: &OrderedCacheProgram, stamp: &[u8; 32]) -> PathBuf {
    debug_assert_eq!(*stamp, program.binding.stamp());
    root.join(program_directory_name(program))
}

impl Vakint {
    /// Attach the Ordered step caches of every loaded program now, as
    /// evaluations would on first use, and return their statistics. Opening
    /// a directory reads and checks only its manifests; shard files are read
    /// at their first lookup. Shipped caches are verified (sha256 of their
    /// files) and, with a cache directory, installed now. A five-loop saved
    /// application is covered once it is loaded. Fails when a directory holds
    /// a cache with another binding (RustRed's stamp check: another cache
    /// schema or step-semantics version, family, variables or policy) or
    /// cannot be read.
    pub fn load_ordered_cache(
        &self,
        settings: &VakintSettings,
    ) -> Result<OrderedCacheStatistics, VakintError> {
        for program in self.ordered_cache_programs()? {
            self.ordered_step_cache(settings, &program)?;
        }
        Ok(self.ordered_cache_statistics())
    }

    /// Write the unsaved records of every directory-backed read-write cache.
    /// Shard files are content-addressed and the manifest is replaced
    /// atomically, so an interrupted save keeps the previous cache valid.
    pub fn save_ordered_cache(&self) -> Result<OrderedCacheSaveReport, VakintError> {
        Ok(self.ordered_cache.save(None)?)
    }

    /// Hits, misses, inserts, records and bytes of every attached cache.
    pub fn ordered_cache_statistics(&self) -> OrderedCacheStatistics {
        self.ordered_cache.statistics()
    }

    /// Detach every cache and drop its resident records. Files are kept; the
    /// next evaluation reopens its directory. Unsaved records are discarded.
    pub fn clear_ordered_cache(&self) {
        self.ordered_cache.clear();
    }

    /// Populate the read-write caches by reducing every integral expression
    /// with RustRed (retained masters; results are discarded), then save
    /// them when they have a directory. Each expression is one evaluation, so
    /// its own cancellations apply. Read-only and disabled cache modes are
    /// treated as read-write here. The first failing evaluation is returned
    /// as an error; records of earlier ones are kept.
    pub fn warm_ordered_cache<'a>(
        &self,
        settings: &VakintSettings,
        integrals: impl IntoIterator<Item = AtomView<'a>>,
    ) -> Result<OrderedCacheWarmReport, VakintError> {
        let started = Instant::now();
        let mut settings = settings.clone();
        settings.ordered_cache.mode = OrderedCacheMode::ReadWrite;
        settings.evaluation_order =
            EvaluationOrder(vec![EvaluationMethod::RustRed(RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Retain,
            })]);
        let before = self.ordered_cache_statistics();
        let mut report = OrderedCacheWarmReport::default();
        for integral in integrals {
            // Only the recorded steps matter; the retained value is dropped.
            drop(self.evaluate_observed(&settings, integral, None, None)?);
            report.integrals += 1;
        }
        report.save = settings
            .ordered_cache
            .directory
            .is_some()
            .then(|| self.save_ordered_cache())
            .transpose()?;
        report.statistics = self.ordered_cache_statistics();
        report.hits = report.statistics.hits.saturating_sub(before.hits);
        report.misses = report.statistics.misses.saturating_sub(before.misses);
        report.inserts = report.statistics.inserts.saturating_sub(before.inserts);
        report.seconds = started.elapsed().as_secs_f64();
        Ok(report)
    }

    /// Run the automatic save after a public evaluation call.
    pub(crate) fn autosave_ordered_cache<T>(&self, result: T) -> T {
        self.ordered_cache.after_evaluation();
        result
    }

    /// The Ordered step cache of one program under these settings.
    pub(crate) fn ordered_step_cache(
        &self,
        settings: &VakintSettings,
        program: &OrderedCacheProgram,
    ) -> Result<Option<Arc<OrderedStepCache>>, RustRedEvaluationError> {
        let data = self.rustred_data().ok();
        self.ordered_cache
            .cache(&settings.ordered_cache, program, data.as_deref())
    }

    /// Detach the caches of programs this engine no longer has, after its
    /// data were replaced. Nothing is detached if the programs cannot be
    /// listed; a poisoned application lock is reported as a warning (the
    /// data are already active, and keeping caches attached is safe).
    ///
    /// Lower-loop programs that were not decoded yet are kept by their
    /// declared rule tables rather than decoded here.
    pub(super) fn detach_superseded_ordered_caches(&self) {
        let Ok(data) = self.rustred_data() else {
            return;
        };
        let mut programs = data.decoded_ordered_cache_programs();
        match self.loaded_application_if_any() {
            Ok(Some(application)) => programs.push(application.ordered_cache_program().clone()),
            Ok(None) => {}
            Err(error) => {
                log::warn!("vakint: Ordered step caches not detached: {error}");
                return;
            }
        }
        self.ordered_cache
            .detach_except(&programs, &data.undecoded_lower_programs());
    }

    /// Every program currently loaded in this engine.
    pub(super) fn ordered_cache_programs(&self) -> Result<Vec<OrderedCacheProgram>, VakintError> {
        let data = self.rustred_data()?;
        let mut programs = data.ordered_cache_programs()?;
        if let Some(application) = self.loaded_application_if_any()? {
            programs.push(application.ordered_cache_program().clone());
        }
        Ok(programs)
    }
}

pub(super) fn operation(error: rustred_app::AppError) -> RustRedEvaluationError {
    RustRedEvaluationError::CacheOperation { source: error }
}

fn failure(error: impl std::fmt::Display) -> VakintError {
    operation(rustred_app::AppError::new(
        rustred_app::AppErrorKind::Input,
        error.to_string(),
    ))
    .into()
}

/// Largest saved-application manifest read, RustRed's own metadata bound.
pub(super) const MAX_APPLICATION_MANIFEST_BYTES: u64 = 16 * 1024 * 1024;

/// Read an `application.json` of at most [`MAX_APPLICATION_MANIFEST_BYTES`],
/// checking for cancellation and limits between chunks.
fn read_application_manifest(path: &Path) -> Result<Vec<u8>, VakintError> {
    const CHUNK: usize = 1 << 20;
    execution::checkpoint()?;
    let mut reader = File::open(path)
        .map_err(failure)?
        .take(MAX_APPLICATION_MANIFEST_BYTES + 1);
    let mut bytes = Vec::new();
    let mut chunk = vec![0; CHUNK];
    loop {
        let read = match reader.read(&mut chunk) {
            Ok(0) => break,
            Ok(read) => read,
            Err(error) if error.kind() == io::ErrorKind::Interrupted => continue,
            Err(error) => return Err(failure(error)),
        };
        bytes.extend_from_slice(&chunk[..read]);
        if bytes.len() as u64 > MAX_APPLICATION_MANIFEST_BYTES {
            return Err(failure(format!(
                "saved-application manifest {} exceeds {MAX_APPLICATION_MANIFEST_BYTES} bytes",
                path.display()
            )));
        }
        execution::checkpoint()?;
    }
    Ok(bytes)
}

/// An application identity deliberately excludes cache inventory, release names
/// and numerical master coefficients: none changes a raw Route/Apply record.
///
/// `path` is a package directory or its `application.json`, of at most
/// [`MAX_APPLICATION_MANIFEST_BYTES`]. The official 5L pack's
/// `application.json` is read through the pack, so it must still have the
/// size and sha256 that the active release recorded: a replaced manifest is
/// an error (one of another size is refused before it is read), never
/// unverified rules evaluated with that release's master catalog. A bare
/// package is identified by its current manifest, so replacing it at the
/// same path yields another identity.
pub(super) fn saved_application_digest(
    data: &RustRedData,
    path: &Path,
) -> Result<[u8; 32], VakintError> {
    let directory = RustRedData::application_directory(path);
    let application = match data.loops.get(&5) {
        Some(pack) if data.directory_root_for_ibps(5, directory).is_some() => {
            pack.read_at_most("ibps/application.json", MAX_APPLICATION_MANIFEST_BYTES)?
        }
        _ if directory.is_dir() => read_application_manifest(&directory.join("application.json"))?,
        _ => read_application_manifest(path)?,
    };
    let mut digest = Sha256::new();
    digest.update(b"vakint-saved-application-cache-v1\0");
    digest.update((application.len() as u64).to_le_bytes());
    digest.update(application);
    if let Some(pack) = data.loops.get(&5) {
        fn field(digest: &mut Sha256, bytes: &[u8]) {
            digest.update((bytes.len() as u64).to_le_bytes());
            digest.update(bytes);
        }
        field(&mut digest, pack.manifest.dimension.as_bytes());
        field(&mut digest, pack.manifest.normalization.as_bytes());
        let mut families = pack
            .manifest
            .families
            .iter()
            .map(|family| {
                family["fingerprint"]
                    .as_str()
                    .ok_or_else(|| failure("family fingerprint is absent"))
            })
            .collect::<Result<Vec<_>, _>>()?;
        families.sort_unstable();
        digest.update((families.len() as u64).to_le_bytes());
        for family in families {
            field(&mut digest, family.as_bytes());
        }
        let mut masters = pack
            .manifest
            .masters
            .iter()
            .map(|master| {
                let family = master["family_sha256"]
                    .as_str()
                    .ok_or_else(|| failure("master family identity is absent"))?;
                let powers = master["powers"]
                    .as_array()
                    .ok_or_else(|| failure("master powers are absent"))?
                    .iter()
                    .map(|power| {
                        power
                            .as_i64()
                            .ok_or_else(|| failure("invalid master power"))
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                Ok((family, powers))
            })
            .collect::<Result<Vec<_>, VakintError>>()?;
        masters.sort_unstable();
        digest.update((masters.len() as u64).to_le_bytes());
        for (family, powers) in masters {
            field(&mut digest, family.as_bytes());
            digest.update((powers.len() as u64).to_le_bytes());
            for power in powers {
                digest.update(power.to_le_bytes());
            }
        }
    }
    Ok(digest.finalize().into())
}
