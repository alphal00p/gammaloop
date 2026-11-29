//! The RustRed p library of one engine (M2 plan, sections 3.1 and 6, M2-V3).
//!
//! An engine reduces p-integrals with ONE RustRed library program whose scope
//! (a range of loop counts) covers the request: one program, one census, one
//! step cache for every loop count of its scope. It comes from, in this order:
//!
//! 1. a library injected into the engine ([`Vakint::inject_p_library`], tests
//!    and callers that build their own program, e.g.
//!    `rustred::propagator::testing::one_loop_reference_library()`), or a
//!    package directory loaded into it ([`Vakint::load_p_library_directory`]);
//!    otherwise the package directory named by the environment variable
//!    [`P_LIBRARY_VARIABLE`] (`VAKINT_P_LIBRARY`, vk5l WP4: the location of
//!    the heavy one-to-five-loop package until it is a downloadable asset,
//!    WP6), loaded without the descent certificate unless
//!    `VAKINT_P_LIBRARY_VERIFY=1` (a verified five-loop load takes about half
//!    an hour); its `p-master-catalogue.json` and `masters/` apply as those
//!    of a package loaded into the engine (`VAKINT_P_MASTER_CATALOGUE` and
//!    `VAKINT_P_MASTERS_DIRECTORY` still win);
//! 2. the external data the engine loaded: a hand-made
//!    `<root>/p/p-library-<a>-<b>/` under the external-data root (the layout
//!    `rustred p-package` writes; loaded with the descent certificate), else
//!    the library the `p_integral/` area of vakint-external-data lists in
//!    `p_integral/manifest.json` `libraries` (M3-V8; adoption, ignored entries
//!    and errors in [`super::p_shipped_cache`]): its files are checked against
//!    their listed sha256 and sizes, and it loads without the certificate like
//!    the built-in library, the bytes pinned by the area manifest (whose own
//!    sha256 the root manifest declares) and certified when `rustred
//!    p-package` wrote them; the shipping tests run the certificate once per
//!    library. A listed library supersedes the built-in one for every loop
//!    count of its scope (one program per engine), said once on stderr when it
//!    is loaded. The external-data root is found only through the vacuum loop
//!    packs the engine loaded (`load_external_data` with at least one loop),
//!    as for the shipped p cache; a p-only root is not discovered;
//! 3. the built-in 1L-3L library embedded from `data/p/` (M2-V4):
//!    `data/p/p-library-1-3/` is the directory `rustred p-package --max-loops 3`
//!    writes, `data/p/manifest.json` (schema [`P_DATA_SCHEMA`]) lists its files
//!    with their sha256 and the library identity. The files are embedded with
//!    the vendored data (`build.rs`) and checked against the manifest before
//!    the library is loaded from memory, once per process.
//!
//! Directory and embedded libraries go through `rustred_app`'s fail-closed
//! loader (`load_p_library`). Every library, injected ones included, is
//! checked once before its first use ([`PLibraryHandle::new`]): the
//! coefficient context `{d}`, one top presentation per vakint family of its
//! scope whose line slots are vakint's canonical lines, and terminals that map
//! onto `1` or a tabulated Forcer master only. Nothing is ever recomputed from
//! a digest; the cache identity is textual ([`p_cache_directory_name`]).
//!
//! RustRed accessors used beyond the frozen `PLibrary` interface (plan
//! section 4): `terminals()` and `basis_map()` (the load-time terminal check).

use std::collections::BTreeMap;
use std::fmt;
use std::fs;
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, PoisonError};

use once_cell::sync::OnceCell;
use rustred::propagator::PresentationId;
use rustred::propagator::library::{PBasis, PLibrary};
use rustred::propagator::presentation::Slot;
use rustred::propagator::tag::GammaTag;
use rustred_app::propagator::loader::read_p_library_manifest;
use rustred_app::propagator::{PLibraryOptions, PLibrarySource, load_p_library};
use serde::{Deserialize, Serialize};
use symbolica::atom::Atom;

use super::RustRedEvaluationError;
use super::cache::OrderedCacheProgram;
use super::data::{checked_bytes, vendored_files};
use super::p_shipped_cache::{self, ListedLibrary};
use crate::Vakint;
use crate::p_integral::{P_FAMILIES, P_INTEGRAL_LOOP_COUNTS, masters, p_residual_symbol, parts};
use crate::utils::vakint_macros::vk_symbol;

/// Directory of the p area under an external-data root.
pub(crate) const P_DATA_DIRECTORY: &str = "p";
/// Prefix of a library directory, `p-library-<a>-<b>` for the scope `a..=b`.
pub(crate) const P_LIBRARY_DIRECTORY_PREFIX: &str = "p-library-";
/// Longest cache directory name: below `NAME_MAX` (255) with a margin.
const MAX_CACHE_DIRECTORY_NAME: usize = 200;
/// Schema of `data/p/manifest.json`, the manifest of the built-in p data.
pub(crate) const P_DATA_SCHEMA: &str = "vakint.p-data.v1";
/// The manifest of a p area, `p/manifest.json` below the data root.
pub(crate) const P_DATA_MANIFEST: &str = "manifest.json";
/// vk5l WP4: the environment variable naming a p package directory (any
/// name, the layout `rustred p-package` or `p5l_library assemble` writes),
/// used ahead of external and built-in data (module documentation).
pub const P_LIBRARY_VARIABLE: &str = "VAKINT_P_LIBRARY";
/// With `1`, the package of [`P_LIBRARY_VARIABLE`] loads with the descent
/// certificate.
pub const P_LIBRARY_VERIFY_VARIABLE: &str = "VAKINT_P_LIBRARY_VERIFY";

fn data_failure(detail: impl fmt::Display) -> RustRedEvaluationError {
    RustRedEvaluationError::ExternalData {
        detail: format!("p library: {detail}"),
    }
}

/// Where an engine's library comes from (reported as the cache's data version).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PLibraryOrigin {
    Injected,
    /// vk5l WP4: a package directory (`load_p_library_directory`,
    /// `VAKINT_P_LIBRARY`).
    Package,
    ExternalData,
    BuiltIn,
}

impl PLibraryOrigin {
    fn as_str(self) -> &'static str {
        match self {
            Self::Injected => "injected",
            Self::Package => "package",
            Self::ExternalData => "external-data",
            Self::BuiltIn => "built-in",
        }
    }

    /// Suffix of the cache directory name: an injected library is any program
    /// a caller built, so its identity (scope and versions) does not tell it
    /// from the shipped library of the same scope; its steps get their own
    /// directory. Shipped (external-data or built-in) libraries of the same
    /// identity are the same program and share one.
    fn cache_suffix(self) -> Option<&'static str> {
        match self {
            Self::Injected => Some("injected"),
            // A package carries its content revision in its identity.
            Self::Package | Self::ExternalData | Self::BuiltIn => None,
        }
    }
}

/// The top presentation of one vakint family in the library.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct PTop {
    pub presentation: PresentationId,
    /// Line slots first (vakint's canonical lines, in order), then ISPs.
    pub line_count: usize,
    pub arity: usize,
}

/// One terminal of [`crate::Vakint::p_terminal_listing`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PTerminalRecord {
    /// RustRed's terminal id (library-local).
    pub id: u32,
    /// The canonical string of the `PResidual(node, k_1, ..)` atom vakint returns.
    pub atom: String,
    /// The boxed node or the owner presentation's family name.
    pub node: String,
    /// The key in the owner presentation's slots.
    pub key: Vec<i64>,
    /// A terminal of a boxed node (an unknown integral).
    pub boxed: bool,
    /// The owner class id in hex (the suffix of the `library.json` class label).
    pub owner_class: String,
    /// The owner's lane (`Custom`, `Triangle`, ...).
    pub lane: String,
    pub presentation: u32,
    pub loops: u8,
    /// The owner presentation's family name.
    pub family: String,
    /// The owner presentation's slots (lines: momentum over `(k_1..k_L, q)`
    /// and eps units; ISPs), in key order.
    pub slots: Vec<String>,
}

/// A checked library and what vakint needs to call it.
pub(crate) struct PLibraryHandle {
    pub library: Arc<PLibrary>,
    pub origin: PLibraryOrigin,
    /// One entry per [`P_FAMILIES`] entry; `None` outside the scope (and for
    /// a five-loop family whose top the library does not hold).
    tops: Vec<Option<PTop>>,
    /// t162-export: the `PResidual(node, k..)` symbol of each residual
    /// terminal met so far (named once, after the reduction that met it).
    residuals: Mutex<BTreeMap<u32, Atom>>,
    /// The library's dimension parameter `d` as an expression.
    pub dimension: Atom,
    /// The step-cache program of this library (one for every loop count).
    pub cache: OrderedCacheProgram,
    /// vk5l WP4: the package's explicit key expressions
    /// (`<package>/relations`), passed to RustRed as a read-only relation root.
    pub(crate) relations_root: Option<PathBuf>,
    /// vk5l WP4: the p master catalogue the package ships next to its
    /// library (`<package>/p-master-catalogue.json`), if any.
    pub(crate) master_catalogue: Option<Arc<crate::p_integral::PMasterCatalogue>>,
    /// lane vk5l-mastermap: the package directory this library was loaded
    /// from (its `masters/` holds the five-loop master basis data), if any.
    pub(crate) package_directory: Option<PathBuf>,
    /// vk5l WP4: split and lowered requests met before
    /// ([`super::p_integral::RequestMemo`]).
    request_memo: Mutex<super::p_integral::RequestMemo>,
    /// lane prune: the zero-sector table of each top presentation the direct
    /// lowering met, or why it has none ([`super::p_zero`]).
    zero_sectors: Mutex<BTreeMap<PresentationId, ZeroOracle>>,
    /// External review 3, finding 4: the content identity of the library
    /// ([`Self::source`]) when it is fixed at construction (shipped data, an
    /// injected library: a token of this injection, or the source its
    /// injector vouched for); `None` for a package (its content digest,
    /// computed once on first use into `source_memo`).
    pub(crate) source_override: Option<String>,
    source_memo: std::sync::OnceLock<Result<String, String>>,
}

/// A token unique to one library injection (process id, time and a counter):
/// captures of an injected library without a vouched source identity are
/// not reusable by any other engine or process (external review 3,
/// finding 4).
fn injection_token() -> String {
    static COUNTER: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |elapsed| elapsed.as_nanos());
    format!(
        "injected:{}:{nanos}:{}",
        std::process::id(),
        COUNTER.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
    )
}

/// `package:<blake3>` over every file of the package `directory` (relative
/// path, length and bytes, in path order; symbolic links followed): the
/// content identity of a package library (external review 3, finding 4).
pub fn p_package_source(directory: &Path) -> Result<String, crate::VakintError> {
    fn walk(
        root: &Path,
        directory: &Path,
        files: &mut Vec<(String, PathBuf)>,
    ) -> std::io::Result<()> {
        for entry in std::fs::read_dir(directory)? {
            let path = entry?.path();
            let metadata = std::fs::metadata(&path)?;
            if metadata.is_dir() {
                walk(root, &path, files)?;
            } else {
                let relative = path
                    .strip_prefix(root)
                    .unwrap_or(&path)
                    .to_string_lossy()
                    .into_owned();
                files.push((relative, path));
            }
        }
        Ok(())
    }
    let failure = |error: std::io::Error| {
        crate::VakintError::from(data_failure(format!(
            "the content digest of the package {}: {error}",
            directory.display()
        )))
    };
    let mut files = Vec::new();
    walk(directory, directory, &mut files).map_err(failure)?;
    files.sort();
    let mut hasher = blake3::Hasher::new();
    for (relative, path) in files {
        // Streamed: a package holds files of several GB.
        let mut file = std::fs::File::open(&path).map_err(failure)?;
        let length = file.metadata().map_err(failure)?.len();
        hasher.update(relative.as_bytes());
        hasher.update(b"\0");
        hasher.update(&length.to_le_bytes());
        let copied = std::io::copy(&mut file, &mut hasher).map_err(failure)?;
        if copied != length {
            return Err(failure(std::io::Error::other(format!(
                "{} changed while it was read",
                path.display()
            ))));
        }
    }
    Ok(format!("package:{}", hasher.finalize().to_hex()))
}

/// lane prune: a top presentation's zero-sector table, or why the oracle is
/// unknown there.
pub(crate) type ZeroOracle = Result<Arc<super::p_zero::ZeroSectors>, &'static str>;

impl fmt::Debug for PLibraryHandle {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("PLibraryHandle")
            .field("scope", &self.library.scope())
            .field("origin", &self.origin)
            .field("cache", &self.cache.label)
            .finish_non_exhaustive()
    }
}

/// `p-library-<a>-<b>_<v>_<v>...`: the cache directory of a library program,
/// a textual rendering of [`PLibrary::identity`] (scope and the value of
/// every `P_*` version constant) followed by RustRed's Ordered step-cache
/// schema and step semantics, each value without its `rustred` prefix, and
/// `_injected` for an injected library ([`PLibraryOrigin::cache_suffix`]). No
/// digest: a version bump names a new directory. Values are made file-name
/// safe; a name longer than 200 bytes is an error (fail closed rather than an
/// unusable path).
pub(crate) fn p_cache_directory_name(
    identity: &str,
    origin: PLibraryOrigin,
) -> Result<String, RustRedEvaluationError> {
    let malformed = || data_failure(format!("unexpected library identity {identity:?}"));
    let rest = identity
        .strip_prefix("p-library:scope=")
        .ok_or_else(malformed)?;
    let (scope, versions) = rest.split_once(':').ok_or_else(malformed)?;
    let mut values = Vec::new();
    for entry in versions.split(',') {
        let (name, value) = entry.split_once('=').ok_or_else(malformed)?;
        if name.is_empty() || value.is_empty() {
            return Err(malformed());
        }
        values.push(value);
    }
    values.push(rustred::reduction::ORDERED_STEP_CACHE_SCHEMA);
    values.push(rustred::reduction::ORDERED_STEP_SEMANTICS);
    values.extend(origin.cache_suffix());
    let safe = |text: &str| -> String {
        let text = text
            .strip_prefix("rustred.")
            .or_else(|| text.strip_prefix("rustred-"))
            .unwrap_or(text);
        text.chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() || matches!(c, '-' | '.') {
                    c
                } else {
                    '-'
                }
            })
            .collect()
    };
    let mut name = format!("{P_LIBRARY_DIRECTORY_PREFIX}{}", safe(scope));
    for value in values {
        name.push('_');
        name.push_str(&safe(value));
    }
    if name.len() > MAX_CACHE_DIRECTORY_NAME {
        return Err(data_failure(format!(
            "the cache directory name of {identity:?} has {} bytes (at most {MAX_CACHE_DIRECTORY_NAME})",
            name.len()
        )));
    }
    Ok(name)
}

impl PLibraryHandle {
    /// Check `library` once for vakint (module documentation).
    pub(crate) fn new(
        library: Arc<PLibrary>,
        origin: PLibraryOrigin,
    ) -> Result<Self, RustRedEvaluationError> {
        // INBOX 311: vakint's RustRed p route switches, before any request
        super::p_route::apply(&library);
        let scope = library.scope();
        let scope_usize = usize::from(*scope.start())..=usize::from(*scope.end());
        if scope.is_empty()
            || !P_INTEGRAL_LOOP_COUNTS.contains(scope_usize.start())
            || !P_INTEGRAL_LOOP_COUNTS.contains(scope_usize.end())
        {
            return Err(data_failure(format!(
                "scope {scope:?} is outside the p-integral loop counts {P_INTEGRAL_LOOP_COUNTS:?}"
            )));
        }
        let context = library.coefficient_context();
        if context.parameter_names() != ["d"] {
            return Err(data_failure(format!(
                "coefficient variables {:?}, expected [\"d\"]",
                context.parameter_names()
            )));
        }
        let dimension = context
            .parameter("d")
            .ok_or_else(|| data_failure("no dimension parameter d"))?
            .to_expression();
        let mut tops = Vec::with_capacity(P_FAMILIES.len());
        for family in &P_FAMILIES {
            if !scope_usize.contains(&family.loops) {
                tops.push(None);
                continue;
            }
            // t162-export: a five-loop package may hold only some of the 64
            // five-loop tops (the campaign assembles them top by top); a
            // missing one is "no family" on request. One to four loops stay
            // complete.
            if family.loops >= 5 && library.top_presentation(family.name).is_none() {
                tops.push(None);
                continue;
            }
            tops.push(Some(Self::check_top(&library, family)?));
        }
        Self::check_terminals(&library)?;
        let identity = library.identity();
        let binding = library
            .step_cache_binding()
            .map_err(RustRedEvaluationError::from_native)?;
        let cache = OrderedCacheProgram::textual(
            *scope.end() as usize,
            &format!(
                "{P_LIBRARY_DIRECTORY_PREFIX}{}-{}",
                scope.start(),
                scope.end()
            ),
            origin.as_str(),
            p_cache_directory_name(&identity, origin)?,
            binding,
        );
        let source_override = match origin {
            PLibraryOrigin::Injected => Some(injection_token()),
            PLibraryOrigin::Package => None,
            PLibraryOrigin::ExternalData | PLibraryOrigin::BuiltIn => {
                Some(format!("shipped:{}:{identity}", origin.as_str()))
            }
        };
        Ok(Self {
            library,
            origin,
            tops,
            residuals: Mutex::new(BTreeMap::new()),
            master_catalogue: None,
            package_directory: None,
            relations_root: None,
            request_memo: Mutex::default(),
            zero_sectors: Mutex::default(),
            dimension,
            cache,
            source_override,
            source_memo: std::sync::OnceLock::new(),
        })
    }

    /// The content identity of this library (external review 3, finding 4):
    /// `shipped:<origin>:<identity>` for the shipped data (whose files are
    /// checked against their recorded digests), [`p_package_source`] of the
    /// package directory (computed once), the source its injector vouched for
    /// ([`crate::Vakint::inject_p_library_with_source`]), or a token of this
    /// injection. Captures, key plans and stage calls compare it with the
    /// engine's.
    pub(crate) fn source(&self) -> Result<String, RustRedEvaluationError> {
        if let Some(source) = &self.source_override {
            return Ok(source.clone());
        }
        self.source_memo
            .get_or_init(|| match &self.package_directory {
                Some(directory) => p_package_source(directory).map_err(|error| error.to_string()),
                None => Err("a package library without its directory".to_owned()),
            })
            .clone()
            .map_err(data_failure)
    }

    /// The top of `family`: a presentation of the family's loop count whose
    /// line slots are vakint's canonical lines (momenta up to an overall sign,
    /// no eps units), followed by ISP slots only.
    fn check_top(
        library: &PLibrary,
        family: &crate::p_integral::PFamilyData,
    ) -> Result<PTop, RustRedEvaluationError> {
        let id = library
            .top_presentation(family.name)
            .ok_or_else(|| data_failure(format!("no top presentation {}", family.name)))?;
        // A top id is one of the library's own presentations (`PLibrary` builds
        // its tops from them).
        check_top_presentation(library.presentation(id), id, family)
    }
}

/// [`PLibraryHandle::check_top`] on one presentation `id` of `family`.
pub(crate) fn check_top_presentation(
    presentation: &rustred::propagator::presentation::Presentation,
    id: PresentationId,
    family: &crate::p_integral::PFamilyData,
) -> Result<PTop, RustRedEvaluationError> {
    let mismatch =
        |detail: String| data_failure(format!("top {} of the library: {detail}", family.name));
    if usize::from(presentation.loops) != family.loops {
        return Err(mismatch(format!("{} loops", presentation.loops)));
    }
    let lines = parts::canonical_lines(family)
        .map_err(|error| mismatch(format!("canonical lines: {error}")))?;
    let arity = presentation.slots.len();
    if arity != lines.len() + family.isps.len() {
        return Err(mismatch(format!(
            "{arity} slots for {} lines and {} ISPs",
            lines.len(),
            family.isps.len()
        )));
    }
    for (index, slot) in presentation.slots.iter().enumerate() {
        match (slot, lines.get(index)) {
            (Slot::Line(line), Some(canonical)) => {
                let mut expected = canonical.loops.clone();
                expected.push(canonical.external);
                let negated = expected.iter().map(|c| -c).collect::<Vec<_>>();
                if line.eps_units != 0 || (line.momentum != expected && line.momentum != negated) {
                    return Err(mismatch(format!(
                        "line slot {} is {:?} (eps units {}), vakint's line is {expected:?}",
                        index + 1,
                        line.momentum,
                        line.eps_units
                    )));
                }
            }
            (Slot::Isp(_), None) => {}
            _ => {
                return Err(mismatch(format!(
                    "slot {} is not a {}",
                    index + 1,
                    if index < lines.len() { "line" } else { "ISP" }
                )));
            }
        }
    }
    Ok(PTop {
        presentation: id,
        line_count: lines.len(),
        arity,
    })
}

impl PLibraryHandle {
    /// Every terminal maps onto `1` or a tabulated Forcer master (convention
    /// C4), except residual terminals that stay symbols `PResidual(node, k..)`
    /// (t162-export): without a basis map, a library whose scope reaches five
    /// loops may end on any residual (no basis map onto masters exists there
    /// yet) and a one- to four-loop library only on the terminals of BOXED
    /// nodes (unknown integrals); any other residual is refused at load.
    fn check_terminals(library: &PLibrary) -> Result<(), RustRedEvaluationError> {
        let names = masters::p_master_names().map_err(|error| data_failure(error.to_string()))?;
        let terminals = library.terminals().len();
        let Some(map) = library.basis_map() else {
            let five = *library.scope().end() >= 5;
            for id in 1..terminals {
                let terminal = rustred::propagator::PTerminalId(
                    u32::try_from(id).map_err(|_| data_failure("terminal index overflow"))?,
                );
                let accepted = if five {
                    matches!(
                        library.terminals()[id],
                        rustred::propagator::library::PTerminal::Residual { .. }
                    )
                } else {
                    library
                        .residual_terminal(terminal)
                        .map_err(RustRedEvaluationError::from_native)?
                        .is_some_and(|residual| residual.boxed)
                };
                if !accepted {
                    return Err(data_failure(format!(
                        "{terminals} terminals but no basis map onto the Forcer masters \
                         (terminal {id} is no boxed-node terminal)"
                    )));
                }
            }
            return Ok(());
        };
        for id in 0..terminals {
            let terminal = rustred::propagator::PTerminalId(
                u32::try_from(id).map_err(|_| data_failure("terminal index overflow"))?,
            );
            let row = map
                .map(terminal, &GammaTag::one())
                .map_err(RustRedEvaluationError::from_native)?;
            if row.is_empty() {
                return Err(data_failure(format!("terminal {id} has no basis row")));
            }
            for term in row {
                match term.basis {
                    PBasis::Unit => {}
                    PBasis::Master(name) if names.contains(&name.as_str()) => {}
                    PBasis::Master(name) => {
                        return Err(RustRedEvaluationError::MasterCapability {
                            detail: format!(
                                "terminal {id} maps onto the p-master {name}, which the vendored \
                                 Forcer Masters.prc does not tabulate"
                            ),
                        });
                    }
                    PBasis::Residual(residual) => {
                        return Err(RustRedEvaluationError::MasterCapability {
                            detail: format!(
                                "terminal {id} maps onto the residual terminal {}",
                                residual.0
                            ),
                        });
                    }
                }
            }
        }
        Ok(())
    }

    pub(crate) fn scope(&self) -> RangeInclusive<u8> {
        self.library.scope()
    }

    /// `PResidual(node, k_1, ..., k_n)` of the residual terminal `terminal`
    /// (t162-export; `node` the boxed node or the owner family, the key in
    /// the owner presentation's slots), named once per terminal.
    pub(crate) fn residual_atom(
        &self,
        terminal: rustred::propagator::PTerminalId,
    ) -> Result<Atom, RustRedEvaluationError> {
        let mut named = self
            .residuals
            .lock()
            .map_err(|_| RustRedEvaluationError::CacheLockPoisoned)?;
        if let Some(atom) = named.get(&terminal.0) {
            return Ok(atom.clone());
        }
        let residual = self
            .library
            .residual_terminal(terminal)
            .map_err(RustRedEvaluationError::from_native)?
            .ok_or_else(|| data_failure(format!("terminal {} is no residual", terminal.0)))?;
        // vk5l WP4 (decision Q9): a key the Retain policy kept instead of
        // refusing it; said once per key, as the vacuum path's retained
        // unresolved masters.
        if let Some(refusal) = &residual.retained {
            log::warn!(
                "RustRed p library: kept PResidual({}, {:?}) unreduced (rustred_p_uncovered = \
                 Retain, master_mode=retain): {refusal}",
                residual.node,
                residual.key.powers()
            );
        }
        let mut builder = symbolica::atom::FunctionBuilder::new(p_residual_symbol())
            .add_arg(Atom::var(vk_symbol!(residual.node.as_str())));
        for &power in residual.key.powers() {
            builder = builder.add_arg(Atom::num(power));
        }
        let atom = builder.finish();
        named.insert(terminal.0, atom.clone());
        Ok(atom)
    }

    /// The request memo of this library.
    pub(crate) fn request_memo(&self) -> std::sync::MutexGuard<'_, super::p_integral::RequestMemo> {
        self.request_memo
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
    }

    /// lane prune: the zero sectors of `top` from the library's census, built
    /// once per presentation ([`super::p_zero::ZeroSectors::from_census`]).
    pub(crate) fn zero_sectors(&self, top: PTop) -> ZeroOracle {
        self.zero_sectors
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .entry(top.presentation)
            .or_insert_with(|| {
                super::p_zero::ZeroSectors::from_census(
                    &self.library,
                    top.presentation,
                    top.line_count,
                )
                .map(Arc::new)
            })
            .clone()
    }

    /// Whether the library holds the top of the [`P_FAMILIES`] entry `family`.
    pub(crate) fn holds(&self, family: usize) -> bool {
        self.tops.get(family).is_some_and(Option::is_some)
    }

    /// The top of the [`P_FAMILIES`] entry `family`.
    pub(crate) fn top(&self, family: usize) -> Result<PTop, RustRedEvaluationError> {
        self.tops.get(family).copied().flatten().ok_or_else(|| {
            RustRedEvaluationError::UnsupportedMatchedFamily {
                // vk5l WP4: a partial five-loop package (assembled top by
                // top) names the tops it holds; the frontend already matched
                // into a held top wherever one contains the sector.
                detail: {
                    let held = P_FAMILIES
                        .iter()
                        .zip(&self.tops)
                        .filter(|(family, top)| family.loops >= 5 && top.is_some())
                        .map(|(family, _)| family.name)
                        .collect::<Vec<_>>();
                    let name = P_FAMILIES.get(family).map_or("?", |family| family.name);
                    if P_FAMILIES.get(family).is_some_and(|family| family.loops >= 5) {
                        format!(
                            "the five-loop top {name} is not in this RustRed p package (scope {:?}; \
                             it holds {} of the 64 five-loop tops: {}), and no top it holds \
                             contains the sector",
                            self.library.scope(),
                            held.len(),
                            held.join(", ")
                        )
                    } else {
                        format!(
                            "the RustRed p library of scope {:?} has no family {name}",
                            self.library.scope()
                        )
                    }
                },
            }
        })
    }
}

/// A library directory under an external-data root.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct PLibraryDirectory {
    /// `<root>/p/p-library-<a>-<b>` or `<root>/p_integral/p-library-<a>-<b>`.
    pub path: PathBuf,
    pub scope: RangeInclusive<u8>,
    /// The `p_integral/manifest.json` entry of a listed library; `None` for a
    /// `p/` directory.
    pub listed: Option<Arc<ListedLibrary>>,
}

impl PLibraryDirectory {
    fn listed(library: ListedLibrary) -> Self {
        Self {
            path: library.path.clone(),
            scope: library.scope.clone(),
            listed: Some(Arc::new(library)),
        }
    }
}

/// `a..=b` of a directory name `p-library-<a>-<b>`.
pub(crate) fn directory_scope(name: &str) -> Option<RangeInclusive<u8>> {
    let (start, end) = name
        .strip_prefix(P_LIBRARY_DIRECTORY_PREFIX)?
        .split_once('-')?;
    let canonical = |text: &str| !text.is_empty() && !text.starts_with('0');
    if !canonical(start) || !canonical(end) {
        return None;
    }
    let (start, end) = (start.parse::<u8>().ok()?, end.parse::<u8>().ok()?);
    (start <= end).then_some(start..=end)
}

/// The library directory of an external-data root: `None` without a `p/`
/// area; an error when the root is missing, `p/` is not a plain directory, or
/// it holds no or several `p-library-<a>-<b>` directories (one engine reduces
/// with one library program).
pub(crate) fn resolve_directory(
    root: &Path,
) -> Result<Option<PLibraryDirectory>, RustRedEvaluationError> {
    if !root.is_dir() {
        return Err(data_failure(format!(
            "external-data root {} is not a directory",
            root.display()
        )));
    }
    let area = root.join(P_DATA_DIRECTORY);
    let metadata = match fs::symlink_metadata(&area) {
        Ok(metadata) => metadata,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(error) => return Err(data_failure(format!("{}: {error}", area.display()))),
    };
    if !metadata.is_dir() {
        return Err(data_failure(format!(
            "{} is not a directory (symlinks are refused)",
            area.display()
        )));
    }
    let mut found = Vec::new();
    for entry in
        fs::read_dir(&area).map_err(|error| data_failure(format!("{}: {error}", area.display())))?
    {
        let entry = entry.map_err(|error| data_failure(format!("{}: {error}", area.display())))?;
        let name = entry.file_name();
        let Some(scope) = name.to_str().and_then(directory_scope) else {
            continue;
        };
        let file_type = entry
            .file_type()
            .map_err(|error| data_failure(format!("{}: {error}", entry.path().display())))?;
        if !file_type.is_dir() {
            return Err(data_failure(format!(
                "{} is not a directory (symlinks are refused)",
                entry.path().display()
            )));
        }
        found.push(PLibraryDirectory {
            path: entry.path(),
            scope,
            listed: None,
        });
    }
    found.sort_by(|a, b| a.path.cmp(&b.path));
    match found.len() {
        0 => Err(data_failure(format!(
            "{} holds no {P_LIBRARY_DIRECTORY_PREFIX}<a>-<b> library directory",
            area.display()
        ))),
        1 => Ok(found.pop()),
        _ => Err(data_failure(format!(
            "{} holds several library directories ({}); one engine uses one library program",
            area.display(),
            found
                .iter()
                .map(|directory| directory.path.display().to_string())
                .collect::<Vec<_>>()
                .join(", ")
        ))),
    }
}

/// Load a library directory through `rustred_app`'s fail-closed loader and
/// check that its scope is the one its name declares. A listed library
/// (module documentation) is first checked file by file against its entry,
/// loads without the descent certificate, must carry the identity its entry
/// records, and says once on stderr that it supersedes the built-in library.
pub(crate) fn load_directory(
    directory: &PLibraryDirectory,
) -> Result<Arc<PLibraryHandle>, RustRedEvaluationError> {
    let located =
        |error: &dyn fmt::Display| data_failure(format!("{}: {error}", directory.path.display()));
    if !directory.path.is_dir() {
        return Err(data_failure(format!(
            "missing library directory {}",
            directory.path.display()
        )));
    }
    if let Some(listed) = &directory.listed {
        p_shipped_cache::verify_listed_files(listed).map_err(|error| located(&error))?;
    }
    let library = load_p_library(
        PLibrarySource::Directory(directory.path.clone()),
        &PLibraryOptions {
            verify_descent: directory.listed.is_none(),
        },
    )
    .map_err(|error| located(&error))?;
    // vk5l WP4: the package directory of RustRed's reproduction commands.
    library.set_source(directory.path.display().to_string());
    if library.scope() != directory.scope {
        return Err(data_failure(format!(
            "{} holds a library of scope {:?}",
            directory.path.display(),
            library.scope()
        )));
    }
    if let Some(listed) = &directory.listed
        && library.identity() != listed.identity
    {
        return Err(located(&format!(
            "the library {:?} is not the one its entry records, {:?}",
            library.identity(),
            listed.identity
        )));
    }
    let mut handle = PLibraryHandle::new(library, PLibraryOrigin::ExternalData)?;
    handle.master_catalogue = package_master_catalogue(&directory.path)?;
    handle.package_directory = Some(directory.path.clone());
    handle.relations_root = package_relations_root(&directory.path);
    let handle = Arc::new(handle);
    if directory.listed.is_some()
        && let Ok(Some((manifest, _))) = built_in_manifest()
    {
        eprintln!(
            "vakint: the RustRed p library {} (listed in {}/manifest.json) supersedes the \
             built-in {}",
            directory.path.display(),
            p_shipped_cache::AREA_DIRECTORY,
            manifest.library
        );
    }
    Ok(handle)
}

/// vk5l WP4: the directory [`P_LIBRARY_VARIABLE`] names, if set and not empty.
fn package_variable() -> Option<PathBuf> {
    std::env::var_os(P_LIBRARY_VARIABLE)
        .filter(|value| !value.is_empty())
        .map(PathBuf::from)
}

/// vk5l WP4: a package directory loaded through RustRed's fail-closed loader
/// (with the descent certificate when `verify`), its source recorded for
/// RustRed's reproduction commands, checked for vakint.
fn load_package(
    directory: &Path,
    verify: bool,
) -> Result<Arc<PLibraryHandle>, RustRedEvaluationError> {
    if !directory.is_dir() {
        return Err(data_failure(format!(
            "the p package directory {} does not exist ({P_LIBRARY_VARIABLE} or \
             load_p_library_directory)",
            directory.display()
        )));
    }
    let library = load_p_library(
        PLibrarySource::Directory(directory.to_owned()),
        &PLibraryOptions {
            verify_descent: verify,
        },
    )
    .map_err(|error| data_failure(format!("{}: {error}", directory.display())))?;
    library.set_source(directory.display().to_string());
    let mut handle = PLibraryHandle::new(library, PLibraryOrigin::Package)?;
    handle.master_catalogue = package_master_catalogue(directory)?;
    handle.package_directory = Some(directory.to_owned());
    handle.relations_root = package_relations_root(directory);
    Ok(Arc::new(handle))
}

/// File name of the p master catalogue a package ships next to its library.
pub const P_MASTER_CATALOGUE_FILE: &str = "p-master-catalogue.json";

/// Environment variable overriding the default five-loop p master
/// catalogue: a file path, or `off` (no catalogue unless one is set).
pub const P_MASTER_CATALOGUE_VARIABLE: &str = "VAKINT_P_MASTER_CATALOGUE";

/// `<directory>/relations` if the package ships explicit key expressions.
fn package_relations_root(directory: &Path) -> Option<PathBuf> {
    let root = directory.join(super::p_relations::P_PACKAGE_RELATIONS_DIRECTORY);
    root.is_dir().then_some(root)
}

/// The catalogue `<directory>/p-master-catalogue.json`, if the package ships one.
fn package_master_catalogue(
    directory: &Path,
) -> Result<Option<Arc<crate::p_integral::PMasterCatalogue>>, RustRedEvaluationError> {
    let path = directory.join(P_MASTER_CATALOGUE_FILE);
    if !path.is_file() {
        return Ok(None);
    }
    crate::p_integral::PMasterCatalogue::load(&path)
        .map(|catalogue| Some(Arc::new(catalogue)))
        .map_err(|error| data_failure(format!("{}: {error}", path.display())))
}

/// vk5l WP4: the built-in five-loop p master catalogue (lane vk5l-mastermap's
/// GGPPSS catalogue v3, `data/p_master/p-master-catalogue-5l.json`: the masters and
/// the map of every residual terminal of the current five-loop packages, in
/// the packages' terminal names and frames), parsed once.
fn built_in_master_catalogue() -> Option<Arc<crate::p_integral::PMasterCatalogue>> {
    static CATALOGUE: std::sync::OnceLock<Option<Arc<crate::p_integral::PMasterCatalogue>>> =
        std::sync::OnceLock::new();
    CATALOGUE
        .get_or_init(|| {
            match crate::p_integral::PMasterCatalogue::from_json(
                "built-in p-master-catalogue-5l.json",
                include_str!("../../data/p_master/p-master-catalogue-5l.json"),
            ) {
                Ok(catalogue) => Some(Arc::new(catalogue)),
                Err(error) => {
                    log::error!(
                        "vakint: the built-in five-loop p master catalogue is invalid: {error}"
                    );
                    None
                }
            }
        })
        .clone()
}

/// The catalogue of [`P_MASTER_CATALOGUE_VARIABLE`]: `Some(None)` for `off`,
/// `None` when unset; a file is read once per path.
fn variable_master_catalogue() -> Option<Option<Arc<crate::p_integral::PMasterCatalogue>>> {
    let value = std::env::var_os(P_MASTER_CATALOGUE_VARIABLE)?;
    if value == "off" {
        return Some(None);
    }
    static LOADED: Mutex<BTreeMap<PathBuf, Arc<crate::p_integral::PMasterCatalogue>>> =
        Mutex::new(BTreeMap::new());
    let path = PathBuf::from(value);
    let mut loaded = LOADED.lock().unwrap_or_else(PoisonError::into_inner);
    if let Some(catalogue) = loaded.get(&path) {
        return Some(Some(Arc::clone(catalogue)));
    }
    match crate::p_integral::PMasterCatalogue::load(&path) {
        Ok(catalogue) => {
            let catalogue = Arc::new(catalogue);
            loaded.insert(path, Arc::clone(&catalogue));
            Some(Some(catalogue))
        }
        Err(error) => {
            log::error!(
                "vakint: {P_MASTER_CATALOGUE_VARIABLE}={}: {error}",
                path.display()
            );
            Some(None)
        }
    }
}

/// Libraries loaded from external-data directories, by directory: loaded once
/// per process, like the vendored data. Failures are not kept.
fn loaded_directories() -> &'static Mutex<BTreeMap<PathBuf, Arc<PLibraryHandle>>> {
    static LOADED: Mutex<BTreeMap<PathBuf, Arc<PLibraryHandle>>> = Mutex::new(BTreeMap::new());
    &LOADED
}

/// Library directories found under external-data roots, by root. Only found
/// directories are kept: a root without a `p/` area costs two `stat` calls
/// per lookup and picks up an area created later.
fn resolved_roots() -> &'static Mutex<BTreeMap<PathBuf, PLibraryDirectory>> {
    static RESOLVED: Mutex<BTreeMap<PathBuf, PLibraryDirectory>> = Mutex::new(BTreeMap::new());
    &RESOLVED
}

/// `data/p/manifest.json` (schema [`P_DATA_SCHEMA`]): the library directory
/// of the built-in p data, its identity and versions (copied from its
/// `library.json`) and every file of the library directory with its sha256.
#[derive(Clone, Debug, PartialEq, Eq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct PDataManifest {
    pub schema: String,
    /// `p-library-<a>-<b>`, the directory below `data/p/`.
    pub library: String,
    /// `PLibrary::identity()` of the shipped program.
    pub identity: String,
    pub versions: BTreeMap<String, String>,
    /// The files of the library directory, by relative path, in path order.
    pub files: Vec<PDataFile>,
}

/// One file of the built-in library directory.
#[derive(Clone, Debug, PartialEq, Eq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct PDataFile {
    /// Relative to the library directory, `/`-separated.
    pub path: String,
    pub sha256: String,
    pub bytes: u64,
}

fn built_in_failure(detail: impl fmt::Display) -> RustRedEvaluationError {
    data_failure(format!("built-in data/p: {detail}"))
}

/// The embedded file `p/<name>` of the vendored data.
fn embedded_p_file(name: &str) -> Option<&'static [u8]> {
    vendored_files()
        .iter()
        .find(|(path, _)| path.strip_prefix("p/") == Some(name))
        .map(|(_, bytes)| *bytes)
}

/// The built-in manifest and its scope: `None` for a build without
/// `data/p/manifest.json`; an error for a manifest that is no valid
/// [`PDataManifest`]. Nothing else is read.
fn built_in_manifest()
-> Result<Option<&'static (PDataManifest, RangeInclusive<u8>)>, RustRedEvaluationError> {
    static MANIFEST: OnceCell<Option<(PDataManifest, RangeInclusive<u8>)>> = OnceCell::new();
    MANIFEST
        .get_or_try_init(|| {
            let Some(bytes) = embedded_p_file(P_DATA_MANIFEST) else {
                return Ok(None);
            };
            let manifest: PDataManifest = serde_json::from_slice(bytes)
                .map_err(|error| built_in_failure(format!("{P_DATA_MANIFEST}: {error}")))?;
            if manifest.schema != P_DATA_SCHEMA {
                return Err(built_in_failure(format!(
                    "{P_DATA_MANIFEST} has the schema {:?}, expected {P_DATA_SCHEMA:?}",
                    manifest.schema
                )));
            }
            let scope = directory_scope(&manifest.library).ok_or_else(|| {
                built_in_failure(format!("the library directory {:?}", manifest.library))
            })?;
            Ok(Some((manifest, scope)))
        })
        .map(Option::as_ref)
}

/// The files of the built-in library directory as a Memory source: exactly
/// the files the manifest lists, each with its recorded size and sha256 (fail
/// closed on a missing, extra or altered file).
fn built_in_files(
    manifest: &PDataManifest,
) -> Result<&'static [(&'static str, &'static [u8])], RustRedEvaluationError> {
    let prefix = format!("p/{}/", manifest.library);
    let mut embedded: BTreeMap<&'static str, &'static [u8]> = BTreeMap::new();
    for (path, bytes) in vendored_files() {
        if let Some(name) = path.strip_prefix(prefix.as_str()) {
            embedded.insert(name, bytes);
        } else if path.starts_with("p/") && *path != format!("p/{P_DATA_MANIFEST}") {
            return Err(built_in_failure(format!(
                "{path} is not part of the library"
            )));
        }
    }
    let mut files = Vec::with_capacity(manifest.files.len());
    for file in &manifest.files {
        let (name, bytes) = embedded
            .remove_entry(file.path.as_str())
            .ok_or_else(|| built_in_failure(format!("missing file {}", file.path)))?;
        if bytes.len() as u64 != file.bytes {
            return Err(built_in_failure(format!(
                "{} has {} bytes, the manifest records {}",
                file.path,
                bytes.len(),
                file.bytes
            )));
        }
        checked_bytes(bytes, &file.sha256)
            .map_err(|error| built_in_failure(format!("{}: {error}", file.path)))?;
        files.push((name, bytes));
    }
    if let Some(extra) = embedded.keys().next() {
        return Err(built_in_failure(format!(
            "{prefix}{extra} is not listed in {P_DATA_MANIFEST}"
        )));
    }
    Ok(Vec::leak(files))
}

/// The loaded built-in library of this process.
fn built_in_cell() -> &'static OnceCell<Arc<PLibraryHandle>> {
    static BUILT_IN: OnceCell<Arc<PLibraryHandle>> = OnceCell::new();
    &BUILT_IN
}

/// The built-in library (module documentation): loaded from memory on first
/// use and shared by every engine of the process. The descent certificate is
/// not re-run: the bytes are those `rustred p-package` certified when it wrote
/// them (it loads its output back with the certificate), pinned here by
/// their sha256, and the shipping tests compare them with the current RustRed
/// assembly. Only a loaded library is kept, so a failure is reported again.
fn built_in() -> Result<Option<Arc<PLibraryHandle>>, RustRedEvaluationError> {
    let Some((manifest, scope)) = built_in_manifest()? else {
        return Ok(None);
    };
    built_in_cell()
        .get_or_try_init(|| {
            let files = built_in_files(manifest)?;
            let library = load_p_library(
                PLibrarySource::Memory(files),
                &PLibraryOptions {
                    verify_descent: false,
                },
            )
            .map_err(|error| built_in_failure(format!("{}: {error}", manifest.library)))?;
            if library.scope() != *scope || library.identity() != manifest.identity {
                return Err(built_in_failure(format!(
                    "{} holds the library {:?}, the manifest records {:?}",
                    manifest.library,
                    library.identity(),
                    manifest.identity
                )));
            }
            PLibraryHandle::new(library, PLibraryOrigin::BuiltIn).map(Arc::new)
        })
        .map(|handle| Some(Arc::clone(handle)))
}

/// What [`Vakint::p_library_scope`] found without loading anything.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum PDataPresence {
    None,
    Scope(RangeInclusive<u8>),
    /// A `p/` area that cannot be resolved, or a listed library of the supported
    /// schema that cannot be used (`p_shipped_cache::listed_library`):
    /// p-integrals fail closed with its error.
    Broken,
}

impl Vakint {
    /// Use `library` for the p-integrals of this engine (and its later clones),
    /// ahead of external and built-in data. The library is checked first
    /// (coefficient context, family tops, terminals). Not part of the API:
    /// tests and M2 consumers inject e.g.
    /// `rustred::propagator::testing::one_loop_reference_library()`.
    #[doc(hidden)]
    pub fn inject_p_library(&mut self, library: Arc<PLibrary>) -> Result<(), crate::VakintError> {
        self.p_library = Some(Arc::new(PLibraryHandle::new(
            library,
            PLibraryOrigin::Injected,
        )?));
        Ok(())
    }

    /// [`Self::inject_p_library`] with the content identity of the library
    /// stated by its caller (external review 3, finding 4): captures made
    /// with it are compatible with every engine whose library has the same
    /// source identity, in any process. For a library loaded from a package
    /// directory, state [`p_package_source`] of that directory (then it is
    /// compatible with an engine that loads the package with
    /// [`Self::load_p_library_directory`] or `VAKINT_P_LIBRARY`). The caller
    /// vouches for the statement; [`Self::inject_p_library`] without one
    /// makes captures that no other engine accepts.
    #[doc(hidden)]
    pub fn inject_p_library_with_source(
        &mut self,
        library: Arc<PLibrary>,
        source: &str,
    ) -> Result<(), crate::VakintError> {
        let mut handle = PLibraryHandle::new(library, PLibraryOrigin::Injected)?;
        handle.source_override = Some(source.to_owned());
        self.p_library = Some(Arc::new(handle));
        Ok(())
    }

    /// vk5l WP4: reduce the p-integrals of this engine (and its later clones)
    /// with the RustRed p package in `directory` (the layout `rustred
    /// p-package` or `p5l_library assemble` writes, e.g. a one-to-five-loop
    /// package), ahead of `VAKINT_P_LIBRARY`, external and built-in data. The
    /// package loads through RustRed's fail-closed loader, with the descent
    /// certificate when `verify` (slow at five loops), and is checked as every
    /// library ([`PLibraryHandle::new`]). Five-loop packages need a vakint
    /// build whose RustRed compiles arity 20 (`docs/p_integrals.md`).
    pub fn load_p_library_directory(
        &mut self,
        directory: impl AsRef<Path>,
        verify: bool,
    ) -> Result<(), crate::VakintError> {
        self.p_library = Some(load_package(directory.as_ref(), verify)?);
        Ok(())
    }

    /// vk5l WP4: finalize five-loop p-integrals with `catalogue` (WP5's p
    /// master catalogue: masters with `known_through`, unknown tails and
    /// digits, residual terminal rows). Without one, five-loop results stay
    /// `PResidual` symbols under `master_mode=retain` and the other modes
    /// refuse them (decision Q3).
    pub fn set_p_master_catalogue(&mut self, catalogue: crate::p_integral::PMasterCatalogue) {
        self.p_master_catalogue = Some(Arc::new(catalogue));
    }

    /// vk5l WP4 (for the p master catalogue): every terminal the engine's p
    /// library can emit, as vakint renders it: the `PResidual(node, k..)`
    /// atom (canonical string), its node, key and owner, and the owner
    /// presentation's family and slots (the frame of the key). Loads the
    /// library like an evaluation; a boxed owner's payload prefix is read to
    /// name its terminals.
    pub fn p_terminal_listing(&self) -> Result<Vec<PTerminalRecord>, crate::VakintError> {
        let handle = self.p_library()?;
        let library = &handle.library;
        let mut records = Vec::new();
        for (index, terminal) in library.terminals().iter().enumerate() {
            let id = rustred::propagator::PTerminalId(index as u32);
            let rustred::propagator::library::PTerminal::Residual { owner, .. } = terminal else {
                continue; // the unit terminal
            };
            let residual = library
                .residual_terminal(id)
                .map_err(RustRedEvaluationError::from_native)?
                .ok_or_else(|| data_failure(format!("terminal {index} is no residual")))?;
            let spec = library
                .owner(*owner)
                .map(|owner| &owner.spec)
                .ok_or_else(|| data_failure(format!("terminal {index} of an unknown owner")))?;
            let presentation = library.presentation(spec.presentation);
            records.push(PTerminalRecord {
                id: index as u32,
                atom: symbolica::atom::AtomCore::to_canonical_string(&handle.residual_atom(id)?),
                node: residual.node.clone(),
                key: residual.key.powers().to_vec(),
                boxed: residual.boxed,
                owner_class: format!("{:016x}", owner.0),
                lane: format!("{:?}", spec.lane),
                presentation: spec.presentation.0,
                loops: presentation.loops,
                family: presentation.family.name().to_owned(),
                slots: presentation
                    .slots
                    .iter()
                    .map(|slot| format!("{slot:?}"))
                    .collect(),
            });
        }
        Ok(records)
    }

    /// vk5l WP4: how the p keys of this process were served, by kind (table
    /// rule steps, explicit key expressions, cached relations, recipe solves,
    /// typed refusals); a reduction call's own counters are in the
    /// diagnostics (`VAKINT_P_PHASES`).
    pub fn p_dispatch_counters(&self) -> super::p_relations::PDispatchCounters {
        super::p_relations::dispatch_counters()
    }

    /// Locations and counters of the RustRed p relation caches of this
    /// process (persistent run-time cache, shipped roots, recipe solves);
    /// [`crate::VakintSettings::rustred_p_relation_cache`].
    pub fn p_relation_cache_statistics(&self) -> super::p_relations::PRelationCacheStatistics {
        super::p_relations::statistics()
    }

    /// lane vk5l-mastermap: the masters directory of this engine's five-loop
    /// package (`<package>/masters`), where the pole-bounded master basis
    /// data lives; `None` without a package directory.
    pub(crate) fn p_masters_directory(&self) -> Option<PathBuf> {
        self.loaded_p_library()
            .and_then(|handle| handle.package_directory.clone())
            .map(|package| crate::p_integral::master_basis::package_masters_directory(&package))
    }

    /// The master basis record of this engine's five-loop p results finalized
    /// with `settings` (result metadata: basis version, sha256 of the masters
    /// manifest, layers, directory; `None` in the original basis). Reads the
    /// basis data only when the pole-bounded basis is selected.
    pub fn p_master_basis_record(
        &self,
        settings: &crate::VakintSettings,
    ) -> Result<Option<crate::p_integral::PMasterBasisRecord>, crate::VakintError> {
        match settings.p_master_basis {
            crate::p_integral::PMasterBasis::Original => Ok(None),
            crate::p_integral::PMasterBasis::PoleBounded => Ok(Some(
                crate::p_integral::master_basis::load(self.p_masters_directory().as_deref())?
                    .record(),
            )),
        }
    }

    /// vk5l WP4: no default five-loop p master catalogue for this engine
    /// (only one set with [`Self::set_p_master_catalogue`]): five-loop results
    /// stay `PResidual` symbols under `master_mode=retain` and the other modes
    /// refuse them.
    pub fn disable_default_p_master_catalogue(&mut self) {
        self.p_master_catalogue_default = false;
    }

    /// The p master catalogue of this engine's five-loop p-integrals: the one
    /// set with [`Self::set_p_master_catalogue`]; else, unless disabled, the
    /// file of `VAKINT_P_MASTER_CATALOGUE` (`off`: none), the catalogue the
    /// loaded package ships (`p-master-catalogue.json`; the package of
    /// [`Self::loaded_p_library`], `VAKINT_P_LIBRARY`'s included), the
    /// built-in one.
    /// The expected but unknown five-loop master coefficients
    /// `UNKNOWN(master, k)` on which `expression` depends after its exact
    /// expansion: `(master id, order k, lowest ε power it enters)` per pair,
    /// empty when none survives. For a caller that evaluates in
    /// `allow_unknown_master_coefficients` mode and decides on ITS final
    /// result (the R* pole projection, the beta-function driver): vakint's own
    /// refusal applies at each evaluate / finalise result, before such
    /// combinations. A surviving ALARM tail (`Oep`) is the error
    /// [`crate::MissingMasterOrders`] here too. `requested_order` only labels
    /// that error.
    pub fn unknown_master_coefficients(
        &self,
        settings: &crate::VakintSettings,
        expression: symbolica::atom::AtomView,
        requested_order: Option<i64>,
    ) -> Result<Vec<crate::UnknownMasterCoefficient>, crate::VakintError> {
        let epsilon = crate::utils::vakint_macros::vk_symbol!(&settings.epsilon_symbol);
        let expression = symbolica::atom::AtomCore::expand(&expression.to_owned());
        let catalogue = self.p_master_catalogue();
        let source = crate::p_integral::master_catalogue::PMasterSource::new(
            catalogue.as_deref(),
            "caller result",
        );
        // A surviving ALARM (exactly nonzero coefficient) is an error.
        let alarm = crate::truncation_guard::exact_part(
            &expression,
            crate::truncation_guard::unknown_tail_symbol(),
            epsilon,
        );
        crate::truncation_guard::ensure_known_orders(
            &symbolica::atom::AtomCore::expand(&alarm),
            epsilon,
            requested_order,
            &source.backend("caller result"),
            |master| source.describe(master),
        )?;
        Ok(crate::truncation_guard::unknown_coefficients(
            &expression,
            epsilon,
            |symbol| {
                catalogue
                    .as_deref()
                    .and_then(|c| c.id_of_symbol(symbol))
                    .unwrap_or(symbol)
                    .to_owned()
            },
        ))
    }

    /// The check of a public result boundary (the returned value of the
    /// outermost public evaluation call, after its sums and truncation): a
    /// surviving ALARM tail, whatever produced it (a finaliser or a caller's
    /// input), is [`crate::MissingMasterOrders`] in either mode; a surviving
    /// UNKNOWN is [`crate::UnknownMasterCoefficients`] unless `settings`
    /// allows them. "Surviving" = exactly nonzero coefficient
    /// ([`crate::truncation_guard::exact_part`]).
    pub(crate) fn refuse_unknown_master_coefficients(
        &self,
        settings: &crate::VakintSettings,
        result: &symbolica::atom::Atom,
    ) -> Result<(), crate::VakintError> {
        use symbolica::atom::AtomCore;
        // ALARM: an error at every public result, in either mode; UNKNOWN:
        // refused in strict mode only.
        let alarm = result.contains_symbol(crate::truncation_guard::unknown_tail_symbol());
        let unknown = result.contains_symbol(crate::truncation_guard::unknown_coefficient_symbol());
        if !alarm && (!unknown || settings.allow_unknown_master_coefficients) {
            return Ok(());
        }
        let coefficients = self.unknown_master_coefficients(settings, result.as_view(), None)?;
        if settings.allow_unknown_master_coefficients || coefficients.is_empty() {
            return Ok(());
        }
        let catalogue = self.p_master_catalogue();
        let backend = crate::p_integral::master_catalogue::PMasterSource::new(
            catalogue.as_deref(),
            "public result",
        )
        .backend("vakint");
        Err(crate::UnknownMasterCoefficients {
            backend,
            requested_order: None,
            coefficients,
        }
        .into())
    }

    pub(crate) fn p_master_catalogue(&self) -> Option<Arc<crate::p_integral::PMasterCatalogue>> {
        if let Some(catalogue) = &self.p_master_catalogue {
            return Some(Arc::clone(catalogue));
        }
        if !self.p_master_catalogue_default {
            return None;
        }
        if let Some(chosen) = variable_master_catalogue() {
            return chosen;
        }
        if let Some(catalogue) = self
            .loaded_p_library()
            .and_then(|handle| handle.master_catalogue.clone())
        {
            return Some(catalogue);
        }
        built_in_master_catalogue()
    }

    /// The external-data root of this engine's loaded data, if it was read
    /// from a directory.
    fn external_data_root(&self) -> Option<PathBuf> {
        let data = self.rustred_data.as_ref()?;
        data.loops.values().find_map(|pack| {
            let manifest = pack.path("manifest.json").ok().flatten()?;
            Some(manifest.parent()?.parent()?.to_owned())
        })
    }

    /// The library directory of this engine's external data: a `p/` area,
    /// else the library its `p_integral/` area lists.
    fn resolved_directory(&self) -> Result<Option<PLibraryDirectory>, RustRedEvaluationError> {
        let Some(root) = self.external_data_root() else {
            return Ok(None);
        };
        if let Some(known) = resolved_roots()
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .get(&root)
        {
            return Ok(Some(known.clone()));
        }
        if let Some(directory) = resolve_directory(&root)? {
            resolved_roots()
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .insert(root, directory.clone());
            return Ok(Some(directory));
        }
        Ok(p_shipped_cache::listed_library(&root)?.map(PLibraryDirectory::listed))
    }

    /// The scope of the library this engine would use, without loading it.
    pub(crate) fn p_library_presence(&self) -> PDataPresence {
        if let Some(handle) = &self.p_library {
            return PDataPresence::Scope(handle.scope());
        }
        if let Some(directory) = package_variable() {
            return match read_p_library_manifest(&PLibrarySource::Directory(directory)) {
                Ok(manifest) => PDataPresence::Scope(manifest.scope[0]..=manifest.scope[1]),
                Err(_) => PDataPresence::Broken,
            };
        }
        match self.resolved_directory() {
            Ok(Some(directory)) => return PDataPresence::Scope(directory.scope),
            Ok(None) => {}
            Err(_) => return PDataPresence::Broken,
        }
        match built_in_manifest() {
            Ok(Some((_, scope))) => PDataPresence::Scope(scope.clone()),
            Ok(None) => PDataPresence::None,
            Err(_) => PDataPresence::Broken,
        }
    }

    /// The library this engine resolves to, if it is loaded already, in the
    /// order of [`Self::p_library`] (an injected one, the package of
    /// [`P_LIBRARY_VARIABLE`], the external-data directory of its data root,
    /// else the built-in library); never loads one. While the variable is set
    /// only its package qualifies, so that its master catalogue and `masters/`
    /// apply with the relations it serves.
    pub(crate) fn loaded_p_library(&self) -> Option<Arc<PLibraryHandle>> {
        if let Some(handle) = &self.p_library {
            return Some(Arc::clone(handle));
        }
        if let Some(directory) = package_variable() {
            return loaded_directories()
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .get(&directory)
                .cloned();
        }
        match self.resolved_directory() {
            Ok(Some(directory)) => loaded_directories()
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .get(&directory.path)
                .cloned(),
            Ok(None) => built_in_cell().get().cloned(),
            Err(_) => None,
        }
    }

    /// The package of [`P_LIBRARY_VARIABLE`], loaded once per process.
    fn package_from_variable(&self) -> Result<Option<Arc<PLibraryHandle>>, RustRedEvaluationError> {
        let Some(directory) = package_variable() else {
            return Ok(None);
        };
        if let Some(handle) = loaded_directories()
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .get(&directory)
        {
            return Ok(Some(Arc::clone(handle)));
        }
        let verify = std::env::var(P_LIBRARY_VERIFY_VARIABLE).is_ok_and(|value| value == "1");
        let handle = load_package(&directory, verify)?;
        loaded_directories()
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .insert(directory, Arc::clone(&handle));
        Ok(Some(handle))
    }

    /// The Ordered-cache program of [`Self::loaded_p_library`]; never loads a
    /// library, so it lists the p program only once one is loaded.
    pub(crate) fn loaded_p_cache_program(&self) -> Option<OrderedCacheProgram> {
        self.loaded_p_library().map(|handle| handle.cache.clone())
    }

    /// The library of this engine (module documentation), loaded on first use.
    pub(crate) fn p_library(&self) -> Result<Arc<PLibraryHandle>, RustRedEvaluationError> {
        if let Some(handle) = &self.p_library {
            return Ok(Arc::clone(handle));
        }
        if let Some(handle) = self.package_from_variable()? {
            return Ok(handle);
        }
        if let Some(directory) = self.resolved_directory()? {
            if let Some(handle) = loaded_directories()
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .get(&directory.path)
            {
                return Ok(Arc::clone(handle));
            }
            let handle = load_directory(&directory)?;
            loaded_directories()
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .insert(directory.path.clone(), Arc::clone(&handle));
            return Ok(handle);
        }
        built_in()?.ok_or_else(|| RustRedEvaluationError::UnsupportedMatchedFamily {
            detail: "no RustRed p library is loaded (this build embeds no data/p; external data \
                     provide p/p-library-<a>-<b>/ or list one in p_integral/manifest.json)"
                .into(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// vk5l WP4: a package directory loaded into the engine
    /// (`load_p_library_directory`) whose `open-nodes.json` (RustRed's
    /// open-node sidecar) declares every owner of the built-in 1-3 package
    /// NOT CLOSED as "T266": a request reaching it fails with RustRed's
    /// `NodeNotClosed` passed through (node, status, key, request and a
    /// reproduction command naming the package directory); under the Retain
    /// policy it stays `PResidual(T266, ..)`.
    #[test]
    fn a_key_reaching_a_node_declared_open_names_node_key_request_and_reproduction() {
        let (manifest, _) = built_in_manifest().unwrap().unwrap();
        let files = built_in_files(manifest).unwrap();
        let root = tempfile::tempdir().unwrap();
        let directory = root.path().join("p5l-package");
        for (name, bytes) in files {
            let path = directory.join(name);
            fs::create_dir_all(path.parent().unwrap()).unwrap();
            fs::write(path, bytes).unwrap();
        }
        let library: serde_json::Value =
            serde_json::from_slice(&fs::read(directory.join("library.json")).unwrap()).unwrap();
        let nodes = (library["owners"].as_array().unwrap().iter())
            .map(|owner| {
                serde_json::json!({"class": owner["class"], "node": "T266",
                    "status": "stuck: not closed"})
            })
            .collect::<Vec<_>>();
        fs::write(
            directory.join(rustred_app::propagator::loader::OPEN_NODES_FILE),
            serde_json::to_vec(&serde_json::json!({
                "schema": rustred_app::propagator::loader::P_OPEN_NODES_SCHEMA,
                "nodes": nodes,
            }))
            .unwrap(),
        )
        .unwrap();
        let mut engine = Vakint::new().unwrap();
        engine.load_p_library_directory(&directory, false).unwrap();
        assert_eq!(engine.p_library().unwrap().origin, PLibraryOrigin::Package);
        let mut settings = crate::VakintSettings {
            evaluation_order: crate::EvaluationOrder(vec![crate::EvaluationMethod::RustRed(
                crate::RustRedEvaluationOptions {
                    master_mode: crate::RustRedMasterMode::Retain,
                },
            )]),
            form_exe_path: "/rustred-p-integrals-must-not-call-form".into(),
            integral_normalization_factor: crate::LoopNormalizationFactor::GScheme,
            n_cores: 1,
            ..crate::VakintSettings::default()
        };
        crate::Vakint::initialize_vakint_symbols();
        let input = crate::utils::vakint_macros::vk_parse!("topo(P2L(p(1),1,1,1,1,1))").unwrap();
        let error = engine.evaluate(&settings, input.as_view()).unwrap_err();
        let crate::VakintError::RustRedEvaluation(native) = &error else {
            panic!("not a RustRed error: {error}");
        };
        assert!(
            matches!(native.p_refusal(),
                Some(rustred::propagator::error::PError::NodeNotClosed { node, status, request: Some(_), .. })
                    if node == "T266" && status == "stuck: not closed"),
            "{error}"
        );
        let text = error.to_string();
        for fragment in [
            "no closed reduction for node T266",
            "request: P2L[p",
            "reproduce: cargo run --release -p rustred-app --example p5l_library -- reduce",
            "p5l-package",
            "reducing the p-integrals P2L(1,1,1,1,1) with the RustRed p library",
        ] {
            assert!(text.contains(fragment), "{fragment:?} not in {text}");
        }
        settings.rustred_p_uncovered = crate::RustRedPUncoveredPolicy::Retain;
        let kept = engine.evaluate(&settings, input.as_view()).unwrap();
        let residuals = crate::p_integral::finalize::unevaluated_terminals(&kept);
        assert!(
            !residuals.is_empty() && residuals.iter().all(|r| r.contains("T266")),
            "{kept}"
        );
    }

    fn reference() -> Arc<PLibrary> {
        rustred::propagator::testing::one_loop_reference_library().unwrap()
    }

    #[test]
    fn the_reference_library_is_accepted_with_its_bubble_top() {
        let handle = PLibraryHandle::new(reference(), PLibraryOrigin::Injected).unwrap();
        assert_eq!(handle.scope(), 1..=1);
        let p1l = P_FAMILIES.iter().position(|f| f.name == "P1L").unwrap();
        let top = handle.top(p1l).unwrap();
        assert_eq!((top.line_count, top.arity), (2, 2));
        let p2l = P_FAMILIES.iter().position(|f| f.name == "P2L").unwrap();
        assert!(matches!(
            handle.top(p2l),
            Err(RustRedEvaluationError::UnsupportedMatchedFamily { .. })
        ));
        assert_eq!(handle.cache.label, "p-library-1-1");
        assert_eq!(handle.cache.loop_count, 1);
    }

    /// The cache directory renders the library identity textually, with
    /// RustRed's step-cache versions, well below NAME_MAX; an injected
    /// library gets its own directory.
    #[test]
    fn the_cache_directory_is_a_textual_rendering_of_the_identity() {
        let library = reference();
        let identity = library.identity();
        let directory =
            |identity: &str| p_cache_directory_name(identity, PLibraryOrigin::ExternalData);
        let name = directory(&identity).unwrap();
        assert!(name.starts_with("p-library-1-1_p-owner-library-"), "{name}");
        for (_, value) in rustred::propagator::p_versions() {
            let value = value
                .strip_prefix("rustred.")
                .or_else(|| value.strip_prefix("rustred-"))
                .unwrap_or(&value)
                .to_owned();
            assert!(name.contains(&value), "{value} missing in {name}");
        }
        assert!(name.ends_with(&format!(
            "_{}",
            rustred::reduction::ORDERED_STEP_SEMANTICS.trim_start_matches("rustred-")
        )));
        assert_eq!(
            p_cache_directory_name(&identity, PLibraryOrigin::BuiltIn).unwrap(),
            name
        );
        let injected = p_cache_directory_name(&identity, PLibraryOrigin::Injected).unwrap();
        assert_eq!(injected, format!("{name}_injected"));
        assert!(
            injected.len() <= MAX_CACHE_DIRECTORY_NAME,
            "{} bytes",
            injected.len()
        );
        assert!(
            injected
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || matches!(c, '-' | '.' | '_'))
        );
        // A different scope or version is a different directory.
        let other = identity.replacen("scope=1-1", "scope=1-3", 1);
        assert_ne!(directory(&other).unwrap(), name);
        let bumped = identity.replacen("P_CLASS_KEY_VERSION=1", "P_CLASS_KEY_VERSION=2", 1);
        assert_ne!(bumped, identity);
        assert_ne!(directory(&bumped).unwrap(), name);
        for malformed in ["", "p-library:1-3", "p-library:scope=1-3:P_X"] {
            assert!(directory(malformed).is_err(), "{malformed}");
        }
        let long = format!("{identity},P_LONG={}", "x".repeat(200));
        assert!(matches!(
            directory(&long),
            Err(RustRedEvaluationError::ExternalData { .. })
        ));
    }

    /// An injected library and a loaded one of the same identity never share
    /// a step cache, on disk or in memory (one engine, one registry).
    #[test]
    fn an_injected_library_has_its_own_step_cache() {
        let root = tempfile::tempdir().unwrap();
        let settings = crate::VakintSettings {
            ordered_cache: crate::OrderedCacheSettings::read_write(root.path()),
            ..Default::default()
        };
        let engine = Vakint::new().unwrap();
        let injected = PLibraryHandle::new(reference(), PLibraryOrigin::Injected).unwrap();
        let loaded = PLibraryHandle::new(reference(), PLibraryOrigin::ExternalData).unwrap();
        let caches = [&injected, &loaded].map(|handle| {
            engine
                .ordered_step_cache(&settings, &handle.cache)
                .unwrap()
                .unwrap()
        });
        assert!(!Arc::ptr_eq(&caches[0], &caches[1]));
        let directories = engine
            .ordered_cache_statistics()
            .programs
            .into_iter()
            .map(|program| (program.data_version, program.directory.unwrap()))
            .collect::<Vec<_>>();
        let name = |handle: &PLibraryHandle| {
            root.path()
                .join(handle.cache.textual_tables.as_ref().unwrap())
        };
        assert_eq!(
            directories,
            [
                ("external-data".to_owned(), name(&loaded)),
                ("injected".to_owned(), name(&injected)),
            ]
        );
        assert_eq!(
            name(&injected).file_name().unwrap().to_str().unwrap(),
            format!(
                "{}_injected",
                name(&loaded).file_name().unwrap().to_str().unwrap()
            )
        );
    }

    #[test]
    fn library_directory_names_declare_their_scope() {
        assert_eq!(directory_scope("p-library-1-3"), Some(1..=3));
        assert_eq!(directory_scope("p-library-1-4"), Some(1..=4));
        for name in [
            "p-library-3-1",
            "p-library-01-3",
            "p-library-1-",
            "p-library-1",
            "library-1-3",
            "p-library-1-3x",
        ] {
            assert_eq!(directory_scope(name), None, "{name}");
        }
    }

    /// The Directory source of an external-data root (critique-phys SF8):
    /// `<root>/p/p-library-<a>-<b>/`, absent without a `p/` area, typed errors
    /// for a missing root, an ambiguous or empty area and a missing library
    /// directory; at this rustred pin the loader itself still refuses.
    #[test]
    fn directory_sources_resolve_under_the_external_data_root() {
        let root = tempfile::tempdir().unwrap();
        assert_eq!(resolve_directory(root.path()).unwrap(), None);
        let missing = root.path().join("missing-root");
        assert!(matches!(
            resolve_directory(&missing),
            Err(RustRedEvaluationError::ExternalData { ref detail }) if detail.contains("missing-root")
        ));

        let area = root.path().join(P_DATA_DIRECTORY);
        fs::create_dir(&area).unwrap();
        assert!(matches!(
            resolve_directory(root.path()),
            Err(RustRedEvaluationError::ExternalData { ref detail }) if detail.contains("no p-library-")
        ));
        fs::write(area.join("manifest.json"), b"{}").unwrap();
        fs::create_dir(area.join("p-library-1-3")).unwrap();
        let resolved = resolve_directory(root.path()).unwrap().unwrap();
        assert_eq!(resolved.path, area.join("p-library-1-3"));
        assert_eq!(resolved.scope, 1..=3);

        fs::create_dir(area.join("p-library-1-4")).unwrap();
        assert!(matches!(
            resolve_directory(root.path()),
            Err(RustRedEvaluationError::ExternalData { ref detail }) if detail.contains("several")
        ));
        fs::remove_dir(area.join("p-library-1-4")).unwrap();
        fs::write(area.join("p-library-1-4"), b"").unwrap();
        assert!(matches!(
            resolve_directory(root.path()),
            Err(RustRedEvaluationError::ExternalData { ref detail }) if detail.contains("not a directory")
        ));
        fs::remove_file(area.join("p-library-1-4")).unwrap();

        let gone = PLibraryDirectory {
            path: area.join("p-library-2-2"),
            scope: 2..=2,
            listed: None,
        };
        assert!(matches!(
            load_directory(&gone),
            Err(RustRedEvaluationError::ExternalData { ref detail }) if detail.contains("missing library directory")
        ));
        // An empty directory is refused by rustred's loader (fail closed).
        assert!(matches!(
            load_directory(&resolved),
            Err(RustRedEvaluationError::ExternalData { ref detail }) if detail.contains("p-library-1-3")
        ));
    }

    /// A `p/` area of the loaded external data takes part in the dispatch:
    /// without one the engine uses the built-in library; a broken library
    /// directory counts as present data (it fails closed instead of falling
    /// back to the built-in library or to Forcer); an injected library comes
    /// first.
    #[test]
    fn an_external_data_p_area_is_found_from_the_loaded_root() {
        let root = tempfile::tempdir().unwrap();
        for (path, bytes) in vendored_files() {
            if path.starts_with("p/") {
                continue;
            }
            let target = root.path().join(path);
            fs::create_dir_all(target.parent().unwrap()).unwrap();
            fs::write(target, bytes).unwrap();
        }
        let (manifest, scope) = built_in_manifest().unwrap().unwrap();
        let mut engine = Vakint::new().unwrap();
        engine.load_external_data(root.path(), 3).unwrap();
        assert_eq!(
            engine.external_data_root().unwrap(),
            root.path().canonicalize().unwrap()
        );
        assert_eq!(
            engine.p_library_presence(),
            PDataPresence::Scope(scope.clone())
        );
        assert_eq!(engine.p_library().unwrap().origin, PLibraryOrigin::BuiltIn);
        fs::create_dir_all(root.path().join("p").join(&manifest.library)).unwrap();
        let mut engine = Vakint::new().unwrap();
        engine.load_external_data(root.path(), 3).unwrap();
        assert_eq!(
            engine.p_library_presence(),
            PDataPresence::Scope(scope.clone())
        );
        assert!(matches!(
            engine.p_library(),
            Err(RustRedEvaluationError::ExternalData { .. })
        ));
        engine.inject_p_library(reference()).unwrap();
        assert_eq!(engine.p_library_presence(), PDataPresence::Scope(1..=1));
        assert_eq!(engine.p_library().unwrap().origin, PLibraryOrigin::Injected);
    }

    /// The built-in library is the program `data/p/manifest.json` describes:
    /// the scope its directory names, its identity, origin `built-in`, the
    /// cache directory of an external-data library of that identity.
    #[test]
    fn the_built_in_library_is_the_program_of_its_manifest() {
        let (manifest, scope) = built_in_manifest().unwrap().unwrap();
        assert_eq!(
            manifest.library,
            format!("p-library-{}-{}", scope.start(), scope.end())
        );
        let handle = built_in().unwrap().unwrap();
        assert_eq!(handle.scope(), *scope);
        assert_eq!(handle.origin, PLibraryOrigin::BuiltIn);
        assert_eq!(handle.library.identity(), manifest.identity);
        assert_eq!(
            handle.cache.textual_tables.as_deref(),
            Some(
                p_cache_directory_name(&manifest.identity, PLibraryOrigin::ExternalData)
                    .unwrap()
                    .as_str()
            )
        );
        assert!(Arc::ptr_eq(&handle, &built_in().unwrap().unwrap()));
    }

    /// vakint's families, RustRed's `P_FAMILIES_V1_JSON` and the shipped
    /// library agree: the same names and loop counts in the same order; every
    /// RustRed top passes vakint's top check (vakint's canonical lines as line
    /// slots, ISPs after); the shipped families file is RustRed's restricted to
    /// the library's scope; the built-in library has a checked top for every
    /// vakint family of its scope.
    #[test]
    fn p_families_match_library() {
        use rustred::propagator::families::{
            P_FAMILIES_5L_V1_JSON, P_FAMILIES_V1_JSON, PFamiliesFile,
        };
        let rustred: PFamiliesFile = serde_json::from_str(P_FAMILIES_V1_JSON).unwrap();
        // t162-export: the 64 five-loop entries are RustRed's five-loop file.
        let five: PFamiliesFile = serde_json::from_str(P_FAMILIES_5L_V1_JSON).unwrap();
        let all = (rustred.families.iter())
            .chain(&five.families)
            .collect::<Vec<_>>();
        assert_eq!(
            (P_FAMILIES.iter())
                .map(|family| (family.name, family.loops))
                .collect::<Vec<_>>(),
            (all.iter())
                .map(|entry| (entry.name.as_str(), usize::from(entry.loops)))
                .collect::<Vec<_>>()
        );
        let context = rustred::algebra::CoefficientContext::try_new(["d"]).unwrap();
        for (index, (family, entry)) in P_FAMILIES.iter().zip(all).enumerate() {
            let id = PresentationId(index as u32);
            check_top_presentation(&entry.presentation(id, &context).unwrap(), id, family)
                .unwrap_or_else(|error| panic!("{}: {error}", family.name));
        }
        let (manifest, scope) = built_in_manifest().unwrap().unwrap();
        let shipped: PFamiliesFile = serde_json::from_slice(
            embedded_p_file(&format!("{}/families/p-families.json", manifest.library)).unwrap(),
        )
        .unwrap();
        assert_eq!(
            shipped.families,
            (rustred.families.iter())
                .filter(|entry| scope.contains(&entry.loops))
                .cloned()
                .collect::<Vec<_>>()
        );
        let handle = built_in().unwrap().unwrap();
        for (index, family) in P_FAMILIES.iter().enumerate() {
            assert_eq!(
                handle.top(index).is_ok(),
                u8::try_from(family.loops).is_ok_and(|loops| scope.contains(&loops)),
                "{}",
                family.name
            );
        }
    }

    /// The embedded files must be exactly the manifest's, byte for byte.
    #[test]
    fn a_built_in_file_that_differs_from_the_manifest_is_refused() {
        let (manifest, _) = built_in_manifest().unwrap().unwrap();
        assert_eq!(
            built_in_files(manifest).unwrap().len(),
            manifest.files.len()
        );
        let tampered = |change: &dyn Fn(&mut PDataManifest)| {
            let mut manifest = manifest.clone();
            change(&mut manifest);
            built_in_files(&manifest).unwrap_err().to_string()
        };
        for (change, message) in [
            (
                &(|m: &mut PDataManifest| m.files[0].sha256 = "0".repeat(64)) as &dyn Fn(&mut _),
                "SHA256 mismatch",
            ),
            (
                &|m: &mut PDataManifest| m.files[0].bytes += 1,
                "the manifest records",
            ),
            (
                &|m: &mut PDataManifest| drop(m.files.pop()),
                "is not listed",
            ),
            (
                &|m: &mut PDataManifest| m.files[0].path = "census.json.missing".into(),
                "missing file",
            ),
        ] {
            let error = tampered(change);
            assert!(error.contains(message), "{error}");
        }
    }

    /// An external-data root: vakint's vendored vacuum data without the `p/`
    /// area, and a `p_integral/` area whose manifest lists the built-in
    /// library (as `tools/p_integral_area.py stage-library` writes it).
    /// `edit` changes the area manifest before the root key records its
    /// sha256.
    fn listed_root(edit: impl FnOnce(&mut serde_json::Value)) -> tempfile::TempDir {
        use sha2::{Digest, Sha256};
        let (manifest, scope) = built_in_manifest().unwrap().unwrap();
        let root = tempfile::tempdir().unwrap();
        let area = root.path().join(p_shipped_cache::AREA_DIRECTORY);
        let library = format!("p/{}/", manifest.library);
        for (path, bytes) in vendored_files() {
            let target = match path.strip_prefix(library.as_str()) {
                Some(name) => area.join(&manifest.library).join(name),
                None if path.starts_with("p/") => continue,
                None => root.path().join(path),
            };
            fs::create_dir_all(target.parent().unwrap()).unwrap();
            fs::write(target, bytes).unwrap();
        }
        let files: serde_json::Map<String, serde_json::Value> = (manifest.files.iter())
            .map(|file| {
                let digest = serde_json::json!({"sha256": file.sha256, "bytes": file.bytes});
                (file.path.clone(), digest)
            })
            .collect();
        let mut listing = serde_json::json!({
            "schema": p_shipped_cache::AREA_SCHEMA,
            "libraries": [{
                "directory": manifest.library,
                "schema": rustred::propagator::P_LIBRARY_SCHEMA,
                "scope": [scope.start(), scope.end()],
                "identity": manifest.identity,
                "files": files,
            }],
            "files": {},
        });
        edit(&mut listing);
        let bytes = serde_json::to_vec_pretty(&listing).unwrap();
        fs::write(area.join(P_DATA_MANIFEST), &bytes).unwrap();
        let release_path = root.path().join("manifest.json");
        let mut release: serde_json::Value =
            serde_json::from_slice(&fs::read(&release_path).unwrap()).unwrap();
        release["p_integral"] = serde_json::json!({
            "manifest": "p_integral/manifest.json",
            "manifest_sha256": format!("{:x}", Sha256::digest(&bytes)),
        });
        fs::write(&release_path, serde_json::to_vec_pretty(&release).unwrap()).unwrap();
        root
    }

    /// The listed-library resolver (M3-V8), one row per case: the stderr
    /// notes of the area, what the engine's presence says and which library
    /// it uses. Only a listed library of the supported schema is adopted, in
    /// place of the built-in one (whose shipped-cache lookup stays silent);
    /// unlisted, unknown, future-schema and future-area libraries are ignored
    /// with one note each (the engine keeps the built-in library); a listed
    /// supported library that fails verification is an error, never a
    /// fallback.
    #[test]
    fn the_listed_library_resolver_adopts_ignores_and_refuses() {
        let (manifest, scope) = built_in_manifest().unwrap().unwrap();
        let library = manifest.library.clone();
        enum Uses {
            Listed,
            BuiltIn,
            /// Presence names the listed scope; loading fails with this text.
            FailsToLoad(&'static str),
            /// Presence is `Broken`; every p-integral fails with this text.
            Broken(&'static str),
        }
        type Edit = Box<dyn Fn(&mut serde_json::Value)>;
        type After = Box<dyn Fn(&Path)>;
        let schema = |value: &'static str| -> Edit {
            Box::new(move |area| area["libraries"][0]["schema"] = value.into())
        };
        let nothing = || -> After { Box::new(|_| {}) };
        let directory = library.clone();
        let cases: Vec<(&str, Edit, After, &[&str], Uses)> = vec![
            ("listed", Box::new(|_| {}), nothing(), &[], Uses::Listed),
            (
                "M2 area: nothing listed",
                Box::new(|area| area["libraries"] = serde_json::json!([])),
                Box::new(move |root| {
                    fs::remove_dir_all(root.join("p_integral").join(&directory)).unwrap()
                }),
                &[],
                Uses::BuiltIn,
            ),
            (
                "unlisted",
                Box::new(|area| area["libraries"] = serde_json::json!([])),
                nothing(),
                &["is not listed in p_integral/manifest.json"],
                Uses::BuiltIn,
            ),
            (
                "unknown schema",
                schema("acme.p-library.v1"),
                nothing(),
                &["the library schema Some(\"acme.p-library.v1\")"],
                Uses::BuiltIn,
            ),
            (
                "future library schema",
                schema("rustred.p-owner-library.v2"),
                nothing(),
                &["the library schema Some(\"rustred.p-owner-library.v2\")"],
                Uses::BuiltIn,
            ),
            (
                "future area schema",
                Box::new(|area| area["schema"] = "vakint.external-data.p-integral.v2".into()),
                nothing(),
                &["has the schema Some(\"vakint.external-data.p-integral.v2\")"],
                Uses::BuiltIn,
            ),
            (
                "broken: a file differs from its entry",
                Box::new(|_| {}),
                Box::new(move |root| {
                    let file = root.join("p_integral").join(&library).join("census.json");
                    let mut bytes = fs::read(&file).unwrap();
                    bytes.push(b' ');
                    fs::write(file, bytes).unwrap();
                }),
                &[],
                Uses::FailsToLoad("census.json does not match its sha256 and size"),
            ),
            (
                "broken: the area manifest is not the root key's",
                Box::new(|_| {}),
                Box::new(|root| {
                    let file = root.join("p_integral/manifest.json");
                    let mut bytes = fs::read(&file).unwrap();
                    bytes.push(b'\n');
                    fs::write(file, bytes).unwrap();
                }),
                &[],
                Uses::Broken("does not match the root manifest's sha256"),
            ),
            (
                "broken: the scope is not the directory's",
                Box::new(|area| area["libraries"][0]["scope"] = serde_json::json!([1, 4])),
                nothing(),
                &[],
                Uses::Broken("does not declare the scope [1, 4]"),
            ),
        ];
        for (name, edit, after, notes, uses) in cases {
            let root = listed_root(edit);
            after(root.path());
            let release: serde_json::Value =
                serde_json::from_slice(&fs::read(root.path().join("manifest.json")).unwrap())
                    .unwrap();
            let declared = release["p_integral"]["manifest_sha256"].as_str().unwrap();
            let resolution = p_shipped_cache::resolve_listed(root.path(), declared).unwrap();
            assert_eq!(
                resolution.notes.len(),
                notes.len(),
                "{name}: {resolution:?}"
            );
            for (note, expected) in resolution.notes.iter().zip(notes) {
                assert!(note.contains(expected), "{name}: {note}");
            }
            let mut engine = Vakint::new().unwrap();
            engine.load_external_data(root.path(), 1).unwrap();
            let presence = engine.p_library_presence();
            let loaded = engine.p_library();
            match uses {
                Uses::Listed => {
                    assert_eq!(presence, PDataPresence::Scope(scope.clone()), "{name}");
                    let handle = loaded.unwrap();
                    assert_eq!(handle.origin, PLibraryOrigin::ExternalData, "{name}");
                    assert_eq!(handle.library.identity(), manifest.identity, "{name}");
                    let path = engine.resolved_directory().unwrap().unwrap().path;
                    assert!(
                        path.starts_with(root.path().canonicalize().unwrap().join("p_integral"))
                    );
                    let data = engine.rustred_data().unwrap();
                    assert!(matches!(
                        p_shipped_cache::resolve(&data, &handle.cache).unwrap(),
                        super::super::shipped_cache::ShippedOrderedCache::None
                    ));
                }
                Uses::BuiltIn => {
                    assert_eq!(presence, PDataPresence::Scope(scope.clone()), "{name}");
                    assert_eq!(loaded.unwrap().origin, PLibraryOrigin::BuiltIn, "{name}");
                }
                Uses::FailsToLoad(text) => {
                    assert_eq!(presence, PDataPresence::Scope(scope.clone()), "{name}");
                    let error = loaded.unwrap_err().to_string();
                    assert!(error.contains(text), "{name}: {error}");
                }
                Uses::Broken(text) => {
                    assert_eq!(presence, PDataPresence::Broken, "{name}");
                    let error = loaded.unwrap_err().to_string();
                    assert!(error.contains(text), "{name}: {error}");
                }
            }
        }
    }

    /// G-B part P6 (loader): the scenario a child process of
    /// [`a_package_named_by_the_variable_brings_its_catalogue_and_masters`]
    /// runs, and the directory of its probe packages.
    const LOADER_SCENARIO: &str = "VAKINT_TEST_LOADER_SCENARIO";
    const LOADER_ROOT: &str = "VAKINT_TEST_LOADER_ROOT";

    /// The built-in five-loop p master catalogue under `data_version`, with
    /// (if `probe_row`) the row `PResidual(Tloaderprobe, 1,1,1,1,1)`, a copy
    /// of the `T002e` row that no other catalogue has.
    fn loader_catalogue(data_version: &str, probe_row: bool) -> String {
        let mut catalogue: serde_json::Value = serde_json::from_str(include_str!(
            "../../data/p_master/p-master-catalogue-5l.json"
        ))
        .unwrap();
        catalogue["data_version"] = data_version.into();
        let terminals = catalogue["terminals"].as_array_mut().unwrap();
        let mut row = terminals
            .iter()
            .find(|row| row["node"] == "T002e" && row["key"] == serde_json::json!([1, 1, 1, 1, 1]))
            .unwrap()
            .clone();
        row["node"] = "Tloaderprobe".into();
        if probe_row {
            terminals.push(row);
        }
        catalogue.to_string()
    }

    /// A probe package: the built-in 1-3 library, the catalogue
    /// [`loader_catalogue`]`(data_version, true)` and `masters/` = the in-repo
    /// pole-bounded fixture.
    fn write_loader_package(directory: &Path, data_version: &str) {
        let (manifest, _) = built_in_manifest().unwrap().unwrap();
        let mut files: Vec<(PathBuf, Vec<u8>)> = built_in_files(manifest)
            .unwrap()
            .iter()
            .map(|(name, bytes)| (PathBuf::from(name), bytes.to_vec()))
            .collect();
        files.push((
            PathBuf::from(P_MASTER_CATALOGUE_FILE),
            loader_catalogue(data_version, true).into_bytes(),
        ));
        let fixture =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("src/p_integral/master_basis_fixture");
        for sub in ["MANIFEST.json", "basis-change", "pole-bounded"] {
            let source = fixture.join(sub);
            let entries = if source.is_dir() {
                fs::read_dir(&source)
                    .unwrap()
                    .map(|entry| entry.unwrap().path())
                    .collect()
            } else {
                vec![source]
            };
            for path in entries {
                let relative = path.strip_prefix(&fixture).unwrap();
                files.push((
                    Path::new(crate::p_integral::master_basis::P_PACKAGE_MASTERS_DIRECTORY)
                        .join(relative),
                    fs::read(&path).unwrap(),
                ));
            }
        }
        for (name, bytes) in files {
            let path = directory.join(name);
            fs::create_dir_all(path.parent().unwrap()).unwrap();
            fs::write(path, bytes).unwrap();
        }
    }

    /// G-B part P6 (loader): a package named by `VAKINT_P_LIBRARY` alone
    /// brings its own `p-master-catalogue.json` and `masters/` (a row only its
    /// catalogue has resolves, to the value of the row it copies); an
    /// engine's own package or catalogue, `VAKINT_P_MASTER_CATALOGUE` and
    /// `VAKINT_P_MASTERS_DIRECTORY` still win; without the variable the
    /// built-in library and catalogue apply as before; a missing or malformed
    /// package is refused, naming it. Each scenario runs in a child process
    /// (the variables are process-wide).
    #[test]
    fn a_package_named_by_the_variable_brings_its_catalogue_and_masters() {
        if let Some(scenario) = std::env::var_os(LOADER_SCENARIO) {
            return loader_scenario(scenario.to_str().unwrap());
        }
        let root = tempfile::tempdir().unwrap();
        let probe = root.path().join("probe-package");
        write_loader_package(&probe, "loader-probe");
        write_loader_package(&root.path().join("explicit-package"), "loader-explicit");
        let malformed = root.path().join("malformed-package");
        write_loader_package(&malformed, "loader-malformed");
        fs::write(malformed.join("library.json"), "{\"schema\": ").unwrap();
        let dedicated = root.path().join("dedicated-catalogue.json");
        fs::write(&dedicated, loader_catalogue("loader-dedicated", false)).unwrap();
        let fixture =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("src/p_integral/master_basis_fixture");
        let masters_variable = crate::p_integral::master_basis::P_MASTERS_DIRECTORY_VARIABLE;
        let test = format!(
            "{}::a_package_named_by_the_variable_brings_its_catalogue_and_masters",
            module_path!().split_once("::").unwrap().1
        );
        let mut failures = Vec::new();
        for (scenario, variables) in [
            ("unset", vec![]),
            ("package", vec![(P_LIBRARY_VARIABLE, probe.clone())]),
            (
                "dedicated",
                vec![
                    (P_LIBRARY_VARIABLE, probe.clone()),
                    (P_MASTER_CATALOGUE_VARIABLE, dedicated.clone()),
                    (masters_variable, fixture.clone()),
                ],
            ),
            (
                "missing",
                vec![(P_LIBRARY_VARIABLE, root.path().join("missing-package"))],
            ),
            ("malformed", vec![(P_LIBRARY_VARIABLE, malformed.clone())]),
        ] {
            let mut command = std::process::Command::new(std::env::current_exe().unwrap());
            command.args(["--exact", &test, "--nocapture", "--test-threads=1"]);
            for name in [
                P_LIBRARY_VARIABLE,
                P_LIBRARY_VERIFY_VARIABLE,
                P_MASTER_CATALOGUE_VARIABLE,
                masters_variable,
            ] {
                command.env_remove(name);
            }
            command
                .env(LOADER_SCENARIO, scenario)
                .env(LOADER_ROOT, root.path());
            command.envs(variables);
            let output = command.output().unwrap();
            let stdout = String::from_utf8_lossy(&output.stdout);
            if !(output.status.success() && stdout.contains("1 passed")) {
                failures.push(format!(
                    "scenario {scenario}:\n{stdout}\n{}",
                    String::from_utf8_lossy(&output.stderr)
                ));
            }
        }
        assert!(failures.is_empty(), "{}", failures.join("\n"));
    }

    /// One scenario of [`a_package_named_by_the_variable_brings_its_catalogue_and_masters`].
    fn loader_scenario(scenario: &str) {
        let root = PathBuf::from(std::env::var_os(LOADER_ROOT).unwrap());
        let probe = root.join("probe-package");
        crate::Vakint::initialize_vakint_symbols();
        let settings = crate::VakintSettings {
            evaluation_order: crate::EvaluationOrder(vec![crate::EvaluationMethod::RustRed(
                crate::RustRedEvaluationOptions {
                    master_mode: crate::RustRedMasterMode::Symbolic,
                },
            )]),
            form_exe_path: "/rustred-p-integrals-must-not-call-form".into(),
            integral_normalization_factor: crate::LoopNormalizationFactor::GScheme,
            number_of_terms_in_epsilon_expansion: 4,
            n_cores: 1,
            ..crate::VakintSettings::default()
        };
        let pole_bounded = crate::VakintSettings {
            p_master_basis: crate::p_integral::PMasterBasis::PoleBounded,
            ..settings.clone()
        };
        let row = |node: &str| {
            let mut arguments = vec![Atom::var(vk_symbol!(node))];
            arguments.extend([1i64; 5].map(Atom::num));
            p_residual_symbol().call(&arguments[..])
        };
        let refinalise = |engine: &Vakint, node: &str| {
            engine.refinalise_p_retained(&settings, row(node).as_view(), 5)
        };
        let masters_record = |engine: &Vakint| {
            engine
                .p_master_basis_record(&pole_bounded)
                .map(|record| record.unwrap().directory)
        };
        let built_in_version = built_in_master_catalogue()
            .unwrap()
            .data_version()
            .to_owned();
        let engine = Vakint::new().unwrap();
        match scenario {
            "unset" => {
                // as before: the built-in library and catalogue, no masters directory
                assert_eq!(engine.p_library().unwrap().origin, PLibraryOrigin::BuiltIn);
                let catalogue = engine.p_master_catalogue().unwrap();
                assert_eq!(catalogue.data_version(), built_in_version);
                assert!(engine.p_masters_directory().is_none());
                assert!(masters_record(&engine).is_err());
                let refused = refinalise(&engine, "Tloaderprobe").unwrap_err().to_string();
                assert!(
                    refused.contains(&built_in_version)
                        && refused.contains("Tloaderprobe")
                        && refused.contains("without a master map row"),
                    "{refused}"
                );
            }
            "package" => {
                // never loads; no other library stands in for the variable's
                assert!(engine.loaded_p_library().is_none());
                let handle = engine.p_library().unwrap();
                assert_eq!(handle.origin, PLibraryOrigin::Package);
                assert!(Arc::ptr_eq(&engine.loaded_p_library().unwrap(), &handle));
                let catalogue = engine.p_master_catalogue().unwrap();
                assert_eq!(catalogue.data_version(), "loader-probe");
                assert_eq!(engine.p_masters_directory(), Some(probe.join("masters")));
                assert_eq!(
                    masters_record(&engine).unwrap(),
                    probe.join("masters").display().to_string()
                );
                // the row only the package's catalogue has resolves, to the
                // value of the row it copies; the built-in catalogue has none
                let probe_value = refinalise(&engine, "Tloaderprobe").unwrap();
                assert_eq!(probe_value, refinalise(&engine, "T002e").unwrap());
                let mut built_in = Vakint::new().unwrap();
                built_in.set_p_master_catalogue(
                    crate::p_integral::PMasterCatalogue::from_json(
                        "built-in",
                        include_str!("../../data/p_master/p-master-catalogue-5l.json"),
                    )
                    .unwrap(),
                );
                assert!(refinalise(&built_in, "Tloaderprobe").is_err());
                // the engine's own package and catalogue settings win
                let mut explicit = Vakint::new().unwrap();
                let explicit_package = root.join("explicit-package");
                explicit
                    .load_p_library_directory(&explicit_package, false)
                    .unwrap();
                let catalogue = explicit.p_master_catalogue().unwrap();
                assert_eq!(catalogue.data_version(), "loader-explicit");
                assert_eq!(
                    explicit.p_masters_directory(),
                    Some(explicit_package.join("masters"))
                );
                let mut set = Vakint::new().unwrap();
                set.set_p_master_catalogue(
                    crate::p_integral::PMasterCatalogue::from_json(
                        "set",
                        &loader_catalogue("loader-set", false),
                    )
                    .unwrap(),
                );
                assert_eq!(
                    set.p_master_catalogue().unwrap().data_version(),
                    "loader-set"
                );
                let mut disabled = Vakint::new().unwrap();
                disabled.disable_default_p_master_catalogue();
                assert!(disabled.p_master_catalogue().is_none());
            }
            "dedicated" => {
                // VAKINT_P_MASTER_CATALOGUE and VAKINT_P_MASTERS_DIRECTORY win
                assert_eq!(engine.p_library().unwrap().origin, PLibraryOrigin::Package);
                let catalogue = engine.p_master_catalogue().unwrap();
                assert_eq!(catalogue.data_version(), "loader-dedicated");
                let refused = refinalise(&engine, "Tloaderprobe").unwrap_err().to_string();
                assert!(
                    refused.contains("loader-dedicated") && refused.contains("Tloaderprobe"),
                    "{refused}"
                );
                let fixture =
                    std::env::var(crate::p_integral::master_basis::P_MASTERS_DIRECTORY_VARIABLE)
                        .unwrap();
                assert_eq!(masters_record(&engine).unwrap(), fixture);
            }
            "missing" | "malformed" => {
                let package = std::env::var(P_LIBRARY_VARIABLE).unwrap();
                let refused = engine.p_library().unwrap_err().to_string();
                eprintln!("LOADER_REFUSAL {scenario}: {refused}");
                let expected = if scenario == "missing" {
                    "does not exist (VAKINT_P_LIBRARY"
                } else {
                    "library.json"
                };
                assert!(
                    refused.contains(&package) && refused.contains(expected),
                    "{refused}"
                );
                // an evaluation refuses with it: no other library stands in
                let input =
                    crate::utils::vakint_macros::vk_parse!("topo(P2L(p(1),1,1,1,1,1))").unwrap();
                let error = engine
                    .evaluate(&settings, input.as_view())
                    .unwrap_err()
                    .to_string();
                assert!(error.contains(&package), "{error}");
                assert!(engine.loaded_p_library().is_none());
                assert!(engine.p_masters_directory().is_none());
                assert!(masters_record(&engine).is_err());
            }
            other => panic!("unknown scenario {other}"),
        }
    }

    /// The RustRed settings of the one- to four-loop catalogue tests in `mode`
    /// (G-scheme, four ε terms, one core, FORM never called).
    fn residual_settings(mode: crate::RustRedMasterMode) -> crate::VakintSettings {
        crate::VakintSettings {
            evaluation_order: crate::EvaluationOrder(vec![crate::EvaluationMethod::RustRed(
                crate::RustRedEvaluationOptions { master_mode: mode },
            )]),
            form_exe_path: "/rustred-p-integrals-must-not-call-form".into(),
            integral_normalization_factor: crate::LoopNormalizationFactor::GScheme,
            number_of_terms_in_epsilon_expansion: 4,
            n_cores: 1,
            ..crate::VakintSettings::default()
        }
    }

    /// A three-loop residual terminal `PResidual(P3L_NO, 1,1,1,1,1,1,1,1,0)`
    /// (the form a 1-5 package gives the non-planar master) is resolved by
    /// the engine's p master catalogue whichever way the library came: a
    /// package that ships its own catalogue, no library loaded (the built-in
    /// chain), a library injected through RustRed. The value is that of the
    /// row's Forcer master combination, written out here from the row of
    /// every shipped catalogue and finalized without any catalogue. Without a
    /// catalogue (disabled) the terminal is refused as before (NoCatalogue).
    #[test]
    fn a_one_to_four_loop_residual_terminal_is_resolved_by_the_loaded_catalogue() {
        use symbolica::atom::AtomCore;
        crate::Vakint::initialize_vakint_symbols();
        for name in [P_LIBRARY_VARIABLE, P_MASTER_CATALOGUE_VARIABLE] {
            assert!(
                std::env::var_os(name).is_none(),
                "{name} is set: this test needs the default catalogue chain"
            );
        }
        let root = tempfile::tempdir().unwrap();
        let probe = root.path().join("residual-package");
        write_loader_package(&probe, "residual-probe");
        let mut package = Vakint::new().unwrap();
        package.load_p_library_directory(&probe, false).unwrap();
        let plain = Vakint::new().unwrap();
        let mut injected = Vakint::new().unwrap();
        injected
            .inject_p_library(
                load_p_library(
                    PLibrarySource::Directory(probe.clone()),
                    &PLibraryOptions {
                        verify_descent: false,
                    },
                )
                .unwrap(),
            )
            .unwrap();
        assert!(
            injected
                .loaded_p_library()
                .unwrap()
                .master_catalogue
                .is_none()
        );
        let mut disabled = Vakint::new().unwrap();
        disabled.disable_default_p_master_catalogue();
        let residual =
            crate::utils::vakint_macros::vk_parse!("PResidual(P3L_NO,1,1,1,1,1,1,1,1,0)").unwrap();
        assert_eq!(
            residual.get_symbol(),
            Some(p_residual_symbol()),
            "{residual}"
        );
        // the P3L_NO row: (1/(d-3)^3) PGamma(-2)^-3 PGamma(-1)^6 PGamma(1)^3 PMaster(no)
        let combination = crate::utils::vakint_macros::vk_parse!(
            "(1/(-27+27*(4-2*ε)-9*(4-2*ε)^2+(4-2*ε)^3))*PGamma(-2)^(-3)*PGamma(-1)^(6)*PGamma(1)^(3)*PMaster(no)"
        )
        .unwrap();
        for mode in [
            crate::RustRedMasterMode::Symbolic,
            crate::RustRedMasterMode::Numerical,
        ] {
            let settings = residual_settings(mode);
            let reference = plain
                .refinalise_p_retained(&settings, combination.as_view(), 3)
                .unwrap();
            assert!(!reference.is_zero());
            for (route, engine) in [
                ("package", &package),
                ("no library loaded", &plain),
                ("injected", &injected),
            ] {
                let value = engine
                    .refinalise_p_retained(&settings, residual.as_view(), 3)
                    .unwrap_or_else(|error| panic!("{route}, {mode}: {error}"));
                assert!(
                    value == reference || (&value - &reference).expand().is_zero(),
                    "{route}, {mode}: {value} != {reference}"
                );
            }
            let refused = disabled
                .refinalise_p_retained(&settings, residual.as_view(), 3)
                .unwrap_err();
            assert!(
                matches!(
                    &refused,
                    crate::VakintError::PMasterCatalogue(
                        crate::p_integral::PMasterCatalogueError::NoCatalogue { .. }
                    )
                ) && refused
                    .to_string()
                    .starts_with("no p master catalogue (vakint.p-master-catalogue."),
                "{mode}: {refused}"
            );
        }
    }

    /// A one- to four-loop evaluation without residual terminals through a
    /// package that ships its own catalogue takes no catalogue, as before:
    /// under the pole-bounded master basis the two-loop kite gives the value
    /// of the original basis (with a catalogue it would be refused for want
    /// of a five-loop masters directory). The guard of the basis for
    /// one- to four-loop values WITH residual terminals is
    /// [`finalize_reduced_resolves_three_and_four_loop_residual_terminals`].
    #[test]
    fn a_one_to_four_loop_value_without_residual_terminals_takes_no_catalogue() {
        crate::Vakint::initialize_vakint_symbols();
        let root = tempfile::tempdir().unwrap();
        let probe = root.path().join("basis-package");
        write_loader_package(&probe, "basis-probe");
        let mut engine = Vakint::new().unwrap();
        engine.load_p_library_directory(&probe, false).unwrap();
        assert!(engine.p_master_catalogue().is_some());
        let kite = crate::utils::vakint_macros::vk_parse!("topo(P2L(p(1),1,1,1,1,1))").unwrap();
        let original = residual_settings(crate::RustRedMasterMode::Symbolic);
        let pole_bounded = crate::VakintSettings {
            p_master_basis: crate::p_integral::PMasterBasis::PoleBounded,
            ..original.clone()
        };
        let expected = engine.evaluate(&original, kite.as_view()).unwrap();
        assert!(!expected.is_zero());
        let value = engine
            .evaluate(&pole_bounded, kite.as_view())
            .unwrap_or_else(|error| panic!("pole-bounded basis: {error}"));
        assert_eq!(value, expected);
    }

    /// `finalize_reduced` (the finaliser of the ordinary p path) on a three-
    /// and a four-loop residual terminal of a 1-5 package, `PResidual(P3L_NO,
    /// 1,1,1,1,1,1,1,1,0)` (master `no`) and `PResidual(P4L_J1, 1,0,1,1,1,1,
    /// 1,1,0,0,1,0,0,0)` (master `bebe`), once in the reduced value and once
    /// in the spectator, in symbolic and numerical mode and symbolic under
    /// the pole-bounded master basis, through the built-in catalogue chain
    /// and through a package that ships its own catalogue (and a masters
    /// directory). The value equals the same finalisation of the row's
    /// Forcer-master combination, written out here (no residual terminal: no
    /// catalogue, the Forcer table alone).
    #[test]
    fn finalize_reduced_resolves_three_and_four_loop_residual_terminals() {
        use crate::p_integral::ReducedPropagatorValue;
        use crate::rustred_evaluation::p_integral::finalize_reduced;
        use std::collections::BTreeSet;
        use symbolica::atom::AtomCore;
        crate::Vakint::initialize_vakint_symbols();
        for name in [P_LIBRARY_VARIABLE, P_MASTER_CATALOGUE_VARIABLE] {
            assert!(
                std::env::var_os(name).is_none(),
                "{name} is set: this test needs the default catalogue chain"
            );
        }
        let parse = |text: &str| crate::utils::vakint_macros::vk_parse!(text).unwrap();
        let root = tempfile::tempdir().unwrap();
        let probe = root.path().join("finalize-package");
        write_loader_package(&probe, "finalize-probe");
        let mut package = Vakint::new().unwrap();
        package.load_p_library_directory(&probe, false).unwrap();
        let plain = Vakint::new().unwrap();
        let d = "(4-2*ε)";
        // (loops, the residual terminal, its row's combination at d = 4 - 2ε)
        let cases = [
            (
                3,
                "PResidual(P3L_NO,1,1,1,1,1,1,1,1,0)".to_owned(),
                format!(
                    "(1/(-27+27*{d}-9*{d}^2+{d}^3))*PGamma(-2)^(-3)*PGamma(-1)^(6)*PGamma(1)^(3)*PMaster(no)"
                ),
            ),
            (
                4,
                "PResidual(P4L_J1,1,0,1,1,1,1,1,1,0,0,1,0,0,0)".to_owned(),
                format!(
                    "(1/(81-108*{d}+54*{d}^2-12*{d}^3+{d}^4))*PGamma(-2)^(-4)*PGamma(-1)^(8)*PGamma(1)^(4)*PMaster(bebe)"
                ),
            ),
        ];
        let head = parse("p(1)");
        let finalize = |engine: &Vakint,
                        settings: &crate::VakintSettings,
                        loops: usize,
                        reduced: Atom,
                        spectator: Option<Atom>| {
            let mode = match &settings.evaluation_order.0[0] {
                crate::EvaluationMethod::RustRed(options) => options.master_mode,
                _ => unreachable!(),
            };
            finalize_reduced(
                engine,
                settings,
                BTreeMap::from([(
                    (loops, head.clone()),
                    vec![ReducedPropagatorValue {
                        scale_power: 1,
                        reduced,
                        spectator,
                    }],
                )]),
                &BTreeMap::from([(
                    (loops, head.clone()),
                    BTreeSet::from([format!("the {loops}-loop test integral")]),
                )]),
                mode,
            )
        };
        let symbolic = crate::VakintSettings {
            number_of_terms_in_epsilon_expansion: 6,
            ..residual_settings(crate::RustRedMasterMode::Symbolic)
        };
        let numerical = crate::VakintSettings {
            number_of_terms_in_epsilon_expansion: 6,
            ..residual_settings(crate::RustRedMasterMode::Numerical)
        };
        let pole_bounded = crate::VakintSettings {
            p_master_basis: crate::p_integral::PMasterBasis::PoleBounded,
            ..symbolic.clone()
        };
        let factor = parse("3+ε");
        let mut failures = Vec::new();
        for (loops, residual, combination) in &cases {
            let residual = parse(residual);
            let combination = parse(combination);
            for (placement, with_residual, with_combination) in [
                (
                    "reduced",
                    (&factor * &residual, None),
                    (&factor * &combination, None),
                ),
                (
                    "spectator",
                    (factor.clone(), Some(residual.clone())),
                    (factor.clone(), Some(combination.clone())),
                ),
            ] {
                for (what, settings) in [
                    ("symbolic", &symbolic),
                    ("numerical", &numerical),
                    ("pole-bounded basis", &pole_bounded),
                ] {
                    let expected = finalize(
                        &plain,
                        settings,
                        *loops,
                        with_combination.0.clone(),
                        with_combination.1.clone(),
                    )
                    .unwrap_or_else(|error| panic!("{loops} loops, {placement}, {what}: {error}"));
                    assert!(!expected.is_zero());
                    for (route, engine) in [("built-in chain", &plain), ("package", &package)] {
                        match finalize(
                            engine,
                            settings,
                            *loops,
                            with_residual.0.clone(),
                            with_residual.1.clone(),
                        ) {
                            Ok(value)
                                if value == expected || (&value - &expected).expand().is_zero() => {
                            }
                            Ok(value) => failures.push(format!(
                                "{loops} loops, {placement}, {what}, {route}: {value} != {expected}"
                            )),
                            Err(error) => failures.push(format!(
                                "{loops} loops, {placement}, {what}, {route}: {error}"
                            )),
                        }
                    }
                }
            }
        }
        assert!(failures.is_empty(), "{}", failures.join("\n"));
    }
}
