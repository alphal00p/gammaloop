//! FORM-independent scalar reduction through shipped RustRed programs.
//!
//! Every request reduces with RustRed's ordered scheduler: all matched
//! contributions of a loop count share one exact frontier per compatible
//! coefficient channel (see `ordered.rs`).
//!
//! One through three loops use sealed artifacts. Four loops use finite-tested
//! candidate programs with pointwise guard, descent, and terminal checks;
//! successful evaluation is not an unrestricted family-closure claim.

mod artifact;
pub(crate) mod data;
pub(crate) mod masters;
pub(crate) use experimental::timing::MathSpan;
pub(crate) use masters::{combine_exact, combine_per_master};
pub(crate) use parallel::map_ordered;
#[cfg(all(unix, not(target_arch = "wasm32")))]
mod official;
#[cfg(all(unix, not(target_arch = "wasm32")))]
pub use official::{ExternalDataLoadReport, ExternalDataLoopReport, OfficialExternalDataOptions};
pub(crate) mod cache;
pub use cache::{
    DEFAULT_ORDERED_CACHE_MAX_RESIDENT_BYTES, OrderedCacheAutosave, OrderedCacheMode,
    OrderedCacheProgramSaveReport, OrderedCacheProgramStatistics, OrderedCacheSaveReport,
    OrderedCacheSettings, OrderedCacheStatistics, OrderedCacheWarmReport,
    RustRedOrderedStepCacheSaveReport, RustRedOrderedStepCacheShardStatistics,
    RustRedOrderedStepCacheStatistics,
};
pub use p_concurrency::PRequestConcurrency;
pub use p_data::PTerminalRecord;
pub use p_relations::{
    P_PACKAGE_RELATIONS_DIRECTORY, P_RELATION_CACHE_DIRECTORY, PDispatchCounters,
    PRelationCacheLocation, PRelationCacheSettings, PRelationCacheStatistics,
    VAKINT_CACHE_DIR_VARIABLE,
};
pub(crate) mod shipped_cache;
pub use shipped_cache::{
    METADATA_SCHEMA as SHIPPED_ORDERED_CACHE_SCHEMA, OrderedCacheExportReport,
    ShippedOrderedCacheCheck, ShippedOrderedCacheMetadata, ShippedOrderedCacheProgram,
    ShippedOrderedCacheStatus, ShippedOrderedCacheUse, ordered_cache_producer,
};
mod factor_projection;
mod factor_provider;
pub(crate) mod five_loop;
pub(crate) use five_loop::rustred_evaluates_loop;
mod four_loop;
mod mass_channels;
mod matching;
mod materialize;
pub(crate) mod monitor;
mod numerator;
mod ordered;
pub(crate) mod p_concurrency;
pub(crate) mod p_data;
pub mod p_gate;
// Used by refpath::direct (feature feynkit-ingress) today; shared lowering for later callers.
#[cfg_attr(not(feature = "feynkit-ingress"), allow(dead_code))]
pub mod p_handover;
pub(crate) mod p_integral;
pub(crate) mod p_lowering;
pub(crate) mod p_batch;
pub(crate) mod p_pool;
#[cfg(test)]
mod p_reciprocal_review4_tests;
#[cfg(test)]
mod p_reciprocal_review_tests;
#[cfg(test)]
mod p_reciprocal_tests;
pub(crate) mod p_relations;
pub mod p_route;
pub(crate) mod p_shipped_cache;
pub(crate) mod p_sweep;
pub(crate) mod p_sweep_data;
pub use p_sweep::{PSweepCampaign, PSweepCampaignUnit, PSweepUnitKind};
#[cfg(test)]
mod p_shipped_cache_tests;
pub(crate) mod p_zero;
pub(crate) mod parallel;
#[cfg(test)]
mod postprocessing_profile_tests;
mod request_dump;
#[cfg(test)]
mod terminal;
#[cfg(test)]
mod test_data;

#[cfg(feature = "experimental-rustred")]
pub mod experimental;
#[cfg(not(feature = "experimental-rustred"))]
// Ordinary 4L evaluation shares the implementation; optional public diagnostics
// and offline preparation APIs remain unused when this module is private.
#[allow(dead_code)]
mod experimental;

use monitor::MonitorContext;
use rustred::solver::CandidateRoutedApplicationObserver;
use std::fmt;
use std::path::PathBuf;

use symbolica::atom::{Atom, AtomView};
use thiserror::Error;

use crate::{EvaluationMethod, ReplacementRules, Topology, Vakint, VakintError, VakintSettings};

use matching::MatchedScalarFamily;

/// One contribution after the shared topology witness and numerator routing.
/// Ordered reduction batches all contributions before expanding any integral.
pub(crate) struct MatchedContribution {
    pub(crate) numerator: Atom,
    pub(crate) matched: ReplacementRules,
}

/// How the final RustRed masters are represented.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord)]
pub enum RustRedMasterMode {
    Retain,
    Symbolic,
    #[default]
    Numerical,
}

impl fmt::Display for RustRedMasterMode {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Retain => "retain",
            Self::Symbolic => "symbolic",
            Self::Numerical => "numerical",
        })
    }
}

/// Options for the FORM-independent RustRed scalar-integral evaluator.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RustRedEvaluationOptions {
    pub master_mode: RustRedMasterMode,
}

impl Default for RustRedEvaluationOptions {
    fn default() -> Self {
        Self {
            master_mode: RustRedMasterMode::Numerical,
        }
    }
}

impl fmt::Display for RustRedEvaluationOptions {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "master_mode={}", self.master_mode)
    }
}

/// Errors owned by the RustRed scalar-evaluation adapter.
#[derive(Debug, Error, PartialEq, Eq)]
#[non_exhaustive]
pub enum RustRedEvaluationError {
    #[error("RustRed resource limit: {0}")]
    ResourceLimit(#[from] symbolica::utils::resources::ResourceLimitError),
    #[error("RustRed external data: {detail}")]
    ExternalData { detail: String },
    #[error("RustRed master data capability: {detail}")]
    MasterCapability { detail: String },
    /// vk5l WP4 (plan VK5L §3.2): a typed refusal of the RustRed p library,
    /// passed through unchanged: `error` is RustRed's
    /// [`rustred::propagator::error::PError::OutsideBox`] (a key of a boxed
    /// node outside its box, with the violated bound),
    /// [`PError::OutsideCertifiedSet`](rustred::propagator::error::PError::OutsideCertifiedSet)
    /// (outside the certified key set of a boxed node) or
    /// [`PError::NodeNotClosed`](rustred::propagator::error::PError::NodeNotClosed)
    /// (a node the package declares not closed, e.g. T266), each naming the
    /// node, the key, the original RustRed request and the command line that
    /// reproduces it; `integrals` names the vakint integrals of the request and
    /// `build` the RustRed build the reproduction needs (arity 20 at five
    /// loops). [`Self::p_refusal`] returns the RustRed error.
    #[error("{error}, reducing the p-integrals {integrals} with the RustRed p library{build}")]
    PRefusal {
        error: Box<rustred::propagator::error::PError>,
        integrals: String,
        build: String,
    },
    /// The sweep of a p request ([`crate::RustRedPSweepSettings`]) costs more
    /// than the limit: its packages are written and nothing was swept. The
    /// call that finds their results in the same directory continues.
    #[error("{0}")]
    PSweepCampaign(Box<PSweepCampaign>),
    /// The sweep of a p request failed: RustRed's error
    /// ([`PError::Sweep`](rustred::propagator::error::PError::Sweep)), e.g. a
    /// campaign result of another demand.
    #[error("{error}, sweeping the p-integrals {integrals}")]
    PSweep {
        error: Box<rustred::propagator::error::PError>,
        integrals: String,
    },
    /// BOUND: a key of a p request whose own reduction exceeds the in-process
    /// memory bound ([`crate::RustRedPSweepSettings::memory_bound`]), passed
    /// through unchanged: `error` is RustRed's
    /// [`PError::ChunkOverBound`](rustred::propagator::error::PError::ChunkOverBound)
    /// (the key, the bound, the anonymous memory measured at the stop and at
    /// the chunk's start); `integrals` names the vakint integrals of the
    /// request. A refusal of resources (a larger bound may pass), not of the
    /// key. [`Self::chunk_over_bound`] returns RustRed's refusal.
    #[error("{error}, reducing the p-integrals {integrals} with the RustRed p library")]
    PChunkOverBound {
        error: Box<rustred::propagator::error::PError>,
        integrals: String,
    },
    /// BOUND: a memory bound with isolation
    /// ([`crate::RustRedPMemoryBound::isolate`]: each chunk in a forked
    /// child) under vakint's own request concurrency above one: refused
    /// before any request, since a child forked while another request thread
    /// holds a lock can wait on it forever.
    #[error(
        "the p memory bound with isolation (each chunk in a forked child) is refused with p_request_concurrency above one \
         (max_in_flight = {max_in_flight}): a child forked while another request thread holds a lock can wait on it forever"
    )]
    PBoundIsolationRefused { max_in_flight: usize },
    /// BOUND: a memory bound with isolation while a vakint monitor runs in
    /// this process (`evaluate_with_monitor`, `evaluate_integral_with_monitor`,
    /// `RustRedMonitorScope::run` with monitoring on): its threads write to
    /// standard error beside the call, so a forked child can wait on their
    /// lock. Refused before any request.
    #[error(
        "the p memory bound with isolation (each chunk in a forked child) is refused while a vakint monitor runs: \
         its threads work beside the call and a forked child can wait on a lock they hold"
    )]
    PBoundIsolationUnderMonitor,
    /// BOUND: RustRed's chunking is in force for the p library
    /// (`PLibrary::set_chunking`, or `RUSTRED_P_CHUNK_MEMORY_GB` in the
    /// environment) without [`crate::RustRedPSweepSettings::memory_bound`]:
    /// RustRed would chunk every request and, by its default, run each chunk
    /// in a forked child. vakint forks only when its settings ask for it, so
    /// this is refused before any request; set `memory_bound` instead.
    #[error(
        "RustRed's chunking is on for the p library (PLibrary::set_chunking or RUSTRED_P_CHUNK_MEMORY_GB) without \
         RustRedPSweepSettings::memory_bound: refused (RustRed would run its chunks in forked children); set memory_bound instead"
    )]
    PChunkingWithoutBound,
    /// The sweep of a p request costs more than
    /// [`crate::RustRedPSweepSettings::cost_limit_core_hours`] and there is no
    /// [`crate::RustRedPSweepSettings::campaign_directory`] for its package:
    /// nothing was swept.
    #[error(
        "the sweep of the p-integrals {integrals} costs an estimated {:.2} core-hours, above rustred_p_sweep's \
         limit of {:.2}, and there is no campaign_directory for its package",
        *estimated_core_seconds as f64 / 3600.0,
        *limit_core_seconds as f64 / 3600.0
    )]
    PSweepOverLimit {
        integrals: String,
        estimated_core_seconds: u64,
        limit_core_seconds: u64,
    },
    /// A campaign result with values whose sweeps were not certified, or whose
    /// certification it does not record (the result's `statistics`:
    /// `uncertified`, else `values` minus `certified`; `uncertified = 0` here
    /// means that the result records neither, `values` then being the count it
    /// records, if any), refused unless
    /// [`crate::RustRedPSweepSettings::accept_uncertified`] is on.
    #[error(
        "the campaign result {} {}; run the package with certificate_points > 0, or set \
         rustred_p_sweep.accept_uncertified (p-integrals {integrals})",
        directory.display(),
        uncertified_text(*uncertified, *values)
    )]
    PSweepUncertified {
        directory: PathBuf,
        uncertified: usize,
        values: usize,
        integrals: String,
    },
    /// Stored sweep data were expected
    /// ([`crate::RustRedPSweepSettings::require_data`]) and the lookup of
    /// `data = FromExternalData` found none for the p library in use:
    /// `library` is its directory (or its origin when it has none), `reason`
    /// the case.
    #[error(
        "rustred_p_sweep.require_data is set and no stored sweep data were found for the p library {library}: \
         {reason}. With data = FromExternalData vakint reads them only beside the library directory it loaded: \
         <parent>/manifest.json, key sweep_data, where <parent> is the directory named p_integral that holds the \
         library directory, with an entry of schema {schema} bound to the library's identity and its directory \
         (p-sweep-<a>-<b>) next to the library",
        schema = rustred::propagator::sweep_data::SWEEP_DATA_SCHEMA
    )]
    PSweepDataNotFound { library: String, reason: String },
    #[error("RustRed application lock is poisoned")]
    CacheLockPoisoned,
    #[error("RustRed cache operation failed: {source}")]
    CacheOperation { source: rustred_app::AppError },
    #[error("RustRed Ordered step cache: {detail}")]
    OrderedStepCache { detail: String },
    #[deprecated(
        since = "0.1.2",
        note = "retained for source compatibility with the pre-artifact RustRed seam"
    )]
    #[error(
        "RustRed scalar reduction is not yet available for the matched {loop_count}-loop topology"
    )]
    ReducerUnavailable { loop_count: usize },
    #[error("RustRed has no sealed scalar artifact for this matched family: {detail}")]
    UnsupportedMatchedFamily { detail: String },
    #[error(
        "RustRed has no shipped scalar artifact for the {loop_count}-loop family yet: {detail}"
    )]
    FourLoopArtifactUnavailable { loop_count: usize, detail: String },
    #[error("five-loop RustRed evaluation requires a loaded saved application package")]
    SavedApplicationUnavailable,
    #[error("RustRed could not read propagator {propagator} power as an integer: {power}")]
    InvalidPower { propagator: usize, power: String },
    #[error("RustRed rejected the matched single-scale vacuum family: {detail}")]
    InvalidMatchedFamily { detail: String },
    #[error("RustRed could not load the shipped {family} artifact: {detail}")]
    ArtifactLoad {
        family: &'static str,
        detail: String,
    },
    #[error("RustRed could not construct the integral key: {detail}")]
    IntegralKey { detail: String },
    #[error("RustRed could not reduce the matched integral: {detail}")]
    Reduction { detail: String },
    #[error("RustRed could not lower the scalar numerator: {detail}")]
    ScalarNumerator { detail: String },
    #[error("RustRed returned an unsupported {family} terminal master {powers:?}")]
    UnsupportedMaster {
        family: &'static str,
        powers: Vec<i64>,
    },
    #[error("RustRed common-mass exponent {exponent} does not fit Vakint's exact exponent type")]
    MassExponentOverflow { exponent: i128 },
    #[error(
        "RustRed common-mass exponent overflowed while adding reduction power {reduction} and scalar-numerator power {numerator}"
    )]
    MassExponentAdditionOverflow { reduction: i128, numerator: u32 },
}

/// What [`RustRedEvaluationError::PSweepUncertified`] says of the result.
fn uncertified_text(uncertified: usize, values: usize) -> String {
    if uncertified == 0 {
        format!("records no certification of its values ({values} values recorded)")
    } else {
        format!(
            "has {uncertified} of its {values} values without a certificate (or without a record of one)"
        )
    }
}

impl RustRedEvaluationError {
    /// vk5l WP4: the RustRed p library's typed refusal (`OutsideBox`,
    /// `OutsideCertifiedSet`, `NodeNotClosed`) behind this error, if any:
    /// node, key, violated bound, request and reproduction command are its
    /// fields.
    pub fn p_refusal(&self) -> Option<&rustred::propagator::error::PError> {
        match self {
            Self::PRefusal { error, .. } => Some(error),
            _ => None,
        }
    }

    /// BOUND: RustRed's refusal behind [`Self::PChunkOverBound`] (the key
    /// above the memory bound, the bound and the measured anonymous memory).
    pub fn chunk_over_bound(&self) -> Option<&rustred::propagator::chunking::PChunkRefusal> {
        match self {
            Self::PChunkOverBound { error, .. } => match error.as_ref() {
                rustred::propagator::error::PError::ChunkOverBound(refusal) => Some(refusal),
                _ => None,
            },
            _ => None,
        }
    }

    pub(super) fn from_native(error: impl std::error::Error + 'static) -> Self {
        match Self::resource_cause(&error) {
            Some(resource) => Self::ResourceLimit(resource.clone()),
            None => Self::Reduction {
                detail: error.to_string(),
            },
        }
    }

    pub(super) fn resource_cause<'a>(
        error: &'a (dyn std::error::Error + 'static),
    ) -> Option<&'a symbolica::utils::resources::ResourceLimitError> {
        let mut source = Some(error);
        while let Some(error) = source {
            if let Some(error) =
                error.downcast_ref::<symbolica::utils::resources::ResourceLimitError>()
            {
                return Some(error);
            }
            // io::Error's source() delegates to the wrapped error's source(),
            // which can skip a ResourceLimitError leaf entirely.
            source = match error
                .downcast_ref::<std::io::Error>()
                .and_then(std::io::Error::get_ref)
            {
                Some(inner) => Some(inner as &(dyn std::error::Error + 'static)),
                None => error.source(),
            };
        }
        None
    }
}

/// Debug wall time of one post-reduction phase, logged at `debug` level with
/// target `vakint::postprocessing` (`RUST_LOG=vakint::postprocessing=debug`).
/// Nothing is measured or printed unless that level is enabled.
pub(crate) fn log_phase(phase: &str, started: Option<std::time::Instant>) {
    if let Some(started) = started {
        log::debug!(
            target: "vakint::postprocessing",
            "phase={phase} elapsed_seconds={:.6}",
            started.elapsed().as_secs_f64()
        );
    }
}

/// The start of a phase timed by [`log_phase`]; `None` when the log level is off.
pub(crate) fn phase_start() -> Option<std::time::Instant> {
    log::log_enabled!(target: "vakint::postprocessing", log::Level::Debug)
        .then(std::time::Instant::now)
}

/// Worker threads for the independent caller-side work around a native
/// reduction: guard and retained-coefficient materialization and the retained
/// catalogue combination. Each item is computed exactly as on one thread and
/// the results are consumed in input order, so the output never depends on
/// this count; `1` runs everything inline on the calling thread. Follows
/// [`VakintSettings::n_cores`].
pub(crate) fn postprocessing_threads(settings: &VakintSettings) -> usize {
    settings.n_cores.max(1)
}

/// The Ordered scheduler of four- and five-loop requests: worker threads
/// follow [`VakintSettings::n_cores`] (`1` is RustRed's sequential scheduler
/// on the calling thread, with no pool), with RustRed's default window. The
/// result is identical for every setting. Closed one- to three-loop programs
/// always use the sequential scheduler.
pub(crate) fn ordered_scheduler(
    settings: &VakintSettings,
) -> rustred::reduction::OrderedSchedulerOptions {
    rustred::reduction::OrderedSchedulerOptions::with_threads(settings.n_cores.max(1))
}

/// Whether the opt-in scalar backend owns a shipped program for this matcher class.
pub(crate) fn supports(
    settings: &VakintSettings,
    topology: &Topology,
    options: &RustRedEvaluationOptions,
) -> bool {
    let _ = (settings, options);
    MatchedScalarFamily::try_from_topology(topology).is_ok()
        || four_loop::supports(topology)
        || five_loop::supports(topology)
        || p_integral::supports(topology)
}

/// Native application options of one request. Vakint always reduces with
/// RustRed's ordered scheduler and preserves exact uncovered leaves; the
/// `reduction_strategy` of [`VakintSettings::rustred_application_options`] is
/// ignored. The Ordered weight arithmetic comes from
/// [`VakintSettings::ordered_weight_arithmetic`]; the scheduler threads and
/// the five-loop route-verification workers follow [`VakintSettings::n_cores`].
pub(crate) fn application_options(
    settings: &VakintSettings,
) -> rustred_app::SavedApplicationOptions {
    rustred_app::SavedApplicationOptions {
        reduction_strategy: rustred::reduction::ReductionStrategy::Ordered,
        unresolved_policy: rustred::solver::UnresolvedPolicy::Preserve,
        ordered_weight_arithmetic: five_loop_ordered_weight_arithmetic(settings),
        ordered_scheduler: ordered_scheduler(settings),
        preparation_workers: settings.n_cores,
        ..settings.rustred_application_options
    }
}

/// Ordered weight arithmetic of five-loop requests: the saved-application
/// requests of the five-loop vacuum path and the p-integral requests on the
/// tables (`PRequestOptions::arithmetic_for`).
///
/// With the default selection ([`crate::OrderedWeightArithmetic::is_default_selection`]),
/// five-loop requests use `modular_sampled` on the same workers; an explicit
/// selection, including an explicit `modular_polynomial`, is kept. Every
/// arithmetic returns the same exact result.
///
/// The reason differs between the two paths. On the vacuum path RustRed
/// composes the raw terminals of a modular request with the package's
/// published terminal rows modulo every prime, before the rational
/// reconstruction (compose before lift), so only the coefficients on the
/// masters are reconstructed; their degree in `d` is far below that of the raw
/// terminal coefficients, and `modular_sampled` replays the recorded walk at as
/// many points as that degree needs, while `modular_polynomial` carries weights
/// of the raw-terminal size through every replay. p-integral requests are not
/// composed; for them the choice is measured: from about 180 factors in the
/// factor basis of the weights upward the sampled replay is 6 to 8 times faster
/// than the partial-fraction replay of `modular_polynomial`, light production
/// requests with 583 to 1,301 factors take 1.2 to 4.5 times as long in total
/// with partial fractions, and the outputs were byte-identical in every pair
/// that finished. Below about 180 factors no case was found where partial
/// fractions are faster (the replay is then a negligible part of a request).
pub(crate) fn five_loop_ordered_weight_arithmetic(
    settings: &VakintSettings,
) -> crate::RustRedOrderedWeightArithmetic {
    let selection = settings.ordered_weight_arithmetic;
    if !selection.is_default_selection() {
        return settings.rustred_ordered_weight_arithmetic();
    }
    let sampled = crate::OrderedWeightArithmetic::modular_sampled();
    match selection.threads() {
        Some(threads) => sampled.with_threads(threads),
        None => sampled,
    }
    .resolve(settings.n_cores)
}

/// Whether the data needed to reduce a supported topology is loaded. One to
/// three loops use the vendored artifacts; four and five loops need external
/// data or, at five loops, a configured application package. A p-integral
/// needs a p library whose scope contains its loop count (`p_data`); without
/// one it goes to Forcer.
pub(crate) fn has_data(vakint: &Vakint, settings: &VakintSettings, topology: &Topology) -> bool {
    if let Topology::Propagator(integral) = topology {
        return p_integral::has_p_data(vakint, integral.n_loops);
    }
    match topology.get_integral().n_loops {
        4 => vakint
            .rustred_data
            .as_ref()
            .is_some_and(|data| data.four_loop.is_some()),
        5 => settings.rustred_artifact_path.is_some() || vakint.has_rustred_loop(5),
        _ => true,
    }
}

/// Whether `method` is RustRed for a p-integral that no p library of the
/// engine covers. `Vakint::evaluation_method` never falls back to such a
/// method: the p-integral keeps Forcer's error (`ForcerUnavailable` without
/// FORM 5, else `NoEvaluationMethodFound`), as before the p backend existed
/// (`docs/p_integrals.md`, section 5).
pub(crate) fn p_integral_without_library(
    vakint: &Vakint,
    settings: &VakintSettings,
    topology: &Topology,
    method: &EvaluationMethod,
) -> bool {
    matches!(topology, Topology::Propagator(_))
        && matches!(method, EvaluationMethod::RustRed(_))
        && !has_data(vakint, settings, topology)
}

impl Vakint {
    /// Reduce one already-matched and simultaneously routed scalar integral.
    ///
    /// `integral_specs` is the sole topology/routing witness. This adapter does
    /// not rematch a graph and never dispatches on a topology name.
    pub(crate) fn rustred_evaluate(
        &self,
        settings: &VakintSettings,
        numerator: AtomView,
        integral_specs: &ReplacementRules,
        options: &RustRedEvaluationOptions,
    ) -> Result<Atom, VakintError> {
        let raw = self.rustred_reduce(settings, numerator, integral_specs)?;
        self.finalize_rustred(
            raw,
            settings,
            integral_specs.canonical_topology.get_integral().n_loops,
            options.master_mode,
            None,
        )
    }

    pub(crate) fn finalize_rustred(
        &self,
        raw: Atom,
        settings: &VakintSettings,
        loop_count: usize,
        mode: RustRedMasterMode,
        observation: Option<&mut CandidateRoutedApplicationObserver<'_>>,
    ) -> Result<Atom, VakintError> {
        let _timing = crate::timing::reduce();
        // Ordered reduction combines all normalized contributions first, so
        // simplify real logarithms and zero powers once here, before master
        // substitution, rather than per contribution.
        let started = phase_start();
        let raw = crate::utils::simplify_real(raw.as_view());
        log_phase("finalize_simplify_real", started);
        let data = self.rustred_data()?;
        let announced = self.announced_bare_masters()?;
        let result = if mode == RustRedMasterMode::Retain {
            data.masters.retain(
                raw,
                &announced,
                observation,
                postprocessing_threads(settings),
            )
        } else {
            if !announced.is_empty() {
                let started = phase_start();
                data.masters.require_coefficients(
                    &masters::MasterCatalog::combine_master_coefficients(
                        raw.clone(),
                        postprocessing_threads(settings),
                    ),
                    &announced,
                )?;
                log_phase("finalize_announced_check", started);
            }
            data.masters.finalize(raw, settings, loop_count, mode)?
        };
        // The catalogue checks its own substitution; every RustRed entry
        // point (single integral, ordered batch, term) passes here as well.
        crate::truncation_guard::ensure_known_orders(
            &result,
            crate::utils::vakint_macros::vk_symbol!(&settings.epsilon_symbol),
            settings
                .number_of_terms_in_epsilon_expansion
                .checked_sub(i64::try_from(loop_count).map_err(data::failure)?)
                .and_then(|value| value.checked_sub(1)),
            "RustRed",
            crate::truncation_guard::plain_name,
        )?;
        if settings.use_dot_product_notation {
            Ok(result)
        } else {
            let indexed = Vakint::convert_from_dot_notation(result.as_view());
            Ok(crate::VakintTerm::repair_expanded_spenso_vector_slots(
                indexed.as_view(),
            ))
        }
    }

    /// Reduce and normalize without inspecting coefficient availability. The
    /// expression owner combines all contributions before materializing masters.
    pub(crate) fn rustred_reduce(
        &self,
        settings: &VakintSettings,
        numerator: AtomView,
        integral_specs: &ReplacementRules,
    ) -> Result<Atom, VakintError> {
        self.rustred_reduce_observed(settings, numerator, integral_specs, None)
    }

    pub(crate) fn rustred_reduce_observed(
        &self,
        settings: &VakintSettings,
        numerator: AtomView,
        integral_specs: &ReplacementRules,
        observation: Option<&mut CandidateRoutedApplicationObserver<'_>>,
    ) -> Result<Atom, VakintError> {
        self.rustred_reduce_ordered(
            settings,
            vec![MatchedContribution {
                numerator: numerator.to_owned(),
                matched: integral_specs.clone(),
            }],
            observation,
            None,
        )
    }
}

#[cfg(test)]
mod selection_tests {
    use crate::{
        EvaluationMethod, EvaluationOrder, FMFTOptions, MATADOptions, RustRedEvaluationOptions,
        Vakint, VakintSettings, topologies::Topology, utils::vakint_macros::vk_parse,
    };

    const FOUR_LOOP_H: &str = "topo(prop(1,edge(5,1),k(1),muvsq,1)*prop(2,edge(2,6),k(2),muvsq,1)\
        *prop(3,edge(6,5),k(3),muvsq,1)*prop(4,edge(3,4),k(4),muvsq,1)\
        *prop(5,edge(4,5),k(1)-k(3),muvsq,1)*prop(6,edge(6,3),k(2)-k(3),muvsq,1)\
        *prop(7,edge(4,1),k(3)-k(1)+k(4),muvsq,1)*prop(8,edge(2,3),k(3)-k(2)+k(4),muvsq,1)\
        *prop(9,edge(1,2),k(3)+k(4),muvsq,1))";

    fn topology(engine: &Vakint, integral: &str) -> Topology {
        let mut matched = engine
            .topologies
            .match_topologies_to_user_input(vk_parse!(integral).unwrap().as_view(), false)
            .unwrap()
            .unwrap();
        matched.apply_replacement_rules().unwrap();
        matched.canonical_topology
    }

    fn order(methods: Vec<EvaluationMethod>) -> VakintSettings {
        VakintSettings {
            evaluation_order: EvaluationOrder(methods),
            ..Default::default()
        }
    }

    #[test]
    fn rustred_yields_to_a_later_backend_only_without_its_data() {
        let rustred = EvaluationMethod::RustRed(RustRedEvaluationOptions::default());
        let with_fmft = order(vec![
            rustred.clone(),
            EvaluationMethod::FMFT(FMFTOptions::default()),
        ]);
        let rustred_only = order(vec![rustred.clone()]);
        let bare = Vakint::new().unwrap();
        let four_loop = topology(&bare, FOUR_LOOP_H);
        assert!(matches!(
            bare.evaluation_method(&with_fmft, &four_loop),
            Some(EvaluationMethod::FMFT(_))
        ));
        // Without a supporting alternative RustRed reports its missing data.
        assert!(matches!(
            bare.evaluation_method(&rustred_only, &four_loop),
            Some(EvaluationMethod::RustRed(_))
        ));
        let loaded = super::test_data::external_engine();
        assert!(matches!(
            loaded.evaluation_method(&with_fmft, &four_loop),
            Some(EvaluationMethod::RustRed(_))
        ));
        // One to three loops use the vendored programs.
        let with_matad = order(vec![
            rustred,
            EvaluationMethod::MATAD(MATADOptions::default()),
        ]);
        let three_loop = topology(&bare, "topo(I3L(muvsq,1,1,1,1,1,1))");
        assert!(matches!(
            bare.evaluation_method(&with_matad, &three_loop),
            Some(EvaluationMethod::RustRed(_))
        ));
    }
}

#[cfg(test)]
mod five_loop_arithmetic_tests {
    use super::five_loop_ordered_weight_arithmetic;
    use crate::{OrderedWeightArithmetic, VakintSettings};

    /// Only the default selection switches five-loop requests to
    /// `modular_sampled` (on `n_cores` workers, or on the workers it fixes);
    /// an explicit selection is kept, also an explicit `modular_polynomial`.
    #[test]
    fn five_loop_requests_use_modular_sampled_only_for_the_default_selection() {
        let base = VakintSettings {
            n_cores: 3,
            ..Default::default()
        };
        let resolved = five_loop_ordered_weight_arithmetic(&base);
        assert_eq!(
            (resolved.name(), resolved.threads()),
            ("modular_sampled", 3)
        );
        let fixed = VakintSettings {
            ordered_weight_arithmetic: OrderedWeightArithmetic::default().with_threads(2),
            ..base.clone()
        };
        let resolved = five_loop_ordered_weight_arithmetic(&fixed);
        assert_eq!(
            (resolved.name(), resolved.threads()),
            ("modular_sampled", 2)
        );
        for explicit in [
            OrderedWeightArithmetic::modular_polynomial(),
            "modular_polynomial".parse().unwrap(),
            OrderedWeightArithmetic::exact(),
        ] {
            let settings = VakintSettings {
                ordered_weight_arithmetic: explicit,
                ..base.clone()
            };
            assert_eq!(
                five_loop_ordered_weight_arithmetic(&settings),
                settings.rustred_ordered_weight_arithmetic()
            );
            assert_ne!(
                five_loop_ordered_weight_arithmetic(&settings).name(),
                "modular_sampled"
            );
        }
    }
}
