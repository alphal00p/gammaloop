//! The p-integral stages as separate calls with captured boundaries.
//!
//! vakint evaluates a massive-closure p-integral in five stages: a) numerator
//! contraction, b) tensor reduction, c) lowering onto the registered integral
//! families of the RustRed p library, d) reduction to terminal keys with
//! coefficients exact in `d`, e) master substitution and ε expansion. The
//! inline entry points ([`MassiveClosure::evaluate_direct_batch`],
//! [`MassiveClosure::evaluate_batch`], [`RemainderBoundary::evaluate_with_stats`])
//! run c)-e) at once and stay the default. This module captures the output of
//! c) ([`LoweredCapture`]): exact rational rows keyed by the finalisation
//! context, the RustRed channel, the ε-basis function and the integral key,
//! plus an additive remnant of what is evaluated at once, so that the rows of
//! many graphs can be merged before d) and e) run once per bucket.
//!
//! Every input of a staged call is accounted for exactly once
//! ([`Disposition`]): as rows, as an already-evaluated remnant value, as a
//! certified zero, or as an explicit refusal ([`RemnantPolicy`]).
//!
//! The binding design is `STAGES-DESIGN.md` of the stage lane (work packages
//! WP1-WP6); this file holds WP1: capture 1 on the integer-power paths.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex};
use std::time::Instant;

use serde::{Deserialize, Serialize};
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::domains::rational::Rational;

pub use rustred::algebra::Coefficient;
pub use rustred::family::IntegralKey;
pub use rustred::propagator::PresentationId;

use super::{
    BoundaryOptions, BoundaryStats, DirectClosureInput, LoweredClosure, MassiveClosure,
    RemainderBoundary,
};
use crate::rustred_evaluation::p_integral::{Channel, FoldMode, FoldedInputs};
use crate::symbols::S;
use crate::utils::vakint_macros::vk_symbol;
use crate::{
    EvaluationMethod, LoopNormalizationFactor, RustRedMasterMode, Vakint, VakintError,
    VakintSettings,
};

/// The meaning of rows, channels, bases and contexts of the captures. Bump on
/// any change of that meaning: captures of different semantics never merge.
pub const STAGE_SEMANTICS: &str = "vakint.p-stages.semantics.1";

/// The refusals of the stage functions. Every public function of this module
/// returns it, so a caller can tell a policy refusal ([`Self::NotCapturable`])
/// or a depth refusal ([`Self::DepthBelowRequired`]) from an evaluation error.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum StageError {
    /// Two captures (or a capture and the settings) disagree on a header field.
    #[error("incompatible stage captures: {field} differs ({left} versus {right})")]
    Incompatible {
        field: &'static str,
        left: String,
        right: String,
    },
    /// The result would be exact only below the required ε order.
    #[error(
        "the stage result is exact only through order {exact_through} in epsilon, below the required order {required}"
    )]
    DepthBelowRequired { required: i64, exact_through: i64 },
    /// The [`RemnantPolicy`] refused to evaluate this input inline.
    #[error("not capturable under the remnant policy: {disposition:?}")]
    NotCapturable { disposition: Disposition },
    /// A precondition of the staged path does not hold; use the inline path.
    #[error("staged p-integral path: {0}; use the inline path")]
    Precondition(String),
    /// A capture file or form is damaged (codec refusals).
    #[error("damaged stage capture at {location}: {detail}")]
    Damaged { location: String, detail: String },
    /// An invalid argument or a broken invariant.
    #[error("invalid stage input: {0}")]
    Invalid(String),
    /// An error of the underlying evaluation.
    #[error(transparent)]
    Vakint(#[from] VakintError),
}

impl From<StageError> for VakintError {
    fn from(error: StageError) -> Self {
        match error {
            StageError::Vakint(error) => error,
            other => VakintError::EvaluationError(other.to_string()),
        }
    }
}

impl From<crate::RustRedEvaluationError> for StageError {
    fn from(error: crate::RustRedEvaluationError) -> Self {
        StageError::Vakint(error.into())
    }
}

// ---------------------------------------------------------------- accounting

/// Why an input part was evaluated at capture time into the [`Remnant`].
#[non_exhaustive]
#[derive(
    Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
pub enum RemnantReason {
    /// A loop-free (local) term: finalised at cut loop count zero.
    Local,
    /// A request routed to Forcer (Forcer method, `BETA_RUSTRED_MAX_RANK`).
    Forcer,
    /// An analytic (ε-dependent) weight: evaluated by the raised cut.
    Analytic,
}

/// Why an input part is a certified zero.
#[non_exhaustive]
#[derive(
    Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
pub enum ZeroReason {
    /// The input atom is zero.
    ZeroInput,
    /// A scaleless p-integral (`normalize_propagator` false).
    Scaleless,
    /// A Forcer-routed term whose Forcer input has no part.
    EmptyForcerInput,
}

/// What became of one leaf of a staged call.
#[non_exhaustive]
#[derive(
    Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
pub enum Outcome {
    /// Lowered into rows of the capture.
    Rows,
    /// Evaluated at capture time into the remnant.
    Remnant(RemnantReason),
    /// A certified zero.
    Zero(ZeroReason),
}

/// The position of a leaf: the unit (`input`: index into the call's input
/// slice, or the boundary pattern), and when the unit went through the
/// ordinary path, the index of its topology factor (`part`) and of the term in
/// that factor's expression (`term`).
#[derive(
    Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
pub struct InputPath {
    pub input: u32,
    pub part: Option<u32>,
    pub term: Option<u32>,
}

impl InputPath {
    /// The whole unit `input`.
    pub(crate) fn unit(input: u32) -> Self {
        Self {
            input,
            part: None,
            term: None,
        }
    }

    /// The topology factor `part` of unit `input`.
    pub(crate) fn part(input: u32, part: u32) -> Self {
        Self {
            input,
            part: Some(part),
            term: None,
        }
    }

    /// The term `term` of the topology factor `part` of unit `input`.
    pub(crate) fn term(input: u32, part: u32, term: u32) -> Self {
        Self {
            input,
            part: Some(part),
            term: Some(term),
        }
    }
}

/// The audit record of one leaf (A6 of the design).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct Disposition {
    /// [`LowerOptions::origin`] of the call that produced it.
    pub origin: String,
    pub path: InputPath,
    pub outcome: Outcome,
    /// The direct reader's decline reason, when the unit went through the
    /// ordinary (batch) path.
    pub via_ordinary: Option<String>,
    /// What was evaluated or why (empty for `Rows` leaves).
    pub detail: String,
}

/// The leaf counts of one staged call.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[non_exhaustive]
pub struct Accounting {
    /// Units (inputs or boundary patterns) of the call.
    pub inputs: usize,
    /// Leaves over all units (`rows + remnant + zero`).
    pub leaves: usize,
    pub rows: usize,
    pub remnant: usize,
    pub zero: usize,
    /// Leaves of units that went through the ordinary path after a decline.
    pub via_ordinary: usize,
}

/// Which non-capturable inputs a staged call may evaluate inline into the
/// remnant. [`Self::evaluate_all`] (the default) allows every reason;
/// [`Self::capture_only`] allows none, so the call fails with
/// [`StageError::NotCapturable`] BEFORE evaluating such an input.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RemnantPolicy {
    all: bool,
    allowed: BTreeSet<RemnantReason>,
}

impl RemnantPolicy {
    /// Every non-capturable input is evaluated into the remnant (the default).
    pub fn evaluate_all() -> Self {
        Self {
            all: true,
            allowed: BTreeSet::new(),
        }
    }

    /// Any remnant outcome is a [`StageError::NotCapturable`] instead.
    pub fn capture_only() -> Self {
        Self {
            all: false,
            allowed: BTreeSet::new(),
        }
    }

    /// This policy, also allowing `reason` (e.g.
    /// `capture_only().allowing(RemnantReason::Local)`).
    pub fn allowing(mut self, reason: RemnantReason) -> Self {
        self.allowed.insert(reason);
        self
    }

    /// Whether a remnant leaf of `reason` is evaluated (else refused).
    pub fn allows(&self, reason: RemnantReason) -> bool {
        self.all || self.allowed.contains(&reason)
    }
}

impl Default for RemnantPolicy {
    fn default() -> Self {
        Self::evaluate_all()
    }
}

/// Options of a staged lowering ([`lower`] and the twins).
#[derive(Clone, Debug, Default)]
#[non_exhaustive]
pub struct LowerOptions {
    /// What may be evaluated inline into the remnant.
    pub remnant: RemnantPolicy,
    /// Stamped into every [`Disposition`] (e.g. `"graph=72164 rem=3"`).
    pub origin: String,
    /// Copied into the header; never used in values.
    pub provenance: BTreeMap<String, String>,
}

// ---------------------------------------------------------------- statistics

/// Wall time, CPU and memory of one stage call (A7 of the design). Every
/// optional value is `None` where the kernel interface is not readable.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub struct ResourceRecord {
    pub wall_seconds: f64,
    /// CPU of the calling thread ([`crate::timing::thread_cpu_ns`]).
    pub thread_cpu_seconds: Option<f64>,
    /// CPU of the whole process (`/proc/self/stat` utime + stime), which
    /// includes worker threads.
    pub process_cpu_seconds: Option<f64>,
    /// The process's resident high-water mark (`VmHWM`) before and after.
    pub peak_rss_before_bytes: Option<u64>,
    pub peak_rss_after_bytes: Option<u64>,
    /// The resident set (`VmRSS`) after.
    pub rss_after_bytes: Option<u64>,
}

/// What one staged lowering did (A7 of the design).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub struct LowerStats {
    pub resources: ResourceRecord,
    /// [`LoweredCapture::size`] of the result.
    pub contexts: usize,
    pub channels: usize,
    pub bases: usize,
    pub rows: usize,
    /// RustRed propagator requests folded into rows.
    pub propagator_requests: usize,
    pub accounting: Accounting,
    /// Remnant leaves per reason.
    pub remnant_counts: BTreeMap<RemnantReason, usize>,
    /// Seconds spent evaluating the remnant (reductions and finalisations
    /// inside the lowering, [`crate::timing::Snapshot`] reduce seconds).
    pub remnant_seconds: f64,
    /// Every leaf, `Rows` included, sorted by `(origin, path)`.
    pub dispositions: Vec<Disposition>,
    /// The boundary statistics of a [`StageInput::Boundary`] lowering.
    pub boundary: Option<BoundaryStats>,
}

/// A wall clock, the thread and process CPU and the memory high-water mark,
/// read at the start and at the end of a stage call.
struct ResourceProbe {
    started: Instant,
    thread_cpu0: Option<u64>,
    process_cpu0: Option<f64>,
    peak0: Option<u64>,
}

/// CPU seconds of the process (`utime + stime` of `/proc/self/stat`).
fn process_cpu_seconds() -> Option<f64> {
    let text = std::fs::read_to_string("/proc/self/stat").ok()?;
    // The command name (field 2) may hold spaces: split after its ')'.
    let rest = &text[text.rfind(')')? + 1..];
    let fields = rest.split_whitespace().collect::<Vec<_>>();
    // Fields from 3 (state) on: utime is field 14, stime field 15.
    let utime: u64 = fields.get(11)?.parse().ok()?;
    let stime: u64 = fields.get(12)?.parse().ok()?;
    let ticks = rustix::param::clock_ticks_per_second();
    if ticks == 0 {
        return None;
    }
    Some((utime + stime) as f64 / ticks as f64)
}

impl ResourceProbe {
    fn start() -> Self {
        Self {
            started: Instant::now(),
            thread_cpu0: crate::timing::thread_cpu_ns(),
            process_cpu0: process_cpu_seconds(),
            peak0: crate::timing::process_peak_rss_bytes(),
        }
    }

    fn finish(&self) -> ResourceRecord {
        let wall_seconds = self.started.elapsed().as_secs_f64();
        let thread_cpu_seconds = match (self.thread_cpu0, crate::timing::thread_cpu_ns()) {
            (Some(before), Some(after)) => Some(after.saturating_sub(before) as f64 * 1e-9),
            _ => None,
        };
        let process_cpu_seconds = match (self.process_cpu0, process_cpu_seconds()) {
            (Some(before), Some(after)) => Some((after - before).max(0.0)),
            _ => None,
        };
        ResourceRecord {
            wall_seconds,
            thread_cpu_seconds,
            process_cpu_seconds,
            peak_rss_before_bytes: self.peak0,
            peak_rss_after_bytes: crate::timing::process_peak_rss_bytes(),
            rss_after_bytes: crate::timing::process_rss_bytes(),
        }
    }
}

// ---------------------------------------------------------------- header

/// The identity of a capture: everything its rows and remnant mean depends
/// on. Captures merge only when [`Self::check_compatible`] holds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StageHeader {
    library: String,
    families: String,
    /// Presentation id → family name of every top the library holds.
    presentations: BTreeMap<u32, &'static str>,
    semantics: String,
    epsilon: String,
    mu_r_sq: String,
    normalization: String,
    dot_notation: bool,
    zero_prune: String,
    fold: String,
    finalizer: String,
    /// Informational (never compared); written by the capture codec (WP3).
    #[allow(dead_code)]
    vakint: String,
    provenance: BTreeMap<String, String>,
    /// Informational (never compared); written by the capture codec (WP3).
    #[allow(dead_code)]
    origin: String,
}

/// The spelling of a normalisation in a header.
fn normalization_spelling(normalization: &LoopNormalizationFactor) -> String {
    match normalization {
        LoopNormalizationFactor::pySecDec => "pySecDec".into(),
        LoopNormalizationFactor::MSbar => "MSbar".into(),
        LoopNormalizationFactor::FMFTandMATAD => "FMFTandMATAD".into(),
        LoopNormalizationFactor::GScheme => "GScheme".into(),
        LoopNormalizationFactor::Custom(expression) => format!("custom {expression}"),
    }
}

/// The normalisation of a header spelling ([`normalization_spelling`]).
fn parse_normalization(spelling: &str) -> Option<LoopNormalizationFactor> {
    Some(match spelling {
        "pySecDec" => LoopNormalizationFactor::pySecDec,
        "MSbar" => LoopNormalizationFactor::MSbar,
        "FMFTandMATAD" => LoopNormalizationFactor::FMFTandMATAD,
        "GScheme" => LoopNormalizationFactor::GScheme,
        other => LoopNormalizationFactor::Custom(other.strip_prefix("custom ")?.to_owned()),
    })
}

/// The full name of a settings symbol (`ε` → `vakint::ε`).
fn symbol_name(name: &str) -> String {
    vk_symbol!(name).get_name().to_string()
}

/// `<finalizer version> catalogue <blake3 of the catalogue's Debug form, or
/// none>`, as the finalised-plan checkpoints key it (massive.rs). The hash is
/// computed once per catalogue instance.
fn finalizer_line(vakint: &Vakint) -> String {
    type Memo = Option<(Arc<super::PMasterCatalogue>, String)>;
    static MEMO: Mutex<Memo> = Mutex::new(None);
    let catalogue = match vakint.p_master_catalogue() {
        None => "none".to_owned(),
        Some(catalogue) => {
            let mut memo = MEMO.lock().unwrap_or_else(|poison| poison.into_inner());
            match memo.as_ref() {
                Some((cached, hash)) if Arc::ptr_eq(cached, &catalogue) => hash.clone(),
                _ => {
                    let hash = blake3::hash(format!("{catalogue:?}").as_bytes())
                        .to_hex()
                        .to_string();
                    *memo = Some((catalogue, hash.clone()));
                    hash
                }
            }
        }
    };
    format!(
        "{} catalogue {catalogue}",
        super::massive::MASSIVE_FINALIZER_VERSION
    )
}

impl StageHeader {
    /// The header of a capture lowered with `settings` by `vakint` (its p
    /// library, master catalogue and the process's fold and prune modes).
    pub fn of(vakint: &Vakint, settings: &VakintSettings) -> Result<Self, StageError> {
        let handle = vakint.p_library()?;
        let mut families = blake3::Hasher::new();
        let mut presentations = BTreeMap::new();
        for (index, family) in super::P_FAMILIES.iter().enumerate() {
            let arity = if handle.holds(index) {
                let top = handle.top(index)?;
                presentations.insert(top.presentation.0, family.name);
                top.arity.to_string()
            } else {
                "-".to_owned()
            };
            families.update(
                format!("{index} {} {} {arity}\n", family.name, family.loops).as_bytes(),
            );
        }
        Ok(Self {
            library: handle.library.identity(),
            families: families.finalize().to_hex().to_string(),
            presentations,
            semantics: STAGE_SEMANTICS.to_owned(),
            epsilon: symbol_name(&settings.epsilon_symbol),
            mu_r_sq: symbol_name(&settings.mu_r_sq_symbol),
            normalization: normalization_spelling(&settings.integral_normalization_factor),
            dot_notation: settings.use_dot_product_notation,
            zero_prune: crate::rustred_evaluation::p_zero::zero_prune()
                .as_str()
                .to_owned(),
            fold: format!("{:?}", crate::rustred_evaluation::p_integral::fold_mode())
                .to_ascii_lowercase(),
            finalizer: finalizer_line(vakint),
            vakint: env!("CARGO_PKG_VERSION").to_owned(),
            provenance: BTreeMap::new(),
            origin: String::new(),
        })
    }

    /// This header with the provenance and origin of `options`.
    pub(crate) fn with_options(mut self, options: &LowerOptions) -> Self {
        self.provenance = options.provenance.clone();
        self.origin = options.origin.clone();
        self
    }

    /// `Ok` when captures with these headers may be merged: every field
    /// except the vakint version, the provenance and the origin agrees.
    /// Otherwise [`StageError::Incompatible`] names the first difference.
    pub fn check_compatible(&self, other: &Self) -> Result<(), StageError> {
        let fields: [(&'static str, String, String); 11] = [
            (
                "semantics",
                self.semantics.clone(),
                other.semantics.clone(),
            ),
            ("library", self.library.clone(), other.library.clone()),
            ("families", self.families.clone(), other.families.clone()),
            (
                "presentations",
                format!("{:?}", self.presentations),
                format!("{:?}", other.presentations),
            ),
            ("epsilon", self.epsilon.clone(), other.epsilon.clone()),
            ("mu_r_sq", self.mu_r_sq.clone(), other.mu_r_sq.clone()),
            (
                "normalization",
                self.normalization.clone(),
                other.normalization.clone(),
            ),
            (
                "dot_notation",
                self.dot_notation.to_string(),
                other.dot_notation.to_string(),
            ),
            (
                "zero_prune",
                self.zero_prune.clone(),
                other.zero_prune.clone(),
            ),
            ("fold", self.fold.clone(), other.fold.clone()),
            (
                "finalizer",
                self.finalizer.clone(),
                other.finalizer.clone(),
            ),
        ];
        for (field, left, right) in fields {
            if left != right {
                return Err(StageError::Incompatible { field, left, right });
            }
        }
        Ok(())
    }

    /// The RustRed p library identity (`PLibrary::identity`).
    pub fn library(&self) -> &str {
        &self.library
    }

    /// Free-form provenance of the producing call; never compared.
    pub fn provenance(&self) -> &BTreeMap<String, String> {
        &self.provenance
    }

    /// `base` with the header's ε, μ², normalisation and dot notation (the
    /// settings a bucket job reduces and finalises with). A settings symbol
    /// that already names the header's symbol keeps its spelling.
    pub fn bucket_settings(&self, base: &VakintSettings) -> Result<VakintSettings, StageError> {
        let mut settings = base.clone();
        if symbol_name(&settings.epsilon_symbol) != self.epsilon {
            settings.epsilon_symbol = self.epsilon.clone();
        }
        if symbol_name(&settings.mu_r_sq_symbol) != self.mu_r_sq {
            settings.mu_r_sq_symbol = self.mu_r_sq.clone();
        }
        settings.integral_normalization_factor = parse_normalization(&self.normalization)
            .ok_or_else(|| {
                StageError::Invalid(format!(
                    "unknown normalisation spelling {:?}",
                    self.normalization
                ))
            })?;
        settings.use_dot_product_notation = self.dot_notation;
        Ok(settings)
    }
}

// ---------------------------------------------------------------- capture 1

/// How a group of rows is finalised at e).
#[non_exhaustive]
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Finalizer {
    /// [`MassiveClosure`]'s finalisation with this closing line.
    Closure {
        momentum: Atom,
        mass_squared: Atom,
        power: i64,
    },
    /// The plain p-integral finaliser (WP6).
    Plain,
}

/// Everything stages d) and e) need that RustRed does not see, per group of
/// channels. Rows with equal RustRed keys in different contexts are never
/// merged, reduced together or finalised together.
#[non_exhaustive]
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct TerminalContext {
    pub finalizer: Finalizer,
    /// The closing head `p(i)`; equal to the head of every channel.
    pub head: Atom,
    /// `None`: finalise per (channel loops, head) with the channel's loop
    /// count (key plans). `Some(p)`: finalise every value of the group with
    /// cut loop count `p`, the physical loops of a raised cut (WP4).
    pub cut_loops: Option<u32>,
    /// The spectator of every value is multiplied by `ε^eps_power` at e).
    pub eps_power: u32,
    /// The spectator of every value is multiplied by `ep(head, radial_shift)`
    /// at e) when nonzero.
    pub radial_shift: i64,
}

impl TerminalContext {
    /// The context of a key plan of `closure` at `head`:
    /// `{Closure(closure), head, None, 0, 0}`.
    pub(crate) fn closure(closure: &MassiveClosure, head: Atom) -> Self {
        Self {
            finalizer: Finalizer::Closure {
                momentum: closure.momentum.clone(),
                mass_squared: closure.mass_squared.clone(),
                power: closure.power,
            },
            head,
            cut_loops: None,
            eps_power: 0,
            radial_shift: 0,
        }
    }

    /// The invariants of a context on its own: `cut_loops == None` implies
    /// no ε power and no radial shift; a plain context has `cut_loops ==
    /// None`. (The channel loop range of `Some(p)` is checked with the group.)
    pub(crate) fn validate(&self) -> Result<(), StageError> {
        if self.cut_loops.is_none() && (self.eps_power != 0 || self.radial_shift != 0) {
            return Err(StageError::Invalid(format!(
                "a context without cut loops carries a lift: {self:?}"
            )));
        }
        if matches!(self.finalizer, Finalizer::Plain) && self.cut_loops.is_some() {
            return Err(StageError::Invalid(format!(
                "a plain context with cut loops: {self:?}"
            )));
        }
        Ok(())
    }

    /// [`Self::validate`] and, for `Some(p)`, every channel loop count in
    /// `p..=5`.
    fn validate_with<'a>(
        &self,
        channels: impl Iterator<Item = &'a Channel>,
    ) -> Result<(), StageError> {
        self.validate()?;
        if let Some(cut) = self.cut_loops {
            for channel in channels {
                if channel.loops < cut as usize || channel.loops > 5 {
                    return Err(StageError::Invalid(format!(
                        "a channel of {} loops in a context of {cut} cut loops",
                        channel.loops
                    )));
                }
            }
        }
        Ok(())
    }

    /// The closing line of a closure context.
    fn closing_line(&self) -> Option<MassiveClosure> {
        match &self.finalizer {
            Finalizer::Closure {
                momentum,
                mass_squared,
                power,
            } => Some(MassiveClosure {
                momentum: momentum.clone(),
                mass_squared: mass_squared.clone(),
                power: *power,
            }),
            Finalizer::Plain => None,
        }
    }

    /// The canonical text of the context (fingerprints).
    fn canonical(&self) -> String {
        let finalizer = match &self.finalizer {
            Finalizer::Closure {
                momentum,
                mass_squared,
                power,
            } => format!(
                "closure {} {} {power}",
                momentum.to_canonical_string(),
                mass_squared.to_canonical_string()
            ),
            Finalizer::Plain => "plain".to_owned(),
        };
        format!(
            "{finalizer} head {} cut {} extra {} shift {}",
            self.head.to_canonical_string(),
            self.cut_loops.map_or(-1, i64::from),
            self.eps_power,
            self.radial_shift
        )
    }
}

/// The rows of one [`TerminalContext`].
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct LoweredGroup {
    /// The group's own expansion depth, used at e); the minimum when the same
    /// context merges.
    pub(crate) epsilon_terms: i64,
    /// V3 only (WP6): the absolute order the finalised group is truncated to.
    pub(crate) truncate: Option<i64>,
    pub(crate) folded: BTreeMap<Channel, FoldedInputs>,
}

/// What a staged call evaluated at once: finalised, Laurent in ε, expanded.
#[non_exhaustive]
#[derive(Clone, Debug, PartialEq)]
pub struct Remnant {
    pub value: Atom,
    /// The absolute ε order through which `value` is exact (the minimum over
    /// its parts); `None` when nothing was evaluated.
    pub exact_through: Option<i64>,
    /// Remnant leaves per reason.
    pub counts: BTreeMap<RemnantReason, usize>,
    /// Every `Remnant(_)` and `Zero(_)` leaf, sorted by `(origin, path)`.
    pub dispositions: Vec<Disposition>,
}

impl Default for Remnant {
    fn default() -> Self {
        Self {
            value: Atom::Zero,
            exact_through: None,
            counts: BTreeMap::new(),
            dispositions: Vec::new(),
        }
    }
}

/// Capture 1: the lowered rows of a staged call (stage c), grouped by
/// finalisation context, and its remnant.
#[derive(Clone, Debug)]
pub struct LoweredCapture {
    header: StageHeader,
    groups: BTreeMap<TerminalContext, LoweredGroup>,
    remnant: Remnant,
}

/// One row of a capture: (context, channel, ε-basis, RustRed key) → exact
/// rational.
#[derive(Clone, Copy, Debug)]
pub struct LoweredRow<'a> {
    pub context: &'a TerminalContext,
    pub epsilon_terms: i64,
    pub loops: usize,
    pub scale_power: i64,
    /// The channel's spectator monomial.
    pub spectator: &'a Atom,
    /// The ε-basis function (a rational function of ε alone).
    pub basis: &'a Atom,
    /// `PresentationId.0` and the family it presents.
    pub presentation: u32,
    pub family: &'static str,
    /// Line slots, then ISP slots (≤ 0).
    pub powers: &'a [i64],
    pub value: &'a Rational,
}

/// The sizes of a capture.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CaptureSize {
    pub contexts: usize,
    pub channels: usize,
    /// Distinct ε-basis functions.
    pub bases: usize,
    pub rows: usize,
    /// `Remnant.dispositions`.
    pub dispositions: usize,
}

/// The flat RustRed inputs of one channel of a capture: exactly what stage
/// d) sends ([`LoweredCapture::rustred_inputs`] arrives in WP2).
#[non_exhaustive]
#[derive(Clone, Debug)]
pub struct RustRedChannelInputs {
    pub context: TerminalContext,
    pub loops: usize,
    pub head: Atom,
    pub scale_power: i64,
    pub spectator: Atom,
    pub inputs: Vec<(PresentationId, IntegralKey, Coefficient)>,
}

impl LoweredCapture {
    /// The identity of the capture.
    pub fn header(&self) -> &StageHeader {
        &self.header
    }

    /// The groups (tests).
    #[cfg(test)]
    pub(crate) fn groups(&self) -> &BTreeMap<TerminalContext, LoweredGroup> {
        &self.groups
    }

    /// Every row, sorted by context, channel, basis and key.
    pub fn rows(&self) -> impl Iterator<Item = LoweredRow<'_>> {
        self.groups.iter().flat_map(move |(context, group)| {
            group.folded.iter().flat_map(move |(channel, inputs)| {
                inputs.by_basis.iter().flat_map(move |(basis, keys)| {
                    keys.iter()
                        .map(move |((presentation, powers), value)| LoweredRow {
                            context,
                            epsilon_terms: group.epsilon_terms,
                            loops: channel.loops,
                            scale_power: channel.scale_power,
                            spectator: &channel.coefficient,
                            basis,
                            presentation: presentation.0,
                            family: self
                                .header
                                .presentations
                                .get(&presentation.0)
                                .copied()
                                .unwrap_or("?"),
                            powers: powers.as_slice(),
                            value,
                        })
                })
            })
        })
    }

    /// The remnant: what was evaluated at capture time.
    pub fn remnant(&self) -> &Remnant {
        &self.remnant
    }

    /// Contexts, channels, distinct bases, rows and remnant dispositions.
    pub fn size(&self) -> CaptureSize {
        let mut bases = BTreeSet::new();
        let mut channels = 0;
        let mut rows = 0;
        for group in self.groups.values() {
            channels += group.folded.len();
            for inputs in group.folded.values() {
                for (basis, keys) in &inputs.by_basis {
                    bases.insert(basis);
                    rows += keys.len();
                }
            }
        }
        CaptureSize {
            contexts: self.groups.len(),
            channels,
            bases: bases.len(),
            rows,
            dispositions: self.remnant.dispositions.len(),
        }
    }

    /// No rows and a zero remnant value (dispositions may exist).
    pub fn is_empty(&self) -> bool {
        self.rows().next().is_none() && self.remnant.value.is_zero()
    }

    /// blake3 over the canonical text of the contexts, depths, rows and the
    /// remnant value and order. Provenance, origin and dispositions (audit
    /// data) are left out: equal fingerprints mean equal values.
    pub fn fingerprint(&self) -> String {
        let mut hasher = blake3::Hasher::new();
        hasher.update(STAGE_SEMANTICS.as_bytes());
        hasher.update(b"\n");
        for (context, group) in &self.groups {
            hasher.update(
                format!(
                    "context {} terms {} truncate {:?}\n",
                    context.canonical(),
                    group.epsilon_terms,
                    group.truncate
                )
                .as_bytes(),
            );
            for (channel, inputs) in &group.folded {
                hasher.update(
                    format!(
                        "channel {} {} {} {}\n",
                        channel.loops,
                        channel.head.to_canonical_string(),
                        channel.scale_power,
                        channel.coefficient.to_canonical_string()
                    )
                    .as_bytes(),
                );
                for (basis, keys) in &inputs.by_basis {
                    hasher.update(format!("basis {}\n", basis.to_canonical_string()).as_bytes());
                    for ((presentation, powers), value) in keys {
                        hasher.update(
                            format!("{} {powers:?} {value}\n", presentation.0).as_bytes(),
                        );
                    }
                }
            }
        }
        hasher.update(
            format!(
                "remnant {:?} {}\n",
                self.remnant.exact_through,
                self.remnant.value.expand().to_canonical_string()
            )
            .as_bytes(),
        );
        hasher.finalize().to_hex().to_string()
    }

    /// The absolute ε order through which [`evaluate`] of this capture is
    /// exact: the minimum over the groups (`epsilon_terms − cut − 2` with cut
    /// = `cut_loops` or each channel's loops; plain `epsilon_terms − L − 1`)
    /// and the remnant. `None` for an empty capture.
    pub fn exact_through_bound(&self) -> Option<i64> {
        let mut bound: Option<i64> = None;
        let mut take = |value: i64| bound = Some(bound.map_or(value, |b| b.min(value)));
        for (context, group) in &self.groups {
            for channel in group.folded.keys() {
                let loops = channel.loops as i64;
                let value = match (&context.finalizer, context.cut_loops) {
                    (Finalizer::Plain, _) => group.epsilon_terms - loops - 1,
                    (_, Some(cut)) => group.epsilon_terms - i64::from(cut) - 2,
                    (_, None) => group.epsilon_terms - loops - 2,
                };
                take(group.truncate.map_or(value, |t| t.min(value)));
            }
        }
        if let Some(order) = self.remnant.exact_through {
            take(order);
        }
        bound
    }
}

// ---------------------------------------------------------------- builder

/// The message of the sentinel error a policy refusal travels as through the
/// evaluation code; [`CaptureBuilder::take_refusal`] turns it back into the
/// stored [`StageError::NotCapturable`].
const REFUSAL_SENTINEL: &str = "vakint stages: refused by the remnant policy";

/// The mutable form of a capture during a staged lowering: the groups, the
/// remnant, and the ledger of leaves that proves exactly-once accounting.
pub(crate) struct CaptureBuilder {
    header: StageHeader,
    groups: BTreeMap<TerminalContext, LoweredGroup>,
    remnant_value: Atom,
    remnant_exact_through: Option<i64>,
    remnant_counts: BTreeMap<RemnantReason, usize>,
    policy: RemnantPolicy,
    origin: String,
    ledger: Ledger,
    refusal: Option<StageError>,
    /// RustRed propagator requests folded into rows.
    pub(crate) propagator_requests: usize,
}

/// The leaves of a staged call and what each unit announced.
#[derive(Default)]
struct Ledger {
    units: usize,
    expected: BTreeMap<u32, usize>,
    parts: BTreeMap<u32, usize>,
    paths: BTreeSet<InputPath>,
    repeated: Option<InputPath>,
    leaves: Vec<Disposition>,
}

impl CaptureBuilder {
    /// An empty builder for a call with `units` inputs.
    pub(crate) fn new(header: StageHeader, options: &LowerOptions, units: usize) -> Self {
        Self {
            header,
            groups: BTreeMap::new(),
            remnant_value: Atom::Zero,
            remnant_exact_through: None,
            remnant_counts: BTreeMap::new(),
            policy: options.remnant.clone(),
            origin: options.origin.clone(),
            ledger: Ledger {
                units,
                ..Ledger::default()
            },
            refusal: None,
            propagator_requests: 0,
        }
    }

    /// Add folded rows to the group of `context` ([`super::massive::absorb_folded`]);
    /// an existing group keeps the smaller depth.
    pub(crate) fn absorb(
        &mut self,
        context: TerminalContext,
        epsilon_terms: i64,
        folded: BTreeMap<Channel, FoldedInputs>,
    ) {
        match self.groups.entry(context) {
            std::collections::btree_map::Entry::Vacant(entry) => {
                let group = entry.insert(LoweredGroup {
                    epsilon_terms,
                    truncate: None,
                    folded: BTreeMap::new(),
                });
                super::massive::absorb_folded(&mut group.folded, folded);
            }
            std::collections::btree_map::Entry::Occupied(mut entry) => {
                let group = entry.get_mut();
                group.epsilon_terms = group.epsilon_terms.min(epsilon_terms);
                super::massive::absorb_folded(&mut group.folded, folded);
            }
        }
    }

    /// Unit `input` will have `leaves` more leaves.
    pub(crate) fn expect(&mut self, input: u32, leaves: usize) {
        *self.ledger.expected.entry(input).or_default() += leaves;
    }

    /// Unit `input` was split into `parts` topology factors.
    pub(crate) fn parts(&mut self, input: u32, parts: usize) {
        self.ledger.parts.insert(input, parts);
    }

    /// Record one leaf. A `Remnant(reason)` the policy does not allow is
    /// refused: the refusal is stored and a sentinel error returned, which the
    /// caller propagates and [`Self::take_refusal`] turns back.
    pub(crate) fn record(
        &mut self,
        path: InputPath,
        outcome: Outcome,
        via_ordinary: Option<String>,
        detail: String,
    ) -> Result<(), VakintError> {
        let disposition = Disposition {
            origin: self.origin.clone(),
            path,
            outcome,
            via_ordinary,
            detail,
        };
        if let Outcome::Remnant(reason) = outcome {
            if !self.policy.allows(reason) {
                self.refusal = Some(StageError::NotCapturable { disposition });
                return Err(VakintError::EvaluationError(REFUSAL_SENTINEL.to_owned()));
            }
            *self.remnant_counts.entry(reason).or_default() += 1;
        }
        if !self.ledger.paths.insert(path) && self.ledger.repeated.is_none() {
            self.ledger.repeated = Some(path);
        }
        self.ledger.leaves.push(disposition);
        Ok(())
    }

    /// Add an evaluated value to the remnant, exact through the absolute
    /// order `exact_through` (also when it is zero: a truncated zero is exact
    /// only through its order).
    pub(crate) fn add_remnant(&mut self, value: Atom, exact_through: i64, reason: RemnantReason) {
        debug_assert!(
            self.remnant_counts.contains_key(&reason),
            "a remnant value of an unrecorded reason {reason:?}"
        );
        self.remnant_value += value;
        self.remnant_exact_through = Some(
            self.remnant_exact_through
                .map_or(exact_through, |order| order.min(exact_through)),
        );
    }

    /// The stored policy refusal, else `error` itself.
    pub(crate) fn take_refusal(&mut self, error: VakintError) -> StageError {
        match self.refusal.take() {
            Some(refusal) => refusal,
            None => StageError::Vakint(error),
        }
    }

    /// The capture, every leaf (sorted) and the accounting, after checking
    /// that every unit has at least one leaf, no path repeats and each unit
    /// has exactly the leaves it announced (a bug guard: `Invalid`).
    pub(crate) fn finish(
        mut self,
    ) -> Result<(LoweredCapture, Vec<Disposition>, Accounting), StageError> {
        if let Some(refusal) = self.refusal.take() {
            return Err(refusal);
        }
        if let Some(path) = self.ledger.repeated {
            return Err(StageError::Invalid(format!(
                "staged accounting: the leaf {path:?} was recorded twice"
            )));
        }
        let mut recorded = BTreeMap::<u32, usize>::new();
        let mut parts = BTreeMap::<u32, BTreeSet<u32>>::new();
        for leaf in &self.ledger.leaves {
            if leaf.path.input as usize >= self.ledger.units {
                return Err(StageError::Invalid(format!(
                    "staged accounting: a leaf {:?} outside the {} units",
                    leaf.path, self.ledger.units
                )));
            }
            *recorded.entry(leaf.path.input).or_default() += 1;
            if let Some(part) = leaf.path.part {
                parts.entry(leaf.path.input).or_default().insert(part);
            }
        }
        for input in 0..self.ledger.units as u32 {
            let count = recorded.get(&input).copied().unwrap_or(0);
            let expected = self.ledger.expected.get(&input).copied().unwrap_or(0);
            if count == 0 {
                return Err(StageError::Invalid(format!(
                    "staged accounting: unit {input} has no leaf"
                )));
            }
            if count != expected {
                return Err(StageError::Invalid(format!(
                    "staged accounting: unit {input} has {count} leaves, {expected} announced"
                )));
            }
            if let Some(&announced) = self.ledger.parts.get(&input) {
                let seen = parts.get(&input).map_or(0, BTreeSet::len);
                if seen != announced {
                    return Err(StageError::Invalid(format!(
                        "staged accounting: unit {input} has leaves in {seen} of its {announced} parts"
                    )));
                }
            }
        }
        // Rows that cancelled leave empty bases, channels and groups: drop them.
        let mut groups = std::mem::take(&mut self.groups);
        for group in groups.values_mut() {
            for inputs in group.folded.values_mut() {
                inputs.by_basis.retain(|_, keys| !keys.is_empty());
            }
            group
                .folded
                .retain(|_, inputs| !inputs.by_basis.is_empty());
        }
        groups.retain(|_, group| !group.folded.is_empty());
        for (context, group) in &groups {
            context.validate_with(group.folded.keys())?;
        }
        let mut leaves = std::mem::take(&mut self.ledger.leaves);
        leaves.sort();
        let mut accounting = Accounting {
            inputs: self.ledger.units,
            leaves: leaves.len(),
            ..Accounting::default()
        };
        for leaf in &leaves {
            match leaf.outcome {
                Outcome::Rows => accounting.rows += 1,
                Outcome::Remnant(_) => accounting.remnant += 1,
                Outcome::Zero(_) => accounting.zero += 1,
            }
            if leaf.via_ordinary.is_some() {
                accounting.via_ordinary += 1;
            }
        }
        let remnant = Remnant {
            value: self.remnant_value.expand(),
            exact_through: self.remnant_exact_through,
            counts: self.remnant_counts,
            dispositions: leaves
                .iter()
                .filter(|leaf| leaf.outcome != Outcome::Rows)
                .cloned()
                .collect(),
        };
        Ok((
            LoweredCapture {
                header: self.header,
                groups,
                remnant,
            },
            leaves,
            accounting,
        ))
    }
}

/// One staged lowering call: its builder, resource probe and timing snapshot.
pub(crate) struct StagedRun {
    pub(crate) builder: CaptureBuilder,
    probe: ResourceProbe,
    snapshot: crate::timing::Snapshot,
}

impl StagedRun {
    /// Start a call with `units` inputs lowered with `settings`.
    pub(crate) fn start(
        vakint: &Vakint,
        settings: &VakintSettings,
        options: &LowerOptions,
        units: usize,
    ) -> Result<Self, StageError> {
        let probe = ResourceProbe::start();
        let snapshot = crate::timing::Snapshot::now();
        let header = StageHeader::of(vakint, settings)?.with_options(options);
        Ok(Self {
            builder: CaptureBuilder::new(header, options, units),
            probe,
            snapshot,
        })
    }

    /// The capture and its statistics.
    pub(crate) fn finish(
        self,
        boundary: Option<BoundaryStats>,
    ) -> Result<(LoweredCapture, LowerStats), StageError> {
        let remnant_seconds = self.snapshot.elapsed().reduce_seconds;
        let propagator_requests = self.builder.propagator_requests;
        let (capture, dispositions, accounting) = self.builder.finish()?;
        let resources = self.probe.finish();
        let size = capture.size();
        let stats = LowerStats {
            resources,
            contexts: size.contexts,
            channels: size.channels,
            bases: size.bases,
            rows: size.rows,
            propagator_requests,
            accounting,
            remnant_counts: capture.remnant.counts.clone(),
            remnant_seconds,
            dispositions,
            boundary,
        };
        Ok((capture, stats))
    }
}

// ---------------------------------------------------------------- stage c)

/// The input of a staged lowering: one variant per existing hand-over, each
/// the twin of an inline entry point.
#[non_exhaustive]
pub enum StageInput<'a> {
    /// V2: the twin of [`RemainderBoundary::evaluate_with_stats`].
    Boundary(&'a RemainderBoundary, BoundaryOptions),
    /// V1 direct: the twin of the SUM of [`MassiveClosure::evaluate_direct_batch`].
    Direct(&'a [(MassiveClosure, DirectClosureInput)]),
    /// V1 ordinary: the twin of the SUM of [`MassiveClosure::evaluate_batch`].
    Closures(&'a [(MassiveClosure, Atom)]),
}

/// Stage c): lower `input` into a [`LoweredCapture`] with its statistics
/// ([`RemainderBoundary::lower_staged`], [`MassiveClosure::lower_direct_staged`],
/// [`MassiveClosure::lower_batch_staged`]).
pub fn lower(
    vakint: &Vakint,
    settings: &VakintSettings,
    input: StageInput<'_>,
    options: &LowerOptions,
) -> Result<(LoweredCapture, LowerStats), StageError> {
    match input {
        StageInput::Boundary(boundary, boundary_options) => {
            boundary.lower_staged(vakint, settings, boundary_options, options)
        }
        StageInput::Direct(inputs) => {
            MassiveClosure::lower_direct_staged(vakint, settings, inputs, options)
        }
        StageInput::Closures(inputs) => {
            MassiveClosure::lower_batch_staged(vakint, settings, inputs, options)
        }
    }
}

/// The preconditions of every staged lowering: the conditions under which
/// the inline direct path lowers (so both paths route the same patterns), and
/// an exact master mode. The production call passes `fold_mode()`,
/// `lowering_mode()` and whether `VAKINT_P_FOLD_CHECK` is set.
pub(crate) fn check_staged(
    settings: &VakintSettings,
    fold: FoldMode,
    lowering: &str,
    fold_check: bool,
) -> Result<(), StageError> {
    if fold != FoldMode::Coefficient {
        return Err(StageError::Precondition(format!(
            "the fold mode is {fold:?} (VAKINT_P_FOLD), the stages need the coefficient fold"
        )));
    }
    if lowering != "direct" {
        return Err(StageError::Precondition(format!(
            "VAKINT_LOWERING={lowering}, the stages need the direct lowering"
        )));
    }
    if fold_check {
        return Err(StageError::Precondition(
            "VAKINT_P_FOLD_CHECK is set".to_owned(),
        ));
    }
    let first = settings
        .evaluation_order
        .0
        .iter()
        .find_map(|method| match method {
            EvaluationMethod::RustRed(options) => Some(Some(options.master_mode)),
            EvaluationMethod::Forcer(_) => Some(None),
            _ => None,
        });
    match first {
        None => Err(StageError::Precondition(
            "the evaluation order has no RustRed method".to_owned(),
        )),
        Some(None) => Err(StageError::Precondition(
            "a Forcer method precedes RustRed in the evaluation order".to_owned(),
        )),
        Some(Some(RustRedMasterMode::Numerical)) => Err(StageError::Precondition(
            "the RustRed master mode is numerical; the stages need symbolic or retain".to_owned(),
        )),
        Some(Some(_)) => Ok(()),
    }
}

/// [`check_staged`] with the process's fold mode, lowering mode and fold check.
pub(crate) fn check_staged_here(settings: &VakintSettings) -> Result<(), StageError> {
    check_staged(
        settings,
        crate::rustred_evaluation::p_integral::fold_mode(),
        super::massive::lowering_mode(),
        super::massive::fold_check_log().is_some(),
    )
}

/// The number of distinct loop momenta `k(i)` in `topology` (the physical
/// loop count of a cut).
pub(crate) fn cut_loop_count(topology: AtomView) -> usize {
    let mut momenta = BTreeSet::new();
    topology.visitor(&mut |part| {
        if let AtomView::Fun(function) = part
            && function.get_symbol() == S.k
        {
            momenta.insert(part.to_owned());
            return false;
        }
        true
    });
    momenta.len()
}

// ---------------------------------------------------------------- d) + e)

/// The control of the stage chain (WP1): every group reduced and finalised
/// as the inline key plan [`LoweredClosure::evaluate`] does, at the group's
/// own depth, plus the remnant, expanded; unknown master coefficients are
/// refused once, on the sum (as the inline public entries do). WP2 replaces
/// the body by `finalize(reduce(..))`; the signature stays.
pub fn evaluate(
    vakint: &Vakint,
    settings: &VakintSettings,
    input: &LoweredCapture,
) -> Result<Atom, StageError> {
    let boundary = crate::public_result_boundary();
    let inner = if boundary.is_some() {
        crate::unknown_master_coefficients_carried(settings)
    } else {
        settings.clone()
    };
    let mut value = input.remnant.value.clone();
    for (context, group) in &input.groups {
        let Some(closure) = context.closing_line() else {
            return Err(StageError::Invalid(
                "plain contexts are finalised from WP6 on".to_owned(),
            ));
        };
        if context.cut_loops.is_some() {
            return Err(StageError::Invalid(
                "lifted contexts are finalised from WP2 on".to_owned(),
            ));
        }
        let mut local = inner.clone();
        local.number_of_terms_in_epsilon_expansion = group.epsilon_terms;
        value += LoweredClosure::from_parts(closure, context.head.clone(), group.folded.clone())
            .evaluate(vakint, &local)?;
    }
    let value = value.expand();
    if boundary.is_some() {
        vakint.refuse_unknown_master_coefficients(settings, &value)?;
    }
    Ok(value)
}

#[cfg(test)]
#[path = "stages/tests.rs"]
mod tests;
