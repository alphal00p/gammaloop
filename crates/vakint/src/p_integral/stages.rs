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
//! Stage d) ([`reduce`]) keeps RustRed's native output per channel
//! ([`ReducedCapture`]: terminal keys, Γ tags, coefficients exact in `d`);
//! stage e) ([`finalize`]) renders it at `d = 4 − 2ε`, substitutes the
//! masters and expands in ε ([`SeriesCapture`]), refusing a result that is not
//! exact through the order the caller requires ([`FinalizeOptions`]).
//!
//! The binding design is `STAGES-DESIGN.md` of the stage lane (work packages
//! WP1-WP6); this file holds WP1 (capture 1 on the integer-power paths) and
//! WP2 (stages d) and e) as separate captured stages).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;
use std::time::Instant;

use serde::{Deserialize, Serialize};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::domains::rational::Rational;

pub use crate::rustred_evaluation::p_data::p_package_source as package_library_source;
pub use rustred::algebra::Coefficient;
pub use rustred::family::IntegralKey;
pub use rustred::propagator::PresentationId;

use super::{
    BoundaryOptions, BoundaryStats, DirectClosureInput, MassiveClosure, ReducedPropagatorValue,
    RemainderBoundary,
};
use crate::rustred_evaluation::p_integral::{self as rr, Channel, FoldMode, FoldedInputs};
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
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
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
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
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
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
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
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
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
    /// How exact the coefficients of the inputs are (external review 3,
    /// finding 8; added 2026-11-26). The default, [`InputValidity::Unstated`],
    /// keeps the M1 behaviour and is recorded in the header.
    pub inputs: InputValidity,
}

/// How exact one factor of an input coefficient is: the caller's
/// certificate for a truncated ε series it supplies (external review 3,
/// finding 8).
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct FactorValidity {
    /// A lower bound of the leading ε power of the EXACT factor (for a
    /// supplied series whose known coefficients are all zero,
    /// `exact_through + 1`).
    pub valuation: i64,
    /// The supplied factor equals the exact one through `ε^exact_through`
    /// (the first omitted coefficient is that of `ε^(exact_through+1)`);
    /// `None`: the factor is exact (a polynomial or exact rational function
    /// of ε, such as a nested pole polynomial).
    pub exact_through: Option<i64>,
}

impl FactorValidity {
    /// An exact factor whose leading power is at least `ε^valuation`.
    pub fn exact(valuation: i64) -> Self {
        Self {
            valuation,
            exact_through: None,
        }
    }

    /// A truncated factor: leading power at least `ε^valuation`, exact
    /// through `ε^exact_through`.
    pub fn truncated(valuation: i64, exact_through: i64) -> Self {
        Self {
            valuation,
            exact_through: Some(exact_through),
        }
    }
}

/// The validity certificate of one input's coefficient (the factor of the
/// input that multiplies its integrals).
#[non_exhaustive]
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum InputCertificate {
    /// The coefficient is exact.
    Exact,
    /// The coefficient equals the exact one through `ε^k`.
    ExactThrough(i64),
    /// The coefficient is the product of these factors; it is exact through
    /// `min_i (a_i + Σ_{j≠i} v_j)` over the truncated factors `i` (the
    /// product rule; exact when no factor is truncated).
    Product(Vec<FactorValidity>),
}

impl InputCertificate {
    /// The absolute order the coefficient is exact through (`None`: exact).
    /// `Invalid` for a factor with `exact_through < valuation − 1` or an
    /// overflow.
    pub fn exact_through(&self) -> Result<Option<i64>, StageError> {
        match self {
            InputCertificate::Exact => Ok(None),
            InputCertificate::ExactThrough(order) => Ok(Some(*order)),
            InputCertificate::Product(factors) => {
                let overflow = || StageError::Invalid("an input certificate overflows".to_owned());
                // a wider intermediate (astra-impl-12 finding 10: `total −
                // valuation` wrapped, i64::MIN − 1 → i64::MAX in an optimised
                // build), one checked conversion at the end
                let mut total = 0i128;
                for factor in factors {
                    if let Some(order) = factor.exact_through
                        && order < factor.valuation.saturating_sub(1)
                    {
                        return Err(StageError::Invalid(format!(
                            "a factor certificate exact through {order} with valuation {}: \
                             the valuation of a truncated factor is at most exact_through + 1",
                            factor.valuation
                        )));
                    }
                    total += i128::from(factor.valuation);
                }
                let mut bound: Option<i64> = None;
                for factor in factors {
                    if let Some(order) = factor.exact_through {
                        let value = i64::try_from(
                            i128::from(order) + total - i128::from(factor.valuation),
                        )
                        .map_err(|_| overflow())?;
                        bound = Some(bound.map_or(value, |b| b.min(value)));
                    }
                }
                Ok(bound)
            }
        }
    }
}

/// What the caller states about the exactness of its input coefficients
/// (external review 3, finding 8): the stages cannot see the omitted tail of
/// a truncated ε series, so its order must be stated to enter the depth
/// certificate ([`LoweredCapture::exact_through_bound`]).
#[non_exhaustive]
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub enum InputValidity {
    /// No statement (the M1 default): every coefficient is taken as exact
    /// and the header records `input_validity unstated`, so that a bucket
    /// can refuse the capture ([`FinalizeOptions::require_stated_inputs`]).
    /// Under any remnant policy other than [`RemnantPolicy::evaluate_all`]
    /// (a capture job), an input whose coefficient depends on ε is refused
    /// before any work ([`StageError::Precondition`]).
    #[default]
    Unstated,
    /// The caller states that every coefficient is exact (header `exact`).
    AllExact,
    /// One certificate per input, in input order (per pattern of a
    /// boundary); header `certified`.
    PerInput(Vec<InputCertificate>),
}

/// The header spellings of [`InputValidity`], weakest first.
pub(crate) const INPUTS_UNSTATED: &str = "unstated";
pub(crate) const INPUTS_CERTIFIED: &str = "certified";
pub(crate) const INPUTS_EXACT: &str = "exact";

impl InputValidity {
    fn spelling(&self) -> &'static str {
        match self {
            InputValidity::Unstated => INPUTS_UNSTATED,
            InputValidity::AllExact => INPUTS_EXACT,
            InputValidity::PerInput(_) => INPUTS_CERTIFIED,
        }
    }

    /// The order every one of `units` inputs is exact through (`None`:
    /// exact); `Invalid` for a certificate list of another length.
    fn orders(&self, units: usize) -> Result<Vec<Option<i64>>, StageError> {
        match self {
            InputValidity::Unstated | InputValidity::AllExact => Ok(vec![None; units]),
            InputValidity::PerInput(certificates) => {
                if certificates.len() != units {
                    return Err(StageError::Invalid(format!(
                        "{} input certificates for {units} inputs",
                        certificates.len()
                    )));
                }
                certificates
                    .iter()
                    .map(InputCertificate::exact_through)
                    .collect()
            }
        }
    }
}

/// The producer versions of a merge: the sorted, deduplicated union of the
/// comma-separated versions of both sides (independent of the merge order;
/// external review 3, finding 10).
fn merged_versions(left: &str, right: &str) -> String {
    left.split(',')
        .chain(right.split(','))
        .filter(|version| !version.is_empty())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect::<Vec<_>>()
        .join(",")
}

/// The weaker of two header input-validity spellings (a merge).
fn weaker_inputs(left: &str, right: &str) -> String {
    for spelling in [INPUTS_UNSTATED, INPUTS_CERTIFIED, INPUTS_EXACT] {
        if left == spelling || right == spelling {
            return spelling.to_owned();
        }
    }
    INPUTS_UNSTATED.to_owned()
}

/// Finding 8: under a capture job's policy (anything but
/// [`RemnantPolicy::evaluate_all`]) and no validity statement, refuse an
/// input whose coefficient depends on ε (the symbol or an ε-dependent tag)
/// before any work. An input with an analytic weight (`analytic`: an ε
/// marker or an ε power of a momentum) is left to the policy's own refusal
/// (`NotCapturable(Remnant(Analytic))`, also before any work) when the
/// policy does not allow analytic remnants.
pub(crate) fn check_unstated_inputs<'a>(
    options: &LowerOptions,
    epsilon: Symbol,
    coefficients: impl IntoIterator<Item = (usize, &'a Atom, bool)>,
) -> Result<(), StageError> {
    if options.inputs != InputValidity::Unstated || options.remnant == RemnantPolicy::evaluate_all()
    {
        return Ok(());
    }
    for (index, coefficient, analytic) in coefficients {
        if analytic && !options.remnant.allows(RemnantReason::Analytic) {
            continue;
        }
        if coefficient.contains_symbol(epsilon) || super::massive::has_epsilon_tag(coefficient) {
            return Err(StageError::Precondition(format!(
                "input {index} has a coefficient that depends on ε and LowerOptions.inputs states \
                 no validity: state InputValidity (the order of the first omitted coefficient of \
                 each truncated series, or AllExact) for a capture job"
            )));
        }
    }
    Ok(())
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
    /// Per record of a [`StageInput::FactorizedClosure`] lowering: the stage
    /// seconds of a) contraction, b) tensor reduction and c) lowering and the
    /// memory high-water mark after the record (added 2026-11-26).
    pub factorized: Vec<FactorizedRecordStats>,
}

/// What one record of a [`StageInput::FactorizedClosure`] lowering did.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub struct FactorizedRecordStats {
    pub label: String,
    /// Stage a): idenso contraction of `projector · factors · insertions`.
    pub contract_seconds: f64,
    /// Between a) and b): the graded split and the denominator expansion.
    pub split_seconds: f64,
    /// Stage b): the vacuum tensor reduction of the q-monomials.
    pub tensor_reduce_seconds: f64,
    /// Stage c): the staged lowering of the record's boundary.
    pub lower_seconds: f64,
    /// The whole record (a) to c)), and the process's resident high-water
    /// mark (`VmHWM`) after it.
    pub wall_seconds: f64,
    pub peak_rss_bytes: Option<u64>,
    /// Power patterns of the boundary, blocks, distinct q-monomials reduced,
    /// external tensors (placeholders), the insertions' pole order and the
    /// ε terms the record was lowered with.
    pub patterns: usize,
    pub blocks: usize,
    pub reduced_monomials: usize,
    pub tensors: usize,
    pub insertion_pole_order: u64,
    pub lowering_terms: i64,
    /// The analytic line markers (lane-stages/ep): seconds splitting the
    /// boundary by marker monomial, finding each marked pattern's ε-shifted
    /// RustRed family and lowering it (included in `lower_seconds` too), and
    /// the number of marked patterns (one per pattern and marker monomial).
    pub lift_seconds: f64,
    pub lifted_patterns: usize,
}

/// A wall clock, the thread and process CPU and the memory high-water mark,
/// read at the start and at the end of a stage call.
pub(crate) struct ResourceProbe {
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
    pub(crate) fn start() -> Self {
        Self {
            started: Instant::now(),
            thread_cpu0: crate::timing::thread_cpu_ns(),
            process_cpu0: process_cpu_seconds(),
            peak0: crate::timing::process_peak_rss_bytes(),
        }
    }

    pub(crate) fn finish(&self) -> ResourceRecord {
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

/// One opaque scalar of a producer ([`StageHeader::scalars`]): `value` a
/// polynomial in ε with non-negative powers, exact through ε^exact_through
/// (informational for the consumer: the capture's input certificate already
/// states the truncation of the inputs that carry the scalar).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OpaqueScalar {
    pub value: Atom,
    pub exact_through: i64,
}

/// The identity of a capture: everything its rows and remnant mean depends
/// on. Captures merge only when [`Self::check_compatible`] holds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StageHeader {
    library: String,
    /// The content identity of the library (external review 3, finding 4;
    /// `PLibraryHandle::source`): a package digest, the shipped data, a
    /// vouched injection source or a token of one injection.
    library_source: String,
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
    /// The master mode and coverage policy the remnant was evaluated with
    /// ([`remnant_mode_line`]), or `none` when the capture has no remnant
    /// leaf (rows do not depend on the mode). `none` is compatible with
    /// every mode.
    remnant_mode: String,
    /// What the producer stated about its input coefficients
    /// ([`InputValidity`]: `unstated`, `certified` or `exact`; a merge keeps
    /// the weakest). Never compared; a bucket may refuse `unstated`.
    input_validity: String,
    /// Informational (never compared); written by the capture codec.
    vakint: String,
    provenance: BTreeMap<String, String>,
    /// The external tensors of a factorised closure capture
    /// ([`StageInput::FactorizedClosure`]): placeholder symbol name →
    /// tensor in the caller's notation. The rows carry the placeholders as
    /// spectator symbols; [`finalize`] substitutes the tensors after stage
    /// e). Names are content addressed (a blake3 of the tensor's canonical
    /// text), so captures of different records and graphs merge; merging
    /// unites the tables and refuses one name with two tensors.
    tensors: BTreeMap<String, Atom>,
    /// The producer's opaque scalars ([`OpaqueScalar`]; lane-rows2, the
    /// owner's static insertion form: one symbol per hole and marker power
    /// stands for its ε-series): symbol name → value. The rows carry the
    /// symbols as spectator symbols (never partition symbols); [`finalize`]
    /// substitutes them after stage e), after the external tensors. Names
    /// are content addressed by the producer; merging unites the tables and
    /// refuses one name with two entries.
    scalars: BTreeMap<String, OpaqueScalar>,
    /// Informational (never compared); written by the capture codec.
    origin: String,
    /// The library the header was made from or checked against (the
    /// coefficient context of the basis d-forms the codec writes); never
    /// compared.
    handle: LibraryRef,
}

/// A loaded p library, held by a header for the codec; equal to every
/// other (headers compare by the library identity).
#[derive(Clone, Default)]
pub(crate) struct LibraryRef(
    pub(crate) Option<Arc<crate::rustred_evaluation::p_data::PLibraryHandle>>,
);

impl PartialEq for LibraryRef {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

impl Eq for LibraryRef {}

impl std::fmt::Debug for LibraryRef {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str(if self.0.is_some() {
            "LibraryRef(loaded)"
        } else {
            "LibraryRef(none)"
        })
    }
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

/// The symbol of a settings name (`ε`, `gammalooprs::{}::ε`, or a full name
/// as a header stores it).
pub(crate) fn settings_symbol(name: &str) -> Symbol {
    vk_symbol!(name)
}

/// An atom of a capture file or form (a canonical string), parsed in
/// vakint's namespace after [`Vakint::initialize_vakint_symbols`].
pub(crate) fn parse_stage_atom(text: &str) -> Result<Atom, String> {
    Vakint::initialize_vakint_symbols();
    crate::utils::vakint_macros::vk_parse!(text)
}

/// The full name of a settings symbol (`ε` → `vakint::ε`).
fn symbol_name(name: &str) -> String {
    settings_symbol(name).get_name().to_string()
}

/// The sha256 content digest of the p master catalogue `vakint` finalises
/// with (the package's `p-master-catalogue.json`, else the built-in one; for
/// an extension, its digest), or `None` without one: the catalogue a stage
/// e) call of this process uses ([`FinalizeStats::master_catalogue`]).
pub fn p_master_catalogue_sha256(vakint: &Vakint) -> Option<String> {
    vakint
        .p_master_catalogue()
        .map(|catalogue| catalogue.content_digest().to_owned())
}

/// `<finalizer version> catalogue <sha256 content digest of the catalogue,
/// or none>`: the catalogue's stable content digest (its file text; for an
/// extension, the base digest and the added masters), the same in every
/// process whatever the symbol registration order (external review 3,
/// finding 9; the Debug rendering of its Atoms was not).
fn finalizer_line(vakint: &Vakint) -> String {
    let catalogue = match p_master_catalogue_sha256(vakint) {
        None => "none".to_owned(),
        Some(digest) => format!("sha256:{digest}"),
    };
    format!(
        "{} catalogue {catalogue}",
        super::massive::MASSIVE_FINALIZER_VERSION
    )
}

/// The `families` hash of a library (blake3 over `index name loops arity` of
/// every [`super::P_FAMILIES`] entry, `-` for a top it does not hold) and its
/// presentation id → family name table.
pub(crate) fn library_tables(
    handle: &crate::rustred_evaluation::p_data::PLibraryHandle,
) -> Result<(String, BTreeMap<u32, &'static str>), StageError> {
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
        families.update(format!("{index} {} {} {arity}\n", family.name, family.loops).as_bytes());
    }
    Ok((families.finalize().to_hex().to_string(), presentations))
}

impl StageHeader {
    /// The header of a capture lowered with `settings` by `vakint` (its p
    /// library, master catalogue and the process's fold and prune modes).
    pub fn of(vakint: &Vakint, settings: &VakintSettings) -> Result<Self, StageError> {
        let handle = vakint.p_library()?;
        let (families, presentations) = library_tables(&handle)?;
        Ok(Self {
            library: handle.library.identity(),
            library_source: handle.source()?,
            families,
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
            remnant_mode: NO_REMNANT_MODE.to_owned(),
            input_validity: INPUTS_UNSTATED.to_owned(),
            vakint: env!("CARGO_PKG_VERSION").to_owned(),
            provenance: BTreeMap::new(),
            tensors: BTreeMap::new(),
            scalars: BTreeMap::new(),
            origin: String::new(),
            handle: LibraryRef(Some(handle)),
        })
    }

    /// This header with the provenance and origin of `options`.
    pub(crate) fn with_options(mut self, options: &LowerOptions) -> Self {
        self.provenance = options.provenance.clone();
        self.origin = options.origin.clone();
        self.input_validity = options.inputs.spelling().to_owned();
        self
    }

    /// `Ok` when captures with these headers may be merged: every field
    /// except the vakint version, the provenance and the origin agrees, and
    /// the remnant modes agree unless one side has no remnant leaf (`none`).
    /// Otherwise [`StageError::Incompatible`] names the first difference.
    pub fn check_compatible(&self, other: &Self) -> Result<(), StageError> {
        self.check_fields(other, true, true)?;
        self.check_tensors(other)?;
        self.check_scalars(other)?;
        self.combined_remnant_mode(other).map(|_| ())
    }

    /// The fields of [`Self::check_compatible`] without the remnant mode;
    /// the lowering-only fields (`zero_prune`, `fold`) only when `lowering`,
    /// the finalizer line only when `finalizer`.
    fn check_fields(&self, other: &Self, lowering: bool, finalizer: bool) -> Result<(), StageError> {
        let fields: [(&'static str, String, String); 12] = [
            ("semantics", self.semantics.clone(), other.semantics.clone()),
            ("library", self.library.clone(), other.library.clone()),
            (
                "library_source",
                self.library_source.clone(),
                other.library_source.clone(),
            ),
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
            ("finalizer", self.finalizer.clone(), other.finalizer.clone()),
        ];
        for (field, left, right) in fields {
            if !lowering && (field == "zero_prune" || field == "fold") {
                continue;
            }
            if !finalizer && field == "finalizer" {
                continue;
            }
            if left != right {
                return Err(StageError::Incompatible { field, left, right });
            }
        }
        Ok(())
    }

    /// The header fields a value depends on (library, families,
    /// presentations, ε, μ, normalisation, dot notation, finalizer and
    /// remnant mode), as one line for value fingerprints: captures with
    /// different value semantics never share a fingerprint (external review
    /// 3, finding 10). The audit fields, the input-validity label and the
    /// lowering-only modes are left out.
    pub(crate) fn semantic_identity(&self) -> String {
        let tensors = self
            .tensors
            .iter()
            .map(|(name, tensor)| format!("tensor {name} {}\n", tensor.to_canonical_string()))
            .chain(self.scalars.iter().map(|(name, scalar)| {
                format!("scalar {name} {} {}\n", scalar.exact_through, scalar.value.to_canonical_string())
            }))
            .collect::<String>();
        tensors
            + format!(
                "header library {} source {} families {} presentations {:?} epsilon {} mu_r_sq {} \
             normalization {} dot_notation {} finalizer {} remnant_mode {}\n",
                self.library,
                self.library_source,
                self.families,
                self.presentations,
                self.epsilon,
                self.mu_r_sq,
                self.normalization,
                self.dot_notation,
                self.finalizer,
                self.remnant_mode
            )
            .as_str()
    }

    /// `Incompatible` when a placeholder name of both tables stands for two
    /// different tensors.
    fn check_tensors(&self, other: &Self) -> Result<(), StageError> {
        for (name, tensor) in &other.tensors {
            if let Some(present) = self.tensors.get(name)
                && present != tensor
            {
                return Err(StageError::Incompatible {
                    field: "tensors",
                    left: format!("{name} = {}", present.to_canonical_string()),
                    right: format!("{name} = {}", tensor.to_canonical_string()),
                });
            }
        }
        Ok(())
    }

    /// The external tensors of a factorised closure capture (placeholder
    /// name → tensor in the caller's notation; empty for every other capture).
    pub fn tensors(&self) -> &BTreeMap<String, Atom> {
        &self.tensors
    }

    /// Add `tensors` to the table (a factorised closure lowering).
    pub(crate) fn add_tensors(
        &mut self,
        tensors: BTreeMap<String, Atom>,
    ) -> Result<(), StageError> {
        for (name, tensor) in tensors {
            if let Some(present) = self.tensors.get(&name)
                && *present != tensor
            {
                return Err(StageError::Incompatible {
                    field: "tensors",
                    left: format!("{name} = {}", present.to_canonical_string()),
                    right: format!("{name} = {}", tensor.to_canonical_string()),
                });
            }
            self.tensors.insert(name, tensor);
        }
        Ok(())
    }

    /// `value` with every placeholder of the table replaced by its tensor.
    pub(crate) fn substitute_tensors(&self, value: Atom) -> Atom {
        if self.tensors.is_empty() {
            return value;
        }
        let replacements = self
            .tensors
            .iter()
            .map(|(name, tensor)| {
                symbolica::id::Replacement::new(
                    Atom::var(settings_symbol(name)).to_pattern(),
                    tensor.to_pattern(),
                )
            })
            .collect::<Vec<_>>();
        value.replace_multiple(&replacements).expand()
    }

    /// The producer's opaque scalars of the capture ([`OpaqueScalar`]).
    pub fn scalars(&self) -> &BTreeMap<String, OpaqueScalar> {
        &self.scalars
    }

    /// `Incompatible` when a scalar name of both tables stands for two
    /// different entries.
    fn check_scalars(&self, other: &Self) -> Result<(), StageError> {
        for (name, scalar) in &other.scalars {
            if let Some(present) = self.scalars.get(name)
                && present != scalar
            {
                return Err(StageError::Incompatible {
                    field: "scalars",
                    left: format!("{name} = {} (exact through {})", present.value.to_canonical_string(), present.exact_through),
                    right: format!("{name} = {} (exact through {})", scalar.value.to_canonical_string(), scalar.exact_through),
                });
            }
        }
        Ok(())
    }

    /// Add `scalars` to the table: each value a polynomial in the header's ε
    /// with non-negative integer powers (substituted after e), it cannot
    /// lower an order), free of every scalar name of the table; one name, one
    /// entry.
    pub(crate) fn add_scalars(&mut self, scalars: BTreeMap<String, OpaqueScalar>) -> Result<(), StageError> {
        let epsilon = settings_symbol(&self.epsilon);
        for (name, scalar) in scalars {
            let value = scalar.value.expand();
            let terms = match value.as_view() {
                AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
                _ => vec![value.clone()],
            };
            for term in &terms {
                let factors = match term.as_view() {
                    AtomView::Mul(product) => product.iter().map(|f| f.to_owned()).collect::<Vec<_>>(),
                    _ => vec![term.clone()],
                };
                for factor in &factors {
                    match epsilon_power_of(factor.as_view(), epsilon) {
                        Some(power) if power < 0 => {
                            return Err(StageError::Invalid(format!("the opaque scalar {name} carries ε^{power}: its value must not have poles")));
                        }
                        Some(_) => {}
                        None if factor.contains_symbol(epsilon) => {
                            return Err(StageError::Invalid(format!("the opaque scalar {name}: ε inside {factor} (a polynomial in ε is required)")));
                        }
                        None => {}
                    }
                }
            }
            if let Some(present) = self.scalars.get(&name)
                && *present != scalar
            {
                return Err(StageError::Incompatible {
                    field: "scalars",
                    left: format!("{name} = {} (exact through {})", present.value.to_canonical_string(), present.exact_through),
                    right: format!("{name} = {} (exact through {})", scalar.value.to_canonical_string(), scalar.exact_through),
                });
            }
            self.scalars.insert(name, scalar);
        }
        let names = self.scalars.keys().map(|name| settings_symbol(name)).collect::<Vec<_>>();
        if let Some((name, _)) = self.scalars.iter().find(|(_, s)| names.iter().any(|n| s.value.contains_symbol(*n))) {
            return Err(StageError::Invalid(format!("the opaque scalar {name}: its value carries an opaque scalar")));
        }
        Ok(())
    }

    /// `value` with every opaque scalar of the table replaced by its value.
    pub(crate) fn substitute_scalars(&self, value: Atom) -> Atom {
        if self.scalars.is_empty() {
            return value;
        }
        let replacements = self
            .scalars
            .iter()
            .map(|(name, scalar)| {
                symbolica::id::Replacement::new(Atom::var(settings_symbol(name)).to_pattern(), scalar.value.to_pattern())
            })
            .collect::<Vec<_>>();
        value.replace_multiple(&replacements).expand()
    }

    /// The remnant mode of a merge of captures with these headers: equal
    /// modes, or the mode of the side that has one (`none` is neutral);
    /// `Incompatible` for two different modes.
    fn combined_remnant_mode(&self, other: &Self) -> Result<String, StageError> {
        match (self.remnant_mode.as_str(), other.remnant_mode.as_str()) {
            (left, right) if left == right => Ok(left.to_owned()),
            (NO_REMNANT_MODE, mode) | (mode, NO_REMNANT_MODE) => Ok(mode.to_owned()),
            (left, right) => Err(StageError::Incompatible {
                field: "remnant_mode",
                left: left.to_owned(),
                right: right.to_owned(),
            }),
        }
    }

    /// Merge `other` into this header: remnant modes combined
    /// ([`Self::combined_remnant_mode`]), provenance united, origin `merged`.
    fn merge_from(&mut self, other: &Self) -> Result<(), StageError> {
        self.merge_fields(other)?;
        merge_provenance(&mut self.provenance, &other.provenance);
        Ok(())
    }

    /// [`Self::merge_from`] without the provenance.
    fn merge_fields(&mut self, other: &Self) -> Result<(), StageError> {
        self.check_tensors(other)?;
        for (name, tensor) in &other.tensors {
            self.tensors.insert(name.clone(), tensor.clone());
        }
        self.check_scalars(other)?;
        for (name, scalar) in &other.scalars {
            self.scalars.insert(name.clone(), scalar.clone());
        }
        self.remnant_mode = self.combined_remnant_mode(other)?;
        self.input_validity = weaker_inputs(&self.input_validity, &other.input_validity);
        self.vakint = merged_versions(&self.vakint, &other.vakint);
        self.origin = "merged".to_owned();
        Ok(())
    }

    /// `Ok` when stage d) or e) with `settings` (whose header is `own`) may
    /// take a capture with this header: every field d) and e) depend on
    /// agrees (not the lowering-only `zero_prune` and `fold`, which the
    /// lowering process's environment sets, and not the finalizer line: the
    /// master catalogue is a reduction-side input of THIS process, recorded
    /// on its output, [`FinalizeStats::master_catalogue`]; the capture's line
    /// stays in its header and value fingerprints; orchestrator ruling
    /// 2026-11-30 under the owner's universal-bucket rule), and a capture with a remnant
    /// leaf was evaluated in the master mode and coverage policy of
    /// `settings` (a remnant of another mode would be added to rows
    /// finalised in this one).
    pub(crate) fn check_stage(
        &self,
        own: &Self,
        settings: &VakintSettings,
    ) -> Result<(), StageError> {
        own.check_fields(self, false, false)?;
        let mode = remnant_mode_line(settings);
        if self.remnant_mode != NO_REMNANT_MODE && self.remnant_mode != mode {
            return Err(StageError::Incompatible {
                field: "remnant_mode",
                left: self.remnant_mode.clone(),
                right: mode,
            });
        }
        Ok(())
    }

    /// What the producer stated about its input coefficients
    /// ([`InputValidity`]): `unstated` (taken as exact without a statement),
    /// `certified` (per-input certificates) or `exact`; the weakest of a
    /// merge (2026-11-26, external review 3, finding 8).
    pub fn input_validity(&self) -> &str {
        &self.input_validity
    }

    /// The master mode and coverage policy the remnant of the capture was
    /// evaluated with ([`remnant_mode_line`]), or `none` when the capture has
    /// no remnant leaf.
    pub fn remnant_mode(&self) -> &str {
        &self.remnant_mode
    }

    /// The header with the remnant mode `mode` (tests).
    #[cfg(test)]
    pub(crate) fn with_remnant_mode(mut self, mode: String) -> Self {
        self.remnant_mode = mode;
        self
    }

    /// The RustRed p library identity (`PLibrary::identity`).
    pub fn library(&self) -> &str {
        &self.library
    }

    /// The content identity of the p library (external review 3, finding
    /// 4): `package:<blake3>`, `shipped:<origin>:<identity>`, a vouched
    /// injection source, or `injected:<token>` (not reusable elsewhere).
    pub fn library_source(&self) -> &str {
        &self.library_source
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
    /// `p..=top`, `top` the p-integral registry's top loop count.
    fn validate_with<'a>(
        &self,
        channels: impl Iterator<Item = &'a Channel>,
    ) -> Result<(), StageError> {
        self.validate()?;
        if let Some(cut) = self.cut_loops {
            for channel in channels {
                if channel.loops < cut as usize
                    || channel.loops > *crate::p_integral::P_INTEGRAL_LOOP_COUNTS.end()
                {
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

/// The key of a channel in the canonical order (canonical strings: the same
/// in every process).
fn channel_order_key(channel: &Channel) -> (usize, String, i64, String) {
    (
        channel.loops,
        channel.head.to_canonical_string(),
        channel.scale_power,
        channel.coefficient.to_canonical_string(),
    )
}

/// The rows of one basis of a channel: (presentation, powers) → value.
pub(crate) type KeyRows = BTreeMap<(PresentationId, Vec<i64>), Rational>;

/// One channel of [`LoweredCapture::canonical_groups`], bases sorted.
pub(crate) struct CanonicalChannel<'a> {
    pub(crate) channel: &'a Channel,
    pub(crate) inputs: &'a FoldedInputs,
    pub(crate) bases: Vec<(&'a Atom, &'a KeyRows)>,
}

/// One group of [`LoweredCapture::canonical_groups`], channels sorted.
pub(crate) struct CanonicalGroup<'a> {
    pub(crate) context: &'a TerminalContext,
    pub(crate) group: &'a LoweredGroup,
    pub(crate) channels: Vec<CanonicalChannel<'a>>,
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
    /// The precision record of the context (external review 3, finding 1):
    /// every loop count a contribution brought, with the smallest validity
    /// order of its inputs. Kept when the rows cancel, merged by minimum, so
    /// that the bound is a function of the multiset of contributions.
    pub(crate) witnesses: Witnesses,
}

/// The precision witnesses of a context: channel loop count → the order
/// `w = min(a, epsilon_terms − 1)` of the contributions at that loop count
/// (`a`: the order their input coefficients are exact through; the
/// expansion depth of each contribution caps it at creation), the minimum
/// over the contributions; `None` (legacy, or a channel without a recorded
/// witness): the group's own `epsilon_terms − 1`. A context is exact through
/// `min_L (w_L − P_L)` and finalises loop count `L` at depth `w_L + 1`, so a
/// merged context is exact through the minimum over its contributions, not
/// through the smallest depth applied to every loop count (production check
/// of external review 3). Merged per loop count by the minimum
/// ([`merge_witnesses`]); never pruned with the rows.
pub(crate) type Witnesses = BTreeMap<usize, Option<i64>>;

/// `witnesses` with every `None` resolved to the group's `epsilon_terms − 1`
/// (before a merge with a group of another depth).
pub(crate) fn settled_witnesses(witnesses: &Witnesses, epsilon_terms: i64) -> Witnesses {
    witnesses
        .iter()
        .map(|(&loops, &order)| (loops, Some(order.unwrap_or(epsilon_terms - 1))))
        .collect()
}

/// The witness order of a contribution lowered at `epsilon_terms` whose
/// inputs are exact through `order` (`None`: exact).
pub(crate) fn witness_order(order: Option<i64>, epsilon_terms: i64) -> Option<i64> {
    Some(order.map_or(epsilon_terms - 1, |order| order.min(epsilon_terms - 1)))
}

/// The depth at which loop count `loops` of a context is finalised: one more
/// than its witness order (never deeper than any of its contributions was
/// lowered), at least one; the group's `epsilon_terms` without a witness.
pub(crate) fn witness_depth(witnesses: &Witnesses, loops: usize, epsilon_terms: i64) -> i64 {
    match witnesses.get(&loops).copied().flatten() {
        Some(order) => order.saturating_add(1).max(1),
        None => epsilon_terms,
    }
}

/// Merge `from` into `into`: per loop count the smaller input order (`None`,
/// exact, is the largest). Commutative, associative and idempotent.
pub(crate) fn merge_witnesses(into: &mut Witnesses, from: &Witnesses) {
    for (&loops, &order) in from {
        into.entry(loops)
            .and_modify(|present| *present = min_order(*present, order))
            .or_insert(order);
    }
}

/// The order of the leading pole of a finalised value of `loops` channel
/// loops in `context`: `cut + 1` for a lifted closure context, `loops + 1`
/// for a key-plan closure context (the closing line adds a loop), `loops`
/// for a plain context. The group bounds are `epsilon_terms − pole − 1`.
pub(crate) fn leading_pole(context: &TerminalContext, loops: usize) -> i64 {
    match (&context.finalizer, context.cut_loops) {
        (Finalizer::Plain, _) => loops as i64,
        (_, Some(cut)) => i64::from(cut) + 1,
        (_, None) => loops as i64 + 1,
    }
}

/// The absolute ε order a context is exact through (external review 3,
/// findings 1 and 8): the minimum over its witnesses `(loops, a)` of
/// `epsilon_terms − P − 1` (the expansion depth) and `a − P` (an input
/// coefficient exact through `ε^a` times a value whose leading pole is
/// `ε^−P`), at most `truncate`. `None` without witnesses.
pub(crate) fn witness_bound(
    context: &TerminalContext,
    epsilon_terms: i64,
    truncate: Option<i64>,
    witnesses: &Witnesses,
) -> Option<i64> {
    witnesses
        .iter()
        .map(|(&loops, &order)| {
            let pole = leading_pole(context, loops);
            let value = order.map_or(epsilon_terms - pole - 1, |order| order.saturating_sub(pole));
            truncate.map_or(value, |t| t.min(value))
        })
        .min()
}

impl LoweredGroup {
    /// The witnesses with the loop count of every present channel (an exact
    /// witness when none is recorded): what the bound and the files use.
    pub(crate) fn effective_witnesses(&self) -> Witnesses {
        let mut witnesses = self.witnesses.clone();
        for channel in self.folded.keys() {
            witnesses.entry(channel.loops).or_insert(None);
        }
        witnesses
    }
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
/// d) sends ([`LoweredCapture::rustred_inputs`]).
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

    /// The groups, channels and bases in the canonical order: contexts by
    /// [`TerminalContext::canonical`], channels by (loops, head, scale power,
    /// spectator), bases by canonical string, keys by (presentation, powers).
    /// Unlike the maps' own order (Atom `Ord`, which follows the process's
    /// symbol registration order), it is the same in every process: the
    /// fingerprints, the written bytes and [`Self::rows`] follow it.
    pub(crate) fn canonical_groups(&self) -> Vec<CanonicalGroup<'_>> {
        let mut groups = self
            .groups
            .iter()
            .map(|(context, group)| {
                let mut channels = group
                    .folded
                    .iter()
                    .map(|(channel, inputs)| {
                        let mut bases = inputs.by_basis.iter().collect::<Vec<_>>();
                        bases.sort_by_cached_key(|(basis, _)| basis.to_canonical_string());
                        (
                            channel_order_key(channel),
                            CanonicalChannel {
                                channel,
                                inputs,
                                bases,
                            },
                        )
                    })
                    .collect::<Vec<_>>();
                channels.sort_by(|left, right| left.0.cmp(&right.0));
                (
                    context.canonical(),
                    CanonicalGroup {
                        context,
                        group,
                        channels: channels.into_iter().map(|(_, channel)| channel).collect(),
                    },
                )
            })
            .collect::<Vec<_>>();
        groups.sort_by(|left, right| left.0.cmp(&right.0));
        groups.into_iter().map(|(_, group)| group).collect()
    }

    /// Every row, in the canonical order ([`Self::canonical_groups`]: by
    /// context, channel, basis and key, the same in every process).
    pub fn rows(&self) -> impl Iterator<Item = LoweredRow<'_>> {
        self.canonical_groups()
            .into_iter()
            .flat_map(move |canonical| {
                let CanonicalGroup {
                    context,
                    group,
                    channels,
                } = canonical;
                channels.into_iter().flat_map(move |canonical| {
                    let CanonicalChannel { channel, bases, .. } = canonical;
                    bases.into_iter().flat_map(move |(basis, keys)| {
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
                                    .unwrap_or("eps-family"),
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
    /// Add the producer's opaque scalars to the header
    /// ([`StageHeader::scalars`], [`StageHeader::add_scalars`]'s conditions).
    pub fn add_opaque_scalars(&mut self, scalars: BTreeMap<String, OpaqueScalar>) -> Result<(), StageError> {
        self.header.add_scalars(scalars)
    }

    /// Add the external tensors of a factorised closure record to the header
    /// ([`StageHeader::tensors`]).
    pub(crate) fn add_tensors(
        &mut self,
        tensors: BTreeMap<String, Atom>,
    ) -> Result<(), StageError> {
        self.header.add_tensors(tensors)
    }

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
        hasher.update(self.header.semantic_identity().as_bytes());
        for CanonicalGroup {
            context,
            group,
            channels,
        } in self.canonical_groups()
        {
            hasher.update(
                format!(
                    "context {} terms {} truncate {:?} witnesses {:?}\n",
                    context.canonical(),
                    group.epsilon_terms,
                    group.truncate,
                    group.effective_witnesses()
                )
                .as_bytes(),
            );
            for CanonicalChannel { channel, bases, .. } in channels {
                // A channel whose rows cancelled in a merge holds no value.
                if bases.is_empty() {
                    continue;
                }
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
                for (basis, keys) in bases {
                    hasher.update(format!("basis {}\n", basis.to_canonical_string()).as_bytes());
                    for ((presentation, powers), value) in keys {
                        hasher
                            .update(format!("{} {powers:?} {value}\n", presentation.0).as_bytes());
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

    /// Declare that this capture's contribution is exact only through `order`
    /// (a factorised record's static bound `a − L`: its certificate and its
    /// loop count, known when the record is built): carried as the remnant's
    /// order, which is merged by the minimum, written in the files and part
    /// of the fingerprint, so pruning, merge order and file round trips
    /// cannot change it.
    pub(crate) fn declare_exact_through(&mut self, order: i64) {
        self.remnant.exact_through =
            Some(self.remnant.exact_through.map_or(order, |present| present.min(order)));
    }

    /// The absolute ε order through which [`evaluate`] of this capture is
    /// exact: the minimum over the groups (`epsilon_terms − cut − 2` with cut
    /// = `cut_loops` or each channel's loops; plain `epsilon_terms − L − 1`)
    /// and the remnant. `None` for an empty capture.
    ///
    /// A certificate (external review 3, findings 1 and 8): every context
    /// keeps its precision witnesses also when its rows cancel, so the bound
    /// is a function of the multiset of merged contributions (not of their
    /// order, parenthesisation, cancellations or file round trips), and each
    /// witness also bounds by the stated validity of its inputs
    /// ([`LowerOptions::inputs`]: `a − P` for inputs exact through `ε^a` and a
    /// leading pole `ε^−P`).
    pub fn exact_through_bound(&self) -> Option<i64> {
        self.groups
            .iter()
            .filter_map(|(context, group)| {
                witness_bound(
                    context,
                    group.epsilon_terms,
                    group.truncate,
                    &group.effective_witnesses(),
                )
            })
            .chain(self.remnant.exact_through)
            .min()
    }

    /// The flat RustRed inputs of every channel, in context and channel
    /// order: exactly the `(presentation, key, coefficient in d)` triples
    /// [`reduce`] sends (the per-key coefficient `Σ_basis value · basis(d)`
    /// built by the inline coefficient fold, zero values dropped). Channels
    /// without a nonzero input, which [`reduce`] does not send, are left out.
    /// The capture must belong to the loaded p library.
    ///
    /// **Limits:** the exact-algebra limits are those of
    /// `VakintSettings::default()` (they bound the work, not the values), so
    /// this can refuse a capture that [`reduce`] handles with raised limits;
    /// [`Self::rustred_inputs_with`] uses the caller's settings.
    pub fn rustred_inputs(&self, vakint: &Vakint) -> Result<Vec<RustRedChannelInputs>, StageError> {
        self.rustred_inputs_with(vakint, &VakintSettings::default())
    }

    /// [`Self::rustred_inputs`] with the exact-algebra limits of `settings`
    /// (`rustred_application_options.reduction_limits.exact_algebra`, as
    /// [`reduce`] uses them).
    pub fn rustred_inputs_with(
        &self,
        vakint: &Vakint,
        settings: &VakintSettings,
    ) -> Result<Vec<RustRedChannelInputs>, StageError> {
        let handle = vakint.p_library()?;
        let identity = handle.library.identity();
        if identity != self.header.library {
            return Err(StageError::Incompatible {
                field: "library",
                left: self.header.library.clone(),
                right: identity,
            });
        }
        let context = handle.library.coefficient_context();
        let exact = settings
            .rustred_application_options
            .reduction_limits
            .exact_algebra;
        let epsilon_at_d = rr::epsilon_at_d(context, &handle, exact)?;
        let epsilon = settings_symbol(&self.header.epsilon);
        let mut channels = Vec::new();
        for (terminal, group) in &self.groups {
            for (channel, inputs) in &group.folded {
                let inputs = rr::rustred_channel_inputs(
                    context,
                    inputs.by_basis.clone(),
                    epsilon,
                    &epsilon_at_d,
                    exact,
                )?;
                if inputs.is_empty() {
                    continue;
                }
                channels.push(RustRedChannelInputs {
                    context: terminal.clone(),
                    loops: channel.loops,
                    head: channel.head.clone(),
                    scale_power: channel.scale_power,
                    spectator: channel.coefficient.clone(),
                    inputs,
                });
            }
        }
        Ok(channels)
    }
}

// ---------------------------------------------------------------- merging

/// What a merge of lowered captures did (section 6 of the design).
#[non_exhaustive]
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct MergeReport {
    /// Rows of the merged captures before the merge.
    pub rows_in: usize,
    /// Rows of the result.
    pub rows_out: usize,
    /// Rows that met a row with the same key and cancelled to zero (both
    /// rows are gone: `rows_in = rows_out + overlaps + cancelled`).
    pub cancelled: usize,
    /// Contexts present on both sides with different depths (the result
    /// keeps the smaller depth).
    pub depth_lowered: usize,
    /// Contexts present on one side only.
    pub contexts_only_left: usize,
    pub contexts_only_right: usize,
}

/// One part of [`LoweredCapture::partition_spectators`]: the rows whose
/// spectators carry the monomial `Π symbols[i]^exponents[i]`, with that
/// monomial removed from their spectators.
#[non_exhaustive]
#[derive(Clone, Debug)]
pub struct SpectatorPart {
    /// Aligned with the partition's symbols; negative only for a declared
    /// denominator symbol ([`LoweredCapture::partition_spectators_with_denominators`]).
    pub exponents: Vec<i32>,
    /// `Π symbols[i]^exponents[i]` (`1` for the all-zero exponents).
    pub monomial: Atom,
    pub capture: LoweredCapture,
}

/// Drop empty bases, then empty channels; a group keeps its precision
/// witnesses (every channel's loop count is recorded before it is dropped)
/// and stays, without rows, as long as it has a witness (external review 3,
/// finding 1: pruning a cancelled group lost its precision history).
/// Drop empty bases, and with `channels` the channels left without rows
/// (a fresh lowering). A merge keeps a channel whose rows cancelled
/// (`channels` false), with its loop count and its diagnostic integral
/// names: the channels and names of a merged capture are the union over its
/// contributions, whatever the order, parenthesisation and file round trips
/// of the merge (verification of external review 3: written bytes).
fn prune(groups: &mut BTreeMap<TerminalContext, LoweredGroup>, channels: bool) {
    for group in groups.values_mut() {
        for channel in group.folded.keys() {
            group.witnesses.entry(channel.loops).or_insert(None);
        }
        for inputs in group.folded.values_mut() {
            inputs.by_basis.retain(|_, keys| !keys.is_empty());
        }
        if channels {
            group.folded.retain(|_, inputs| !inputs.by_basis.is_empty());
        }
    }
    groups.retain(|_, group| !group.folded.is_empty() || !group.witnesses.is_empty());
}

/// The smaller of two optional orders, a `None` side ignored.
fn min_order(left: Option<i64>, right: Option<i64>) -> Option<i64> {
    match (left, right) {
        (Some(left), Some(right)) => Some(left.min(right)),
        (order, None) | (None, order) => order,
    }
}

/// Merge `from` into the group `into` of the same context: the smaller depth
/// and truncation, rows added ([`super::massive::absorb_folded`]). Returns
/// whether the depths differed and the number of row keys present on both
/// sides.
fn absorb_group(into: &mut LoweredGroup, from: LoweredGroup) -> (bool, usize) {
    let lowered = into.epsilon_terms != from.epsilon_terms;
    into.witnesses = settled_witnesses(&into.effective_witnesses(), into.epsilon_terms);
    merge_witnesses(
        &mut into.witnesses,
        &settled_witnesses(&from.effective_witnesses(), from.epsilon_terms),
    );
    into.epsilon_terms = into.epsilon_terms.min(from.epsilon_terms);
    into.truncate = min_order(into.truncate, from.truncate);
    let mut overlaps = 0;
    for (channel, inputs) in &from.folded {
        let Some(target) = into.folded.get(channel) else {
            continue;
        };
        for (basis, keys) in &inputs.by_basis {
            if let Some(present) = target.by_basis.get(basis) {
                overlaps += keys.keys().filter(|key| present.contains_key(*key)).count();
            }
        }
    }
    super::massive::absorb_folded(&mut into.folded, from.folded);
    (lowered, overlaps)
}

/// Add `group` to the group of `context` in `groups` ([`absorb_group`]).
fn add_group(
    groups: &mut BTreeMap<TerminalContext, LoweredGroup>,
    context: TerminalContext,
    group: LoweredGroup,
) {
    match groups.entry(context) {
        std::collections::btree_map::Entry::Vacant(entry) => {
            let witnesses = settled_witnesses(&group.effective_witnesses(), group.epsilon_terms);
            let LoweredGroup {
                epsilon_terms,
                truncate,
                folded,
                ..
            } = group;
            let target = entry.insert(LoweredGroup {
                epsilon_terms,
                truncate,
                folded: BTreeMap::new(),
                witnesses,
            });
            super::massive::absorb_folded(&mut target.folded, folded);
        }
        std::collections::btree_map::Entry::Occupied(mut entry) => {
            absorb_group(entry.get_mut(), group);
        }
    }
}

/// Merge the provenance of `other` into `into`: equal keys keep the sorted
/// union of their `;`-separated values (independent of the merge order).
fn merge_provenance(into: &mut BTreeMap<String, String>, other: &BTreeMap<String, String>) {
    for (key, value) in other {
        match into.get_mut(key) {
            None => {
                into.insert(key.clone(), value.clone());
            }
            Some(present) if present != value => {
                let values = present
                    .split(';')
                    .chain(value.split(';'))
                    .map(str::to_owned)
                    .collect::<BTreeSet<_>>();
                *present = values.into_iter().collect::<Vec<_>>().join(";");
            }
            Some(_) => {}
        }
    }
}

impl Remnant {
    /// Add `other`: values summed, the smaller order (a `None` side ignored),
    /// counts summed per reason, dispositions concatenated and sorted. Equal
    /// records are kept, one per leaf of each merged capture (two graphs
    /// lowered with the same origin, or a capture merged with a scaled copy
    /// of itself, audit two leaves each), so `counts[r]` stays the number of
    /// `Remnant(r)` dispositions ([`Self::check_counts`]).
    fn absorb(&mut self, other: Remnant) {
        self.value = (&self.value + &other.value).expand();
        self.exact_through = min_order(self.exact_through, other.exact_through);
        for (reason, count) in other.counts {
            *self.counts.entry(reason).or_default() += count;
        }
        self.dispositions.extend(other.dispositions);
        self.dispositions.sort();
        debug_assert!(self.check_counts().is_ok(), "{:?}", self.check_counts());
    }

    /// [`Self::absorb`] in a deferred bucket merge ([`DeferredMerge`]): the
    /// value is collected into `values`, the dispositions are appended
    /// unsorted.
    fn absorb_deferred(&mut self, other: Remnant, values: &mut Vec<Atom>) {
        values.push(other.value);
        self.exact_through = min_order(self.exact_through, other.exact_through);
        for (reason, count) in other.counts {
            *self.counts.entry(reason).or_default() += count;
        }
        self.dispositions.extend(other.dispositions);
    }

    /// The A6 invariant of a remnant: `counts[r]` is the number of
    /// `Remnant(r)` dispositions for every reason, no count is zero, and no
    /// disposition is a `Rows` leaf. `Err` names the first violation.
    pub(crate) fn check_counts(&self) -> Result<(), String> {
        let mut seen = BTreeMap::<RemnantReason, usize>::new();
        for leaf in &self.dispositions {
            match leaf.outcome {
                Outcome::Remnant(reason) => *seen.entry(reason).or_default() += 1,
                Outcome::Rows => return Err(format!("a Rows leaf in the remnant: {leaf:?}")),
                Outcome::Zero(_) => {}
            }
        }
        if seen != self.counts {
            return Err(format!(
                "remnant counts {:?} differ from the Remnant dispositions per reason {seen:?}",
                self.counts
            ));
        }
        Ok(())
    }
}

/// `atom = Π symbols[i]^e_i · rest` with integer `e_i ≥ 0` and `rest` free
/// of every symbol, for a monomial `atom` (a product or a single factor); a
/// symbol listed in `denominators` (a declared denominator symbol of the
/// caller's colour basis, e.g. N_A in d44/N_A) may also carry a negative
/// integer exponent. `Invalid` (naming the atom) when a symbol has a
/// non-integer exponent, a negative one outside `denominators`, or occurs
/// inside a function argument, a sum or another power.
fn split_monomial(atom: &Atom, symbols: &[Symbol], denominators: &[Symbol]) -> Result<(Vec<i32>, Atom), StageError> {
    let mut exponents = vec![0i32; symbols.len()];
    let mut rest = Atom::num(1);
    let factors = match atom.as_view() {
        AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
        other => vec![other],
    };
    let index_of = |view: AtomView| match view {
        AtomView::Var(var) => symbols
            .iter()
            .position(|symbol| *symbol == var.get_symbol()),
        _ => None,
    };
    for factor in factors {
        if let Some(index) = index_of(factor) {
            exponents[index] += 1;
            continue;
        }
        if let AtomView::Pow(power) = factor {
            let (base, exponent) = power.get_base_exp();
            if let Some(index) = index_of(base) {
                let signed = denominators.contains(&symbols[index]);
                let exponent = crate::get_integer_from_atom(exponent)
                    .filter(|exponent| *exponent >= 1 || (signed && *exponent <= -1))
                    .and_then(|exponent| i32::try_from(exponent).ok())
                    .ok_or_else(|| {
                        StageError::Invalid(format!(
                            "the partition symbol {base} has a negative or non-integer exponent in {factor} (spectator {atom})"
                        ))
                    })?;
                exponents[index] += exponent;
                continue;
            }
        }
        if symbols.iter().any(|symbol| factor.contains_symbol(*symbol)) {
            return Err(StageError::Invalid(format!(
                "a partition symbol inside {factor} (spectator {atom}): not a polynomial factor"
            )));
        }
        rest *= factor.to_owned();
    }
    Ok((exponents, rest))
}

/// The atoms of a context (closing momentum and mass², head).
fn context_atoms(context: &TerminalContext) -> Vec<&Atom> {
    let mut atoms = vec![&context.head];
    if let Finalizer::Closure {
        momentum,
        mass_squared,
        ..
    } = &context.finalizer
    {
        atoms.push(momentum);
        atoms.push(mass_squared);
    }
    atoms
}

impl LoweredCapture {
    /// Add `other` to this capture (a bucket merge, section 6 of the
    /// design). Refused ([`StageError::Incompatible`], the first differing
    /// field) unless the headers agree on everything but the vakint version,
    /// the provenance and the origin. Rows merge only on equal (context,
    /// channel, basis, presentation, powers), by exact rational addition;
    /// zero rows, then empty bases and channels are dropped; a group whose
    /// rows all cancelled stays, without rows, with its depth and precision
    /// witnesses ([`Self::exact_through_bound`]).
    /// Different contexts stay separate groups; the same context keeps the
    /// smaller depth and truncation. Remnants add ([`Remnant`]); the
    /// provenance is merged and the origin becomes `merged`. Commutative and
    /// associative: the fingerprint and the written bytes do not depend on
    /// the merge order.
    pub fn absorb(&mut self, other: LoweredCapture) -> Result<MergeReport, StageError> {
        self.header.check_compatible(&other.header)?;
        let left_rows = self.size().rows;
        let right_rows = other.size().rows;
        let LoweredCapture {
            header,
            groups,
            remnant,
        } = other;
        let mut report = MergeReport {
            rows_in: left_rows + right_rows,
            contexts_only_left: self
                .groups
                .keys()
                .filter(|context| !groups.contains_key(*context))
                .count(),
            ..MergeReport::default()
        };
        let mut overlaps = 0;
        for (context, group) in groups {
            match self.groups.entry(context) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    report.contexts_only_right += 1;
                    entry.insert(group);
                }
                std::collections::btree_map::Entry::Occupied(mut entry) => {
                    let (lowered, common) = absorb_group(entry.get_mut(), group);
                    report.depth_lowered += usize::from(lowered);
                    overlaps += common;
                }
            }
        }
        prune(&mut self.groups, false);
        self.remnant.absorb(remnant);
        self.header.merge_from(&header)?;
        report.rows_out = self.size().rows;
        report.cancelled = report.rows_in - report.rows_out - overlaps;
        Ok(report)
    }

    /// [`Self::absorb`] inside a bucket merge that combines the parts whose
    /// cost grows with every capture merged once at the end
    /// ([`DeferredMerge::finish`]): the remnant value is collected instead of
    /// summed and expanded, the dispositions are appended unsorted, the
    /// provenance values are collected per key, and rows are counted without
    /// the other sizes. Everything else, and the report, is exactly
    /// [`Self::absorb`]'s; after [`DeferredMerge::finish`] the capture equals
    /// the step-by-step merge.
    fn absorb_deferred(
        &mut self,
        other: LoweredCapture,
        pending: &mut DeferredMerge,
    ) -> Result<MergeReport, StageError> {
        self.header.check_compatible(&other.header)?;
        let left_rows = row_count(&self.groups);
        let right_rows = row_count(&other.groups);
        let LoweredCapture {
            header,
            groups,
            remnant,
        } = other;
        let mut report = MergeReport {
            rows_in: left_rows + right_rows,
            contexts_only_left: self
                .groups
                .keys()
                .filter(|context| !groups.contains_key(*context))
                .count(),
            ..MergeReport::default()
        };
        let mut overlaps = 0;
        for (context, group) in groups {
            match self.groups.entry(context) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    report.contexts_only_right += 1;
                    entry.insert(group);
                }
                std::collections::btree_map::Entry::Occupied(mut entry) => {
                    let (lowered, common) = absorb_group(entry.get_mut(), group);
                    report.depth_lowered += usize::from(lowered);
                    overlaps += common;
                }
            }
        }
        prune(&mut self.groups, false);
        pending.absorbed = true;
        self.remnant
            .absorb_deferred(remnant, &mut pending.remnant_values);
        self.header.merge_fields(&header)?;
        pending.provenance(&self.header.provenance, &header.provenance);
        for (key, value) in header.provenance {
            self.header.provenance.entry(key).or_insert(value);
        }
        report.rows_out = row_count(&self.groups);
        report.cancelled = report.rows_in - report.rows_out - overlaps;
        Ok(report)
    }

    /// Merge every capture of `captures` into the first ([`Self::absorb`],
    /// one at a time). The report sums the steps; `rows_in` counts the rows
    /// of every input capture. `Invalid` for no capture.
    pub fn merge_all(
        captures: impl IntoIterator<Item = LoweredCapture>,
    ) -> Result<(LoweredCapture, MergeReport), StageError> {
        let (merged, report, _) = merge_stream(captures.into_iter().map(Ok))?;
        Ok((merged, report))
    }

    /// Multiply every row value and the remnant value by the exact rational
    /// `factor` (the colour or multiplicity a caller applies outside). A zero
    /// factor empties the rows and the remnant value and keeps the
    /// dispositions, counts and order (audit data).
    pub fn scale(&mut self, factor: &Rational) -> Result<(), StageError> {
        if factor.is_zero() {
            self.groups.clear();
            self.remnant.value = Atom::Zero;
            return Ok(());
        }
        for group in self.groups.values_mut() {
            for inputs in group.folded.values_mut() {
                for keys in inputs.by_basis.values_mut() {
                    for value in keys.values_mut() {
                        *value *= factor;
                    }
                }
            }
        }
        self.remnant.value = (&self.remnant.value * Atom::num(factor.clone())).expand();
        Ok(())
    }

    /// Rename the closing head `from` to `to` in the contexts (head, closing
    /// momentum and mass²), the channels (head and spectator) and the
    /// remnant value, so that graphs closed on different heads merge
    /// (section 6). Refused (`Invalid`) when `to` already occurs in a
    /// spectator or in the remnant: the rename would not be invertible.
    /// Contexts that become equal merge as in [`Self::absorb`].
    pub fn rename_head(&mut self, from: &Atom, to: &Atom) -> Result<(), StageError> {
        if from == to {
            return Ok(());
        }
        for group in self.groups.values() {
            for channel in group.folded.keys() {
                if channel.coefficient.contains(to.as_view()) {
                    return Err(StageError::Invalid(format!(
                        "rename_head: {to} already occurs in the spectator {}",
                        channel.coefficient
                    )));
                }
            }
        }
        if self.remnant.value.contains(to.as_view()) {
            return Err(StageError::Invalid(format!(
                "rename_head: {to} already occurs in the remnant"
            )));
        }
        let rename = |atom: &Atom| atom.replace(from.to_pattern()).with(to.to_pattern());
        for (context, group) in std::mem::take(&mut self.groups) {
            let renamed = TerminalContext {
                finalizer: match &context.finalizer {
                    Finalizer::Closure {
                        momentum,
                        mass_squared,
                        power,
                    } => Finalizer::Closure {
                        momentum: rename(momentum),
                        mass_squared: rename(mass_squared),
                        power: *power,
                    },
                    Finalizer::Plain => Finalizer::Plain,
                },
                head: rename(&context.head),
                ..context
            };
            renamed.validate()?;
            let mut folded = BTreeMap::new();
            for (channel, inputs) in group.folded {
                let channel = Channel {
                    head: rename(&channel.head),
                    coefficient: rename(&channel.coefficient),
                    ..channel
                };
                super::massive::absorb_folded(&mut folded, BTreeMap::from([(channel, inputs)]));
            }
            add_group(&mut self.groups, renamed, LoweredGroup { folded, ..group });
        }
        prune(&mut self.groups, false);
        self.remnant.value = rename(&self.remnant.value).expand();
        Ok(())
    }

    /// Split the capture by the monomials of `symbols` (colour invariants,
    /// `n_f`) in its spectators (A2 of the design). Every channel spectator
    /// is a monomial; it is written `m · r` with `m = Π σ^e` (integer `e ≥ 0`)
    /// and `r` free of every σ, and the channel's rows move unchanged to the
    /// part of `m` under the spectator `r`. The remnant value is expanded and
    /// split summand by summand the same way. Exact:
    /// `Σ monomial · value(part) = value(whole)`.
    ///
    /// The parts are sorted by exponents; monomial `1` is a part when some
    /// spectator or remnant summand is free of every σ. Every part keeps the
    /// header, the remnant's order, counts and dispositions (they audit the
    /// call; a truncated remnant is exact only through its order in every
    /// part). A capture without rows and remnant value gives one part,
    /// monomial `1`.
    ///
    /// `Invalid` (naming the atom) for a σ with a negative or non-integer
    /// exponent, a σ inside a function argument, a sum or another power, and
    /// a σ in a context (closing momentum, mass², head).
    pub fn partition_spectators(
        self,
        symbols: &[Symbol],
    ) -> Result<Vec<SpectatorPart>, StageError> {
        self.partition_spectators_with_denominators(symbols, &[])
    }

    /// [`Self::partition_spectators`] where the symbols in `denominators`
    /// (each also in `symbols`: declared denominator symbols of the caller's
    /// colour basis, e.g. N_A of the quartic invariants d44/N_A of a
    /// four-loop two-point row) may carry negative integer exponents: their
    /// power, of either sign, is part of the part's monomial (the bucket key)
    /// exactly like a positive power. Exact in the same sense.
    pub fn partition_spectators_with_denominators(
        self,
        symbols: &[Symbol],
        denominators: &[Symbol],
    ) -> Result<Vec<SpectatorPart>, StageError> {
        if let Some(stray) = denominators.iter().find(|d| !symbols.contains(d)) {
            return Err(StageError::Invalid(format!(
                "the denominator symbol {} is not a partition symbol",
                Atom::var(*stray)
            )));
        }
        for context in self.groups.keys() {
            for atom in context_atoms(context) {
                if symbols.iter().any(|symbol| atom.contains_symbol(*symbol)) {
                    return Err(StageError::Invalid(format!(
                        "a partition symbol in the context atom {atom}"
                    )));
                }
            }
        }
        #[derive(Default)]
        struct Part {
            groups: BTreeMap<TerminalContext, LoweredGroup>,
            remnant: Atom,
        }
        let mut parts = BTreeMap::<Vec<i32>, Part>::new();
        // Every part keeps the depth and precision witnesses of every
        // context of the whole (external review 3, finding 1): rows that
        // cancelled carried no monomial, so their witnesses bound every part.
        let records = self
            .groups
            .iter()
            .map(|(context, group)| {
                (
                    context.clone(),
                    LoweredGroup {
                        epsilon_terms: group.epsilon_terms,
                        truncate: group.truncate,
                        folded: BTreeMap::new(),
                        witnesses: group.effective_witnesses(),
                    },
                )
            })
            .collect::<Vec<_>>();
        for (context, group) in self.groups {
            // A channel's rows carry the whole group's witness of their loop
            // count: after a merge at different depths (`depth_lowered`) the
            // group's `epsilon_terms` is the smaller depth while a loop count
            // lowered deeper keeps its own settled order; an empty witness
            // would be settled at the smaller depth and lower that loop
            // count's bound in every part (lane-sink2: c L4 145, the bare
            // four-loop record finalised one order short).
            let whole = group.effective_witnesses();
            for (channel, inputs) in group.folded {
                let (exponents, rest) = split_monomial(&channel.coefficient, symbols, denominators)?;
                let witnesses = Witnesses::from([(
                    channel.loops,
                    whole.get(&channel.loops).copied().flatten(),
                )]);
                let channel = Channel {
                    coefficient: rest,
                    ..channel
                };
                add_group(
                    &mut parts.entry(exponents).or_default().groups,
                    context.clone(),
                    LoweredGroup {
                        epsilon_terms: group.epsilon_terms,
                        truncate: group.truncate,
                        folded: BTreeMap::from([(channel, inputs)]),
                        witnesses,
                    },
                );
            }
        }
        let value = self.remnant.value.expand();
        let summands = match value.as_view() {
            AtomView::Add(sum) => sum.iter().map(|term| term.to_owned()).collect::<Vec<_>>(),
            _ if value.is_zero() => Vec::new(),
            _ => vec![value.clone()],
        };
        for summand in summands {
            let (exponents, rest) = split_monomial(&summand, symbols, denominators)?;
            parts.entry(exponents).or_default().remnant += rest;
        }
        if parts.is_empty() {
            parts.insert(vec![0; symbols.len()], Part::default());
        }
        for part in parts.values_mut() {
            for (context, record) in &records {
                add_group(&mut part.groups, context.clone(), record.clone());
            }
        }
        Ok(parts
            .into_iter()
            .map(|(exponents, part)| {
                let monomial = symbols
                    .iter()
                    .zip(&exponents)
                    .filter(|(_, exponent)| **exponent != 0)
                    .fold(Atom::num(1), |monomial, (symbol, exponent)| {
                        monomial * Atom::var(*symbol).pow(Atom::num(i64::from(*exponent)))
                    });
                let mut groups = part.groups;
                prune(&mut groups, false);
                SpectatorPart {
                    exponents,
                    monomial,
                    capture: LoweredCapture {
                        header: self.header.clone(),
                        groups,
                        remnant: Remnant {
                            value: part.remnant.expand(),
                            exact_through: self.remnant.exact_through,
                            counts: self.remnant.counts.clone(),
                            dispositions: self.remnant.dispositions.clone(),
                        },
                    },
                }
            })
            .collect())
    }
}

/// The rows of the groups ([`CaptureSize::rows`] alone).
fn row_count(groups: &BTreeMap<TerminalContext, LoweredGroup>) -> usize {
    groups
        .values()
        .flat_map(|group| group.folded.values())
        .flat_map(|inputs| inputs.by_basis.values())
        .map(BTreeMap::len)
        .sum()
}

/// The parts of a bucket merge ([`LoweredCapture::absorb_deferred`]) that
/// the step-by-step merge recomputes at every capture, collected and
/// combined once by [`Self::finish`]. Equal to the step-by-step merge:
/// the remnant value is the expanded sum of all values (each step expands
/// the sum so far: the same canonical sum), the dispositions are the stable
/// sort of all of them in merge order (each step sorts the sorted list with
/// the new ones appended), and a provenance key keeps its first value while
/// every later value equals it, else becomes the sorted union of the
/// `;`-separated parts of all its values (once a step has taken the union,
/// every later step takes the union again: [`merge_provenance`]).
#[derive(Default)]
struct DeferredMerge {
    absorbed: bool,
    remnant_values: Vec<Atom>,
    /// Per provenance key that diverged: the parts of all its values.
    provenance: BTreeMap<String, BTreeSet<String>>,
}

impl DeferredMerge {
    /// Record the provenance `other` merged into `present` (before `present`
    /// takes the keys it does not have).
    fn provenance(&mut self, present: &BTreeMap<String, String>, other: &BTreeMap<String, String>) {
        for (key, value) in other {
            let Some(first) = present.get(key) else {
                continue;
            };
            match self.provenance.get_mut(key) {
                Some(parts) => parts.extend(value.split(';').map(str::to_owned)),
                None if first != value => {
                    self.provenance.insert(
                        key.clone(),
                        first
                            .split(';')
                            .chain(value.split(';'))
                            .map(str::to_owned)
                            .collect(),
                    );
                }
                None => {}
            }
        }
    }

    /// Combine the collected parts into `merged`.
    fn finish(self, merged: &mut LoweredCapture) {
        if !self.absorbed {
            return;
        }
        let remnant = &mut merged.remnant;
        let value = std::mem::replace(&mut remnant.value, Atom::Zero);
        remnant.value =
            Atom::add_many(std::iter::once(&value).chain(self.remnant_values.iter())).expand();
        remnant.dispositions.sort();
        debug_assert!(
            remnant.check_counts().is_ok(),
            "{:?}",
            remnant.check_counts()
        );
        for (key, parts) in self.provenance {
            merged
                .header
                .provenance
                .insert(key, parts.into_iter().collect::<Vec<_>>().join(";"));
        }
    }
}

/// One message to a shard of a sharded [`BucketMerge`]: the inputs of the
/// channel with this id, set as they are (the channel of a context new to the
/// merge, inserted whole as [`LoweredCapture::absorb`] inserts it) or added
/// ([`super::massive::absorb_folded_inputs`]).
enum ShardInput {
    Set(usize, FoldedInputs),
    Absorb(usize, FoldedInputs),
}

/// The shard threads of a sharded [`BucketMerge`]: each owns the rows of the
/// channels whose id is its index modulo the number of shards, adds the rows
/// it receives in the order it receives them, and counts the keys already
/// present. The threads carry no thread-local state of the caller: they do
/// exact rational additions on rows and nothing else.
struct MergeShards {
    senders: Vec<std::sync::mpsc::SyncSender<ShardInput>>,
    handles: Vec<std::thread::JoinHandle<(BTreeMap<usize, FoldedInputs>, usize)>>,
    /// Set when the merge is dropped unfinished: the shards stop at their
    /// next message.
    stop: Arc<std::sync::atomic::AtomicBool>,
}

impl MergeShards {
    fn spawn(shards: usize) -> Self {
        let stop = Arc::new(std::sync::atomic::AtomicBool::new(false));
        let mut senders = Vec::with_capacity(shards);
        let mut handles = Vec::with_capacity(shards);
        for _ in 0..shards {
            let (sender, receiver) = std::sync::mpsc::sync_channel::<ShardInput>(256);
            let stop = Arc::clone(&stop);
            senders.push(sender);
            handles.push(
                std::thread::Builder::new()
                    .name("vakint-merge-shard".to_owned())
                    .spawn(move || {
                        let mut channels = BTreeMap::<usize, FoldedInputs>::new();
                        let mut overlaps = 0usize;
                        for message in receiver {
                            if stop.load(std::sync::atomic::Ordering::Relaxed) {
                                break;
                            }
                            match message {
                                ShardInput::Set(id, inputs) => {
                                    channels.insert(id, inputs);
                                }
                                ShardInput::Absorb(id, inputs) => {
                                    let target = channels.entry(id).or_default();
                                    for (basis, keys) in &inputs.by_basis {
                                        if let Some(present) = target.by_basis.get(basis) {
                                            overlaps += keys
                                                .keys()
                                                .filter(|key| present.contains_key(*key))
                                                .count();
                                        }
                                    }
                                    super::massive::absorb_folded_inputs(target, inputs);
                                }
                            }
                        }
                        (channels, overlaps)
                    })
                    .expect("spawn a merge shard"),
            );
        }
        Self {
            senders,
            handles,
            stop,
        }
    }

    fn send(&self, message: ShardInput) {
        let id = match &message {
            ShardInput::Set(id, _) | ShardInput::Absorb(id, _) => *id,
        };
        // A shard only stops by a panic, raised at its join.
        let _ = self.senders[id % self.senders.len()].send(message);
    }

    /// Close the shards and take their rows (by channel id) and the number
    /// of keys they found present; a shard's panic is raised here.
    fn join(&mut self) -> (BTreeMap<usize, FoldedInputs>, usize) {
        self.senders.clear();
        let mut overlaps = 0;
        let mut rows = BTreeMap::new();
        for handle in std::mem::take(&mut self.handles) {
            match handle.join() {
                Ok((channels, found)) => {
                    overlaps += found;
                    rows.extend(channels);
                }
                Err(payload) => std::panic::resume_unwind(payload),
            }
        }
        (rows, overlaps)
    }
}

impl Drop for MergeShards {
    /// A merge dropped before [`BucketMerge::finish`] (a caller's error,
    /// cancellation, a panic): the shards stop at their next message and are
    /// joined here, their rows dropped; no thread outlives the merge.
    fn drop(&mut self) {
        self.stop.store(true, std::sync::atomic::Ordering::Relaxed);
        self.senders.clear();
        for handle in std::mem::take(&mut self.handles) {
            let _ = handle.join();
        }
    }
}

/// How a [`BucketMerge`] combines its captures. Every mode gives the same
/// merged capture, byte for byte, and the same [`MergeReport`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MergeMode {
    /// [`LoweredCapture::absorb`] of each capture into the first, one at a
    /// time: the step-by-step merge (request-level concurrency off).
    Step,
    /// Each capture absorbed without the parts whose cost grows with every
    /// capture merged (the remnant value re-expanded, the dispositions
    /// re-sorted, the provenance re-united at every step: combined once by
    /// [`BucketMerge::finish`]); with `shards > 1` the rows of every channel
    /// are added, in capture order, on one of `shards` threads while the
    /// calling thread keeps the merge without rows. `shards` is capped by the
    /// Symbolica licence (one thread unlicensed); `0` counts as `1`.
    Deferred { shards: usize },
}

impl MergeMode {
    /// The mode of a bucket job under `settings`: [`Self::Deferred`] on
    /// `min(n_cores, 16)` shards (licensed cores) when request-level
    /// concurrency is on ([`crate::PRequestConcurrency`] with more than one
    /// request in flight and more than one licensed core), else
    /// [`Self::Step`]. Only `n_cores` and `p_request_concurrency` are read.
    pub fn from_settings(settings: &VakintSettings) -> Self {
        if crate::rustred_evaluation::p_concurrency::plan(settings, usize::MAX).is_some() {
            Self::Deferred {
                shards: crate::rustred_evaluation::p_concurrency::merge_shards(settings),
            }
        } else {
            Self::Step
        }
    }

    /// `step`, `deferred` (one thread) or `sharded`.
    pub fn name(self) -> &'static str {
        match self {
            Self::Step => "step",
            Self::Deferred { shards } if shards > 1 => "sharded",
            Self::Deferred { .. } => "deferred",
        }
    }
}

/// The counters and timings of a [`BucketMerge`] (for a job's statistics).
/// The time spent reading the captures is the caller's (or
/// [`read_in_order`]'s [`ReadTimings`]): a push starts with a capture in
/// memory.
#[non_exhaustive]
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct MergeTimings {
    /// [`MergeMode::name`].
    pub mode: String,
    /// Shard threads (`1` without shards).
    pub shards: usize,
    /// Captures taken (the first, which becomes the merge, included).
    pub captures: usize,
    /// Merge steps: captures taken after the first.
    pub absorbs: usize,
    /// Pushes refused ([`BucketMerge::push`] errors; nothing of them taken).
    pub refused: usize,
    /// Seconds inside [`BucketMerge::push`] on the calling thread (the
    /// absorb steps; with shards, the bookkeeping and the hand-over of rows).
    pub push_seconds: f64,
    /// Seconds of [`BucketMerge::finish`]: the shards' remaining rows, the
    /// deferred parts combined, the final sizes.
    pub finish_seconds: f64,
    /// Seconds from [`BucketMerge::new`] to the end of [`BucketMerge::finish`]
    /// (the caller's reading between pushes included).
    pub wall_seconds: f64,
}

/// The result of [`BucketMerge::finish`].
#[non_exhaustive]
#[derive(Clone, Debug)]
pub struct MergedBucket {
    /// The merged capture: byte for byte the step-by-step merge of the
    /// pushed captures in push order.
    pub capture: LoweredCapture,
    /// The step-by-step merge's report: `rows_in` the rows of every pushed
    /// capture, `cancelled`, `depth_lowered` and `contexts_only_*` summed
    /// over the steps, `rows_out` the rows of the merged capture.
    pub report: MergeReport,
    pub timings: MergeTimings,
}

/// A bucket merge as a stream (A8 of the design), for a caller that reads,
/// verifies and admits each member capture itself: [`Self::push`] each
/// admitted capture in the caller's order, read [`Self::exact_through_bound`]
/// at any point (e.g. between the members of a bucket and the carriers of a
/// fold, which are pushed only when they lower the bound), then
/// [`Self::finish`]. The result, merged capture and report, is byte for byte
/// that of the step-by-step merge in push order:
///
/// ```text
/// let mut merged = None;
/// for capture in captures {
///     match merged.as_mut() {
///         None => merged = Some(capture),
///         Some(acc) => report += acc.absorb(capture)?,   // field by field
///     }
/// }
/// ```
///
/// [`Self::new`] takes the mode from the settings ([`MergeMode::from_settings`]):
/// with request-level concurrency off, exactly that loop; on, the deferred
/// merge with the rows on shard threads ([`MergeMode::Deferred`]), which is
/// what makes a bucket of tens of thousands of captures cheap (the
/// step-by-step merge is quadratic in the captures). The bucket jobs
/// ([`reduce_and_finalize_bucket`], [`run_bucket_directory`],
/// [`run_bucket_manifest`]) merge through it.
///
/// **Errors.** A push refused (`Incompatible`: the headers differ, checked
/// before anything is taken) leaves the merge as it was: every capture
/// pushed before stays merged, the bound stays readable, and the caller may
/// push further captures or finish (as with [`LoweredCapture::absorb`]).
/// The caller's own errors (reading, verifying, admitting) never reach the
/// merge: it stops pushing and drops the merge, or finishes it.
///
/// **Cancellation.** Dropping the merge before [`Self::finish`] stops and
/// joins its shard threads (each finishes the message at hand) and frees
/// everything; nothing is written anywhere.
///
/// **Memory.** Step: the merge plus the capture being pushed. Deferred: the
/// same plus one remnant value per capture and the provenance values of the
/// keys that diverge. Sharded: the merge's rows live on the shards (the
/// calling thread keeps the contexts and channels without rows) plus at most
/// 256 queued channel parts per shard.
pub struct BucketMerge {
    mode: MergeMode,
    /// The merge so far (the first capture as it was taken); with shards,
    /// without rows (every channel's inputs empty: the rows are on the
    /// shards).
    merged: Option<LoweredCapture>,
    report: MergeReport,
    pending: DeferredMerge,
    shards: Option<MergeShards>,
    /// The channel ids of every context (a channel's shard is `id % shards`).
    ids: BTreeMap<TerminalContext, BTreeMap<Channel, usize>>,
    next_id: usize,
    timings: MergeTimings,
    created: Instant,
    pushing: std::time::Duration,
}

impl BucketMerge {
    /// An empty merge in the mode of `settings` ([`MergeMode::from_settings`]).
    pub fn new(settings: &VakintSettings) -> Self {
        Self::with_mode(MergeMode::from_settings(settings))
    }

    /// An empty merge in `mode`.
    pub fn with_mode(mode: MergeMode) -> Self {
        let mode = match mode {
            MergeMode::Step => MergeMode::Step,
            MergeMode::Deferred { shards } => MergeMode::Deferred {
                shards: symbolica::license::LicenseManager::max_threads(shards.max(1)).max(1),
            },
        };
        Self {
            mode,
            merged: None,
            report: MergeReport::default(),
            pending: DeferredMerge::default(),
            shards: None,
            ids: BTreeMap::new(),
            next_id: 0,
            timings: MergeTimings {
                mode: mode.name().to_owned(),
                shards: match mode {
                    MergeMode::Deferred { shards } => shards,
                    MergeMode::Step => 1,
                },
                ..MergeTimings::default()
            },
            created: Instant::now(),
            pushing: std::time::Duration::ZERO,
        }
    }

    /// The mode (the shards capped by the licence).
    pub fn mode(&self) -> MergeMode {
        self.mode
    }

    /// Captures taken so far (refused pushes not counted).
    pub fn captures(&self) -> usize {
        self.timings.captures
    }

    /// [`LoweredCapture::exact_through_bound`] of the merge so far, `None`
    /// before the first capture: equal, at every point of the stream, to
    /// the bound of the step-by-step merge of the same captures. Cheap
    /// (contexts × loop counts): the bound reads the depths, truncations,
    /// precision witnesses and channel loop counts of the contexts and the
    /// remnant's order, which every mode keeps up to date at each push; only
    /// rows, the remnant value, the order of the dispositions and the
    /// diverged provenance are combined later.
    pub fn exact_through_bound(&self) -> Option<i64> {
        self.merged
            .as_ref()
            .and_then(LoweredCapture::exact_through_bound)
    }

    /// Merge `capture` into the merge (the first capture becomes the merge
    /// as it is). `Incompatible` when its header differs from the merge's:
    /// then nothing of it is taken and the merge is unchanged.
    pub fn push(&mut self, capture: LoweredCapture) -> Result<(), StageError> {
        let clock = Instant::now();
        let outcome = self.take(capture);
        self.pushing += clock.elapsed();
        match outcome {
            Ok(()) => self.timings.captures += 1,
            Err(_) => self.timings.refused += 1,
        }
        outcome
    }

    fn take(&mut self, capture: LoweredCapture) -> Result<(), StageError> {
        // Every merge step below checks the headers first, before it changes
        // anything, and every later fallible call repeats a check that has
        // passed on the same pair of headers: an error leaves the merge as
        // it was.
        match self.merged.as_mut() {
            None => self.take_first(capture),
            Some(merged) => {
                match (self.mode, self.shards.as_ref()) {
                    (MergeMode::Step, _) => {
                        let rows = capture.size().rows;
                        let step = merged.absorb(capture)?;
                        self.report.rows_in += rows;
                        add_step(&mut self.report, &step);
                    }
                    (MergeMode::Deferred { .. }, None) => {
                        let rows = row_count(&capture.groups);
                        let step = merged.absorb_deferred(capture, &mut self.pending)?;
                        self.report.rows_in += rows;
                        add_step(&mut self.report, &step);
                    }
                    (MergeMode::Deferred { .. }, Some(shards)) => absorb_sharded(
                        merged,
                        capture,
                        shards,
                        &mut self.ids,
                        &mut self.next_id,
                        &mut self.report,
                        &mut self.pending,
                    )?,
                }
                self.timings.absorbs += 1;
            }
        }
        Ok(())
    }

    /// The first capture becomes the merge; with shards, its rows go to the
    /// shards, channel by channel.
    fn take_first(&mut self, mut capture: LoweredCapture) {
        self.report = MergeReport {
            rows_in: row_count(&capture.groups),
            ..MergeReport::default()
        };
        if let MergeMode::Deferred { shards } = self.mode
            && shards > 1
        {
            let sharded = MergeShards::spawn(shards);
            for (context, group) in &mut capture.groups {
                let channel_ids = self.ids.entry(context.clone()).or_default();
                for (channel, inputs) in &mut group.folded {
                    let id = self.next_id;
                    self.next_id += 1;
                    channel_ids.insert(channel.clone(), id);
                    sharded.send(ShardInput::Set(id, std::mem::take(inputs)));
                }
            }
            self.shards = Some(sharded);
        }
        self.merged = Some(capture);
    }

    /// The merged capture, the report and the timings. `Invalid("empty
    /// bucket")` when nothing was pushed. A panic of a shard is raised here.
    pub fn finish(mut self) -> Result<MergedBucket, StageError> {
        let clock = Instant::now();
        let Some(mut merged) = self.merged.take() else {
            return Err(StageError::Invalid("empty bucket".to_owned()));
        };
        let mut report = std::mem::take(&mut self.report);
        let pending = std::mem::take(&mut self.pending);
        match self.shards.as_mut() {
            Some(shards) => {
                let (mut rows, overlaps) = shards.join();
                for (context, group) in &mut merged.groups {
                    let channel_ids = &self.ids[context];
                    for (channel, inputs) in &mut group.folded {
                        *inputs = rows.remove(&channel_ids[channel]).unwrap_or_default();
                    }
                }
                prune(&mut merged.groups, false);
                pending.finish(&mut merged);
                report.rows_out = merged.size().rows;
                report.cancelled = report.rows_in - report.rows_out - overlaps;
            }
            None => {
                if matches!(self.mode, MergeMode::Deferred { .. }) {
                    pending.finish(&mut merged);
                }
                report.rows_out = merged.size().rows;
            }
        }
        let mut timings = std::mem::take(&mut self.timings);
        timings.push_seconds = self.pushing.as_secs_f64();
        timings.finish_seconds = clock.elapsed().as_secs_f64();
        timings.wall_seconds = self.created.elapsed().as_secs_f64();
        crate::rustred_evaluation::p_concurrency::trace_line(&serde_json::json!({
            "call": "merge",
            "mode": timings.mode,
            "captures": timings.captures,
            "shards": timings.shards,
            "wall": timings.wall_seconds,
            "push": timings.push_seconds,
            "finish": timings.finish_seconds,
        }));
        Ok(MergedBucket {
            capture: merged,
            report,
            timings,
        })
    }
}

/// Add the counters of one merge step to `report` (`rows_in` and `rows_out`
/// are the caller's).
fn add_step(report: &mut MergeReport, step: &MergeReport) {
    report.cancelled += step.cancelled;
    report.depth_lowered += step.depth_lowered;
    report.contexts_only_left += step.contexts_only_left;
    report.contexts_only_right += step.contexts_only_right;
}

/// One step of a sharded [`BucketMerge`]: `merged` is the merge without rows
/// and receives exactly what [`LoweredCapture::absorb_deferred`] does, which
/// needs the channels but not their rows ([`absorb_group`] on the row-free
/// group, [`prune`], remnant, header, report); the rows of a channel go, in
/// capture order, to the one shard that owns the channel, which adds them as
/// [`absorb_group`] does and counts the keys already present. Every channel
/// therefore receives the same additions in the same order as in the
/// step-by-step merge; empty bases are dropped once at the end instead of
/// after every capture (a basis emptied and filled again ends with the same
/// rows). The report is the step-by-step one: `cancelled` summed over the
/// steps telescopes to the rows in, minus the rows out, minus the keys found
/// present ([`BucketMerge::finish`]).
fn absorb_sharded(
    merged: &mut LoweredCapture,
    capture: LoweredCapture,
    shards: &MergeShards,
    ids: &mut BTreeMap<TerminalContext, BTreeMap<Channel, usize>>,
    next_id: &mut usize,
    report: &mut MergeReport,
    pending: &mut DeferredMerge,
) -> Result<(), StageError> {
    merged.header.check_compatible(&capture.header)?;
    report.rows_in += row_count(&capture.groups);
    let LoweredCapture {
        header,
        groups,
        remnant,
    } = capture;
    report.contexts_only_left += merged
        .groups
        .keys()
        .filter(|context| !groups.contains_key(*context))
        .count();
    for (context, mut group) in groups {
        let folded = std::mem::take(&mut group.folded);
        group.folded = folded
            .keys()
            .map(|channel| (channel.clone(), FoldedInputs::default()))
            .collect();
        let channel_ids = ids.entry(context.clone()).or_default();
        match merged.groups.entry(context) {
            std::collections::btree_map::Entry::Vacant(entry) => {
                report.contexts_only_right += 1;
                entry.insert(group);
                for (channel, inputs) in folded {
                    let id = *next_id;
                    *next_id += 1;
                    channel_ids.insert(channel, id);
                    shards.send(ShardInput::Set(id, inputs));
                }
            }
            std::collections::btree_map::Entry::Occupied(mut entry) => {
                let (lowered, _) = absorb_group(entry.get_mut(), group);
                report.depth_lowered += usize::from(lowered);
                for (channel, inputs) in folded {
                    let id = *channel_ids.entry(channel).or_insert_with(|| {
                        *next_id += 1;
                        *next_id - 1
                    });
                    shards.send(ShardInput::Absorb(id, inputs));
                }
            }
        }
    }
    prune(&mut merged.groups, false);
    ids.retain(|context, _| merged.groups.contains_key(context));
    pending.absorbed = true;
    merged
        .remnant
        .absorb_deferred(remnant, &mut pending.remnant_values);
    merged.header.merge_fields(&header)?;
    pending.provenance(&merged.header.provenance, &header.provenance);
    for (key, value) in header.provenance {
        merged.header.provenance.entry(key).or_insert(value);
    }
    Ok(())
}

/// Merge a stream of captures into the first, one at a time (the memory peak
/// is the merged capture plus one). Returns the merge, the summed report and
/// the number of captures; `Invalid("empty bucket")` for none.
fn merge_stream(
    captures: impl Iterator<Item = Result<LoweredCapture, StageError>>,
) -> Result<(LoweredCapture, MergeReport, usize), StageError> {
    merge_stream_with(captures, false)
}

/// [`merge_stream`]; `deferred`: each capture is absorbed by
/// [`LoweredCapture::absorb_deferred`] and the parts whose cost grows with
/// every capture merged (remnant value, dispositions, provenance) are
/// combined once at the end ([`DeferredMerge`]), with the same merged
/// capture and report as the step-by-step merge.
fn merge_stream_with(
    captures: impl Iterator<Item = Result<LoweredCapture, StageError>>,
    deferred: bool,
) -> Result<(LoweredCapture, MergeReport, usize), StageError> {
    merge_stream_in(captures, deferred, 1)
}

/// [`merge_stream_with`] through a [`BucketMerge`]; deferred with
/// `shards > 1`: the rows on shard threads. The first error of the stream or
/// of a push is returned.
fn merge_stream_in(
    captures: impl Iterator<Item = Result<LoweredCapture, StageError>>,
    deferred: bool,
    shards: usize,
) -> Result<(LoweredCapture, MergeReport, usize), StageError> {
    let mut merge = BucketMerge::with_mode(if deferred {
        MergeMode::Deferred { shards }
    } else {
        MergeMode::Step
    });
    for capture in captures {
        merge.push(capture?)?;
    }
    let MergedBucket {
        capture,
        report,
        timings,
    } = merge.finish()?;
    Ok((capture, report, timings.captures))
}

/// What [`read_in_order`] did (for a job's statistics).
#[non_exhaustive]
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ReadTimings {
    /// Items taken by the consumer.
    pub items: usize,
    /// Reader threads (`1`: each item read in turn on the consuming thread).
    pub readers: usize,
    /// Seconds inside `init` and `read`, summed over the readers.
    pub read_seconds: f64,
    /// Seconds the consumer waited for its next item (with one reader, the
    /// reading itself).
    pub wait_seconds: f64,
}

/// The items `0..count` of [`read_in_order`], yielded in index order.
pub struct InOrder<'a, R> {
    source: InOrderSource<'a, R>,
    count: usize,
    position: usize,
    readers: usize,
    /// One reader: the seconds inside `read`.
    reading: std::time::Duration,
    waiting: std::time::Duration,
}

enum InOrderSource<'a, R> {
    Turn(Box<dyn FnMut(usize) -> R + 'a>),
    Readers(crate::rustred_evaluation::p_concurrency::OrderedReader<R>),
}

impl<R> Iterator for InOrder<'_, R> {
    type Item = R;

    fn next(&mut self) -> Option<R> {
        if self.position >= self.count {
            return None;
        }
        let clock = Instant::now();
        let item = match &mut self.source {
            InOrderSource::Turn(read) => {
                let item = read(self.position);
                self.reading += clock.elapsed();
                item
            }
            InOrderSource::Readers(reader) => reader.next()?,
        };
        self.waiting += clock.elapsed();
        self.position += 1;
        Some(item)
    }
}

impl<R> InOrder<'_, R> {
    /// The timings so far.
    pub fn timings(&self) -> ReadTimings {
        ReadTimings {
            items: self.position,
            readers: self.readers,
            read_seconds: match &self.source {
                InOrderSource::Turn(_) => self.reading.as_secs_f64(),
                InOrderSource::Readers(reader) => reader.read_seconds(),
            },
            wait_seconds: self.waiting.as_secs_f64(),
        }
    }
}

/// Read the items `0..count` on the capture readers of `settings` and hand
/// them to `consume` in index order: [`read_in_order_with`] with
/// [`crate::PRequestConcurrency::capture_readers`] readers when request-level
/// concurrency is on (default `n_cores`, licensed cores), else one (each item
/// read in turn on the calling thread, exactly as a plain loop would).
pub fn read_in_order<S, R: Send, T>(
    settings: &VakintSettings,
    count: usize,
    init: impl Fn() -> S + Sync,
    read: impl Fn(&mut S, usize) -> R + Sync,
    consume: impl FnOnce(&mut InOrder<'_, R>) -> T,
) -> (T, ReadTimings) {
    read_in_order_with(
        crate::rustred_evaluation::p_concurrency::capture_readers(settings, count),
        count,
        init,
        read,
        consume,
    )
}

/// An ordered parallel prefetch for a caller that reads its member captures
/// itself (A8 of the design): `read(state, index)` (the caller's own
/// fallible read, verification and admission of item `index`) runs on
/// `readers` threads (capped by `count` and the Symbolica licence), at most
/// four items per reader ahead of the consumer; `consume` takes the results
/// in index order ([`InOrder`]). Each reader thread calls `init` once,
/// before its first item, for its own `state` (e.g. its own handle on a
/// database that cannot be shared between threads). With one reader no
/// thread is started: `init` once and each `read` on the calling thread,
/// when `consume` asks for the item. Returns `consume`'s value and the
/// timings.
///
/// **Thread-local state.** A reader thread runs `init` and `read` with, from
/// the calling thread at the start: the Symbolica resource budgets
/// (`ResourceBudget::capture_current`, which includes the budget of a
/// [`crate::Cancellation::run`] scope), vakint's request scopes
/// ([`crate::Cancellation`]: vakint's own checkpoints observe the caller's
/// cancellation) and vakint's route-census strict scope
/// (`p_integral::route_census`); the route counts recorded on a reader are
/// added to the consuming thread's when it takes the item. Not carried
/// (each reader has its own, empty): vakint's timing spans and stage
/// timings, the p-reduction statistics, the key-dump context, the
/// allocation-accounting registration (`alloc_account`; a reader's
/// allocations are not counted to the caller's job), the public-result
/// nesting, and every thread-local of the caller's own crates: a caller
/// re-enters its own scopes in `init` or around each `read`. Reading a
/// capture ([`LoweredCapture::read`]) consults none of the state that is not
/// carried.
///
/// **Order.** The items reach `consume` in index order whatever the readers
/// finish first. Parsing captures on several threads registers the symbols
/// they introduce (e.g. new spectator symbols) in another order than a
/// sequential read: the channels of a context are then ordered differently
/// in memory, so a reduction sends, and its statistics list, the requests of
/// a context in another order, as after a sequential read of the files in
/// another order. The merged capture, the reduced capture and the series
/// (written bytes, fingerprints and digests: canonical orders) and the merge
/// report are the same for every number of readers. One reader keeps the
/// sequential order.
///
/// **Errors and cancellation.** A failed item is the caller's `R` (e.g. a
/// `Result`): `consume` decides; when it returns early (or panics), the
/// readers stop after the item at hand and are joined before this returns,
/// and the items read ahead are dropped. A panic of `init` or `read` is
/// raised in `consume` when it reaches that item.
///
/// **Memory.** At most `4 × readers` items read ahead, plus one per reader
/// being read.
pub fn read_in_order_with<S, R: Send, T>(
    readers: usize,
    count: usize,
    init: impl Fn() -> S + Sync,
    read: impl Fn(&mut S, usize) -> R + Sync,
    consume: impl FnOnce(&mut InOrder<'_, R>) -> T,
) -> (T, ReadTimings) {
    let readers =
        symbolica::license::LicenseManager::max_threads(readers.clamp(1, count.max(1))).max(1);
    if readers == 1 {
        let mut state = None;
        let mut items = InOrder {
            source: InOrderSource::Turn(Box::new(|index: usize| {
                read(state.get_or_insert_with(&init), index)
            })),
            count,
            position: 0,
            readers: 1,
            reading: std::time::Duration::ZERO,
            waiting: std::time::Duration::ZERO,
        };
        let value = consume(&mut items);
        let timings = items.timings();
        return (value, timings);
    }
    std::thread::scope(|scope| {
        let mut items = InOrder {
            source: InOrderSource::Readers(
                crate::rustred_evaluation::p_concurrency::OrderedReader::spawn(
                    scope,
                    count,
                    readers,
                    4 * readers,
                    &init,
                    &read,
                ),
            ),
            count,
            position: 0,
            readers,
            reading: std::time::Duration::ZERO,
            waiting: std::time::Duration::ZERO,
        };
        let value = consume(&mut items);
        let timings = items.timings();
        (value, timings)
    })
}

impl ReducedCapture {
    /// Add `other` (a bucket merge of reduced captures, D13): the entries
    /// are concatenated (finalisation is linear and per entry); the same
    /// context keeps the smaller depth and truncation and the union of its
    /// lowered loop counts; the remnants add. Refused (`Incompatible`) unless
    /// the headers agree and the reduction lines agree up to the sweep's route
    /// (`p_sweep::split_route`); the merged line records the stronger policy.
    pub fn absorb(&mut self, other: ReducedCapture) -> Result<(), StageError> {
        self.header.check_compatible(&other.header)?;
        let (left, left_rank) = crate::rustred_evaluation::p_sweep::split_route(&self.reduction);
        let (right, right_rank) = crate::rustred_evaluation::p_sweep::split_route(&other.reduction);
        if left != right {
            return Err(StageError::Incompatible {
                field: "reduction",
                left: self.reduction.clone(),
                right: other.reduction,
            });
        }
        self.entries.extend(other.entries);
        self.sort_entries();
        for (context, group) in other.groups {
            match self.groups.entry(context) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(group);
                }
                std::collections::btree_map::Entry::Occupied(mut entry) => {
                    let target = entry.get_mut();
                    target.loops = settled_witnesses(&target.loops, target.epsilon_terms);
                    merge_witnesses(
                        &mut target.loops,
                        &settled_witnesses(&group.loops, group.epsilon_terms),
                    );
                    target.epsilon_terms = target.epsilon_terms.min(group.epsilon_terms);
                    target.truncate = min_order(target.truncate, group.truncate);
                }
            }
        }
        self.remnant.absorb(other.remnant);
        self.header.merge_from(&other.header)?;
        // Lines that differ only in the sweep's route merge (its results are
        // exact). The merged line records the stronger policy (none <
        // WhenRefused < Always), the same for every merge order.
        if right_rank > left_rank {
            self.reduction = other.reduction;
        }
        Ok(())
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
    /// The remnant mode a remnant leaf records ([`remnant_mode_line`]);
    /// `None` for a builder that never evaluates (key plans).
    pub(crate) remnant_mode: Option<String>,
    /// RustRed propagator requests folded into rows.
    pub(crate) propagator_requests: usize,
    /// Per unit, the order its coefficient is exact through (`None`: exact),
    /// from [`LowerOptions::inputs`] (finding 8).
    input_orders: Vec<Option<i64>>,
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
            remnant_mode: None,
            propagator_requests: 0,
            input_orders: vec![None; units],
        }
    }

    /// The validity order of unit `input`, or with `None` the smallest over
    /// every unit (rows that coalesce several units, e.g. boundary classes).
    fn input_order(&self, input: Option<u32>) -> Option<i64> {
        match input {
            Some(input) => self.input_orders.get(input as usize).copied().flatten(),
            None => self.input_orders.iter().copied().fold(None, min_order),
        }
    }

    /// Add folded rows of unit `input` (`None`: of several units) to the
    /// group of `context` ([`super::massive::absorb_folded`]); an existing
    /// group keeps the smaller depth. Every channel's loop count becomes a
    /// precision witness with the unit's validity order (finding 8), also
    /// when its rows cancel.
    pub(crate) fn absorb(
        &mut self,
        context: TerminalContext,
        epsilon_terms: i64,
        folded: BTreeMap<Channel, FoldedInputs>,
        input: Option<u32>,
    ) {
        let order = witness_order(self.input_order(input), epsilon_terms);
        let witnesses = folded
            .keys()
            .map(|channel| (channel.loops, order))
            .collect::<Witnesses>();
        let group = self.groups.entry(context).or_insert_with(|| LoweredGroup {
            epsilon_terms,
            truncate: None,
            folded: BTreeMap::new(),
            witnesses: Witnesses::new(),
        });
        group.epsilon_terms = group.epsilon_terms.min(epsilon_terms);
        merge_witnesses(&mut group.witnesses, &witnesses);
        super::massive::absorb_folded(&mut group.folded, folded);
    }

    /// The precision witness of a zero input of unit `input` whose
    /// coefficient is certified truncated (exact through `ε^a`): its omitted
    /// tail multiplies an integral of `loops` loops in `context`, so the
    /// context is exact only through `a` plus that integral's leading pole,
    /// although the input has no row (verification of external review 3:
    /// an all-zero known prefix). Nothing for an exact input.
    pub(crate) fn witness_zero_input(
        &mut self,
        context: TerminalContext,
        epsilon_terms: i64,
        loops: usize,
        input: u32,
    ) {
        let Some(order) = self.input_order(Some(input)) else {
            return;
        };
        let group = self.groups.entry(context).or_insert_with(|| LoweredGroup {
            epsilon_terms,
            truncate: None,
            folded: BTreeMap::new(),
            witnesses: Witnesses::new(),
        });
        group.epsilon_terms = group.epsilon_terms.min(epsilon_terms);
        merge_witnesses(
            &mut group.witnesses,
            &Witnesses::from([(loops, witness_order(Some(order), epsilon_terms))]),
        );
    }

    /// Refuse (a stored [`StageError::Precondition`] and the sentinel) a zero
    /// input or topology factor of unit `input` whose coefficient is
    /// certified truncated, met where its integral is unknown (the ordinary
    /// entry's Atom inputs): its tail cannot be bound to a context.
    pub(crate) fn refuse_certified_zero(
        &mut self,
        input: u32,
        what: &str,
    ) -> Result<(), VakintError> {
        let Some(order) = self.input_order(Some(input)) else {
            return Ok(());
        };
        self.refusal = Some(StageError::Precondition(format!(
            "input {input}: {what} with a truncated validity certificate (exact through ε^{order}): \
             the integral its omitted tail multiplies is unknown here; pass it with its topology \
             (StageInput::Direct or a boundary pattern) or state it exact"
        )));
        Err(VakintError::EvaluationError(REFUSAL_SENTINEL.to_owned()))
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
    /// only through its order), of unit `input` whose value has its leading
    /// pole at `ε^−pole`: also at most `a − pole` for an input exact through
    /// `ε^a` (finding 8).
    pub(crate) fn add_remnant(
        &mut self,
        value: Atom,
        exact_through: i64,
        reason: RemnantReason,
        input: u32,
        pole: i64,
    ) {
        debug_assert!(
            self.remnant_counts.contains_key(&reason),
            "a remnant value of an unrecorded reason {reason:?}"
        );
        let exact_through = match self.input_order(Some(input)) {
            Some(order) => exact_through.min(order.saturating_sub(pole)),
            None => exact_through,
        };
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
        prune(&mut groups, true);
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
        if !self.remnant_counts.is_empty() {
            // A builder without a mode never evaluates; an unknown mode is
            // compatible with no finalising mode.
            self.header.remnant_mode = self
                .remnant_mode
                .take()
                .unwrap_or_else(|| "unknown".to_owned());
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
        let mut builder = CaptureBuilder::new(header, options, units);
        builder.input_orders = options.inputs.orders(units)?;
        builder.remnant_mode = Some(remnant_mode_line(settings));
        Ok(Self {
            builder,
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
            factorized: Vec::new(),
        };
        Ok((capture, stats))
    }
}

// ---------------------------------------------------------------- stage c)

/// One marked pattern of a factorised closure record, lowered on its
/// ε-shifted RustRed family (lane-stages/ep, option (iii)): the pattern's cut
/// graph with every marked line `e` at `n_e + m_e ε` (the marker
/// `(−q_e²/μ²)^(−m_e ε)`), its rows in that family's presentation, finalised
/// in the context `{Closure(closure), head, Some(loops), 0, Σm}` (weight
/// `ep(head, Σm)`: the scale and `μ^(2Σm ε)` of the shifted powers, the
/// physical loops' measure).
#[derive(Clone, Debug)]
pub(crate) struct LiftedInput {
    pub(crate) closure: MassiveClosure,
    pub(crate) head: Atom,
    pub(crate) folded: BTreeMap<Channel, FoldedInputs>,
    pub(crate) loops: u32,
    pub(crate) radial_shift: i64,
}

/// Stage c) of marked patterns ([`LiftedInput`], already lowered onto their
/// ε-families): one `Rows` leaf per input, its rows in its context. The units
/// of the call are the inputs: `lower.inputs` states one certificate per input.
pub(crate) fn lower_lifted_staged(
    vakint: &Vakint,
    settings: &VakintSettings,
    inputs: Vec<LiftedInput>,
    lower: &LowerOptions,
) -> Result<(LoweredCapture, LowerStats), StageError> {
    check_staged_here(settings)?;
    let terms = settings.number_of_terms_in_epsilon_expansion;
    let mut run = StagedRun::start(vakint, settings, lower, inputs.len())?;
    for (index, lifted) in inputs.into_iter().enumerate() {
        let index = index as u32;
        let builder = &mut run.builder;
        builder.expect(index, 1);
        if let Err(error) = builder.record(InputPath::unit(index), Outcome::Rows, None, String::new()) {
            return Err(run.builder.take_refusal(error));
        }
        let mut context = TerminalContext::closure(&lifted.closure, lifted.head);
        context.cut_loops = Some(lifted.loops);
        context.eps_power = 0;
        context.radial_shift = lifted.radial_shift;
        // rows that all cancel leave no channel for the precision witness
        // of the unit's truncated tail (Channel::canonical)
        if lifted.folded.is_empty() {
            builder.witness_zero_input(context.clone(), terms, lifted.loops as usize, index);
        }
        builder.absorb(context, terms, lifted.folded, Some(index));
    }
    run.finish(None)
}

/// The input of a staged lowering: one variant per existing hand-over, each
/// the twin of an inline entry point.
#[non_exhaustive]
pub enum StageInput<'a> {
    /// V2: the twin of [`RemainderBoundary::evaluate_with_stats`].
    Boundary(&'a RemainderBoundary, BoundaryOptions),
    /// V1 direct: the twin of the SUM of [`MassiveClosure::evaluate_direct_batch`]
    /// (when every control value succeeds: unknown master coefficients are
    /// refused once, on the staged sum; see [`finalize`]).
    Direct(&'a [(MassiveClosure, DirectClosureInput)]),
    /// V1 ordinary: the twin of the SUM of [`MassiveClosure::evaluate_batch`]
    /// (when every control value succeeds, as for `Direct`).
    Closures(&'a [(MassiveClosure, Atom)]),
    /// Stages a)–c) of the factorised closure entry: the twin of the SUM of
    /// [`crate::p_integral::factorized::evaluate_factorized_closure`] (`records`, each
    /// times `prefactors[r]`), contracted and tensor-reduced by vakint, then
    /// lowered (added 2026-11-26; see
    /// [`crate::p_integral::lower_factorized_closure_staged`]).
    FactorizedClosure {
        records: &'a [crate::p_integral::FactorizedNumerator],
        prefactors: &'a [Atom],
    },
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
        StageInput::FactorizedClosure {
            records,
            prefactors,
        } => crate::p_integral::lower_factorized_closure_staged(
            vakint, settings, records, prefactors, options,
        ),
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

/// The preconditions every staged entry checks before it lowers, for a
/// caller that wants to refuse at start-up rather than at the first staged
/// call: the coefficient fold (`VAKINT_P_FOLD`), the direct lowering
/// (`VAKINT_LOWERING`), no fold check (`VAKINT_P_FOLD_CHECK`), and a first
/// exact RustRed method (symbolic or retain) in `settings`' evaluation order.
/// `Precondition` naming the first condition that fails. The same check as
/// the staged entries make (the process's modes are read once per process).
pub fn check_preconditions(settings: &VakintSettings) -> Result<(), StageError> {
    check_staged_here(settings)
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

// ---------------------------------------------------------------- capture 2

/// RustRed's own name of a terminal of a reduction (capture after d)): no
/// Atom and nothing process-local. A residual is stored by its node and key,
/// never by its `PTerminalId`.
#[non_exhaustive]
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ReducedTerminal {
    /// `PBasis::Unit`.
    Unit,
    /// `PBasis::Master(name)`, a `Masters.prc` name such as `no` or `t105`.
    Master(String),
    /// `PBasis::Residual(id)` as `PLibrary::residual_terminal(id)` names it:
    /// the owner node (or family), the key in its slots, whether the owner
    /// is boxed, and the refusal text of a key kept by the Retain policy.
    Residual {
        node: String,
        powers: Vec<i64>,
        boxed: bool,
        retained: Option<String>,
    },
}

/// One term of a reduction: terminal, Γ tag (`GammaTag::exponents`) and
/// coefficient in the library's `d`.
#[derive(Clone, Debug, PartialEq)]
pub struct ReducedTerm {
    pub terminal: ReducedTerminal,
    pub tag: Vec<(i8, i16)>,
    pub coefficient: Coefficient,
}

/// RustRed's reduction of one channel, as it returned it.
#[derive(Clone, Debug, PartialEq)]
pub struct ReducedChannel {
    /// In RustRed's order (`PReduction.terms`).
    pub terms: Vec<ReducedTerm>,
    pub nonzero_conditions: Vec<Coefficient>,
    /// The vakint integrals of the channel (diagnostics).
    pub integrals: BTreeSet<String>,
    /// `terms_blake3` of the p output digest (equal to
    /// `native_terms_digest(&terms)`).
    pub digest: String,
}

/// One reduced channel with its context and channel key.
#[derive(Clone, Debug, PartialEq)]
pub struct ReducedEntry {
    pub context: TerminalContext,
    pub loops: usize,
    pub head: Atom,
    pub scale_power: i64,
    /// The channel's spectator monomial.
    pub spectator: Atom,
    pub channel: ReducedChannel,
}

/// Capture 2: the output of stage d) ([`reduce`]): one entry per reduced
/// channel, the depth of every context and the remnant of capture 1.
#[derive(Clone, Debug)]
pub struct ReducedCapture {
    header: StageHeader,
    /// The header line of d) (`uncovered=<Reject|Retain> onto_masters=true`,
    /// then ` sweep=<policy>` when the sweep was on: recorded, not digested).
    reduction: String,
    entries: Vec<ReducedEntry>,
    groups: BTreeMap<TerminalContext, ReducedGroup>,
    remnant: Remnant,
}

/// The `reduction` header line of a capture reduced with `settings`: the
/// coverage policy of its requests (Retain only for `rustred_p_uncovered =
/// Retain` with the Retain master mode, as the p requests choose it) and
/// `onto_masters=true`.
fn reduction_line(settings: &VakintSettings) -> String {
    format!(
        "{}{}",
        coverage_line(settings),
        crate::rustred_evaluation::p_sweep::route_line(settings),
    )
}

/// The coverage policy part of [`reduction_line`], without the sweep's route.
fn coverage_line(settings: &VakintSettings) -> String {
    let retain = settings.rustred_p_uncovered == crate::RustRedPUncoveredPolicy::Retain
        && master_mode(settings) == RustRedMasterMode::Retain
        && settings
            .evaluation_order
            .0
            .iter()
            .any(|method| matches!(method, EvaluationMethod::RustRed(_)));
    format!(
        "uncovered={} onto_masters=true",
        if retain { "Retain" } else { "Reject" },
    )
}

/// The canonical order of reduced entries: context, loops, head, scale power
/// and spectator by canonical text, then the terms digest (entries of the
/// same channel from merged captures), the same in every process and for
/// every merge order. Entries with equal terms digests are ordered by the
/// remaining fields the writer emits (nonzero conditions, then the
/// diagnostic integral names), so that the written bytes do not depend on
/// the merge order either (external review 3, finding 10).
#[allow(clippy::type_complexity)]
fn entry_order_key(
    entry: &ReducedEntry,
) -> (
    String,
    usize,
    String,
    i64,
    String,
    String,
    Vec<String>,
    Vec<String>,
) {
    (
        entry.context.canonical(),
        entry.loops,
        entry.head.to_canonical_string(),
        entry.scale_power,
        entry.spectator.to_canonical_string(),
        entry.channel.digest.clone(),
        entry
            .channel
            .nonzero_conditions
            .iter()
            .map(|condition| condition.to_expression().to_canonical_string())
            .collect(),
        entry.channel.integrals.iter().cloned().collect(),
    )
}

/// The depth of one context of a reduced capture and the loop counts of all
/// its lowered channels (also those without a nonzero input, which have no
/// entry): the order the context is exact through does not depend on
/// which channels cancelled before d).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct ReducedGroup {
    pub(crate) epsilon_terms: i64,
    pub(crate) truncate: Option<i64>,
    /// The precision witnesses of the lowered context
    /// ([`LoweredGroup::effective_witnesses`]): loop count → input order.
    pub(crate) loops: Witnesses,
}

impl ReducedGroup {
    /// The absolute order this group is exact through (`None` without
    /// channels).
    fn bound(&self, context: &TerminalContext) -> Option<i64> {
        witness_bound(context, self.epsilon_terms, self.truncate, &self.loops)
    }
}

impl ReducedCapture {
    /// The identity of the capture (that of the lowered capture).
    pub fn header(&self) -> &StageHeader {
        &self.header
    }

    /// The reduced channels, in context and channel order.
    pub fn entries(&self) -> &[ReducedEntry] {
        &self.entries
    }

    /// The remnant, carried unchanged from the lowered capture.
    pub fn remnant(&self) -> &Remnant {
        &self.remnant
    }

    /// blake3 over the canonical text of the contexts and depths, the
    /// entries (channel key, terms digest, nonzero conditions) and the
    /// remnant value and order. Audit data (dispositions, integral names) is
    /// left out: equal fingerprints mean equal values. The sweep's policy (the
    /// ` sweep=<policy>` suffix of the reduction line) is left out: it is
    /// recorded, not digested.
    pub fn fingerprint(&self) -> String {
        let mut hasher = blake3::Hasher::new();
        hasher.update(STAGE_SEMANTICS.as_bytes());
        hasher.update(b"\nreduced\n");
        hasher.update(self.header.semantic_identity().as_bytes());
        // The sweep's route is recorded in the line, not digested: its results
        // are exact (p_sweep::split_route). A line without it (Off) is hashed
        // as before.
        let (reduction, _) = crate::rustred_evaluation::p_sweep::split_route(&self.reduction);
        hasher.update(format!("reduction {reduction}\n").as_bytes());
        for (context, group) in self.canonical_groups() {
            hasher.update(
                format!(
                    "context {} terms {} truncate {:?} loops {:?}\n",
                    context.canonical(),
                    group.epsilon_terms,
                    group.truncate,
                    group.loops
                )
                .as_bytes(),
            );
        }
        for entry in self.canonical_entries() {
            hasher.update(
                format!(
                    "entry {} {} {} {} {} {} {}\n",
                    entry.context.canonical(),
                    entry.loops,
                    entry.head.to_canonical_string(),
                    entry.scale_power,
                    entry.spectator.to_canonical_string(),
                    entry.channel.terms.len(),
                    entry.channel.digest
                )
                .as_bytes(),
            );
            for condition in &entry.channel.nonzero_conditions {
                hasher.update(
                    format!(
                        "nonzero {}\n",
                        condition.to_expression().to_canonical_string()
                    )
                    .as_bytes(),
                );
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

    /// The groups by [`TerminalContext::canonical`] (the same order in every
    /// process, unlike Atom `Ord`).
    pub(crate) fn canonical_groups(&self) -> Vec<(&TerminalContext, &ReducedGroup)> {
        let mut groups = self.groups.iter().collect::<Vec<_>>();
        groups.sort_by_cached_key(|(context, _)| context.canonical());
        groups
    }

    /// The entries in the canonical order ([`entry_order_key`]).
    pub(crate) fn canonical_entries(&self) -> Vec<&ReducedEntry> {
        let mut entries = self.entries.iter().collect::<Vec<_>>();
        entries.sort_by_cached_key(|entry| entry_order_key(entry));
        entries
    }

    /// Put the entries in the canonical order (after a reduction or a merge),
    /// so that the written bytes, a read-back capture and [`Self::entries`]
    /// agree in every process.
    fn sort_entries(&mut self) {
        self.entries.sort_by_cached_key(entry_order_key);
    }

    /// The absolute ε order through which [`finalize`] of this capture is
    /// exact at the captured depths: the minimum over the lowered channels
    /// of every context (`epsilon_terms − cut − 2`, cut = `cut_loops` or the
    /// channel's loops; plain `epsilon_terms − L − 1`; at most a group's
    /// `truncate`) and the remnant: [`LoweredCapture::exact_through_bound`]
    /// of the capture it was reduced from. `None` for an empty capture.
    pub(crate) fn exact_through_bound(&self) -> Option<i64> {
        self.groups
            .iter()
            .filter_map(|(context, group)| group.bound(context))
            .chain(self.remnant.exact_through)
            .min()
    }

    /// Tests: a capture with the given parts.
    #[cfg(test)]
    pub(crate) fn from_parts(
        header: StageHeader,
        entries: Vec<ReducedEntry>,
        groups: BTreeMap<TerminalContext, ReducedGroup>,
        remnant: Remnant,
    ) -> Self {
        Self {
            header,
            reduction: "uncovered=Reject onto_masters=true".to_owned(),
            entries,
            groups,
            remnant,
        }
    }

    /// Tests: the depth and truncation of every context.
    #[cfg(test)]
    pub(crate) fn groups(&self) -> &BTreeMap<TerminalContext, ReducedGroup> {
        &self.groups
    }
}

// ---------------------------------------------------------------- capture 3

/// Capture 3: the output of stage e) ([`finalize`]), the Laurent polynomial
/// `Σ_i coefficients[i] · ε^(valuation + i)` and the absolute order it is
/// exact through. Under `RustRedMasterMode::Symbolic` every coefficient is
/// free of ε; under `Retain` a coefficient may hold unexpanded ε-dependent
/// master factors (the inline Retain value is not a Laurent polynomial
/// either; for example `Γ(−1+3ε)` carries a pole). Such a value is kept
/// whole ([`Self::is_laurent`] false): `valuation` 0 and one coefficient,
/// the expanded value, since splitting off the explicit powers of ε would
/// not give the coefficients of the powers of ε. It is not truncated by
/// order ([`Self::truncated`] keeps every term), and [`finalize`] refuses
/// [`EpsilonTarget::AbsoluteOrder`] under `Retain`. `exact_through` stays
/// the order through which the value agrees with the exact result (a
/// conservative bound under `Retain`, whose finalisation does not truncate).
///
/// Equality compares the values (header, ε, valuation, coefficients and
/// `exact_through`), not the audit lines of the finalisation (the order the
/// finalising call required and its master mode).
#[derive(Clone, Debug)]
pub struct SeriesCapture {
    header: StageHeader,
    pub epsilon: Symbol,
    pub valuation: i64,
    pub coefficients: Vec<Atom>,
    pub exact_through: i64,
    /// The order the finalising call required (audit; `None` for a series
    /// built from an Atom).
    required_order: Option<i64>,
    /// The master mode of the finalising call (audit).
    master_mode: Option<String>,
}

impl PartialEq for SeriesCapture {
    fn eq(&self, other: &Self) -> bool {
        self.header == other.header
            && self.epsilon == other.epsilon
            && self.valuation == other.valuation
            && self.coefficients == other.coefficients
            && self.exact_through == other.exact_through
    }
}

/// `coefficient` depends on `epsilon`: the symbol itself or an ε-dependent
/// tag (`PG`, `PGamma`, `PMaster`, `PResidual`) that keeps its dependence
/// opaque (external review 3, finding 3).
fn depends_on_epsilon(coefficient: &Atom, epsilon: Symbol) -> bool {
    coefficient.contains_symbol(epsilon) || super::massive::has_epsilon_tag(coefficient)
}

/// The explicit power of `epsilon` of one factor (`ε`, `ε^k`), if it is one.
fn epsilon_power_of(factor: AtomView, epsilon: Symbol) -> Option<i64> {
    match factor {
        AtomView::Var(var) if var.get_symbol() == epsilon => Some(1),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            match base {
                AtomView::Var(var) if var.get_symbol() == epsilon => i64::try_from(exponent).ok(),
                _ => None,
            }
        }
        _ => None,
    }
}

impl SeriesCapture {
    /// A series from its coefficients by power (zero coefficients dropped,
    /// gaps filled with zeros).
    fn from_powers(
        header: StageHeader,
        epsilon: Symbol,
        powers: BTreeMap<i64, Atom>,
        exact_through: i64,
    ) -> Self {
        let powers = powers
            .into_iter()
            .filter(|(_, coefficient)| !coefficient.is_zero())
            .collect::<BTreeMap<_, _>>();
        let valuation = powers.keys().next().copied().unwrap_or(0);
        let top = powers.keys().next_back().copied().unwrap_or(valuation - 1);
        let coefficients = (valuation..=top)
            .map(|power| powers.get(&power).cloned().unwrap_or(Atom::Zero))
            .collect();
        Self {
            header,
            epsilon,
            valuation,
            coefficients,
            exact_through,
            required_order: None,
            master_mode: None,
        }
    }

    /// The coefficients by power.
    fn powers(&self) -> BTreeMap<i64, Atom> {
        self.coefficients
            .iter()
            .enumerate()
            .filter(|(_, coefficient)| !coefficient.is_zero())
            .map(|(index, coefficient)| (self.valuation + index as i64, coefficient.clone()))
            .collect()
    }

    /// The identity of the capture (that of the reduced capture).
    pub fn header(&self) -> &StageHeader {
        &self.header
    }

    /// `Σ_i coefficients[i] · ε^(valuation + i)`, expanded.
    pub fn to_atom(&self) -> Atom {
        let epsilon = Atom::var(self.epsilon);
        self.coefficients
            .iter()
            .enumerate()
            .fold(Atom::Zero, |total, (index, coefficient)| {
                total + coefficient * epsilon.pow(Atom::num(self.valuation + index as i64))
            })
            .expand()
    }

    /// blake3 over the canonical text of the series (ε, valuation, the order
    /// it is exact through and every coefficient).
    pub fn digest(&self) -> String {
        let mut hasher = blake3::Hasher::new();
        hasher.update(
            format!(
                "series {} {} {}\n",
                self.epsilon.get_name(),
                self.valuation,
                self.exact_through
            )
            .as_bytes(),
        );
        for (index, coefficient) in self.coefficients.iter().enumerate() {
            hasher.update(
                format!(
                    "coeff {} {}\n",
                    self.valuation + index as i64,
                    coefficient.to_canonical_string()
                )
                .as_bytes(),
            );
        }
        hasher.finalize().to_hex().to_string()
    }

    /// `true` when every coefficient is free of ε: the series is the Laurent
    /// polynomial `Σ_i coefficients[i] · ε^(valuation + i)`. `false` for a
    /// value kept whole (`valuation` 0, one coefficient that depends on ε,
    /// such as a `Retain` finalisation).
    ///
    /// A coefficient with an ε-dependent tag (`PG`, `PGamma`, `PMaster`,
    /// `PResidual`) depends on ε although it has no ε symbol (in the G
    /// scheme `ε·PG(0,0) = 1`; external review 3, finding 3): it is not a
    /// Laurent coefficient either.
    pub fn is_laurent(&self) -> bool {
        self.coefficients
            .iter()
            .all(|coefficient| !depends_on_epsilon(coefficient, self.epsilon))
    }

    /// The series of `value` in `epsilon`: `value` is expanded and each term
    /// is split into its explicit power of ε and the rest. When a rest still
    /// depends on ε (an unexpanded `Retain` value), the value is kept whole
    /// instead: `valuation` 0 and the expanded value as the only coefficient
    /// ([`Self::is_laurent`] false). Exact either way:
    /// `from_atom(h, x, ε, t).to_atom() == x.expand()`.
    pub fn from_atom(
        header: StageHeader,
        value: &Atom,
        epsilon: Symbol,
        exact_through: i64,
    ) -> Result<Self, StageError> {
        if epsilon.get_name() != settings_symbol(&header.epsilon).get_name() {
            return Err(StageError::Invalid(format!(
                "the series variable {} is not the header's epsilon {}",
                epsilon.get_name(),
                header.epsilon
            )));
        }
        let expanded = value.expand();
        let mut powers = BTreeMap::<i64, Atom>::new();
        let mut add = |term: AtomView| -> Result<(), StageError> {
            let mut power = 0i64;
            let mut rest = Atom::num(1);
            let factors = match term {
                AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                other => vec![other],
            };
            for factor in factors {
                match epsilon_power_of(factor, epsilon) {
                    Some(exponent) => {
                        power = power.checked_add(exponent).ok_or_else(|| {
                            StageError::Invalid(format!("an ε power overflows in {term}"))
                        })?;
                    }
                    None => rest *= factor.to_owned(),
                }
            }
            *powers.entry(power).or_insert(Atom::Zero) += rest;
            Ok(())
        };
        match expanded.as_view() {
            AtomView::Add(sum) => {
                for term in sum.iter() {
                    add(term)?;
                }
            }
            other if !expanded.is_zero() => add(other)?,
            _ => {}
        }
        if powers
            .values()
            .any(|coefficient| depends_on_epsilon(coefficient, epsilon))
        {
            return Ok(Self::from_powers(
                header,
                epsilon,
                BTreeMap::from([(0, expanded)]),
                exact_through,
            ));
        }
        Ok(Self::from_powers(header, epsilon, powers, exact_through))
    }

    /// Add `other` (same ε, a compatible header and, when both record one,
    /// the same master mode): coefficients add, `exact_through` is the
    /// minimum. A sum with a value kept whole ([`Self::is_laurent`] false) is
    /// kept whole.
    pub fn add(&mut self, other: &SeriesCapture) -> Result<(), StageError> {
        self.header.check_compatible(&other.header)?;
        if self.epsilon != other.epsilon {
            return Err(StageError::Incompatible {
                field: "epsilon",
                left: self.epsilon.get_name().to_string(),
                right: other.epsilon.get_name().to_string(),
            });
        }
        let master_mode = match (&self.master_mode, &other.master_mode) {
            (Some(left), Some(right)) if left != right => {
                return Err(StageError::Incompatible {
                    field: "master_mode",
                    left: left.clone(),
                    right: right.clone(),
                });
            }
            (Some(mode), _) | (None, Some(mode)) => Some(mode.clone()),
            (None, None) => None,
        };
        let mut header = self.header.clone();
        header.remnant_mode = self.header.combined_remnant_mode(&other.header)?;
        let required_order = match (self.required_order, other.required_order) {
            (Some(left), Some(right)) => Some(left.min(right)),
            _ => None,
        };
        let exact_through = self.exact_through.min(other.exact_through);
        *self = if self.is_laurent() && other.is_laurent() {
            let mut powers = self.powers();
            for (power, coefficient) in other.powers() {
                let entry = powers.entry(power).or_insert(Atom::Zero);
                *entry = (&*entry + coefficient).expand();
            }
            Self::from_powers(header, self.epsilon, powers, exact_through)
        } else {
            Self::from_atom(
                header,
                &(self.to_atom() + other.to_atom()),
                self.epsilon,
                exact_through,
            )?
        };
        self.required_order = required_order;
        self.master_mode = master_mode;
        Ok(())
    }

    /// The series without the powers above `order`, exact through
    /// `min(exact_through, order)`. A value kept whole ([`Self::is_laurent`]
    /// false, e.g. `Retain`) cannot be truncated by order: every term is kept
    /// (it is still exact through `min(exact_through, order)`).
    pub fn truncated(&self, order: i64) -> SeriesCapture {
        if !self.is_laurent() {
            let mut kept = self.clone();
            kept.exact_through = self.exact_through.min(order);
            kept.required_order = self.required_order.map(|required| required.min(order));
            return kept;
        }
        let powers = self
            .powers()
            .into_iter()
            .filter(|(power, _)| *power <= order)
            .collect();
        let mut truncated = Self::from_powers(
            self.header.clone(),
            self.epsilon,
            powers,
            self.exact_through.min(order),
        );
        truncated.required_order = self.required_order.map(|required| required.min(order));
        truncated.master_mode = self.master_mode.clone();
        truncated
    }
}

// ---------------------------------------------------------------- d) + e)

/// Options of stage d): [`reduce`] has none; [`reduce_pool`] reads
/// [`Self::pool`]. Start from [`Default`] and use the builders.
#[derive(Clone, Debug, Default)]
#[non_exhaustive]
pub struct ReduceOptions {
    /// The options of a pool ([`reduce_pool`]); ignored by [`reduce`].
    pub pool: PoolOptions,
}

impl ReduceOptions {
    /// These options with the pool options `pool`.
    pub fn with_pool(mut self, pool: PoolOptions) -> Self {
        self.pool = pool;
        self
    }
}

/// The ε order stage e) finalises to.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum EpsilonTarget {
    /// Every context at its own captured depth (the inline result).
    #[default]
    AsCaptured,
    /// Every context finalised through this absolute order (at most what
    /// the capture allows, at least the required order); the series is
    /// truncated there.
    AbsoluteOrder(i64),
}

/// Options of stage e) ([`finalize`]). No `Default`: every call states the
/// order its result must be exact through (−1 for counterterm buckets, a
/// non-negative order for finite parts).
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct FinalizeOptions {
    /// [`StageError::DepthBelowRequired`] when the result is not exact
    /// through this absolute ε order.
    pub required_order: i64,
    pub target: EpsilonTarget,
    /// Refuse ([`StageError::Precondition`], before any work) a capture
    /// whose header records `input_validity unstated` (a producer that did
    /// not state the validity of its input coefficients; finding 8, added
    /// 2026-11-26). `false` from [`Self::new`].
    pub require_stated_inputs: bool,
}

impl FinalizeOptions {
    /// Required through `required_order`, finalised as captured.
    pub fn new(required_order: i64) -> Self {
        Self {
            required_order,
            target: EpsilonTarget::AsCaptured,
            require_stated_inputs: false,
        }
    }

    /// These options with [`Self::require_stated_inputs`] set.
    pub fn requiring_stated_inputs(mut self) -> Self {
        self.require_stated_inputs = true;
        self
    }

    /// The refusal of a header whose input validity is unstated when
    /// [`Self::require_stated_inputs`] is set.
    fn check_inputs(&self, header: &StageHeader) -> Result<(), StageError> {
        if self.require_stated_inputs && header.input_validity == INPUTS_UNSTATED {
            return Err(StageError::Precondition(
                "the capture's input validity is unstated (input_validity unstated) and the \
                 caller requires stated inputs: lower with LowerOptions::inputs"
                    .to_owned(),
            ));
        }
        Ok(())
    }
}

/// RustRed's own statistics of one p request of stage d) (A7 of the design),
/// copied from `PReduction`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub struct RustRedRequestStats {
    /// The index of the request's context in the capture's context order.
    pub context: usize,
    pub loops: usize,
    pub scale_power: i64,
    /// Nonzero `(key, coefficient)` pairs sent.
    pub input_pairs: usize,
    /// Terms returned.
    pub output_terms: usize,
    pub nonzero_conditions: usize,
    /// Wall seconds of the request.
    pub seconds: f64,
    /// `terms_blake3` of the output (the entry's digest).
    pub digest: String,
    /// `PReduction.statistics.work`.
    pub cache_hits: usize,
    pub rule_applications: usize,
    pub coalescing_additions: usize,
    pub cached_integrals: usize,
    pub cached_coefficient_terms: usize,
    pub cached_coefficient_bytes: usize,
    /// `PReduction.statistics.progress`.
    pub completed_phases: usize,
    pub total_phases: usize,
    pub input_keys: usize,
    pub peak_frontier_keys: usize,
    pub terminal_keys: usize,
    /// `PReduction.outside_certified.len()` and `PReduction.relation_cache`.
    pub outside_certified: usize,
    pub relation_shipped_hits: u64,
    pub relation_cache_hits: u64,
    pub relation_misses: u64,
    pub relation_inserts: u64,
    /// Input keys dropped before the request as keys of zero sectors
    /// ([`crate::RustRedPSweepSettings::zero_sector_drop`]); 0 without the
    /// drop, and then absent from the JSON (a record keeps its bytes).
    #[serde(default, skip_serializing_if = "count_is_zero")]
    pub zero_sector_dropped: usize,
    /// The index of the pool's joint call ([`PoolReport::calls`]) that
    /// reduced this request's Off part ([`reduce_pool`]); `None`, and absent
    /// from the JSON, otherwise.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pooled: Option<u32>,
}

/// Whether a count is 0 (a field written only when it is not).
fn count_is_zero(count: &usize) -> bool {
    *count == 0
}

/// What one stage d) call did (A7 of the design).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub struct ReduceStats {
    pub resources: ResourceRecord,
    pub contexts: usize,
    /// Channels of the lowered capture.
    pub channels: usize,
    /// Channels without a nonzero input (not sent).
    pub empty_channels: usize,
    /// RustRed requests (= nonempty channels = `per_request.len()`).
    pub requests: usize,
    /// Nonzero input pairs over all requests.
    pub input_pairs: usize,
    /// Terms over all reductions.
    pub output_terms: usize,
    /// Seconds building the coefficients in d and in the library.
    pub prepare_seconds: f64,
    pub library_seconds: f64,
    /// Dispositions of the remnant carried along.
    pub remnant_dispositions: usize,
    pub per_request: Vec<RustRedRequestStats>,
    /// INBOX 311: the RustRed p route switches the requests ran with
    /// (`orbit_routes=off route_staged=1` by vakint's default,
    /// [`crate::rustred_evaluation::p_route`]); empty in a record written
    /// before the field existed.
    #[serde(default)]
    pub p_route: String,
    /// This member's part of a pool ([`reduce_pool`]); `None`, and absent
    /// from the JSON, for [`reduce`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pool: Option<PoolShare>,
    /// What route (B) consumed in round 2 ([`crate::RustRedPSweepSettings::pbatch`]);
    /// `None`, and absent from the JSON, otherwise.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pbatch: Option<PBatchShare>,
}

/// What one stage e) call did (A7 of the design).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub struct FinalizeStats {
    pub resources: ResourceRecord,
    pub contexts: usize,
    pub entries: usize,
    /// Closure finalisations (one per `(loops, head)` of a key-plan context,
    /// one per lifted context).
    pub finalize_calls: usize,
    /// Additive terms of the finalised value.
    pub output_terms: usize,
    pub remnant_dispositions: usize,
    /// The series' order and the order the call required.
    pub exact_through: i64,
    pub required_order: i64,
    /// Seconds rendering the native reductions at `d = 4 − 2ε`.
    pub render_seconds: f64,
    /// The master catalogue this call finalised with: `sha256:<content
    /// digest>` ([`p_master_catalogue_sha256`]) or `none`; empty in a record
    /// written before the field existed. A capture header's finalizer line
    /// names the catalogue of the LOWERING process, which stage e) does not
    /// compare.
    #[serde(default)]
    pub master_catalogue: String,
}

/// The master mode of the first RustRed method of `settings` (Symbolic when
/// none), as the inline key plan reads it.
fn master_mode(settings: &VakintSettings) -> RustRedMasterMode {
    settings
        .evaluation_order
        .0
        .iter()
        .find_map(|method| match method {
            EvaluationMethod::RustRed(options) => Some(options.master_mode),
            _ => None,
        })
        .unwrap_or(RustRedMasterMode::Symbolic)
}

/// The remnant mode of a header without a remnant leaf.
pub(crate) const NO_REMNANT_MODE: &str = "none";

/// The remnant mode a staged lowering with `settings` records when it
/// evaluates a remnant leaf: the master mode of the first RustRed method and
/// the coverage policy (`master=<Symbolic|Retain> uncovered=<Reject|Retain>
/// onto_masters=true`). Under `Retain` a remnant is kept unexpanded, under
/// `Symbolic` it is Laurent-expanded: a remnant finalised (added to rows) in
/// another mode would equal neither control. The sweep is not part of it: the
/// remnant is evaluated at lowering, where the sweep never runs, and the sweep
/// changes no value (the reduction line records it).
pub(crate) fn remnant_mode_line(settings: &VakintSettings) -> String {
    format!(
        "master={:?} {}",
        master_mode(settings),
        coverage_line(settings)
    )
}

/// Stage d): reduce every channel of `input` with RustRed, one request per
/// (context, channel) in context and channel order, and keep RustRed's
/// native output ([`ReducedCapture`]). The inputs and requests are those of
/// the inline key plan ([`crate::p_integral::LoweredClosure::evaluate`]:
/// the coefficient fold and the ordered step cache); the relation cache is
/// installed first, as the inline request path does. Contexts never share a
/// request. Refused: a header that differs from the settings' and the
/// preconditions of the staged path.
pub fn reduce(
    vakint: &Vakint,
    settings: &VakintSettings,
    input: &LoweredCapture,
    options: &ReduceOptions,
) -> Result<(ReducedCapture, ReduceStats), StageError> {
    let ReduceOptions { pool: _ } = options;
    let probe = ResourceProbe::start();
    input
        .header
        .check_stage(&StageHeader::of(vakint, settings)?, settings)?;
    check_staged_here(settings)?;
    // Route (B) (`RustRedPSweepSettings::pbatch`): the start refusals, then
    // the rounds of `pbatch`.
    if let Some(level) = crate::rustred_evaluation::p_batch::pbatch_level(settings)
        .map_err(StageError::Precondition)?
    {
        return pbatch::reduce_pbatch(vakint, settings, input, level, probe);
    }
    let handle = vakint.p_library()?;
    let mut entries = Vec::new();
    let mut stats = ReduceStats {
        contexts: input.groups.len(),
        remnant_dispositions: input.remnant.dispositions.len(),
        p_route: crate::rustred_evaluation::p_route::record_line(&handle.library),
        ..ReduceStats::default()
    };
    {
        let _timing = crate::timing::reduce();
        crate::rustred_evaluation::p_relations::install(settings, handle.relations_root.as_deref());
        // BOUND: refused before the sweep or any concurrent plan (each
        // request of a plan runs with sequential settings).
        rr::check_bound(settings, &handle.library)?;
        // With the sweep on, the contexts go through one call: one package per
        // top presentation across them (one right-hand side per context and
        // channel); a campaign outcome of that call names the packages of all
        // contexts.
        let swept = if crate::rustred_evaluation::p_sweep::active(settings) {
            let mut per_context = vec![Vec::new(); input.groups.len()];
            let reduced = rr::reduce_contexts_captured(
                vakint,
                settings,
                &handle,
                input
                    .groups
                    .iter()
                    .map(|(context, group)| (context.canonical(), group.folded.clone()))
                    .collect(),
                &mut per_context,
            )?;
            Some((reduced, per_context))
        } else {
            None
        };
        let mut swept = swept.map(|(reduced, per_context)| {
            reduced
                .into_iter()
                .zip(per_context)
                .map(Some)
                .collect::<Vec<_>>()
        });
        if swept.is_some() {
            let last = rr::last_stats();
            stats.prepare_seconds += last.prepare_seconds;
            stats.library_seconds += last.library_seconds;
        }
        // Request-level concurrency (off by default, and never with the sweep
        // on: the plan is None then): every channel of every context reduced
        // concurrently, the results taken below in context and channel order,
        // as the sequential loop makes them.
        let requests_total = input.groups.values().map(|group| group.folded.len()).sum();
        let mut concurrent = match crate::rustred_evaluation::p_concurrency::request_plan(
            settings,
            requests_total,
        ) {
            Some(plan) => Some(
                rr::reduce_folded_groups_captured(
                    vakint,
                    settings,
                    &handle,
                    &input
                        .groups
                        .values()
                        .map(|group| &group.folded)
                        .collect::<Vec<_>>(),
                    &plan,
                )?
                .into_iter(),
            ),
            None => None,
        };
        for (index, (context, group)) in input.groups.iter().enumerate() {
            if let Some(swept) = &mut swept {
                let (reduced, requests) = swept[index].take().expect("each context once");
                add_context(
                    &mut entries,
                    &mut stats,
                    index,
                    context,
                    group,
                    reduced,
                    requests,
                );
                continue;
            }
            // Without the sweep (the swept path above takes every context when
            // it is on), so no campaign outcome can arise here.
            let (reduced, requests, last) = match concurrent.as_mut() {
                Some(results) => results.next().expect("one result per context"),
                None => {
                    let mut requests = Vec::new();
                    let reduced = rr::reduce_folded_channels_captured(
                        vakint,
                        settings,
                        &handle,
                        group.folded.clone(),
                        &mut requests,
                    )?;
                    (reduced, requests, rr::last_stats())
                }
            };
            stats.prepare_seconds += last.prepare_seconds;
            stats.library_seconds += last.library_seconds;
            add_context(
                &mut entries,
                &mut stats,
                index,
                context,
                group,
                reduced,
                requests,
            );
        }
    }
    stats.requests = stats.per_request.len();
    let capture = assemble(input, settings, entries);
    stats.resources = probe.finish();
    Ok((capture, stats))
}

/// One context's stage-d result (`reduced`, `requests`) into the capture's
/// `entries` and `stats` (the context at `index` of the capture's context
/// order): the assembly [`reduce`] and [`reduce_pool`] share.
fn add_context(
    entries: &mut Vec<ReducedEntry>,
    stats: &mut ReduceStats,
    index: usize,
    context: &TerminalContext,
    group: &LoweredGroup,
    reduced: Vec<(Channel, ReducedChannel)>,
    requests: Vec<RustRedRequestStats>,
) {
    stats.channels += group.folded.len();
    stats.empty_channels += group.folded.len() - reduced.len();
    for mut request in requests {
        request.context = index;
        stats.input_pairs += request.input_pairs;
        stats.output_terms += request.output_terms;
        stats.per_request.push(request);
    }
    for (channel, reduced) in reduced {
        let Channel {
            loops,
            head,
            scale_power,
            coefficient,
        } = channel;
        entries.push(ReducedEntry {
            context: context.clone(),
            loops,
            head,
            scale_power,
            spectator: coefficient,
            channel: reduced,
        });
    }
}

/// The reduced capture of `input` with `entries`: its header, the
/// reduction line of `settings`, its groups' depths, truncations and
/// witnesses, its remnant, the entries in canonical order. The assembly
/// [`reduce`] and [`reduce_pool`] share.
fn assemble(
    input: &LoweredCapture,
    settings: &VakintSettings,
    entries: Vec<ReducedEntry>,
) -> ReducedCapture {
    let mut capture = ReducedCapture {
        header: input.header.clone(),
        reduction: reduction_line(settings),
        entries,
        groups: input
            .groups
            .iter()
            .map(|(context, group)| {
                (
                    context.clone(),
                    ReducedGroup {
                        epsilon_terms: group.epsilon_terms,
                        truncate: group.truncate,
                        loops: group.effective_witnesses(),
                    },
                )
            })
            .collect(),
        remnant: input.remnant.clone(),
    };
    capture.sort_entries();
    capture
}

/// The number of additive terms of `value`.
fn additive_terms(value: &Atom) -> usize {
    match value.as_view() {
        AtomView::Add(sum) => sum.get_nargs(),
        _ if value.is_zero() => 0,
        _ => 1,
    }
}

/// Stage e): render every reduced channel at `d = 4 − 2ε`, substitute the
/// masters and expand in ε, per context exactly as the inline code does,
/// each context at its own depth (the group's `epsilon_terms`, or the
/// depth of [`EpsilonTarget::AbsoluteOrder`]):
/// - a key-plan context (`cut_loops` `None`): the values `{scale_power,
///   reduced, spectator}` grouped by `(loops, head)`, one closure
///   finalisation each ([`crate::p_integral::LoweredClosure::evaluate`]);
///   zero renderings are skipped as the inline reduction skips them;
/// - a lifted context (`Some(p)`): every spectator times
///   `ε^eps_power · ep(head, radial_shift)` (no `ep` when the shift is zero),
///   one finalisation at cut loop count `p` (the raised cut);
///
/// then the remnant is added, the sum expanded, and unknown master
/// coefficients refused once, on the sum (as the inline public entries do).
///
/// Refused before any rendering: settings whose library, ε, μ²,
/// normalisation or dot notation differ from the header (the master
/// catalogue is this process's, recorded in [`FinalizeStats::master_catalogue`];
/// the header's finalizer line is the lowering process's and not compared), or a
/// capture with a remnant leaf evaluated in another master mode or coverage
/// policy than the settings' ([`StageHeader::remnant_mode`])
/// (`Incompatible`), the numerical master mode (`Precondition`), a capture
/// not exact through `options.required_order` (`DepthBelowRequired`), an
/// `AbsoluteOrder(k)` under the Retain master mode, below the required order
/// or above the capture's bound, and plain or truncated contexts (WP6)
/// (`Invalid`). The series is checked against the required order again at
/// the end.
///
/// Error order: the inline reduction renders each channel right after
/// reducing it, the staged chain reduces every channel at d) and renders at
/// e). A capture that fails both in a rendering (an untabulated master, a
/// nonzero condition vanishing at `d = 4 − 2ε`) and in a later channel's
/// reduction reports the reduction error staged and the rendering error
/// inline. Unknown master coefficients are refused once, on the sum: V1
/// inputs whose `UNKNOWN` tails cancel across inputs are accepted staged,
/// while `evaluate_batch` / `evaluate_direct_batch` refuse the first value.
/// The staged twins equal the SUM of the controls when every control
/// succeeds.
pub fn finalize(
    vakint: &Vakint,
    settings: &VakintSettings,
    input: &ReducedCapture,
    options: &FinalizeOptions,
) -> Result<(SeriesCapture, FinalizeStats), StageError> {
    let probe = ResourceProbe::start();
    input
        .header
        .check_stage(&StageHeader::of(vakint, settings)?, settings)?;
    let mode = master_mode(settings);
    if mode == RustRedMasterMode::Numerical {
        return Err(StageError::Precondition(
            "the RustRed master mode is numerical; the stages finalise symbolic or retain"
                .to_owned(),
        ));
    }
    options.check_inputs(&input.header)?;
    // External review 3, finding 5: a terminal kept by d)'s Retain coverage
    // policy is finalised only when the caller's settings retain uncovered
    // integrals too (the inline control returns OutsideBox otherwise).
    let policy = reduction_line(settings);
    if !policy.starts_with("uncovered=Retain")
        && input.entries.iter().any(|entry| {
            entry.channel.terms.iter().any(|term| {
                matches!(
                    &term.terminal,
                    ReducedTerminal::Residual {
                        retained: Some(_),
                        ..
                    }
                )
            })
        })
    {
        return Err(StageError::Precondition(format!(
            "the capture holds a terminal outside the library's coverage, kept by stage d) \
             ({}), and these settings reject uncovered integrals ({policy}): finalise with \
             rustred_p_uncovered = Retain and the Retain master mode",
            input.reduction
        )));
    }
    let required = options.required_order;
    let bound = input.exact_through_bound();
    if let Some(bound) = bound
        && bound < required
    {
        return Err(StageError::DepthBelowRequired {
            required,
            exact_through: bound,
        });
    }
    let target = match options.target {
        EpsilonTarget::AsCaptured => None,
        EpsilonTarget::AbsoluteOrder(order) => {
            if mode == RustRedMasterMode::Retain {
                return Err(StageError::Invalid(format!(
                    "AbsoluteOrder({order}) under the Retain master mode: a Retain value keeps \
                     unexpanded master factors with poles and cannot be truncated by order"
                )));
            }
            if order < required {
                return Err(StageError::Invalid(format!(
                    "the target order {order} is below the required order {required}"
                )));
            }
            if let Some(bound) = bound
                && order > bound
            {
                return Err(StageError::Invalid(format!(
                    "the target order {order} is above the order {bound} the capture is exact through"
                )));
            }
            Some(order)
        }
    };
    for (context, ReducedGroup { truncate, .. }) in &input.groups {
        if matches!(context.finalizer, Finalizer::Plain) {
            return Err(StageError::Invalid(
                "plain contexts are finalised from WP6 on".to_owned(),
            ));
        }
        if truncate.is_some() {
            return Err(StageError::Invalid(
                "truncated contexts are finalised from WP6 on".to_owned(),
            ));
        }
    }
    let handle = vakint.p_library()?;
    let epsilon = settings_symbol(&settings.epsilon_symbol);
    let boundary = crate::public_result_boundary();
    let inner = if boundary.is_some() {
        crate::unknown_master_coefficients_carried(settings)
    } else {
        settings.clone()
    };
    // The entries of every context, in capture order.
    let mut by_context = BTreeMap::<&TerminalContext, Vec<&ReducedEntry>>::new();
    for entry in &input.entries {
        by_context.entry(&entry.context).or_default().push(entry);
    }
    let mut value = input.remnant.value.clone();
    let mut finalize_calls = 0;
    let mut render_seconds = 0.0;
    {
        let _timing = crate::timing::reduce();
        let _step = crate::timing::finalize();
        let mut render = |entry: &ReducedEntry| -> Result<Atom, StageError> {
            let rendering = Instant::now();
            let rendered = rr::render_captured(&entry.channel, &handle.dimension, epsilon)?;
            render_seconds += rendering.elapsed().as_secs_f64();
            Ok(rendered)
        };
        for (context, entries) in by_context {
            let Some(ReducedGroup {
                epsilon_terms,
                loops: witnesses,
                ..
            }) = input.groups.get(context)
            else {
                return Err(StageError::Invalid(format!(
                    "an entry of a context without group: {}",
                    context.canonical()
                )));
            };
            let Some(closure) = context.closing_line() else {
                return Err(StageError::Invalid(
                    "plain contexts are finalised from WP6 on".to_owned(),
                ));
            };
            // The depth that finalises through `target` at cut loop count `cut`.
            // Without a target: loop count `loops` at its witness depth (a
            // lifted context: the smallest over its loop counts).
            let epsilon_terms = *epsilon_terms;
            let depth = |cut: i64, loops: Option<usize>| {
                target.map_or_else(
                    || match loops {
                        Some(loops) => witness_depth(witnesses, loops, epsilon_terms),
                        None => witnesses
                            .keys()
                            .map(|loops| witness_depth(witnesses, *loops, epsilon_terms))
                            .min()
                            .unwrap_or(epsilon_terms),
                    },
                    |order| order + cut + 2,
                )
            };
            match context.cut_loops {
                None => {
                    let mut values = BTreeMap::<(usize, Atom), Vec<ReducedPropagatorValue>>::new();
                    for entry in entries {
                        let reduced = render(entry)?;
                        if reduced.is_zero() {
                            continue;
                        }
                        values
                            .entry((entry.loops, entry.head.clone()))
                            .or_default()
                            .push(ReducedPropagatorValue {
                                scale_power: entry.scale_power,
                                reduced,
                                spectator: Some(entry.spectator.clone()),
                            });
                    }
                    for ((loops, _), values) in values {
                        let mut local = inner.clone();
                        local.number_of_terms_in_epsilon_expansion =
                            depth(loops as i64, Some(loops));
                        value += closure.finalize(
                            vakint,
                            &values,
                            loops,
                            &context.head,
                            &local,
                            mode,
                        )?;
                        finalize_calls += 1;
                    }
                }
                Some(cut) => {
                    let weight = Atom::var(epsilon).pow(u64::from(context.eps_power))
                        * if context.radial_shift == 0 {
                            Atom::num(1)
                        } else {
                            S.ep.call((&context.head, context.radial_shift))
                        };
                    let mut values = Vec::new();
                    for entry in entries {
                        let reduced = render(entry)?;
                        if reduced.is_zero() {
                            continue;
                        }
                        values.push(ReducedPropagatorValue {
                            scale_power: entry.scale_power,
                            reduced,
                            spectator: Some(entry.spectator.clone() * &weight),
                        });
                    }
                    let mut local = inner.clone();
                    local.number_of_terms_in_epsilon_expansion = depth(i64::from(cut), None);
                    value += closure.finalize(
                        vakint,
                        &values,
                        cut as usize,
                        &context.head,
                        &local,
                        mode,
                    )?;
                    finalize_calls += 1;
                }
            }
        }
    }
    let value = value.expand();
    if boundary.is_some() {
        vakint.refuse_unknown_master_coefficients(settings, &value)?;
    }
    // The external tensors of a factorised closure capture, after e) (they
    // are ε-free: the series below is that of the substituted value).
    let value = input.header.substitute_tensors(value);
    // The producer's opaque scalars (lane-rows2, the static insertion form),
    // after e): ε-polynomials without poles; the capture's certificate states
    // their truncation, so the series below is exact through its bound.
    let value = input.header.substitute_scalars(value);
    let exact_through = target.or(bound).unwrap_or(i64::MAX);
    let mut series =
        SeriesCapture::from_atom(input.header.clone(), &value, epsilon, exact_through)?;
    if let Some(order) = target {
        series = series.truncated(order);
    }
    series.required_order = Some(required);
    // The master mode and the coverage policy of this call (external
    // review 3, finding 5).
    series.master_mode = Some(format!("{mode:?} {policy}"));
    if series.exact_through < required {
        return Err(StageError::DepthBelowRequired {
            required,
            exact_through: series.exact_through,
        });
    }
    let stats = FinalizeStats {
        resources: probe.finish(),
        contexts: input.groups.len(),
        entries: input.entries.len(),
        finalize_calls,
        output_terms: additive_terms(&value),
        remnant_dispositions: input.remnant.dispositions.len(),
        exact_through: series.exact_through,
        required_order: required,
        render_seconds,
        master_catalogue: p_master_catalogue_sha256(vakint)
            .map_or_else(|| "none".to_owned(), |digest| format!("sha256:{digest}")),
    };
    Ok((series, stats))
}

/// The stage chain d) + e) of a lowered capture at its own depths:
/// `finalize(reduce(input))` with the capture's bound as the required order
/// (it never refuses on depth), as an Atom. Equal to the sum of the inline
/// entry points the capture's inputs came from.
pub fn evaluate(
    vakint: &Vakint,
    settings: &VakintSettings,
    input: &LoweredCapture,
) -> Result<Atom, StageError> {
    let (reduced, _) = reduce(vakint, settings, input, &ReduceOptions::default())?;
    let options = FinalizeOptions::new(input.exact_through_bound().unwrap_or(i64::MIN));
    Ok(finalize(vakint, settings, &reduced, &options)?.0.to_atom())
}

// ---------------------------------------------------------------- buckets

/// The schema of [`BucketStats`] as JSON.
const STAGE_STATS_SCHEMA: &str = "vakint.p-stage-stats.v1";

/// What one bucket job did (A7/A8 of the design), ready for a database
/// (JSON schema `vakint.p-stage-stats.v1`).
#[non_exhaustive]
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct BucketStats {
    /// `vakint.p-stage-stats.v1`.
    pub schema: String,
    /// Lowered captures merged.
    pub captures: usize,
    pub merge: MergeReport,
    /// The merge (reading the captures included when they stream from files).
    pub merge_resources: ResourceRecord,
    /// The merged lowered capture.
    pub lowered: CaptureSize,
    pub reduce: ReduceStats,
    pub finalize: FinalizeStats,
    /// The whole job.
    pub resources: ResourceRecord,
    /// [`ReducedCapture::fingerprint`] and [`SeriesCapture::digest`] of the
    /// results.
    pub reduced_fingerprint: String,
    pub series_digest: String,
}

/// The results of one bucket: the capture after d), the series after e)
/// and the statistics.
#[non_exhaustive]
#[derive(Clone, Debug)]
pub struct BucketOutput {
    pub reduced: ReducedCapture,
    pub series: SeriesCapture,
    pub stats: BucketStats,
}

/// One bucket (A8 of the design): merge the lowered captures one at a time
/// into the first ([`BucketMerge::new`]: [`LoweredCapture::absorb`] with
/// request-level concurrency off, the memory peak the merged capture plus
/// one; the deferred, sharded merge with it on, the same merged capture and
/// report), reduce once ([`reduce`]), drop the lowered capture,
/// finalise once ([`finalize`]). `Invalid("empty bucket")` for no capture;
/// the first error of the stream, a merge refusal or a stage refusal
/// (`DepthBelowRequired` included) is returned as is. A merged capture not
/// exact through the required order is refused (`DepthBelowRequired`)
/// before the reduction.
pub fn reduce_and_finalize_bucket(
    vakint: &Vakint,
    settings: &VakintSettings,
    captures: impl IntoIterator<Item = Result<LoweredCapture, StageError>>,
    reduce_options: &ReduceOptions,
    finalize_options: &FinalizeOptions,
) -> Result<BucketOutput, StageError> {
    let job = ResourceProbe::start();
    let merging = ResourceProbe::start();
    // The merge of the settings' mode ([`BucketMerge::new`]): with
    // request-level concurrency on (not the default) the deferred merge with
    // the rows on shard threads (the same merged capture and report).
    let mut merge = BucketMerge::new(settings);
    for capture in captures {
        merge.push(capture?)?;
    }
    let MergedBucket {
        capture: merged,
        report: merge,
        timings,
    } = merge.finish()?;
    let captures = timings.captures;
    let merge_resources = merging.finish();
    finalize_options.check_inputs(&merged.header)?;
    // Refuse a depth the merged capture cannot meet before any reduction
    // (finalize would refuse it only after d)).
    if let Some(bound) = merged.exact_through_bound()
        && bound < finalize_options.required_order
    {
        return Err(StageError::DepthBelowRequired {
            required: finalize_options.required_order,
            exact_through: bound,
        });
    }
    let lowered = merged.size();
    let (reduced, reduce_stats) = reduce(vakint, settings, &merged, reduce_options)?;
    drop(merged);
    let (series, finalize_stats) = finalize(vakint, settings, &reduced, finalize_options)?;
    let stats = BucketStats {
        schema: STAGE_STATS_SCHEMA.to_owned(),
        captures,
        merge,
        merge_resources,
        lowered,
        reduce: reduce_stats,
        finalize: finalize_stats,
        resources: job.finish(),
        reduced_fingerprint: reduced.fingerprint(),
        series_digest: series.digest(),
    };
    Ok(BucketOutput {
        reduced,
        series,
        stats,
    })
}

/// The suffix of the lowered capture files of a bucket directory.
const LOWERED_SUFFIX: &str = ".lowered.vks";

/// The first line of a bucket manifest ([`run_bucket_manifest`]).
pub const BUCKET_MANIFEST_SCHEMA: &str = "vakint.p-bucket-manifest.v1";

/// The schema of the receipt of a published bucket generation.
const BUCKET_RECEIPT_SCHEMA: &str = "vakint.p-bucket-receipt.v1";

/// One named input of a bucket: its file name, path and the blake3 of its
/// bytes when it was listed.
struct BucketInput {
    name: String,
    path: std::path::PathBuf,
    digest: String,
}

/// The blake3 of a named bucket input; `Invalid` naming the file when it
/// cannot be read (a dangling link, a directory, no permission).
fn input_digest(name: &str, path: &std::path::Path) -> Result<String, StageError> {
    let bytes = std::fs::read(path).map_err(|error| {
        StageError::Invalid(format!(
            "the bucket input {name} ({}) cannot be read: {error}",
            path.display()
        ))
    })?;
    Ok(blake3::hash(&bytes).to_hex().to_string())
}

/// The `*.lowered.vks` entries of `directory` (any file type: an entry that
/// is not a readable file is an error later, never skipped), by name.
fn lowered_names(directory: &std::path::Path) -> Result<Vec<String>, StageError> {
    let listing = |error: std::io::Error| {
        StageError::Invalid(format!("cannot list {}: {error}", directory.display()))
    };
    let mut names = Vec::new();
    for entry in std::fs::read_dir(directory).map_err(listing)? {
        let name = entry.map_err(listing)?.file_name();
        let Some(name) = name.to_str() else {
            return Err(StageError::Invalid(format!(
                "a bucket input name in {} is not UTF-8: {name:?}",
                directory.display()
            )));
        };
        if name.ends_with(LOWERED_SUFFIX) {
            names.push(name.to_owned());
        }
    }
    names.sort();
    Ok(names)
}

/// A lowered capture file, read with its file name prefixed to a codec
/// refusal's location; `Invalid` when its bytes are not those listed
/// (changed between listing and reading).
fn read_bucket_input(vakint: &Vakint, input: &BucketInput) -> Result<LoweredCapture, StageError> {
    let bytes = std::fs::read(&input.path).map_err(|error| {
        StageError::Invalid(format!(
            "the bucket input {} cannot be read: {error}",
            input.name
        ))
    })?;
    if blake3::hash(&bytes).to_hex().as_str() != input.digest {
        return Err(StageError::Invalid(format!(
            "the bucket input {} changed between listing and reading",
            input.name
        )));
    }
    LoweredCapture::read(vakint, &mut bytes.as_slice()).map_err(|error| match error {
        StageError::Damaged { location, detail } => StageError::Damaged {
            location: format!("{}: {location}", input.path.display()),
            detail,
        },
        other => other,
    })
}

/// The bucket job on a directory (A8 of the design): every
/// `*.lowered.vks` entry of `input_dir` in file-name order (the merge does not
/// depend on the order, which only fixes the logs), with the settings `base`
/// takes from the first capture's header ([`StageHeader::bucket_settings`]),
/// through [`reduce_and_finalize_bucket`]. Every entry with the suffix must
/// be a readable file: one that is not (a dangling link, a directory) is
/// refused by name before any work (external review 3, finding 7), and an
/// input whose bytes change between listing and reading is refused. The
/// outputs are published as one generation ([`publish_bucket`]): the
/// directory `<output_dir>/<bucket>.gen-<id>/` with `<bucket>.reduced.vks`
/// ([`ReducedCapture::write`]), `<bucket>.series.txt`
/// ([`SeriesCapture::write_text`]), `<bucket>.stats.json` and
/// `<bucket>.receipt.json` (the blake3 of every input and output), made
/// current by an atomic replacement of the link `<output_dir>/<bucket>.current`;
/// a refusal or a failed publication leaves the previous generation current
/// and no temporary file. `Invalid` for an empty directory or a bucket name
/// that is not a plain file name. The directory alone cannot detect a graph
/// that was never written: production buckets use [`run_bucket_manifest`].
pub fn run_bucket_directory(
    vakint: &Vakint,
    base: &VakintSettings,
    input_dir: &std::path::Path,
    output_dir: &std::path::Path,
    bucket: &str,
    reduce_options: &ReduceOptions,
    finalize_options: &FinalizeOptions,
) -> Result<BucketStats, StageError> {
    check_bucket_name(bucket)?;
    let mut inputs = Vec::new();
    for name in lowered_names(input_dir)? {
        let path = input_dir.join(&name);
        let digest = input_digest(&name, &path)?;
        inputs.push(BucketInput { name, path, digest });
    }
    if inputs.is_empty() {
        return Err(StageError::Invalid(format!(
            "empty bucket: no *{LOWERED_SUFFIX} file in {}",
            input_dir.display()
        )));
    }
    run_bucket_inputs(
        vakint,
        base,
        &inputs,
        output_dir,
        bucket,
        reduce_options,
        finalize_options,
    )
}

/// The bucket job on a manifest (external review 3, finding 7, added
/// 2026-11-26): `manifest` is a text file whose first line is
/// [`BUCKET_MANIFEST_SCHEMA`] and whose further lines are
/// `<file name>\t<blake3 of the file>`, one per expected input, the inputs
/// living next to the manifest. Refused (`Invalid`, before any work): a
/// malformed line, a name without the `.lowered.vks` suffix or with a path,
/// a duplicate name, a listed file that is missing, unreadable or has
/// another digest, and a `*.lowered.vks` entry of the directory the manifest
/// does not list. Then as [`run_bucket_directory`] (the receipt binds the
/// same digests).
pub fn run_bucket_manifest(
    vakint: &Vakint,
    base: &VakintSettings,
    manifest: &std::path::Path,
    output_dir: &std::path::Path,
    bucket: &str,
    reduce_options: &ReduceOptions,
    finalize_options: &FinalizeOptions,
) -> Result<BucketStats, StageError> {
    check_bucket_name(bucket)?;
    let text = std::fs::read_to_string(manifest).map_err(|error| {
        StageError::Invalid(format!(
            "cannot read the manifest {}: {error}",
            manifest.display()
        ))
    })?;
    let directory = manifest
        .parent()
        .map(std::path::Path::to_path_buf)
        .unwrap_or_default();
    let bad = |line: usize, detail: String| {
        StageError::Invalid(format!(
            "manifest {} line {line}: {detail}",
            manifest.display()
        ))
    };
    let mut lines = text.lines();
    if lines.next() != Some(BUCKET_MANIFEST_SCHEMA) {
        return Err(bad(
            1,
            format!("the first line is not {BUCKET_MANIFEST_SCHEMA}"),
        ));
    }
    let mut listed = BTreeMap::<String, String>::new();
    for (offset, line) in lines.enumerate() {
        let number = offset + 2;
        let Some((name, digest)) = line.split_once('\t') else {
            return Err(bad(number, format!("not <name>\\t<blake3>: {line:?}")));
        };
        if !name.ends_with(LOWERED_SUFFIX)
            || name.contains(['/', '\\', '\0'])
            || name.starts_with('.')
        {
            return Err(bad(
                number,
                format!("{name:?} is not a plain *{LOWERED_SUFFIX} name"),
            ));
        }
        if digest.len() != 64 || !digest.bytes().all(|byte| byte.is_ascii_hexdigit()) {
            return Err(bad(number, format!("{digest:?} is not a blake3 digest")));
        }
        if listed
            .insert(name.to_owned(), digest.to_ascii_lowercase())
            .is_some()
        {
            return Err(bad(number, format!("{name} is listed twice")));
        }
    }
    if listed.is_empty() {
        return Err(StageError::Invalid(format!(
            "empty bucket: the manifest {} lists no input",
            manifest.display()
        )));
    }
    if let Some(unlisted) = lowered_names(&directory)?
        .into_iter()
        .find(|name| !listed.contains_key(name))
    {
        return Err(StageError::Invalid(format!(
            "the bucket input {unlisted} is not listed in the manifest {}",
            manifest.display()
        )));
    }
    let mut inputs = Vec::new();
    for (name, expected) in listed {
        let path = directory.join(&name);
        let digest = input_digest(&name, &path)?;
        if digest != expected {
            return Err(StageError::Invalid(format!(
                "the bucket input {name} has the digest {digest}, the manifest lists {expected}"
            )));
        }
        inputs.push(BucketInput { name, path, digest });
    }
    run_bucket_inputs(
        vakint,
        base,
        &inputs,
        output_dir,
        bucket,
        reduce_options,
        finalize_options,
    )
}

fn check_bucket_name(bucket: &str) -> Result<(), StageError> {
    if bucket.is_empty() || bucket.starts_with('.') || bucket.contains(['/', '\\', '\0']) {
        return Err(StageError::Invalid(format!(
            "the bucket name {bucket:?} is not a plain file name"
        )));
    }
    Ok(())
}

/// The bucket job on listed inputs, then [`publish_bucket`].
fn run_bucket_inputs(
    vakint: &Vakint,
    base: &VakintSettings,
    inputs: &[BucketInput],
    output_dir: &std::path::Path,
    bucket: &str,
    reduce_options: &ReduceOptions,
    finalize_options: &FinalizeOptions,
) -> Result<BucketStats, StageError> {
    let (first, rest) = inputs
        .split_first()
        .ok_or_else(|| StageError::Invalid("empty bucket".to_owned()))?;
    let first = read_bucket_input(vakint, first)?;
    let settings = first.header().bucket_settings(base)?;
    // Request-level concurrency (off by default): the inputs are also read
    // and parsed on `capture_readers` threads ahead of the merge, which still
    // absorbs them one at a time in this order (the merge and its report are
    // those of the sequential reading).
    let (output, _) = read_in_order(
        &settings,
        rest.len(),
        || (),
        |_: &mut (), index| read_bucket_input(vakint, &rest[index]),
        |captures| {
            reduce_and_finalize_bucket(
                vakint,
                &settings,
                std::iter::once(Ok(first)).chain(captures),
                reduce_options,
                finalize_options,
            )
        },
    );
    let output = output?;
    let mut reduced = Vec::new();
    output.reduced.write(&mut reduced)?;
    let series = output.series.write_text();
    let stats = serde_json::to_string_pretty(&output.stats)
        .map_err(|error| StageError::Invalid(format!("bucket statistics: {error}")))?;
    let outputs = [
        (format!("{bucket}.reduced.vks"), reduced),
        (format!("{bucket}.series.txt"), series.into_bytes()),
        (format!("{bucket}.stats.json"), (stats + "\n").into_bytes()),
    ];
    publish_bucket(output_dir, bucket, inputs, &outputs)?;
    Ok(output.stats)
}

/// Publish the outputs of a bucket as one complete generation (external
/// review 3, finding 7): the files and a receipt (`vakint.p-bucket-receipt.v1`:
/// bucket, generation, the blake3 of every input and output) are written into
/// a temporary directory private to this attempt, which is renamed to
/// `<bucket>.gen-<id>` (`id`: blake3 over the outputs; an existing generation
/// with the same receipt is kept), and the link `<bucket>.current` is
/// replaced atomically by a renamed temporary link. On any failure the
/// temporary entries are removed and the previous generation stays current.
fn publish_bucket(
    output_dir: &std::path::Path,
    bucket: &str,
    inputs: &[BucketInput],
    outputs: &[(String, Vec<u8>)],
) -> Result<std::path::PathBuf, StageError> {
    let io = |what: &std::path::Path, error: std::io::Error| {
        StageError::Invalid(format!("cannot publish {}: {error}", what.display()))
    };
    let mut generation = blake3::Hasher::new();
    let mut digests = serde_json::Map::new();
    for (name, bytes) in outputs {
        let digest = blake3::hash(bytes).to_hex().to_string();
        generation.update(format!("{name} {digest}\n").as_bytes());
        digests.insert(name.clone(), serde_json::Value::String(digest));
    }
    let generation = format!("{bucket}.gen-{}", &generation.finalize().to_hex()[..16]);
    let receipt = serde_json::json!({
        "schema": BUCKET_RECEIPT_SCHEMA,
        "bucket": bucket,
        "generation": generation,
        "inputs": inputs
            .iter()
            .map(|input| (input.name.clone(), serde_json::Value::String(input.digest.clone())))
            .collect::<serde_json::Map<_, _>>(),
        "outputs": digests,
    });
    let receipt = serde_json::to_string_pretty(&receipt)
        .map_err(|error| StageError::Invalid(format!("bucket receipt: {error}")))?
        + "\n";
    std::fs::create_dir_all(output_dir).map_err(|error| io(output_dir, error))?;
    let attempt = format!(
        "{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |elapsed| elapsed.as_nanos())
    );
    let temporary = output_dir.join(format!(".{bucket}.tmp-{attempt}"));
    let target = output_dir.join(&generation);
    let receipt_name = format!("{bucket}.receipt.json");
    let written = (|| -> Result<(), StageError> {
        std::fs::create_dir(&temporary).map_err(|error| io(&temporary, error))?;
        for (name, bytes) in outputs
            .iter()
            .map(|(name, bytes)| (name.as_str(), bytes.as_slice()))
            .chain([(receipt_name.as_str(), receipt.as_bytes())])
        {
            let path = temporary.join(name);
            let mut file = std::fs::File::create(&path).map_err(|error| io(&path, error))?;
            std::io::Write::write_all(&mut file, bytes).map_err(|error| io(&path, error))?;
            file.sync_all().map_err(|error| io(&path, error))?;
        }
        match std::fs::rename(&temporary, &target) {
            Ok(()) => Ok(()),
            Err(_)
                if std::fs::read(target.join(&receipt_name))
                    .is_ok_and(|existing| existing == receipt.as_bytes()) =>
            {
                // The same generation was published before (or by a
                // concurrent attempt): keep it.
                std::fs::remove_dir_all(&temporary).map_err(|error| io(&temporary, error))
            }
            Err(error) => Err(io(&target, error)),
        }
    })();
    if let Err(error) = written {
        let _ = std::fs::remove_dir_all(&temporary);
        return Err(error);
    }
    let link = output_dir.join(format!(".{bucket}.current.tmp-{attempt}"));
    let current = output_dir.join(format!("{bucket}.current"));
    let pointed = std::os::unix::fs::symlink(&generation, &link)
        .and_then(|()| std::fs::rename(&link, &current));
    if let Err(error) = pointed {
        let _ = std::fs::remove_file(&link);
        return Err(io(&current, error));
    }
    Ok(target)
}

mod codec;

mod pbatch;
pub use pbatch::{PBATCH_INDEX_FILE, PBATCH_INDEX_SCHEMA, PBatchShare, PBatchShareRhs};

#[cfg(test)]
#[path = "stages/pbatch_tests.rs"]
mod pbatch_tests;

mod pool;
pub use pool::{
    JointDecline, PBatchSchemas, POOL_CAPABILITY, PlannedPoolCall, PoolCall, PoolCapability, PoolError, PoolGuards,
    PoolMember, PoolMemoryModel, PoolPlan,
    PoolOptions, PoolOutcome, PoolReport, PoolRhsGuards, PoolRoute, PoolShare, PoolShareRhs,
    PoolSlot, PooledReduce, plan_pool, reduce_pool,
};

#[cfg(test)]
#[path = "stages/pool_tests.rs"]
mod pool_tests;

#[cfg(test)]
#[path = "stages/value_tool_tests.rs"]
mod value_tool_tests;

#[cfg(test)]
#[path = "stages/tests.rs"]
mod tests;

#[cfg(test)]
#[path = "stages/certificate_tests.rs"]
mod certificate_tests;

#[cfg(test)]
#[path = "stages/fixture_tests.rs"]
mod fixture_tests;

#[cfg(test)]
#[path = "stages/integrity_tests.rs"]
mod integrity_tests;

#[cfg(test)]
#[path = "stages/verify_tests.rs"]
mod verify_tests;

#[cfg(test)]
#[path = "stages/factorized_tests.rs"]
mod factorized_tests;

#[cfg(test)]
#[path = "stages/marker_tests.rs"]
pub(crate) mod marker_tests;
