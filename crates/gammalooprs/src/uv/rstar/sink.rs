//! The terminal sink (lane-sink `SINK-DESIGN.md`, revision 2; work package
//! S3a): the terminal integrations of a TOP-LEVEL root are captured after
//! vakint's lowering (stage c) instead of being reduced at once, so that the
//! captures of many graphs can be merged into buckets and each bucket reduced
//! once (stages d and e, the caller's business).
//!
//! Term kinds and their one route each (design §1.1):
//! - **K1** (tree cut): an ordinary root remainder of one loop, or an IR outer
//!   integration whose hard part has one loop. The cut leaves no loop:
//!   vakint's loop-free closure finalisation, captured as a `Remnant(Local)`
//!   from `flush_closures` (hooks H7 + H8a), one closure per staged call.
//! - **K2** (boundary): an ordinary root remainder of two or more loops,
//!   lowered from its closed-root boundary (hook H6).
//! - **K3** (IR outer, hard part of two or more loops): refused in S3a (owners'
//!   Q2: a boundary built from the closed integrand, not yet in GammaLoop).
//! - **I** (immediate): local terms, zero-loop terms, `Built::Zero`: what the
//!   root returns (`−K` of it).
//!
//! Scope: a request is installed per thread by [`capture_roots`]; only
//! `projected_counterterm_closing_root_with` claims a root ([`claim`]); nested
//! evaluations (children, quotients, soft-pair tests) have no slot and run as
//! today. Every refusal is an error naming the graph, the term and the reason
//! ([`is_sink_refusal`] recognises it; the counterterm cache never stores it).
//! With no request installed every hook is two thread-local reads and the
//! evaluation is unchanged.

use std::{
    cell::{Cell, RefCell},
    collections::{BTreeMap, BTreeSet},
    sync::{
        Arc, OnceLock,
        atomic::{AtomicBool, AtomicI64, AtomicUsize, Ordering},
    },
    time::Instant,
};

use eyre::Result;
use linnet::half_edge::involution::EdgeIndex;
use serde::Serialize;
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function,
};
use vakint::{
    Vakint, VakintSettings,
    p_integral::{BoundaryOptions, MassiveClosure, RemainderBoundary},
    stages::{
        CaptureSize, LowerOptions, LowerStats, LoweredCapture, MergeReport, RemnantPolicy,
        RemnantReason, StageHeader,
    },
    symbols::S,
    vakint_parse,
};

use crate::uv::{UVgenerationSettings, approx::integrated::Integrated};

use super::RootClosure;

/// The reserved label of the closing head of every captured row (vakint
/// `p(SINK_HEAD)`); never an edge label of a graph.
pub const SINK_HEAD: i64 = 9_001;
/// The reserved label of the root's external momentum (`p(SINK_EXTERNAL)`).
pub const SINK_EXTERNAL: i64 = 9_002;
/// Bumped whenever rule D, the labels or the kinds change; part of the bucket key.
pub const SINK_SEMANTICS: &str = "gammaloop.rstar.sink.2";

/// `p(SINK_HEAD)` in vakint symbols.
pub fn canonical_head() -> Atom {
    function!(S.p, SINK_HEAD)
}

/// `p(SINK_EXTERNAL)` in vakint symbols.
pub fn canonical_external() -> Atom {
    function!(S.p, SINK_EXTERNAL)
}

/// The external `p(x0)` of a closed root in vakint symbols, as the boundary
/// grammar spells it (`boundary.rs`, `RootGrammar::new`).
pub fn external_atom(external: EdgeIndex) -> Atom {
    function!(S.p, usize::from(external) as i64)
}

// ---------------------------------------------------------------- refusals

/// The error type of every sink refusal (R1–R15 of the design): never
/// cached, never declined by a fallback (it is also a diagnostic failure,
/// so the soft-pair test's `Err(_) => false` re-raises it).
#[derive(Debug)]
pub struct SinkRefusal(pub String);

impl std::fmt::Display for SinkRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "terminal sink: {}", self.0)
    }
}

impl std::error::Error for SinkRefusal {}

fn refusal(message: String) -> eyre::Report {
    // A diagnostic failure carrying the refusal as its message: the
    // diagnostic class makes the soft-pair test and the guarded child route
    // re-raise it; the text names the sink.
    super::ir_dirac::diagnostic_failure(eyre::Report::new(SinkRefusal(message)))
}

/// A sink refusal from a hook site outside this module.
pub(super) fn error(message: String) -> eyre::Report {
    refusal(message)
}

macro_rules! refuse {
    ($($arg:tt)*) => {
        return Err(refusal(format!($($arg)*)))
    };
}

/// Whether `error` is (or replays) a sink refusal.
pub fn is_sink_refusal(error: &eyre::Report) -> bool {
    error.chain().any(|cause| {
        cause.is::<SinkRefusal>() || cause.to_string().starts_with("terminal sink: ")
    })
}

// ---------------------------------------------------------------- public types

/// How K3 terms (IR outer integrations with a hard part of ≥ 2 loops) are
/// taken. S3a supports only `Refused`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub enum IrOuterRoute {
    Refused,
    Boundary,
    Direct,
}

/// Installed by the caller around one colour branch's evaluation.
#[derive(Clone, Debug)]
pub struct SinkRequest {
    /// `<run_label>/<process>/L<L>/g<graph>/<role>/b<branch>`: provenance and
    /// the prefix of every `LowerOptions.origin`.
    pub label: String,
    /// D (rule D): the ε depth of every class-T lowering = the truncation.
    pub depth: i64,
    /// Copied into the capture headers (never compared).
    pub provenance: BTreeMap<String, String>,
    pub ir_outer_multi_loop: IrOuterRoute,
}

/// The three term kinds (design §1.1).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
pub enum TermKind {
    K1TreeCut,
    K2Boundary,
    K3IrOuter,
}

impl TermKind {
    pub fn index(self) -> usize {
        match self {
            TermKind::K1TreeCut => 0,
            TermKind::K2Boundary => 1,
            TermKind::K3IrOuter => 2,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            TermKind::K1TreeCut => "K1",
            TermKind::K2Boundary => "K2",
            TermKind::K3IrOuter => "K3",
        }
    }
}

/// Which term of the root a lowering belongs to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
pub enum TermLabel {
    Ordinary { index: u32 },
    IrOuter { correction: u32, term: u32, forest: u32 },
}

impl std::fmt::Display for TermLabel {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            TermLabel::Ordinary { index } => write!(f, "ordinary[{index}]"),
            TermLabel::IrOuter {
                correction,
                term,
                forest,
            } => write!(f, "ir_outer[corr={correction},term={term},forest={forest}]"),
        }
    }
}

/// What the lowering calls of one term did, summed (vakint `LowerStats`).
#[derive(Clone, Debug, Default, Serialize)]
pub struct LowerSummary {
    pub calls: u32,
    pub wall_s: f64,
    pub thread_cpu_s: f64,
    pub process_cpu_s: f64,
    pub remnant_s: f64,
    pub rows: usize,
    pub propagator_requests: usize,
    pub leaves: usize,
    pub remnant_leaves: usize,
    pub zero_leaves: usize,
    pub peak_rss_after_bytes: Option<u64>,
}

impl LowerSummary {
    fn add(&mut self, stats: &LowerStats) {
        self.calls += 1;
        self.wall_s += stats.resources.wall_seconds;
        self.thread_cpu_s += stats.resources.thread_cpu_seconds.unwrap_or(0.0);
        self.process_cpu_s += stats.resources.process_cpu_seconds.unwrap_or(0.0);
        self.remnant_s += stats.remnant_seconds;
        self.rows += stats.rows;
        self.propagator_requests += stats.propagator_requests;
        self.leaves += stats.accounting.leaves;
        self.remnant_leaves += stats.accounting.remnant;
        self.zero_leaves += stats.accounting.zero;
        self.peak_rss_after_bytes = self
            .peak_rss_after_bytes
            .max(stats.resources.peak_rss_after_bytes);
    }

    fn merge(&mut self, other: &LowerSummary) {
        self.calls += other.calls;
        self.wall_s += other.wall_s;
        self.thread_cpu_s += other.thread_cpu_s;
        self.process_cpu_s += other.process_cpu_s;
        self.remnant_s += other.remnant_s;
        self.rows += other.rows;
        self.propagator_requests += other.propagator_requests;
        self.leaves += other.leaves;
        self.remnant_leaves += other.remnant_leaves;
        self.zero_leaves += other.zero_leaves;
        self.peak_rss_after_bytes = self.peak_rss_after_bytes.max(other.peak_rss_after_bytes);
    }
}

/// One captured term of a root.
#[derive(Clone, Debug, Serialize)]
pub struct TermCapture {
    /// The integration id the term consumed (the same sequence as without
    /// the sink).
    pub integration_id: usize,
    pub kind: TermKind,
    pub term: TermLabel,
    pub loops: u32,
    /// `LoweredCapture::fingerprint` of the term's capture (canonical labels).
    pub fingerprint: String,
    pub size: CaptureSize,
    pub lower: LowerSummary,
}

/// Wall, CPU and memory of one root evaluation (R* + stages a, b, c) and
/// its vakint stage split (exclusive wall seconds, `vakint::timing`).
#[derive(Clone, Debug, Default, Serialize)]
pub struct RootStats {
    pub wall_s: f64,
    pub thread_cpu_s: Option<f64>,
    /// Sampled peak of the registered threads' live bytes during the root
    /// (vakint's counting allocator; `None` when it is not installed): a lower
    /// bound on the transient peak, absolute.
    pub live_peak_bytes: Option<i64>,
    /// This thread's live bytes when the root was claimed.
    pub live_baseline_bytes: Option<i64>,
    pub contraction_s: f64,
    pub lowering_s: f64,
    pub reduction_s: f64,
    pub finalization_s: f64,
    pub reduce_calls: u64,
    /// The staged lowering calls of the root's terms (subset of the above).
    pub lower: LowerSummary,
    /// Σ `LowerStats.remnant_seconds` of the K1 calls (the loop-free
    /// finalisations evaluated at stage c).
    pub k1_remnant_s: f64,
    /// Captured terms per kind (K1, K2, K3).
    pub captured: [u32; 3],
    /// Terms of kind I: zero-loop integrations and `Built::Zero` boundaries.
    pub immediate_terms: u32,
    pub built_zero: u32,
    /// Armed K1 terms whose integration made no lowering call (every vacuum
    /// term local, zero or scaleless).
    pub armed_empty: u32,
    /// The root's own ordinary remainders routed `boundary_not_admitted:
    /// one_loop_tree_cut` (the census site, counted under this root's slot).
    pub tree_cut_routes: u32,
    /// The root's ordinary one-loop terms armed as K1 (captured or armed
    /// empty). [`deliver`] requires `tree_cut_routes == k1_ordinary` (R16).
    pub k1_ordinary: u32,
    pub rows: usize,
}

/// One claimed (top-level) root.
#[derive(Clone, Debug)]
pub struct RootCapture {
    /// Claim order within the request (1, 2, …).
    pub ordinal: u32,
    /// The necklace term of `skeleton_counterterm` (0 without one).
    pub necklace: u32,
    pub graph: String,
    pub closure: RootClosure,
    /// The root's physical external `p(x0)` (vakint symbols) in the labels of
    /// the entry's graph, i.e. after the necklace relabelings of its necklace
    /// term are restored (H11, R13); [`canonical_external`] in `lowered`
    /// stands for it. Equal to `necklace_external` outside a necklace.
    pub external: Atom,
    /// The same external in the necklace graph's own labels (what the root
    /// was claimed with).
    pub necklace_external: Atom,
    /// What the entry returned: `−K` of the immediate part.
    pub immediate: Atom,
    /// Σ of the root's captured terms: canonical labels, sign +, pre-K.
    pub lowered: Option<LoweredCapture>,
    pub terms: Vec<TermCapture>,
    pub stats: RootStats,
}

/// Totals of a request.
#[derive(Clone, Debug, Default, Serialize)]
pub struct SinkStats {
    pub roots: u32,
    /// Necklace terms begun ([`begin_necklace`]) inside the request: every
    /// one claims one root per closure of the caller.
    pub necklace_terms: u32,
    /// Captured terms per kind (K1, K2, K3).
    pub calls: [u32; 3],
    pub rows: usize,
    pub lower_wall_s: f64,
    pub lower_thread_cpu_s: f64,
    pub lower_process_cpu_s: f64,
    pub k1_remnant_s: f64,
    pub built_zero: u32,
    pub immediate_terms: u32,
    pub armed_empty: u32,
    pub merge: MergeReport,
}

/// Every root claimed inside one [`capture_roots`].
#[derive(Clone, Debug, Default)]
pub struct Harvest {
    pub roots: Vec<RootCapture>,
    pub stats: SinkStats,
}

// ---------------------------------------------------------------- state

struct RequestState {
    request: SinkRequest,
    ordinal: u32,
    necklace: u32,
    /// Index into `roots` of the first root of the open necklace term.
    necklace_start: Option<usize>,
    /// A claimed root not yet delivered.
    root_open: bool,
    roots: Vec<RootCapture>,
    stats: SinkStats,
}

/// What [`RootSlot::armed`] installs for the lowering hooks.
struct ArmedTerm {
    kind: ArmKind,
    depth: i64,
    graph: String,
    term: TermLabel,
    origin: String,
    provenance: BTreeMap<String, String>,
    external: Atom,
    lowered: Option<LoweredCapture>,
    lower: LowerSummary,
    merge: MergeReport,
}

/// The kind an armed term expects at its lowering hooks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum ArmKind {
    /// A zero-loop term: no lowering may happen.
    Immediate,
    Term(TermKind),
}

thread_local! {
    static REQUEST: RefCell<Option<RequestState>> = const { RefCell::new(None) };
    static ARMED: RefCell<Option<ArmedTerm>> = const { RefCell::new(None) };
    static CLAIMING: Cell<bool> = const { Cell::new(false) };
}

/// Requests installed in this process (I4).
static REQUESTS_ACTIVE: AtomicUsize = AtomicUsize::new(0);
/// [`validate_environment`] passed in this process.
static VALIDATED: OnceLock<()> = OnceLock::new();

fn requested() -> bool {
    REQUEST.with(|slot| slot.try_borrow().map_or(true, |state| state.is_some()))
}

fn armed() -> bool {
    ARMED.with(|slot| slot.try_borrow().map_or(true, |term| term.is_some()))
}

/// Whether a request is installed on this thread.
pub fn request_installed() -> bool {
    requested()
}

// ---------------------------------------------------------------- start-up

/// The environment as data (tests pass their own; no `set_var`).
#[derive(Clone, Debug, Default)]
pub struct EnvSnapshot(pub BTreeMap<String, String>);

impl EnvSnapshot {
    pub fn current() -> Self {
        Self(std::env::vars().collect())
    }

    fn get(&self, name: &str) -> Option<&str> {
        self.0.get(name).map(|value| value.trim())
    }
}

/// One row of the start-up table: variable, the accepted values (`None` =
/// unset), where it is read.
const ENVIRONMENT: &[(&str, &[Option<&str>])] = &[
    ("GAMMALOOP_IR_HARD", &[Some("closed")]),
    ("GAMMALOOP_IR_OUTER", &[None]),
    ("GAMMALOOP_IR_QUOTIENT", &[None, Some("rstar")]),
    ("GAMMALOOP_REMAINDER_BOUNDARY", &[Some("1"), Some("on")]),
    ("GAMMALOOP_REMAINDER_BOUNDARY_STRICT", &[Some("1")]),
    ("GAMMALOOP_UNCONTRACTED_NUMERATOR", &[Some("off")]),
    ("GAMMALOOP_UV_STREAM", &[Some("off")]),
    ("GAMMALOOP_EDGE_CONTRACTION", &[Some("off")]),
    ("GAMMALOOP_RSTAR_TERMS", &[None, Some("all")]),
    ("GAMMALOOP_RSTAR_TOP_MASS_TERMS", &[None, Some("keep")]),
    ("GAMMALOOP_TOP_MASS_SPLIT", &[None, Some("0"), Some("off")]),
    ("GAMMALOOP_IR_HARD_DRYRUN", &[None]),
    ("GAMMALOOP_IR_HARD_KEYS", &[None]),
    ("GAMMALOOP_IR_HARD_CENSUS", &[None]),
    ("GAMMALOOP_IR_DIRAC_CLOSURE", &[Some("on")]),
    ("GAMMALOOP_ALGEBRA_LEGACY", &[None]),
    ("GAMMALOOP_ALGEBRA_CHECK", &[None]),
    ("PINT6_CLOSURE_DUMP", &[None]),
    ("PINT6_BOUNDARY_V1", &[None]),
    ("PINT6_BOUNDARY_VERIFY", &[None]),
    ("GAMMALOOP_BOUNDARY_CHECK_DUMP", &[None]),
    ("VAKINT_P_FOLD", &[Some("coefficient")]),
    ("VAKINT_LOWERING", &[None, Some("direct")]),
    ("VAKINT_P_FOLD_CHECK", &[None]),
    ("VAKINT_P_DIRECT_STRICT", &[Some("1")]),
    ("VAKINT_ALLOW_UNKNOWN_MASTER_COEFFICIENTS", &[None]),
];

/// Name words of a check, dump, legacy, comparison, census or recording
/// switch. Design §2.6: every such switch is refused at start-up, so beyond
/// the table any `VAKINT_*`, `GAMMALOOP_*` or `PINT6_*` variable whose name
/// has a word containing one of these is refused when it is set at all (any
/// value, also `0`; review-exact finding 4: `VAKINT_ALGEBRA_CHECK`,
/// `VAKINT_ALGEBRA_LEGACY`, `VAKINT_LOWERING_SUMCHECK`,
/// `VAKINT_SERIES_COMPARE`, the `*_DUMP*` and census switches were accepted).
pub const DIAGNOSTIC_WORDS: &[&str] = &[
    "CHECK", "DUMP", "LEGACY", "COMPARE", "VERIFY", "CENSUS", "DRYRUN", "PROBE", "RECORD",
    "REPLAY", "EXPERIMENT", "AUDIT", "WITNESS", "SNAPSHOT", "CAPTURE",
];

/// Whether `name` is a diagnostic switch of [`DIAGNOSTIC_WORDS`] (refused
/// whenever set unless the table accepts it).
pub fn is_diagnostic_switch(name: &str) -> bool {
    ["VAKINT_", "GAMMALOOP_", "PINT6_"]
        .iter()
        .any(|prefix| name.starts_with(prefix))
        && name
            .split('_')
            .any(|word| DIAGNOSTIC_WORDS.iter().any(|w| word.contains(w)))
}

/// The environment part of [`validate_environment`] (design §2.6): every
/// variable of the table at an accepted value, and no diagnostic switch
/// ([`is_diagnostic_switch`]) outside the table set; else an error naming it.
pub fn validate_env_snapshot(env: &EnvSnapshot) -> Result<()> {
    for (name, value) in &env.0 {
        if is_diagnostic_switch(name) && !ENVIRONMENT.iter().any(|(listed, _)| listed == name) {
            refuse!(
                "start-up: {name}=`{}` is refused under the sink (a check, dump, legacy, comparison or recording switch: unset it)",
                value.trim()
            );
        }
    }
    for (name, accepted) in ENVIRONMENT {
        let value = env.get(name);
        if !accepted.contains(&value) {
            let wanted = accepted
                .iter()
                .map(|v| v.map_or("unset".to_owned(), |v| format!("`{v}`")))
                .collect::<Vec<_>>()
                .join(" or ");
            refuse!(
                "start-up: {name}={} is refused under the sink (accepted: {wanted})",
                value.map_or("unset".to_owned(), |v| format!("`{v}`"))
            );
        }
    }
    Ok(())
}

/// Start-up refusals (design §2.6): the environment table, vakint's staged
/// preconditions, the stage header, no unknown master coefficients, no
/// checkpoints, no strict-split branch. Records success, which
/// [`capture_roots`] requires.
pub fn validate_environment(
    env: &EnvSnapshot,
    vakint: &Vakint,
    settings: &VakintSettings,
    uv: &UVgenerationSettings,
) -> Result<()> {
    validate_env_snapshot(env)?;
    vakint::stages::check_preconditions(settings)
        .map_err(|error| refusal(format!("start-up: vakint's staged preconditions: {error}")))?;
    StageHeader::of(vakint, settings)
        .map_err(|error| refusal(format!("start-up: vakint's stage header: {error}")))?;
    if settings.allow_unknown_master_coefficients {
        refuse!("start-up: unknown master coefficients are allowed in the vakint settings");
    }
    if settings.p_checkpoint_dir.is_some() {
        refuse!("start-up: vakint p checkpoints are configured (p_checkpoint_dir)");
    }
    if settings.verify_numerator_identification
        || uv.vakint.true_settings().verify_numerator_identification
    {
        refuse!("start-up: the strict-split branch (verify_numerator_identification) is on");
    }
    let _ = VALIDATED.set(());
    Ok(())
}

/// Tests: as if [`validate_environment`] had passed.
#[cfg(test)]
pub(super) fn mark_validated_for_tests() {
    let _ = VALIDATED.set(());
}

// ---------------------------------------------------------------- requests

struct Active;

impl Active {
    fn enter() -> Self {
        REQUESTS_ACTIVE.fetch_add(1, Ordering::SeqCst);
        Active
    }
}

impl Drop for Active {
    fn drop(&mut self) {
        REQUESTS_ACTIVE.fetch_sub(1, Ordering::SeqCst);
    }
}

/// Run `f` with `request` installed on this thread; returns `f`'s value and
/// every root claimed inside. Errors: [`validate_environment`] not passed;
/// outside `strict::in_strict_scope` (U7); a K3 route other than `Refused`
/// (S3a); a request already installed or a term armed; any sink error
/// raised inside `f`; a root claimed and not delivered.
pub fn capture_roots<T>(request: SinkRequest, f: impl FnOnce() -> Result<T>) -> Result<(T, Harvest)> {
    if VALIDATED.get().is_none() {
        refuse!(
            "capture_roots({}) before validate_environment passed in this process",
            request.label
        );
    }
    if !super::strict::strict() {
        refuse!("capture_roots({}) outside the strict scope", request.label);
    }
    if request.ir_outer_multi_loop != IrOuterRoute::Refused {
        refuse!(
            "capture_roots({}): IR outer route {:?} is not implemented (S3a refuses K3)",
            request.label,
            request.ir_outer_multi_loop
        );
    }
    if request.depth < 1 {
        refuse!("capture_roots({}): depth {} < 1", request.label, request.depth);
    }
    if requested() {
        refuse!("capture_roots({}): a request is already installed on this thread", request.label);
    }
    if armed() {
        refuse!("capture_roots({}) inside a terminal lowering", request.label);
    }
    let _active = Active::enter();
    let scope = super::ScopedSlot::enter(
        &REQUEST,
        RequestState {
            request,
            ordinal: 0,
            necklace: 0,
            necklace_start: None,
            root_open: false,
            roots: Vec::new(),
            stats: SinkStats::default(),
        },
    );
    let result = f();
    let state = scope
        .exit()
        .ok_or_else(|| refusal("the request state vanished".to_owned()))?;
    let value = result?;
    if state.root_open {
        refuse!("{}: a root was claimed and never delivered", state.request.label);
    }
    Ok((
        value,
        Harvest {
            roots: state.roots,
            stats: state.stats,
        },
    ))
}

// ---------------------------------------------------------------- guards

/// I2 (H9): an error when a term is armed (the site must not run inside a
/// terminal lowering).
pub(crate) fn refuse_if_armed(site: &'static str) -> Result<()> {
    if !armed() {
        return Ok(());
    }
    let (graph, term) = ARMED.with(|slot| {
        slot.try_borrow()
            .ok()
            .and_then(|term| term.as_ref().map(|t| (t.graph.clone(), t.term.to_string())))
            .unwrap_or_else(|| ("?".into(), "?".into()))
    });
    refuse!("graph {graph} term {term}: `{site}` reached inside a terminal lowering (R5)")
}

/// I3 (H10): an error when a request is installed (rows run outside
/// `capture_roots`).
pub(super) fn refuse_if_requested(site: &'static str) -> Result<()> {
    if !requested() {
        return Ok(());
    }
    let label = REQUEST.with(|slot| {
        slot.try_borrow()
            .ok()
            .and_then(|state| state.as_ref().map(|s| s.request.label.clone()))
            .unwrap_or_else(|| "?".into())
    });
    refuse!("request {label}: the row entry `{site}` is refused while a capture request is installed (R8)")
}

/// H2 (I1 + I2): the first statement of every `Evaluation` construction.
pub(super) fn check_construction(root_boundary_is_none: bool, graph: &str) -> Result<()> {
    if armed() {
        refuse!("graph {graph}: an evaluation constructed inside a terminal lowering (R6)");
    }
    if root_boundary_is_none && requested() {
        if CLAIMING.with(|claiming| claiming.replace(false)) {
            return Ok(());
        }
        refuse!(
            "graph {graph}: a top-level evaluation constructed under a capture request other than the claimed root (R7)"
        );
    }
    Ok(())
}

/// RAII: the claimed root's own constructor may pass I1 once.
pub(super) struct Claiming;

impl Claiming {
    pub(super) fn enter() -> Self {
        CLAIMING.with(|claiming| claiming.set(true));
        Claiming
    }
}

impl Drop for Claiming {
    fn drop(&mut self) {
        CLAIMING.with(|claiming| claiming.set(false));
    }
}

// ---------------------------------------------------------------- roots

/// The memory sampler of a root (vakint's counting allocator).
struct LiveSampler {
    stop: Arc<AtomicBool>,
    peak: Arc<AtomicI64>,
    handle: Option<std::thread::JoinHandle<()>>,
}

impl LiveSampler {
    fn start() -> Option<Self> {
        if !vakint::alloc_account::counting_installed() {
            return None;
        }
        let stop = Arc::new(AtomicBool::new(false));
        let peak = Arc::new(AtomicI64::new(i64::MIN));
        let (s, p) = (stop.clone(), peak.clone());
        let handle = std::thread::Builder::new()
            .name("sink-live-sampler".into())
            .spawn(move || {
                while !s.load(Ordering::Relaxed) {
                    p.fetch_max(vakint::alloc_account::max_other_live_bytes(), Ordering::Relaxed);
                    std::thread::park_timeout(std::time::Duration::from_millis(20));
                }
                p.fetch_max(vakint::alloc_account::max_other_live_bytes(), Ordering::Relaxed);
            })
            .ok()?;
        Some(Self {
            stop,
            peak,
            handle: Some(handle),
        })
    }

    fn finish(mut self) -> i64 {
        self.halt();
        self.peak.load(Ordering::Relaxed)
    }

    fn halt(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
        if let Some(handle) = self.handle.take() {
            handle.thread().unpark();
            let _ = handle.join();
        }
    }
}

impl Drop for LiveSampler {
    fn drop(&mut self) {
        self.halt();
    }
}

struct RootClock {
    started: Instant,
    cpu0: Option<u64>,
    timing: vakint::timing::Snapshot,
    live0: Option<i64>,
    sampler: Option<LiveSampler>,
}

impl RootClock {
    fn start() -> Self {
        Self {
            live0: vakint::alloc_account::current_live_bytes(),
            sampler: LiveSampler::start(),
            started: Instant::now(),
            cpu0: vakint::timing::thread_cpu_ns(),
            timing: vakint::timing::Snapshot::now(),
        }
    }

    fn finish(self, stats: &mut RootStats) {
        use vakint::timing::Stage;
        stats.wall_s = self.started.elapsed().as_secs_f64();
        stats.thread_cpu_s = match (self.cpu0, vakint::timing::thread_cpu_ns()) {
            (Some(before), Some(after)) => Some(after.saturating_sub(before) as f64 * 1e-9),
            _ => None,
        };
        let delta = self.timing.elapsed();
        let wall = |stage| delta.stage(stage).wall_ns as f64 * 1e-9;
        stats.contraction_s = wall(Stage::Contraction);
        stats.lowering_s = wall(Stage::Lowering);
        stats.reduction_s = wall(Stage::Reduction);
        stats.finalization_s = wall(Stage::Finalization);
        stats.reduce_calls = delta.reduce_calls;
        stats.live_baseline_bytes = self.live0;
        stats.live_peak_bytes = self.sampler.map(LiveSampler::finish);
    }
}

/// The terminal slot of a claimed root's evaluation (H1).
pub(super) struct RootSlot {
    ordinal: u32,
    necklace: u32,
    graph: String,
    closure: RootClosure,
    external: Atom,
    depth: i64,
    label: String,
    provenance: BTreeMap<String, String>,
    lowered: Option<LoweredCapture>,
    terms: Vec<TermCapture>,
    stats: RootStats,
    merge: MergeReport,
    clock: Option<RootClock>,
}

/// H3: claim the top-level root `graph` closed by `closure` on the external
/// edge `external`; `None` without a request on this thread.
pub(super) fn claim(graph: &str, closure: RootClosure, external: EdgeIndex) -> Result<Option<RootSlot>> {
    if !requested() {
        if REQUESTS_ACTIVE.load(Ordering::SeqCst) > 0 {
            refuse!(
                "graph {graph}: a top-level root evaluated on a thread without a request while a capture request is installed in this process (R9)"
            );
        }
        return Ok(None);
    }
    if armed() {
        refuse!("graph {graph}: a root claimed inside a terminal lowering (R6)");
    }
    REQUEST.with(|slot| {
        let mut state = slot.borrow_mut();
        let state = state.as_mut().expect("requested");
        if state.root_open {
            refuse!(
                "graph {graph}: a second top-level root entered while root {} of {} is open (R7)",
                state.ordinal,
                state.request.label
            );
        }
        state.ordinal += 1;
        state.root_open = true;
        let mut provenance = state.request.provenance.clone();
        provenance.insert("sink_request".into(), state.request.label.clone());
        provenance.insert("sink_semantics".into(), SINK_SEMANTICS.into());
        Ok(Some(RootSlot {
            ordinal: state.ordinal,
            necklace: state.necklace,
            graph: graph.to_owned(),
            closure,
            external: external_atom(external),
            depth: state.request.depth,
            label: format!("{}/r{}", state.request.label, state.ordinal),
            provenance,
            lowered: None,
            terms: Vec::new(),
            stats: RootStats::default(),
            merge: MergeReport::default(),
            clock: Some(RootClock::start()),
        }))
    })
}

/// H3: deliver a claimed root with the value its entry returned (`−K` of
/// the immediate part).
pub(super) fn deliver(mut slot: RootSlot, immediate: &Atom) -> Result<()> {
    if let Some(clock) = slot.clock.take() {
        clock.finish(&mut slot.stats);
    }
    // R16 (review-scope finding 1): every one-loop ordinary remainder of the
    // root that took the tree-cut route was armed as K1, and nothing else
    // was (the census counts children's tree cuts as well, so this is the
    // per-root form of "K1 against the census").
    if slot.stats.tree_cut_routes != slot.stats.k1_ordinary {
        refuse!(
            "graph {}: {} one-loop tree-cut routes but {} ordinary K1 terms armed (R16)",
            slot.graph,
            slot.stats.tree_cut_routes,
            slot.stats.k1_ordinary
        );
    }
    slot.stats.rows = slot.lowered.as_ref().map_or(0, |capture| capture.size().rows);
    REQUEST.with(|cell| {
        let mut state = cell.borrow_mut();
        let Some(state) = state.as_mut() else {
            refuse!("graph {}: a root delivered without a request", slot.graph);
        };
        let stats = &mut state.stats;
        stats.roots += 1;
        for (total, count) in stats.calls.iter_mut().zip(slot.stats.captured) {
            *total += count;
        }
        stats.rows += slot.stats.rows;
        stats.lower_wall_s += slot.stats.lower.wall_s;
        stats.lower_thread_cpu_s += slot.stats.lower.thread_cpu_s;
        stats.lower_process_cpu_s += slot.stats.lower.process_cpu_s;
        stats.k1_remnant_s += slot.stats.k1_remnant_s;
        stats.built_zero += slot.stats.built_zero;
        stats.immediate_terms += slot.stats.immediate_terms;
        stats.armed_empty += slot.stats.armed_empty;
        add_merge(&mut stats.merge, &slot.merge);
        state.root_open = false;
        state.roots.push(RootCapture {
            ordinal: slot.ordinal,
            necklace: slot.necklace,
            graph: slot.graph,
            closure: slot.closure,
            necklace_external: slot.external.clone(),
            external: slot.external,
            immediate: immediate.clone(),
            lowered: slot.lowered,
            terms: slot.terms,
            stats: slot.stats,
        });
        Ok(())
    })
}

fn add_merge(total: &mut MergeReport, step: &MergeReport) {
    total.rows_in += step.rows_in;
    total.rows_out += step.rows_out;
    total.cancelled += step.cancelled;
    total.depth_lowered += step.depth_lowered;
    total.contexts_only_left += step.contexts_only_left;
    total.contexts_only_right += step.contexts_only_right;
}

/// Absorb `capture` into `into` (R12: no depth may be lowered).
fn absorb_into(
    into: &mut Option<LoweredCapture>,
    capture: LoweredCapture,
    merge: &mut MergeReport,
    who: &str,
) -> Result<()> {
    match into {
        None => *into = Some(capture),
        Some(present) => {
            let report = present
                .absorb(capture)
                .map_err(|error| refusal(format!("{who}: absorb: {error}")))?;
            if report.depth_lowered != 0 {
                refuse!(
                    "{who}: {} context(s) merged at different depths (R12, rule D)",
                    report.depth_lowered
                );
            }
            add_merge(merge, &report);
        }
    }
    Ok(())
}

impl RootSlot {
    /// The arming kind of a term reaching `Evaluation::integrate` (H7).
    pub(super) fn kind_for(&self, term: Option<TermLabel>, loops: usize) -> Result<ArmKind> {
        let Some(term) = term else {
            refuse!(
                "graph {}: an outer integration without a term label reached the root's integrate (R4)",
                self.graph
            );
        };
        if loops == 0 {
            return Ok(ArmKind::Immediate);
        }
        match (term, loops) {
            (_, 1) => Ok(ArmKind::Term(TermKind::K1TreeCut)),
            (TermLabel::IrOuter { .. }, _) => refuse!(
                "graph {} term {term}: an IR outer integration whose hard part has {loops} loops (K3) is refused: its route is the owners' question Q2 (a boundary built from the closed integrand), not implemented in S3a (R4)",
                self.graph
            ),
            (TermLabel::Ordinary { .. }, _) => refuse!(
                "graph {} term {term}: an ordinary remainder of {loops} loops reached the single-mass route instead of its boundary (R4)",
                self.graph
            ),
        }
    }

    fn origin(&self, id: usize, kind: TermKind) -> String {
        format!("{}/id{id}/{}", self.label, kind.as_str())
    }

    fn push_term(
        &mut self,
        id: usize,
        kind: TermKind,
        term: TermLabel,
        loops: usize,
        capture: LoweredCapture,
        lower: LowerSummary,
    ) -> Result<()> {
        let fingerprint = capture.fingerprint();
        let size = capture.size();
        self.stats.captured[kind.index()] += 1;
        self.stats.lower.merge(&lower);
        if kind == TermKind::K1TreeCut {
            self.stats.k1_remnant_s += lower.remnant_s;
        }
        let who = format!("graph {} term {term}", self.graph);
        absorb_into(&mut self.lowered, capture, &mut self.merge, &who)?;
        self.terms.push(TermCapture {
            integration_id: id,
            kind,
            term,
            loops: loops as u32,
            fingerprint,
            size,
            lower,
        });
        Ok(())
    }

    /// The census route `boundary_not_admitted:one_loop_tree_cut` of one of
    /// this root's own ordinary remainders (R16).
    pub(super) fn note_tree_cut_route(&mut self) {
        self.stats.tree_cut_routes += 1;
    }

    /// `Built::Zero` of a root boundary (kind I, no vakint call).
    pub(super) fn note_built_zero(&mut self) {
        self.stats.built_zero += 1;
        self.stats.immediate_terms += 1;
    }

    /// The boundary kind check of H6: an ordinary remainder of ≥ 2 loops.
    pub(super) fn check_boundary_term(&self, term: Option<TermLabel>, loops: usize) -> Result<TermLabel> {
        match term {
            Some(term @ TermLabel::Ordinary { .. }) if loops >= 2 => Ok(term),
            Some(term) => refuse!(
                "graph {} term {term}: a {loops}-loop term reached the root boundary; only ordinary remainders of >= 2 loops (K2) take it (R4)",
                self.graph
            ),
            None => refuse!(
                "graph {}: a boundary without a term label (R4)",
                self.graph
            ),
        }
    }

    /// H6: lower the built boundary of a K2 term at depth D (rule D).
    #[allow(clippy::too_many_arguments)]
    pub(super) fn lower_boundary(
        &mut self,
        boundary: &RemainderBoundary,
        vakint: &Vakint,
        settings: &VakintSettings,
        options: BoundaryOptions,
        id: usize,
        loops: usize,
        term: TermLabel,
    ) -> Result<()> {
        if loops as i64 > self.depth {
            refuse!(
                "graph {} term {term}: {loops} loops exceed the request depth {} (R12)",
                self.graph,
                self.depth
            );
        }
        let kind = TermKind::K2Boundary;
        let mut lower = LowerOptions::default();
        lower.remnant = RemnantPolicy::capture_only();
        lower.origin = self.origin(id, kind);
        lower.provenance = self.provenance.clone();
        let settings = settings_at(settings, self.depth);
        let (capture, stats) = boundary
            .lower_staged(vakint, &settings, options, &lower)
            .map_err(|error| {
                refusal(format!(
                    "graph {} term {term} (K2): the staged boundary lowering failed (R1/R3): {error}",
                    self.graph
                ))
            })?;
        let what = format!("graph {} term {term} (K2)", self.graph);
        let capture = take_call(kind, &self.external, &settings, capture, &stats, &what)?;
        let mut summary = LowerSummary::default();
        summary.add(&stats);
        self.push_term(id, kind, term, loops, capture, summary)
    }

    /// H7: run `f` (the root's outer integration of one term) armed with
    /// `kind`; its lowering hooks capture into this root.
    pub(super) fn armed<R>(
        &mut self,
        id: usize,
        loops: usize,
        term: Option<TermLabel>,
        kind: ArmKind,
        f: impl FnOnce() -> Result<R>,
    ) -> Result<R> {
        if armed() {
            refuse!("graph {}: a term armed inside an armed term", self.graph);
        }
        if loops as i64 > self.depth {
            refuse!(
                "graph {}: {loops} loops exceed the request depth {} (R12)",
                self.graph,
                self.depth
            );
        }
        let label = term.expect("kind_for requires a label");
        let origin = match kind {
            ArmKind::Term(kind) => self.origin(id, kind),
            ArmKind::Immediate => format!("{}/id{id}/I", self.label),
        };
        let scope = super::ScopedSlot::enter(
            &ARMED,
            ArmedTerm {
                kind,
                depth: self.depth,
                graph: self.graph.clone(),
                term: label,
                origin,
                provenance: self.provenance.clone(),
                external: self.external.clone(),
                lowered: None,
                lower: LowerSummary::default(),
                merge: MergeReport::default(),
            },
        );
        let result = f();
        let armed = scope
            .exit()
            .ok_or_else(|| refusal(format!("graph {}: the armed term vanished", self.graph)))?;
        let value = result?;
        add_merge(&mut self.merge, &armed.merge);
        if kind == ArmKind::Term(TermKind::K1TreeCut) && matches!(label, TermLabel::Ordinary { .. }) {
            self.stats.k1_ordinary += 1;
        }
        match (kind, armed.lowered) {
            (ArmKind::Immediate, None) => self.stats.immediate_terms += 1,
            (ArmKind::Immediate, Some(_)) => refuse!(
                "graph {} term {label}: a zero-loop term produced a lowering",
                self.graph
            ),
            (ArmKind::Term(_), None) => self.stats.armed_empty += 1,
            (ArmKind::Term(kind), Some(capture)) => {
                self.push_term(id, kind, label, loops, capture, armed.lower)?
            }
        }
        Ok(value)
    }
}

/// `settings` with `number_of_terms_in_epsilon_expansion = depth`.
fn settings_at(settings: &VakintSettings, depth: i64) -> VakintSettings {
    let mut settings = settings.clone();
    settings.number_of_terms_in_epsilon_expansion = depth;
    settings
}

/// H8a (`flush_closures`): when a K1 term is armed, lower each closure on
/// its own (one input per staged call, `Remnant(Local)` allowed) into the
/// armed term and return `true` (the caller adds nothing); `false` when no
/// term is armed (today's evaluation).
pub(super) fn lower_closures_if_armed(
    vakint: &Vakint,
    settings: &VakintSettings,
    closures: &[(MassiveClosure, Atom)],
) -> Result<bool> {
    if !armed() {
        return Ok(false);
    }
    let (kind, depth, graph, term, origin, provenance, external) = ARMED.with(|slot| {
        let slot = slot.borrow();
        let armed = slot.as_ref().expect("armed");
        (
            armed.kind,
            armed.depth,
            armed.graph.clone(),
            armed.term,
            armed.origin.clone(),
            armed.provenance.clone(),
            armed.external.clone(),
        )
    });
    if kind != ArmKind::Term(TermKind::K1TreeCut) {
        refuse!(
            "graph {graph} term {term}: {} closure input(s) reached flush_closures under kind {kind:?}; only K1 is captured there (R4)",
            closures.len()
        );
    }
    let settings = settings_at(settings, depth);
    for (index, input) in closures.iter().enumerate() {
        if input.1.contains_symbol(S.topo) {
            refuse!(
                "graph {graph} term {term}: a K1 closure input with a topo factor (a loop left after the cut) reached flush_closures (R15)"
            );
        }
        let mut lower = LowerOptions::default();
        lower.remnant = RemnantPolicy::capture_only().allowing(RemnantReason::Local);
        lower.origin = format!("{origin}/c{index}");
        lower.provenance = provenance.clone();
        let (capture, stats) = MassiveClosure::lower_batch_staged(
            vakint,
            &settings,
            std::slice::from_ref(input),
            &lower,
        )
        .map_err(|error| {
            refusal(format!(
                "graph {graph} term {term} (K1): the staged closure lowering failed (R1): {error}"
            ))
        })?;
        let what = format!("graph {graph} term {term} (K1)");
        let capture = take_call(TermKind::K1TreeCut, &external, &settings, capture, &stats, &what)?;
        ARMED.with(|slot| -> Result<()> {
            let mut slot = slot.borrow_mut();
            let armed = slot.as_mut().expect("armed");
            armed.lower.add(&stats);
            let ArmedTerm {
                lowered, merge, ..
            } = armed;
            absorb_into(lowered, capture, merge, &what)
        })?;
    }
    Ok(true)
}

/// `take_term` of the design (§2.1), steps 1–3, for one staged call:
/// accounting, canonical labels, the spectator / context / remnant check.
fn take_call(
    kind: TermKind,
    external: &Atom,
    settings: &VakintSettings,
    mut capture: LoweredCapture,
    stats: &LowerStats,
    what: &str,
) -> Result<LoweredCapture> {
    // 1. Accounting (R2).
    let accounting = &stats.accounting;
    if accounting.via_ordinary != 0 {
        refuse!(
            "{what}: {} leaf/leaves went through the ordinary path after a direct-reader decline (R2)",
            accounting.via_ordinary
        );
    }
    let remnant = capture.remnant();
    match kind {
        TermKind::K1TreeCut => {
            if capture.rows().next().is_some() {
                refuse!("{what}: a tree-cut closure produced rows (R2)");
            }
            if let Some(reason) = remnant
                .counts
                .keys()
                .chain(stats.remnant_counts.keys())
                .find(|reason| **reason != RemnantReason::Local)
            {
                refuse!("{what}: a remnant of reason {reason:?}, only Local is admitted for K1 (R2)");
            }
        }
        TermKind::K2Boundary | TermKind::K3IrOuter => {
            if accounting.remnant != 0 || !remnant.value.is_zero() || !remnant.counts.is_empty() {
                refuse!(
                    "{what}: {} remnant leaf/leaves (reasons {:?}); a {} term captures rows only (R2)",
                    accounting.remnant,
                    remnant.counts.keys().collect::<Vec<_>>(),
                    kind.as_str()
                );
            }
        }
    }
    if let Some(order) = remnant.exact_through
        && order < -1
    {
        refuse!("{what}: the remnant is exact only through eps^{order} (< -1) (R2)");
    }
    if let Some(bound) = capture.exact_through_bound()
        && bound < -1
    {
        refuse!("{what}: the capture is exact only through eps^{bound} (< -1) (R12)");
    }
    // 2. Canonical labels (R11): the external, then the one closing head.
    let heads = capture
        .rows()
        .map(|row| row.context.head.clone())
        .collect::<BTreeSet<_>>();
    if heads.len() > 1 {
        refuse!("{what}: {} closing heads in one call's capture", heads.len());
    }
    capture
        .rename_head(external, &canonical_external())
        .map_err(|error| refusal(format!("{what}: rename of the external {external}: {error} (R11)")))?;
    if let Some(head) = heads.into_iter().next() {
        if head == *external {
            refuse!("{what}: the closing head {head} is the root's external (R11)");
        }
        capture
            .rename_head(&head, &canonical_head())
            .map_err(|error| refusal(format!("{what}: rename of the head {head}: {error} (R11)")))?;
    }
    // 3. Spectators, contexts, remnant summands (R10).
    let epsilon = vakint_parse!(&settings.epsilon_symbol)
        .map_err(|error| refusal(format!("{what}: the epsilon symbol: {error}")))?
        .get_symbol()
        .ok_or_else(|| refusal(format!("{what}: vakint's epsilon is not a symbol")))?;
    let mut spectators = BTreeSet::new();
    let mut contexts = BTreeSet::new();
    for row in capture.rows() {
        spectators.insert(row.spectator.clone());
        contexts.insert(row.context.head.clone());
        if let vakint::stages::Finalizer::Closure {
            momentum,
            mass_squared,
            ..
        } = &row.context.finalizer
        {
            contexts.insert(momentum.clone());
            contexts.insert(mass_squared.clone());
        }
    }
    for atom in &spectators {
        check_atom(atom, epsilon, false, what, "spectator")?;
    }
    for atom in &contexts {
        check_atom(atom, epsilon, false, what, "context atom")?;
    }
    let value = capture.remnant().value.expand();
    let summands = match value.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
        _ if value.is_zero() => Vec::new(),
        _ => vec![value.clone()],
    };
    for summand in &summands {
        check_atom(summand, epsilon, true, what, "remnant summand")?;
    }
    Ok(capture)
}

/// R10 on one atom: a closed dot scalar, no scalar `dim`, no ε (unless
/// `allow_epsilon`), no UNKNOWN coefficient, no `k(·)`, no `p(·)` other than
/// the canonical head and external.
fn check_atom(atom: &Atom, epsilon: Symbol, allow_epsilon: bool, what: &str, role: &str) -> Result<()> {
    let shown = || {
        let text = atom.to_canonical_string();
        if text.len() > 400 {
            format!("{}…", &text[..400])
        } else {
            text
        }
    };
    if !super::closed_dot_scalar(atom.as_view()) {
        refuse!("{what}: the {role} {} is not a closed dot scalar (R10)", shown());
    }
    if Integrated::dimensionally_regularized(atom) != *atom {
        refuse!("{what}: the {role} {} carries a scalar dim (R10)", shown());
    }
    if !allow_epsilon && atom.contains_symbol(epsilon) {
        refuse!("{what}: the {role} {} carries epsilon (R10)", shown());
    }
    if atom.contains_symbol(vakint::truncation_guard::unknown_coefficient_symbol()) {
        refuse!("{what}: the {role} {} carries an UNKNOWN master coefficient (R10)", shown());
    }
    let head = canonical_head();
    let external = canonical_external();
    let mut bad = None;
    atom.visitor(&mut |view| {
        if bad.is_some() {
            return false;
        }
        if let AtomView::Fun(function) = view {
            let symbol = function.get_symbol();
            if symbol == S.k {
                bad = Some(view.to_owned());
                return false;
            }
            if symbol == S.p {
                // `p(i)` or `p(i, payload)`: the label `i` must be H or E.
                let label = function.iter().next().map(|first| function!(S.p, first.to_owned()));
                if label.as_ref() != Some(&head) && label.as_ref() != Some(&external) {
                    bad = Some(view.to_owned());
                }
                return false;
            }
        }
        true
    });
    if let Some(bad) = bad {
        refuse!("{what}: the {role} {} carries {bad}, a momentum other than the canonical head and external (R10)", shown());
    }
    Ok(())
}

// ---------------------------------------------------------------- necklaces

/// H11: the necklace term `index` of `skeleton_counterterm` begins.
pub(super) fn begin_necklace(index: usize) {
    if !requested() {
        return;
    }
    REQUEST.with(|slot| {
        if let Some(state) = slot.borrow_mut().as_mut() {
            state.necklace = index as u32;
            state.necklace_start = Some(state.roots.len());
            state.stats.necklace_terms += 1;
        }
    });
}

/// H11 (R13): the relabelings of the necklace term restore the skeleton's
/// notation on its value (`restore` maps a GammaLoop atom in the necklace
/// graph's owners to the entry graph's). On every root delivered since
/// [`begin_necklace`]:
/// - the root's external `p(x0)` is restored: `restore(Q(x0))` must be a
///   single momentum `Q(y0)`, and the root's [`RootCapture::external`]
///   becomes `p(y0)`, so that the caller's `E -> external` rename of the
///   rebuilt terminal part uses the same labels as the (restored) immediate
///   part (review-scope finding 2);
/// - the relabelings must be the identity on the captured atoms (a capture
///   carries canonical labels and vakint symbols only; a GammaLoop owner in
///   it would be moved here).
pub(super) fn end_necklace(restore: impl Fn(&Atom) -> Result<Atom>) -> Result<()> {
    if !requested() {
        return Ok(());
    }
    let (label, start, externals, atoms) =
        REQUEST.with(|slot| -> Result<(String, usize, Vec<Atom>, Vec<Atom>)> {
            let mut slot = slot.borrow_mut();
            let state = slot.as_mut().expect("requested");
            let start = state.necklace_start.take().ok_or_else(|| {
                refusal(format!("{}: end_necklace without begin_necklace", state.request.label))
            })?;
            let mut atoms = BTreeSet::new();
            let mut externals = Vec::new();
            for root in &state.roots[start..] {
                externals.push(root.necklace_external.clone());
                let Some(capture) = &root.lowered else {
                    continue;
                };
                for row in capture.rows() {
                    atoms.insert(row.spectator.clone());
                    atoms.insert(row.context.head.clone());
                }
                atoms.insert(capture.remnant().value.clone());
            }
            Ok((state.request.label.clone(), start, externals, atoms.into_iter().collect()))
        })?;
    let mut restored_externals = Vec::with_capacity(externals.len());
    for external in &externals {
        let edge = external_edge(external).ok_or_else(|| {
            refusal(format!("{label}: the root external {external} is not p(<edge>) (R13)"))
        })?;
        let gl = function!(crate::utils::GS.emr_mom, edge);
        let restored = restore(&gl).map_err(|error| {
            refusal(format!(
                "{label}: the necklace relabeling cannot restore the root external {gl}: {error} (R13)"
            ))
        })?;
        let target = match restored.as_view() {
            AtomView::Fun(f) if f.get_symbol() == crate::utils::GS.emr_mom && f.get_nargs() == 1 => {
                i64::try_from(f.iter().next().expect("one argument")).ok()
            }
            _ => None,
        };
        let Some(target) = target else {
            refuse!("{label}: the necklace relabeling maps the root external {gl} to {restored}, not a single momentum (R13)");
        };
        restored_externals.push(function!(S.p, target));
    }
    for atom in atoms {
        let restored = restore(&atom)?;
        if restored != atom {
            refuse!(
                "{label}: a necklace relabeling changes the captured atom {atom} into {restored} (R13)"
            );
        }
    }
    REQUEST.with(|slot| {
        let mut slot = slot.borrow_mut();
        let state = slot.as_mut().expect("requested");
        for (root, external) in state.roots[start..].iter_mut().zip(restored_externals) {
            root.external = external;
        }
    });
    Ok(())
}

/// `x` of a vakint `p(x)` with an integer label.
fn external_edge(external: &Atom) -> Option<i64> {
    match external.as_view() {
        AtomView::Fun(f) if f.get_symbol() == S.p && f.get_nargs() == 1 => {
            i64::try_from(f.iter().next()?).ok()
        }
        _ => None,
    }
}

// ---------------------------------------------------------------- values

/// The terminal value of a captured (finalised) series `value`, as the root
/// would have added it: `−K[finish_tensor(value)]` with GammaLoop's pole
/// projection (`d = 4 − 2ε`, `series(ε, 0, −1)`), `epsilon` vakint's ε.
pub fn terminal_counterterm(value: &Atom, epsilon: Symbol) -> Result<Atom> {
    let finished = super::expression::RStarIntegrand::finish_tensor(value.clone(), 0)?;
    let regulated =
        Integrated::regulated_for_expansion_in(&finished, epsilon, "sink_terminal_poles")?;
    Ok(-regulated.series(epsilon, 0, -1)?.to_atom().expand())
}

#[cfg(test)]
pub(super) fn test_state() -> (bool, bool, usize) {
    (requested(), armed(), REQUESTS_ACTIVE.load(Ordering::SeqCst))
}

/// Tests: run `f` with a synthetic armed term of `kind` (no root).
#[cfg(test)]
pub(super) fn with_armed_for_tests<R>(kind: ArmKind, external: Atom, depth: i64, f: impl FnOnce() -> R) -> (R, Option<LoweredCapture>) {
    let scope = super::ScopedSlot::enter(
        &ARMED,
        ArmedTerm {
            kind,
            depth,
            graph: "test".into(),
            term: TermLabel::Ordinary { index: 0 },
            origin: "test".into(),
            provenance: BTreeMap::new(),
            external,
            lowered: None,
            lower: LowerSummary::default(),
            merge: MergeReport::default(),
        },
    );
    let value = f();
    let armed = scope.exit();
    (value, armed.and_then(|a| a.lowered))
}

/// Tests: [`take_call`].
#[cfg(test)]
pub(super) fn take_call_for_tests(
    kind: TermKind,
    external: &Atom,
    settings: &VakintSettings,
    capture: LoweredCapture,
    stats: &LowerStats,
) -> Result<LoweredCapture> {
    take_call(kind, external, settings, capture, stats, "test")
}

/// Tests: a request with one necklace term whose single root (external
/// `p(edge)`, nothing captured) is delivered, then [`end_necklace`] with
/// `restore`; returns the harvest.
#[cfg(test)]
pub(super) fn necklace_for_tests(
    edge: usize,
    restore: impl Fn(&Atom) -> Result<Atom>,
) -> Result<Harvest> {
    let ((), harvest) = capture_roots(
        SinkRequest {
            label: "test/necklace".into(),
            depth: 1,
            provenance: BTreeMap::new(),
            ir_outer_multi_loop: IrOuterRoute::Refused,
        },
        || {
            begin_necklace(1);
            let slot = claim("test", RootClosure::Metric, EdgeIndex::from(edge))?
                .ok_or_else(|| eyre::eyre!("no slot"))?;
            deliver(slot, &Atom::Zero)?;
            end_necklace(restore)
        },
    )?;
    Ok(harvest)
}

/// Tests: [`check_atom`].
#[cfg(test)]
pub(super) fn check_atom_for_tests(atom: &Atom, epsilon: Symbol, allow_epsilon: bool) -> Result<()> {
    check_atom(atom, epsilon, allow_epsilon, "test", "atom")
}
