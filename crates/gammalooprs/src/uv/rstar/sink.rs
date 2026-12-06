//! The terminal sink: the terminal integrations of a TOP-LEVEL root are
//! captured after vakint's lowering (stage c) instead of being reduced at
//! once, so that the captures of many graphs can be merged into buckets and
//! each bucket reduced once (stages d and e, the caller's business).
//!
//! The capture point (lane-sink cp, on the factorised pipeline): a claimed
//! root's ordinary remainders are captured where their record is handed to
//! vakint (`uncontracted::attempt` -> [`capture_record`]: vakint's staged
//! factorised entry contracts (stage a), tensor-reduces (b) and lowers (c)),
//! with one validity certificate per record. Kinds: **K1** a one-loop root
//! record (a loop-free cut: a `Local` remnant), **K2** a root record of two
//! or more loops (rows); **K3** (IR records) is not captured: a claimed root's
//! IR corrections, and records the builder declines by design, are evaluated
//! immediately on both legs (counted per root). **I** (immediate): local and
//! zero-loop terms, structural zeros: what the root returns (`−K` of it).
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
        Arc, Mutex,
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
    stages::{
        CaptureSize, LowerOptions, LowerStats, LoweredCapture, MergeReport, RemnantPolicy,
        RemnantReason, StageHeader,
    },
    symbols::S,
    vakint_parse,
};

use crate::utils::GS;
use crate::uv::delta_store::VALUE_NEUTRAL_RUSTRED_CONTROLS;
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
    // The typed refusal itself (review 7 finding 4: it must survive context
    // wrapping and the counterterm cache's replay as a type, not as a text
    // prefix). `ir_dirac::is_diagnostic_failure` counts it as a diagnostic
    // failure, so the soft-pair test and the guarded child route re-raise it.
    eyre::Report::new(SinkRefusal(message))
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

/// Whether `error` is (or replays) a sink refusal: a [`SinkRefusal`]
/// anywhere in its chain, also inside a counterterm-cache replay
/// (`CachedError`, recursively) under any number of context layers.
pub fn is_sink_refusal(error: &eyre::Report) -> bool {
    error.chain().any(|cause| {
        cause.is::<SinkRefusal>()
            || cause
                .downcast_ref::<crate::uv::counterterm_cache::CachedError>()
                .is_some_and(|cached| is_sink_refusal(cached.cause()))
    })
}

// ---------------------------------------------------------------- public types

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
}

/// The term kinds: K1 a one-loop root record, K2 a root record of two or
/// more loops, K3 IR records (not captured on the factorised pipeline yet).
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
    /// The hook that captured the term: `H6` (the boundary: K1 one-loop
    /// root remainders, K2) or `H8a` (the closure flush: K1 one-loop IR outer
    /// integrations).
    pub hook: &'static str,
    /// `Remnant::exact_through` of the term's capture (the K1 local series'
    /// depth or the record's declared static bound; `None` for a term without
    /// either). The remnant's bound only: the term's admissible order is
    /// [`Self::exact_through_bound`].
    pub remnant_exact_through: Option<i64>,
    /// `LoweredCapture::exact_through_bound` of the term's capture: the
    /// minimum of its row groups' witness bounds and the remnant's bound, i.e.
    /// the order through which the whole term is certified (review 16 note on
    /// the per-term receipt: the remnant bound alone leaves rows out); `None`
    /// for an empty capture.
    pub exact_through_bound: Option<i64>,
    /// Whether the term's capture holds a nonzero closed-form remnant (a
    /// value evaluated at once, carried in the capture and finalised with
    /// it); with `size.rows` it tells what the term contributes: rows, a
    /// series, or nothing (a certified zero through `remnant_exact_through`).
    pub remnant_nonzero: bool,
}

/// Why an IR hard term of a claimed root is evaluated immediately.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum IrImmediate {
    /// The correction is not on the linear route.
    OffLinear,
    /// The record builder declined the record.
    Declined,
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
    /// Armed K1 terms (one-loop IR outer integrations) whose integration
    /// made no lowering call (every vacuum term local, zero or scaleless).
    pub armed_empty: u32,
    /// The root's ordinary remainders that entered the ordinary loop (H4)
    /// under this root's slot.
    pub ordinary_terms: u32,
    /// The root's ordinary remainders disposed of at the boundary hook H6:
    /// captured as K1 (one loop) or K2 (two or more), or `Built::Zero`.
    /// [`deliver`] requires `ordinary_terms == boundary_terms` (R16: every
    /// ordinary remainder has exactly one disposition, at H6).
    pub boundary_terms: u32,
    /// Of `boundary_terms`: the one-loop remainders captured as K1 at H6.
    pub k1_boundary: u32,
    /// vakint's per-record stage times of the captured records
    /// (`LowerStats::factorized`): stage a) contraction, the graded split,
    /// stage b) tensor reduction, stage c) lowering (seconds).
    pub fc_contract_s: f64,
    pub fc_split_s: f64,
    pub fc_tensor_reduce_s: f64,
    pub fc_lower_s: f64,
    /// The root's IR work evaluated immediately: every IR hard term that is
    /// not captured (since the linear form, lane-sink cp: terms off the
    /// linear route, declined records). With
    /// `ordinary_immediate`, 0 means the root captures completely. (The
    /// soft-side coefficients C_j are immediate by design and not counted.)
    pub ir_corrections_immediate: u32,
    /// The root's IR hard records captured (linear form, lane-sink cp).
    pub ir_records_captured: u32,
    /// The root's IR hard terms evaluated immediately (the sum of the
    /// reasons below).
    pub ir_terms_immediate: u32,
    /// Of `ir_terms_immediate`, by reason: terms off the linear route,
    /// records declined. (Zero-loop records and C_j with external invariants
    /// are captured since lane-stages/cr: vakint's staged linear entry.)
    pub ir_immediate_off_linear: u32,
    pub ir_immediate_declined: u32,
    /// The root's ordinary remainders whose record the builder declined by
    /// design (`one_loop_tree_cut`): evaluated immediately on today's path,
    /// as without a request (one disposition each for R16).
    pub ordinary_immediate: u32,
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
    /// The holes of the open necklace term (capture point, certificates):
    /// `(coefficient vertex chain[0] in the term graph, N = the row's loops,
    /// j = the chain length)`; the coefficient `e_j` of an N-loop row
    /// truncated at T is exact through ε^(T−N+j−1).
    necklace_holes: Vec<(usize, usize, usize)>,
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
    /// The duration of one staged lowering call at the boundary hook H6
    /// (K1 or K2; review 7 finding 5): no evaluation, cache access, closure
    /// flush or claim may happen inside it.
    Lowering(TermKind),
}

thread_local! {
    /// Deferred parts pushed on this thread (every capture, [`RootSlot::push_term`]):
    /// a counterterm-cache fill during which this moved holds a deferred part.
    static CAPTURES_PUSHED: Cell<u64> = const { Cell::new(0) };
    static REQUEST: RefCell<Option<RequestState>> = const { RefCell::new(None) };
    static ARMED: RefCell<Option<ArmedTerm>> = const { RefCell::new(None) };
    static CLAIMING: Cell<bool> = const { Cell::new(false) };
}

/// Requests installed in this process (I4).
static REQUESTS_ACTIVE: AtomicUsize = AtomicUsize::new(0);
/// What the last successful [`validate_environment`] of this process
/// approved (review 7 finding 3): the controlled environment, the UV
/// settings and vakint's true settings. A failed validation clears it;
/// [`capture_roots`] re-reads the environment and every claimed root's
/// engine is compared with it.
static VALIDATED: Mutex<Option<Validated>> = Mutex::new(None);
/// `Evaluation` constructions in this process (H2). [`validate_environment`]
/// refuses once any evaluation ran: every memoised mode (the `LazyLock`
/// switches of GammaLoop and vakint, read on first use) must be latched
/// under the validated environment, never before it (review 7 finding 3).
static EVALUATIONS: AtomicUsize = AtomicUsize::new(0);

/// The approved configuration.
#[derive(Clone, Debug)]
struct Validated {
    env: BTreeMap<String, String>,
    uv: UVgenerationSettings,
    vakint: String,
}

/// The prefixes of the controlled environment (bound at validation).
const CONTROLLED_PREFIXES: &[&str] = &["VAKINT_", "GAMMALOOP_", "PINT6_", "BETA_", "IDENSO_", "RUSTRED_"];

/// vakint's RustRed p route switches are not controlled (INBOX 311: they
/// change no value, and vakint sets `RUSTRED_P_ROUTE_STAGED` in its own
/// process at its first p library, after the validation).
fn controlled(env: &EnvSnapshot) -> BTreeMap<String, String> {
    env.0
        .iter()
        .filter(|(name, _)| CONTROLLED_PREFIXES.iter().any(|prefix| name.starts_with(prefix)))
        .filter(|(name, _)| !vakint::rustred_evaluation::p_route::P_ROUTE_SWITCHES.contains(&name.as_str()))
        .map(|(name, value)| (name.clone(), value.trim().to_owned()))
        .collect()
}

/// The first difference of two controlled environments, named.
fn env_difference(approved: &BTreeMap<String, String>, now: &BTreeMap<String, String>) -> Option<String> {
    approved
        .keys()
        .chain(now.keys())
        .find(|name| approved.get(*name) != now.get(*name))
        .map(|name| {
            let show = |v: Option<&String>| v.map_or("unset".to_owned(), |v| format!("`{v}`"));
            format!("{name}: validated {}, now {}", show(approved.get(name)), show(now.get(name)))
        })
}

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

/// Whether capture mode is active: a request installed on this thread or on
/// any thread of this process.
pub fn capture_mode_active() -> bool {
    requested() || REQUESTS_ACTIVE.load(Ordering::SeqCst) > 0
}

/// The deferred parts pushed on this thread so far (a mark for
/// [`refuse_deferred_fill`]).
pub fn captures_pushed() -> u64 {
    CAPTURES_PUSHED.with(Cell::get)
}

/// THE store criterion in capture mode (lane-sink cp, store round): a
/// counterterm-cache fill may be kept — in the process cache and in the
/// global Δ store (`GAMMALOOP_DELTA_STORE`) — and a stored value may be
/// served, because a fill under a request is immediate and complete (UV
/// children, insertions: no root is claimed inside them, and no capture is
/// pushed, I1/R7). A fill during which a capture was pushed on its thread
/// (`captures_pushed()` moved from `mark`) is or contains a deferred part: it
/// is refused here, so it is neither cached nor stored (R-store).
pub fn refuse_deferred_fill(mark: u64, graph: &str, support: &str) -> Result<()> {
    let pushed = captures_pushed().saturating_sub(mark);
    if pushed > 0 {
        refuse!(
            "graph {graph} support {support}: a counterterm-cache fill pushed {pushed} deferred part(s); a value with a captured part is never cached nor offered to the Δ store (R-store)"
        );
    }
    Ok(())
}

/// R-quotient (lane-sink, F15): a record of kind `quotient` — a remainder of
/// the R* of a decorated IR quotient, i.e. part of an IR correction's
/// soft-side coefficient C_j — is evaluated immediately by design and never
/// captured. The quotient's R* runs as a UV child's counterterm-cache fill
/// (`RStarPlan::rstar_child_counterterm_classified`, an evaluation without a
/// root slot, inside `Scope::Quotient`); both capture entries refuse inside
/// that scope, and the fill is refused if anything was captured in it
/// ([`refuse_deferred_fill`]).
pub(super) fn refuse_in_quotient_scope(what: &str) -> Result<()> {
    if super::uncontracted::in_scope(super::uncontracted::Scope::Quotient) {
        refuse!("{what}: a capture inside the R* of a decorated IR quotient (kind quotient: the soft side, immediate by design) (R-quotient)");
    }
    Ok(())
}

/// R8 (lane-sink, F20): a ROW entry (`two_point_row` = the record row of a
/// two-point graph or skeleton (lane-rows), `integrate_propagator`,
/// `integrate_propagator_closed`, `insertion_coefficients(_at)`,
/// `physical_uv_terms_by_loops`) reached under a capture request — e.g. the
/// one-graph route's unit scalar bubble K(B), the normalisation of every
/// tagged vertex factor (`PropagatorInsertionEvaluator::
/// onegraph_skeleton_scaled`), or a two-point row — is not part of any
/// counterterm's bucket: it runs IMMEDIATELY with this thread's request
/// SUSPENDED (no root can be claimed in it, nothing is captured), never inside
/// a terminal lowering or a record capture (R5), and is refused only if a
/// capture was pushed in it (R8 / R-store: a row with a deferred part).
/// Without a request it just runs `f`.
pub(super) fn immediate_row<T>(site: &'static str, f: impl FnOnce() -> Result<T>) -> Result<T> {
    if !requested() {
        return f();
    }
    if armed() || record_capture_active() {
        refuse!("`{site}`: a row entry inside a terminal lowering or a record capture (R5)");
    }
    struct Restore(Option<RequestState>);
    impl Drop for Restore {
        fn drop(&mut self) {
            let state = self.0.take();
            REQUEST.with(|slot| *slot.borrow_mut() = state);
        }
    }
    let _restore = Restore(REQUEST.with(|slot| slot.borrow_mut().take()));
    let mark = captures_pushed();
    let out = f();
    if captures_pushed() != mark {
        refuse!("`{site}`: a row entry under a capture request pushed a deferred part (R8)");
    }
    out
}

/// Tests: push a deferred part's mark on this thread, as a capture does.
#[cfg(test)]
pub(crate) fn note_capture_pushed_for_tests() {
    CAPTURES_PUSHED.with(|count| count.set(count.get() + 1));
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
    ("GAMMALOOP_IR_OUTER", &[None]),
    ("GAMMALOOP_IR_QUOTIENT", &[None, Some("rstar")]),
    ("GAMMALOOP_REMAINDER_BOUNDARY", &[Some("1"), Some("on")]),
    ("GAMMALOOP_REMAINDER_BOUNDARY_STRICT", &[Some("1")]),
    // `quotient` (lane quotient): the remainders of a decorated IR quotient's
    // R* are records; they belong to the soft-side coefficient C_j, which is
    // immediate by design: never captured ([`refuse_in_quotient_scope`]).
    (
        "GAMMALOOP_UNCONTRACTED_NUMERATOR",
        &[Some("on"), Some("on:root,child,ir-hard"), Some("on:root,child,ir-hard,quotient")],
    ),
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
/// whenever set unless the table accepts it). The prefixes include beta's
/// and the reducers' (review 7 finding 3: `BETA_RUSTRED_DUMP_DIR`).
pub fn is_diagnostic_switch(name: &str) -> bool {
    CONTROLLED_PREFIXES.iter().any(|prefix| name.starts_with(prefix))
        && name
            .split('_')
            .any(|word| DIAGNOSTIC_WORDS.iter().any(|w| word.contains(w)))
}

/// Whether the VALUE of a controlled variable selects a diagnostic mode
/// (review 7 finding 3: `GAMMALOOP_CLOSED_SKIP_SUMMAND_SIMPLIFY=check`,
/// `BETA_ROOT_CLOSED_SKIP_SIMPLIFY=check` were admitted): a value that is
/// not a path (no `/`) with a word (split at `,` `;` `:` `=` `+` and space)
/// containing one of [`DIAGNOSTIC_WORDS`], case-insensitive.
pub fn is_diagnostic_value(name: &str, value: &str) -> bool {
    CONTROLLED_PREFIXES.iter().any(|prefix| name.starts_with(prefix))
        && !value.contains('/')
        && value
            .split([',', ';', ':', '=', '+', ' '])
            .map(str::to_ascii_uppercase)
            .any(|word| DIAGNOSTIC_WORDS.iter().any(|w| word.contains(w)))
}

/// The environment part of [`validate_environment`] (design §2.6): every
/// variable of the table at an accepted value, and no diagnostic switch
/// ([`is_diagnostic_switch`]) outside the table set; else an error naming it.
/// RustRed's value-neutral resource and progress controls
/// ([`VALUE_NEUTRAL_RUSTRED_CONTROLS`]: `RUSTRED_REPLAY_*` names contain the
/// word `REPLAY`) are not refused by name; their values (numbers, `on`) are
/// checked like every other value.
pub fn validate_env_snapshot(env: &EnvSnapshot) -> Result<()> {
    for (name, value) in &env.0 {
        if is_diagnostic_switch(name)
            && !ENVIRONMENT.iter().any(|(listed, _)| listed == name)
            && !VALUE_NEUTRAL_RUSTRED_CONTROLS.contains(&name.as_str())
        {
            refuse!(
                "start-up: {name}=`{}` is refused under the sink (a check, dump, legacy, comparison or recording switch: unset it)",
                value.trim()
            );
        }
        if is_diagnostic_value(name, value.trim()) {
            refuse!(
                "start-up: {name}=`{}` is refused under the sink (the value selects a check, dump, comparison or recording mode)",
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
    // A failed validation leaves nothing approved (review 7 finding 3).
    *VALIDATED.lock().expect("sink validation poisoned") = None;
    let evaluations = EVALUATIONS.load(Ordering::SeqCst);
    if evaluations > 0 {
        refuse!(
            "start-up: {evaluations} evaluation(s) ran in this process before validate_environment; its memoised modes may have been latched under another environment (validate first, in a fresh process)"
        );
    }
    let current = EnvSnapshot::current();
    if let Some(difference) = env_difference(&controlled(env), &controlled(&current)) {
        refuse!("start-up: the environment snapshot is not this process's environment ({difference})");
    }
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
    *VALIDATED.lock().expect("sink validation poisoned") = Some(Validated {
        env: controlled(env),
        uv: uv.clone(),
        vakint: format!("{settings:?}"),
    });
    Ok(())
}

/// H2: an `Evaluation` is constructed (counted for [`validate_environment`]).
fn note_evaluation() {
    EVALUATIONS.fetch_add(1, Ordering::SeqCst);
}

/// The approved configuration, or a refusal naming `what`; the controlled
/// environment must still be the approved one.
fn approved(what: &str) -> Result<Validated> {
    let Some(validated) = VALIDATED.lock().expect("sink validation poisoned").clone() else {
        refuse!("{what} before validate_environment passed in this process");
    };
    if let Some(difference) = env_difference(&validated.env, &controlled(&EnvSnapshot::current())) {
        refuse!("{what}: the environment changed after validate_environment ({difference})");
    }
    Ok(validated)
}

/// H3: the engine of a claimed root must be the validated one (its UV
/// settings and vakint's true settings), review 7 finding 3.
fn check_engine(graph: &str, uv: &UVgenerationSettings) -> Result<()> {
    let validated = approved(&format!("graph {graph}: claim"))?;
    if validated.uv != *uv {
        refuse!("graph {graph}: the root's UV settings are not the ones validate_environment approved (another engine)");
    }
    if validated.vakint != format!("{:?}", uv.vakint.true_settings()) {
        refuse!("graph {graph}: the root's vakint settings are not the ones validate_environment approved (another engine)");
    }
    Ok(())
}

/// Tests: as if [`validate_environment`] had passed with this process's
/// environment and the tests' UV settings (`recursive_tests::settings`).
#[cfg(test)]
pub(super) fn mark_validated_for_tests() {
    let uv = super::recursive_tests::settings();
    *VALIDATED.lock().expect("sink validation poisoned") = Some(Validated {
        env: controlled(&EnvSnapshot::current()),
        vakint: format!("{:?}", uv.vakint.true_settings()),
        uv,
    });
}

/// Tests: as [`mark_validated_for_tests`] with the controlled environment
/// `env` (a configuration that differs from the process's).
#[cfg(test)]
pub(super) fn mark_validated_with_env_for_tests(env: &EnvSnapshot) {
    mark_validated_for_tests();
    if let Some(validated) = VALIDATED.lock().expect("sink validation poisoned").as_mut() {
        validated.env = controlled(env);
    }
}

/// Tests: the evaluation counter, and a way to reset it (one process per
/// test under nextest; the module's own tests may share a process).
#[cfg(test)]
pub(super) fn evaluations_for_tests(reset: bool) -> usize {
    if reset {
        EVALUATIONS.swap(0, Ordering::SeqCst)
    } else {
        EVALUATIONS.load(Ordering::SeqCst)
    }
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
    approved(&format!("capture_roots({})", request.label))?;
    if !super::strict::strict() {
        refuse!("capture_roots({}) outside the strict scope", request.label);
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
            necklace_holes: Vec::new(),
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
#[cfg(test)]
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
    note_evaluation();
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
/// edge `external`; `None` without a request on this thread. Whole-graph
/// ownership is verified first (review 7 finding 5): a plan of a proper UV
/// support (`RStarPlan::for_support`, `root_boundary` set) presented to the
/// closed-root entry under a request is refused before any ordinal or
/// provenance is allocated.
#[cfg(test)]
pub(super) fn claim(graph: &str, closure: RootClosure, external: EdgeIndex) -> Result<Option<RootSlot>> {
    claim_whole(graph, closure, external, true, None)
}

/// [`claim`] with the plan's ownership: `whole_graph` is
/// `plan.root_boundary.is_none()`.
pub(super) fn claim_whole(
    graph: &str,
    closure: RootClosure,
    external: EdgeIndex,
    whole_graph: bool,
    engine: Option<&UVgenerationSettings>,
) -> Result<Option<RootSlot>> {
    if requested() && !whole_graph {
        refuse!(
            "graph {graph}: a plan of a proper UV support reached the closed-root entry under a capture request; only the whole graph's plan may claim a root (R7)"
        );
    }
    if requested()
        && let Some(uv) = engine
    {
        check_engine(graph, uv)?;
    }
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
    // R16 (review-scope finding 1, review 7 note 10): every ordinary
    // remainder of the root that entered the ordinary loop has exactly one
    // disposition at the boundary hook H6 (K1, K2 or `Built::Zero`); the
    // single-mass route refuses ordinary remainders under a request.
    if slot.stats.ordinary_terms != slot.stats.boundary_terms {
        refuse!(
            "graph {}: {} ordinary remainders entered, {} were disposed of at the boundary hook (R16)",
            slot.graph,
            slot.stats.ordinary_terms,
            slot.stats.boundary_terms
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

/// Absorb `capture` into `into` (R12, rule D). Every contribution carries a
/// DECLARED bound, fixed when its record is built: per inserted two-point row
/// its stored ε depth minus the pole order of what multiplies it (exact
/// without insertions; nested counterterms and everything rational in d are
/// exact), capped by the depth the record is lowered at. Merging records of
/// different depths is not an error: per loop count the merged bound is the
/// minimum of the members' (vakint's `absorb`; `depth_lowered` is counted in
/// the root's merge report). The one refusal: a merged bound short of ε^-1.
pub(super) fn absorb_into(
    into: &mut Option<LoweredCapture>,
    capture: LoweredCapture,
    merge: &mut MergeReport,
    who: &str,
) -> Result<MergeReport> {
    match into {
        None => {
            *into = Some(capture);
            Ok(MergeReport::default())
        }
        Some(present) => {
            let report = present
                .absorb(capture)
                .map_err(|error| refusal(format!("{who}: absorb: {error}")))?;
            if let Some(bound) = present.exact_through_bound()
                && bound < -1
            {
                refuse!(
                    "{who}: the merged capture is exact only through ε^{bound} (< -1, the simple pole is not certified; R12, rule D)"
                );
            }
            add_merge(merge, &report);
            Ok(report)
        }
    }
}

// Test-only negative control (no production switch): drop every IR record's
// capture after it was lowered, as a defective sink would; the record still
// reports itself captured, so it contributes nothing anywhere. A capture
// check on a root with IR records must then fail.
#[cfg(test)]
thread_local! {
    pub(super) static TEST_DROP_IR_CAPTURES: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

impl RootSlot {
    /// The claimed root's graph name.
    pub(super) fn graph_name(&self) -> &str {
        &self.graph
    }

    fn push_term(
        &mut self,
        id: usize,
        kind: TermKind,
        term: TermLabel,
        loops: usize,
        capture: LoweredCapture,
        lower: LowerSummary,
        hook: &'static str,
    ) -> Result<()> {
        #[cfg(test)]
        if hook == "ir" && TEST_DROP_IR_CAPTURES.with(std::cell::Cell::get) {
            return Ok(());
        }
        CAPTURES_PUSHED.with(|count| count.set(count.get() + 1));
        let fingerprint = capture.fingerprint();
        let size = capture.size();
        let remnant_exact_through = capture.remnant().exact_through;
        let exact_through_bound = capture.exact_through_bound();
        let remnant_nonzero = !capture.remnant().value.is_zero();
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
            hook,
            remnant_exact_through,
            exact_through_bound,
            remnant_nonzero,
        });
        Ok(())
    }

    /// An ordinary remainder whose record was declined by design: evaluated
    /// immediately (one disposition, R16).
    pub(super) fn note_ordinary_immediate(&mut self) {
        self.stats.ordinary_immediate += 1;
        self.stats.boundary_terms += 1;
    }

    /// An IR hard term of this root evaluated immediately (no record, off
    /// the linear route, or a declined record). Counted in
    /// `ir_corrections_immediate` too (the interface beta's schema-5 terminal
    /// share reads: complete capture = it and `ordinary_immediate` are 0).
    pub(super) fn note_ir_term_immediate(&mut self, why: IrImmediate) {
        match why {
            IrImmediate::OffLinear => self.stats.ir_immediate_off_linear += 1,
            IrImmediate::Declined => self.stats.ir_immediate_declined += 1,
        }
        self.stats.ir_terms_immediate += 1;
        self.stats.ir_corrections_immediate += 1;
    }

    /// H4: one of this root's ordinary remainders enters the ordinary loop
    /// (R16 counts its disposition at H6).
    pub(super) fn note_ordinary_term(&mut self) {
        self.stats.ordinary_terms += 1;
    }

    /// `Built::Zero` of a root boundary (kind I, no vakint call; one
    /// disposition of an ordinary remainder at H6).
    pub(super) fn note_built_zero(&mut self) {
        self.stats.built_zero += 1;
        self.stats.immediate_terms += 1;
        self.stats.boundary_terms += 1;
    }

}

/// The guarded window of one H6 lowering call.
struct LoweringWindow(super::ScopedSlot<ArmedTerm>);

impl LoweringWindow {
    /// End the window; whatever was captured into it (nothing may be).
    fn close(self) -> Result<Option<LoweredCapture>> {
        let armed = self
            .0
            .exit()
            .ok_or_else(|| refusal("the boundary lowering window vanished".to_owned()))?;
        Ok(armed.lowered)
    }
}

#[cfg(test)]
thread_local! {
    /// Tests: called inside every guarded lowering window (H6) and inside
    /// every K1 flush (H8a), to inject nested construction and cache access
    /// (review 7 finding 5).
    static LOWERING_PROBE: RefCell<Option<Box<dyn FnMut()>>> = const { RefCell::new(None) };
}

#[cfg(test)]
fn lowering_probe() {
    let probe = LOWERING_PROBE.with(|slot| slot.borrow_mut().take());
    if let Some(mut probe) = probe {
        probe();
        LOWERING_PROBE.with(|slot| *slot.borrow_mut() = Some(probe));
    }
}

#[cfg(not(test))]
fn lowering_probe() {}

/// Tests: install `probe` for [`lowering_probe`] until `f` returns.
#[cfg(test)]
pub(super) fn with_lowering_probe<R>(probe: Box<dyn FnMut()>, f: impl FnOnce() -> R) -> R {
    LOWERING_PROBE.with(|slot| *slot.borrow_mut() = Some(probe));
    let result = f();
    LOWERING_PROBE.with(|slot| *slot.borrow_mut() = None);
    result
}

/// vakint's census sites of stages d) (reduction) and e) (master substitution,
/// ε expansion): deferred to the bucket jobs, so none of them may be counted
/// INSIDE a capture call (H6, H8a). Classification: lane-sink r7
/// ACCOUNTING.md (beta `sink_accounting.rs`). Immediate evaluations outside
/// the capture calls (children Δ) run them as without a request. Stage d)
/// also holds vakint's pooled reduction (route (A) in process, route (B)'s
/// round 2, the zero-sector drop) and the calls under its memory bound
/// (BOUND), all counted inside `vakint::p_integral::stages::reduce` /
/// `reduce_pool` only. NOT listed: `route:vakint_finalize_joint`, vakint's
/// key for the joint finalisation since lane vsr-d (merged 26 November).
/// Until g133 this list held the key it replaced,
/// `fallback:vakint_finalize_joint_expansion`, which vakint no longer
/// counts, so R2 has admitted a joint-form finalisation inside a capture
/// call since that merge; g133 keeps that behaviour (lane wf46, the
/// coordinator's advice). By reading, a capture call finalises no value
/// with a spectator: loop-free parts are finalised without one, analytic
/// and Forcer remnants are refused before they run. Listing it is a
/// decision of its own.
pub const DEFERRED_SITES: &[&str] = &[
    "fallback:vakint_rustred_outside_certified",
    "route:vakint_channel_replay",
    "route:vakint_channel_replay_off_strict",
    "route:vakint_channel_resumed",
    "route:vakint_finalize_factored",
    "fallback:vakint_series_generic",
    "fallback:vakint_vacuum_alias_lacks_data",
    "fallback:vakint_master_transport_skipped",
    "fallback:vakint_constant_definition_legacy",
    "fallback:vakint_p_pool_joint",
    "route:vakint_p_pool",
    "route:vakint_p_pool_single",
    "route:vakint_p_pool_one_by_one",
    "route:vakint_p_batch",
    "route:vakint_p_batch_single",
    "route:vakint_p_batch_one_by_one",
    "route:vakint_p_zero_sector_dropped",
    "route:vakint_p_bounded_call",
    "route:vakint_p_bounded_split",
];

/// The deferred sites counted between two `route_census::snapshot()`s.
fn deferred_counted(
    before: &BTreeMap<&'static str, u64>,
    after: &BTreeMap<&'static str, u64>,
) -> Vec<(&'static str, u64)> {
    DEFERRED_SITES
        .iter()
        .filter_map(|key| {
            let n = after.get(key).copied().unwrap_or(0).saturating_sub(before.get(key).copied().unwrap_or(0));
            (n > 0).then_some((*key, n))
        })
        .collect()
}

/// R2 (stage accounting, r7): no stage d)/e) site inside a capture call.
fn check_no_deferred_sites(
    before: &BTreeMap<&'static str, u64>,
    after: &BTreeMap<&'static str, u64>,
    what: &str,
) -> Result<()> {
    let counted = deferred_counted(before, after);
    if !counted.is_empty() {
        refuse!("{what}: vakint stage d/e sites counted inside the capture call: {counted:?} (R2)");
    }
    Ok(())
}

/// Tests: [`check_no_deferred_sites`].
#[cfg(test)]
pub(super) fn check_no_deferred_sites_for_tests(
    before: &BTreeMap<&'static str, u64>,
    after: &BTreeMap<&'static str, u64>,
) -> Result<()> {
    check_no_deferred_sites(before, after, "test")
}

// ---------------------------------------------------------------- record capture point (lane-sink cp)

/// The capture context of one root-scope record call: the claimed root's
/// slot and the term, installed by `Evaluation::integrate_ordinary_uncontracted`
/// around `uncontracted::attempt` ([`with_record_capture`]) and consumed at
/// the one evaluation call of the record ([`capture_record`]).
struct RecordCapture {
    slot: RootSlot,
    term: TermLabel,
    /// > 0 while the record is being built (children Δ are computed then and
    /// stay immediate: [`suspended`]).
    suspended: u32,
}

thread_local! {
    static RECORD_CAPTURE: RefCell<Option<RecordCapture>> = const { RefCell::new(None) };
}

/// Run `f` (one root-scope record attempt) with the root's slot as the
/// capture context; the slot comes back with what was captured.
pub(super) fn with_record_capture<R>(slot: RootSlot, term: TermLabel, f: impl FnOnce() -> R) -> (RootSlot, R) {
    let scope = super::ScopedSlot::enter(&RECORD_CAPTURE, RecordCapture { slot, term, suspended: 0 });
    let result = f();
    let capture = scope.exit().expect("the record capture context vanished");
    (capture.slot, result)
}

/// Whether the record about to be evaluated is a captured root-scope record.
pub(super) fn record_capture_active() -> bool {
    RECORD_CAPTURE.with(|slot| slot.try_borrow().map_or(false, |c| c.as_ref().is_some_and(|c| c.suspended == 0)))
}

/// Run `f` (the build of a record: routing, children Δ, quotients) with the
/// capture context suspended: everything nested is evaluated immediately.
pub(super) fn suspended<T>(f: impl FnOnce() -> T) -> T {
    let change = |delta: i32| {
        RECORD_CAPTURE.with(|slot| {
            if let Ok(mut slot) = slot.try_borrow_mut()
                && let Some(c) = slot.as_mut()
            {
                c.suspended = (c.suspended as i32 + delta).max(0) as u32;
            }
        })
    };
    struct Resume<F: Fn(i32)>(F);
    impl<F: Fn(i32)> Drop for Resume<F> {
        fn drop(&mut self) {
            (self.0)(-1)
        }
    }
    change(1);
    let _resume = Resume(change);
    f()
}

/// The ε valuation of an exact factor `atom` (`None` for zero; review 16
/// finding 1). The factor is put in normal form as ONE rational function over
/// the Gaussian rationals (symbolica's factorised rational polynomial: a
/// numerator polynomial and denominator factors with multiplicities, ε and
/// every other symbol, function or opaque power a polynomial variable) and
/// valued as the least power of ε over the numerator's monomials minus, for
/// each denominator factor, its multiplicity times the least power of ε over
/// its monomials. Every monomial of the normal form has a nonzero coefficient,
/// so this is the exact valuation, also when the constant terms of a sum cancel
/// inside a denominator (`1/((1+u)(1−1/(1+u))) = 1/u` with `u = (4−D)/2 = ε`:
/// −1, where a minimum over unnormalised summands said 0). Refused, never
/// estimated: a factor without such a normal form, and ε inside any variable
/// other than ε itself (a function argument, a non-integer or symbolic power).
pub(super) fn eps_valuation(atom: &Atom, epsilon: Symbol, what: &str) -> Result<Option<i64>> {
    use symbolica::{
        domains::{algebraic::AlgebraicExtension, rational::Q},
        poly::PolyVariable,
    };
    let field = AlgebraicExtension::complex(Q);
    let normal = atom
        .try_to_factorized_rational_polynomial::<_, _, u32>(&field, &field, None::<std::sync::Arc<Vec<PolyVariable>>>)
        .map_err(|error| refusal(format!("{what}: no rational normal form in ε of {atom}: {error}")))?;
    if normal.is_zero() {
        return Ok(None);
    }
    let mut index = None;
    for (i, variable) in normal.get_variables().iter().enumerate() {
        match variable {
            PolyVariable::Symbol(symbol) if *symbol == epsilon => index = Some(i),
            PolyVariable::Function(..) if variable.to_atom().contains_symbol(epsilon) => {
                refuse!("{what}: ε inside a function ({variable}) in {atom}")
            }
            other if other.to_atom().contains_symbol(epsilon) => {
                refuse!("{what}: ε inside a power that is not an integer power ({other}) in {atom}")
            }
            _ => {}
        }
    }
    let Some(i) = index else {
        return Ok(Some(0));
    };
    let least = |exponents: std::slice::Chunks<'_, u32>| exponents.map(|e| i64::from(e[i])).min().unwrap_or(0);
    let mut valuation = least(normal.numerator.exponents_iter());
    for (factor, multiplicity) in &normal.denominators {
        valuation = i64::try_from(*multiplicity)
            .ok()
            .and_then(|m| least(factor.exponents_iter()).checked_mul(m))
            .and_then(|d| valuation.checked_sub(d))
            .ok_or_else(|| refusal(format!("{what}: an ε valuation out of range in {atom}")))?;
    }
    Ok(Some(valuation))
}

/// `atom` with the record's scalar dimension continued, `D → 4 − 2ε` (review
/// 13 finding 2): the exact factors are valued in ε after it, as vakint's
/// `insertion_pole_order` reads them, so a pole spelled in D (`1/ε` written
/// `−2/(D − 4)`) is not read as order 0. A representation slot (`mink(D, i)`:
/// a label, not a scalar) is kept; D anywhere else becomes ε there, and
/// [`eps_valuation`] refuses ε inside a function (a hard error, no analysis).
/// Shared with the two-point rows (review 16 finding 4: TwoPointRow reads every
/// coefficient, weight and mapped value after this continuation).
pub(super) fn continue_dimension(atom: AtomView<'_>, dimension: Symbol, epsilon: Symbol) -> Atom {
    match atom {
        AtomView::Var(v) if v.get_symbol() == dimension => {
            Atom::num(4) - Atom::num(2) * Atom::var(epsilon)
        }
        AtomView::Fun(f) if f.get_symbol().has_tag(&spenso::network::tags::SPENSO_TAG.representation) => {
            atom.to_owned()
        }
        AtomView::Fun(f) => f
            .iter()
            .fold(symbolica::atom::FunctionBuilder::new(f.get_symbol()), |builder, arg| {
                builder.add_arg(continue_dimension(arg, dimension, epsilon))
            })
            .finish(),
        AtomView::Mul(m) => m
            .iter()
            .fold(Atom::num(1), |product, factor| product * continue_dimension(factor, dimension, epsilon)),
        AtomView::Add(a) => a
            .iter()
            .fold(Atom::Zero, |sum, term| sum + continue_dimension(term, dimension, epsilon)),
        AtomView::Pow(p) => {
            let (base, exponent) = p.get_base_exp();
            continue_dimension(base, dimension, epsilon).pow(continue_dimension(exponent, dimension, epsilon))
        }
        _ => atom.to_owned(),
    }
}

/// The (valuation, exact-through order) of a skeleton hole's factor in the
/// owner's static form (R15-1, R15-7): every summand is `ε^k × C × R` with
/// exactly one static insertion scalar `C` (series `S = ε^p c_m`, exact through
/// ε^(p+a), its data), `k = −p` and `R` free of ε (the exact tensor structure
/// and the line markers); the summand is `c_m R`, exact through ε^a, of
/// valuation `k + val(S)`. A summand of another shape is refused.
pub(super) fn hole_certificate(factor: &Atom, epsilon: Symbol, what: &str) -> Result<(i64, i64)> {
    let expanded = factor.expand();
    let summands = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
        _ if expanded.is_zero() => Vec::new(),
        _ => vec![expanded.clone()],
    };
    if summands.is_empty() {
        refuse!("{what}: a zero hole factor (no certificate)");
    }
    let mut least: Option<i64> = None;
    let mut exact: Option<i64> = None;
    for summand in &summands {
        let factors = match summand.as_view() {
            AtomView::Mul(product) => product.iter().map(|f| f.to_owned()).collect::<Vec<_>>(),
            _ => vec![summand.clone()],
        };
        let mut power = 0i64;
        let mut scalar = None;
        for f in &factors {
            match f.as_view() {
                AtomView::Var(v) if v.get_symbol() == epsilon => power += 1,
                AtomView::Pow(p) if matches!(p.get_base(), AtomView::Var(v) if v.get_symbol() == epsilon) => {
                    power += i64::try_from(p.get_exp())
                        .map_err(|_| refusal(format!("{what}: a non-integer power of ε in {summand} (R15-1)")))?;
                }
                AtomView::Var(v) if v.get_symbol().get_name().starts_with(super::insertions::STATIC_SCALAR_PREFIX) => {
                    if scalar.replace(v.get_symbol()).is_some() {
                        refuse!("{what}: two static insertion scalars in one summand {summand} (R15-1)");
                    }
                }
                _ => {
                    if f.contains_symbol(epsilon) {
                        refuse!("{what}: ε outside the static scalar's explicit pole, in {f} of {summand}: the tensor structure must be exact and ε-free (R15-1)");
                    }
                    if !super::insertions::static_scalars_in(f).is_empty() {
                        refuse!("{what}: a static insertion scalar inside {f} of {summand} (R15-1)");
                    }
                }
            }
        }
        let Some(scalar) = scalar else {
            refuse!("{what}: a hole summand without its static insertion scalar: {summand} (the expanded form has no certificate)");
        };
        let data = super::insertions::static_scalar_data(scalar)?;
        if power != -i64::from(data.pole) {
            refuse!(
                "{what}: the static scalar {} carries ε^{power}, its data says pole order {} (R15-7)",
                scalar.get_name(),
                data.pole
            );
        }
        let series_valuation = super::insertions::laurent_valuation(&data.series)?
            .ok_or_else(|| refusal(format!("{what}: the static scalar {} has a zero series", scalar.get_name())))?;
        let v = power + series_valuation;
        least = Some(least.map_or(v, |l| l.min(v)));
        exact = Some(exact.map_or(data.exact_through, |e| e.min(data.exact_through)));
    }
    Ok((least.expect("summands"), exact.expect("summands")))
}

/// The validity certificate of one root record (MERGE-NOTE-r3 §2.1, §6): the
/// order through which `prefactor × Π insertion coefficients × Π insertion
/// factors` is exact. A `ct:` insertion (a child Δ: a pole polynomial) and
/// the prefactor are exact factors with their ε valuation; an `ins:`
/// insertion (a skeleton hole's `e_j`, of an N-loop row truncated at T) is
/// truncated, exact through ε^(T−N+j−1), with its ε valuation. Every factor
/// is valued after `D → 4 − 2ε` ([`continue_dimension`]). An insertion
/// of another rule, or a hole that is not in the open necklace term, is
/// refused (no certificate can be stated).
pub(super) fn record_certificate(
    record: &vakint::p_integral::factorized::FactorizedNumerator,
    prefactor: &Atom,
    epsilon: Symbol,
    depth: i64,
    holes: &[(usize, usize, usize)],
    what: &str,
) -> Result<(vakint::stages::InputCertificate, String)> {
    use vakint::stages::{FactorValidity, InputCertificate};
    let mut factors = Vec::new();
    let mut shown = Vec::new();
    // R15-1 (review 15 finding 1): a static insertion scalar is certified only
    // inside its hole's `ins:` factor; anywhere else (prefactor, an edge or
    // vertex factor, a `ct:` child, an insertion coefficient) its truncation
    // would be stated as exact
    let stray = |atom: &Atom, place: String| -> Result<()> {
        if !super::insertions::static_scalars_in(atom).is_empty() {
            refuse!("{what}: a static insertion scalar outside its hole's factor ({place}): no certificate can be stated (R15-1)");
        }
        Ok(())
    };
    stray(prefactor, "the prefactor".to_owned())?;
    for edge in &record.edges {
        stray(&edge.factor, format!("edge {}", edge.id))?;
    }
    for vertex in &record.vertices {
        stray(&vertex.factor, format!("vertex {}", vertex.id))?;
    }
    let continued = continue_dimension(prefactor.as_view(), record.dimension, epsilon);
    match eps_valuation(&continued, epsilon, &format!("{what}: prefactor"))? {
        Some(0) | None => {}
        Some(v) => {
            factors.push(FactorValidity::exact(v));
            shown.push(format!("prefactor:exact({v})"));
        }
    }
    for insertion in &record.insertions {
        let rule = record
            .vertices
            .iter()
            .find(|vertex| vertex.id == insertion.vertex)
            .map(|vertex| vertex.rule.as_str())
            .unwrap_or("");
        stray(&insertion.coefficient, format!("the coefficient of the insertion at {}", insertion.vertex))?;
        if !rule.starts_with("ins:") {
            stray(&insertion.factor, format!("the `{rule}` insertion at {}", insertion.vertex))?;
        }
        let content = continue_dimension(
            (&insertion.coefficient * &insertion.factor).as_view(),
            record.dimension,
            epsilon,
        );
        let valuation = eps_valuation(&content, epsilon, &format!("{what}: insertion at {}", insertion.vertex))?;
        if rule.starts_with("ct:") {
            let v = valuation.unwrap_or(0);
            factors.push(FactorValidity::exact(v));
            shown.push(format!("ct@{}:exact({v})", insertion.vertex));
        } else if rule.starts_with("ins:") {
            let Some(&(_, loops, j)) = holes.iter().find(|(vertex, _, _)| *vertex == insertion.vertex) else {
                refuse!(
                    "{what}: the hole insertion at vertex {} is not a hole of the open necklace term (no certificate)",
                    insertion.vertex
                );
            };
            let certified = depth - loops as i64 + j as i64 - 1;
            // the owner's static form: the hole's order and valuation are the
            // scalars' DATA (R15-7: depth as data), its tensor exact and ε-free
            // (R15-1)
            let coefficient = continue_dimension(insertion.coefficient.as_view(), record.dimension, epsilon);
            if coefficient.contains_symbol(epsilon) {
                refuse!(
                    "{what}: the hole insertion at {} has an ε-dependent coefficient {coefficient}: the truncated form must be wholly in its factor (R15-1)",
                    insertion.vertex
                );
            }
            let factor = continue_dimension(insertion.factor.as_view(), record.dimension, epsilon);
            let (v, a) = hole_certificate(&(&coefficient * &factor), epsilon, &format!("{what}: hole at {}", insertion.vertex))?;
            // known only through ε^a: its valuation is at most a + 1 (a higher
            // one would rest on stored terms beyond the truncation; review 16
            // finding 1, lane-sink2)
            let v = v.min(a + 1);
            if a > certified {
                refuse!(
                    "{what}: the hole at {} states its scalars exact through ε^{a}, beyond its certified order ε^{certified} (N={loops}, j={j}, depth {depth})",
                    insertion.vertex
                );
            }
            factors.push(FactorValidity::truncated(v, a));
            shown.push(format!("hole@{}(N={loops},j={j}):truncated({v},{a})", insertion.vertex));
        } else {
            refuse!(
                "{what}: an insertion at vertex {} of rule `{rule}`: no certificate can be stated",
                insertion.vertex
            );
        }
    }
    let certificate = if factors.is_empty() {
        InputCertificate::Exact
    } else {
        InputCertificate::Product(factors)
    };
    Ok((certificate, shown.join(" ")))
}

/// THE capture point (lane-sink cp; design S10 on the factorised pipeline):
/// the root-scope record `record` with `prefactor` is lowered by vakint's
/// staged factorised entry (contraction, tensor reduction and lowering in
/// vakint, `stages::lower` with `StageInput::FactorizedClosure`) instead of
/// being evaluated, under `capture_only().allowing(Local)` (a loop-free cut
/// gives a Local remnant), with its validity certificate, inside the capture
/// owner, vakint's strict scope and a guarded window. Checks (R2/R10/R12): no
/// ordinary-path leaf, only Local remnants, no stage d/e site, the capture
/// exact through ε^-1 at least (the pole part), no open index rename, no
/// GammaLoop momentum, no `k`, no ε in a spectator; the record's flavour
/// placeholders are renamed back inside the capture. The capture goes to
/// the root; the record contributes 0 to the immediate value.
#[allow(clippy::too_many_arguments)]
pub(super) fn capture_record(
    vakint: &Vakint,
    settings: &VakintSettings,
    record: &vakint::p_integral::factorized::FactorizedNumerator,
    prefactor: &Atom,
    flavour: &[(Symbol, Symbol)],
    index_renames: &[(Atom, Atom)],
    id: usize,
    loops: usize,
) -> Result<()> {
    use vakint::stages::{InputValidity, StageInput};
    let (graph, term, depth, label, provenance, external) = RECORD_CAPTURE.with(|slot| {
        let slot = slot.borrow();
        let c = slot.as_ref().expect("record capture active");
        (
            c.slot.graph.clone(),
            c.term,
            c.slot.depth,
            c.slot.label.clone(),
            c.slot.provenance.clone(),
            c.slot.external.clone(),
        )
    });
    let kind = if loops <= 1 { TermKind::K1TreeCut } else { TermKind::K2Boundary };
    let what = format!("graph {graph} term {term} (record {}, {loops} loop(s))", record.label);
    refuse_in_quotient_scope(&what)?;
    if !index_renames.is_empty() {
        refuse!("{what}: the record renames {} open index(es); a capture cannot rename them back (R10)", index_renames.len());
    }
    if loops as i64 > depth {
        refuse!("{what}: {loops} loops exceed the request depth {depth} (R12)");
    }
    let epsilon = vakint_parse!(&settings.epsilon_symbol)
        .map_err(|error| refusal(format!("{what}: the epsilon symbol: {error}")))?
        .get_symbol()
        .ok_or_else(|| refusal(format!("{what}: vakint's epsilon is not a symbol")))?;
    let holes = REQUEST.with(|slot| {
        slot.borrow().as_ref().map(|state| state.necklace_holes.clone()).unwrap_or_default()
    });
    let (certificate, shown) = record_certificate(record, prefactor, epsilon, depth, &holes, &what)?;
    let mut lower = LowerOptions::default();
    lower.remnant = RemnantPolicy::capture_only().allowing(RemnantReason::Local);
    lower.origin = format!("{label}/id{id}/{}", kind.as_str());
    lower.provenance = provenance;
    lower.inputs = InputValidity::PerInput(vec![certificate]);
    let records = std::slice::from_ref(record);
    let prefactors = std::slice::from_ref(prefactor);
    let window = LoweringWindow(super::ScopedSlot::enter(
        &ARMED,
        ArmedTerm {
            kind: ArmKind::Lowering(kind),
            depth,
            graph: graph.clone(),
            term,
            origin: format!("{label}/record"),
            provenance: BTreeMap::new(),
            external: external.clone(),
            lowered: None,
            lower: LowerSummary::default(),
            merge: MergeReport::default(),
        },
    ));
    let (lowered, census_before, census_after) =
        super::strict::with_owner(super::strict::Owner::Capture, || {
            let before = vakint::p_integral::route_census::snapshot();
            let lowered = vakint::p_integral::route_census::in_strict_scope(|| {
                idenso::strict::owned_by_vakint(|| {
                    vakint::stages::lower(
                        vakint,
                        settings,
                        StageInput::FactorizedClosure { records, prefactors },
                        &lower,
                    )
                })
            });
            lowering_probe();
            (lowered, before, vakint::p_integral::route_census::snapshot())
        });
    let inside = window.close()?;
    let (mut capture, stats) = lowered.map_err(|error| {
        refusal(format!("{what}: the staged factorised lowering refused the record (R1/R3): {error} [certificate {shown}]"))
    })?;
    if inside.is_some() {
        refuse!("{what}: a capture was made inside the record lowering window (R5)");
    }
    check_no_deferred_sites(&census_before, &census_after, &what)?;
    // R2: accounting, remnants
    if stats.accounting.via_ordinary != 0 {
        refuse!("{what}: {} leaf/leaves went through the ordinary path (R2)", stats.accounting.via_ordinary);
    }
    if let Some(reason) = capture
        .remnant()
        .counts
        .keys()
        .chain(stats.remnant_counts.keys())
        .find(|reason| **reason != RemnantReason::Local)
    {
        refuse!("{what}: a remnant of reason {reason:?}; only Local is captured (R2)");
    }
    // the certificate: the pole part must be exact (absolute order -1)
    if let Some(bound) = capture.exact_through_bound()
        && bound < -1
    {
        refuse!("{what}: the capture is exact only through ε^{bound} (< -1): the certificate {shown} does not cover the pole part (R12)");
    }
    // flavour placeholders back (a symbol rename inside the capture)
    for (original, placeholder) in flavour {
        capture
            .rename_head(&Atom::var(*placeholder), &Atom::var(*original))
            .map_err(|error| refusal(format!("{what}: renaming the flavour placeholder back: {error}")))?;
    }
    // R10 on spectators and remnant summands
    let mut spectators = BTreeSet::new();
    for row in capture.rows() {
        spectators.insert(row.spectator.clone());
    }
    for atom in &spectators {
        check_record_atom(atom, epsilon, false, Some(&external), &what, "spectator")?;
    }
    // the record's external tensors are placeholders; what a spectator may
    // still carry is the record's ONE external momentum p(x) (the projector
    // normalisation `dot(p(x),p(x))^n`, vakint notation): one label per capture
    let mut labels = BTreeSet::new();
    for atom in &spectators {
        atom.visitor(&mut |view| {
            if let AtomView::Fun(f) = view
                && f.get_symbol() == S.p
            {
                labels.insert(view.to_owned());
                return false;
            }
            true
        });
    }
    if labels.len() > 1 {
        refuse!(
            "{what}: the spectators carry {} momenta {:?}; only the record's external is admitted (R10)",
            labels.len(),
            labels.iter().map(|l| l.to_string()).collect::<Vec<_>>()
        );
    }
    let value = capture.remnant().value.expand();
    let summands = match value.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
        _ if value.is_zero() => Vec::new(),
        _ => vec![value.clone()],
    };
    for summand in &summands {
        check_record_atom(summand, epsilon, true, Some(&external), &what, "remnant summand")?;
    }
    attach_static_scalars(&mut capture, &what)?;
    let mut summary = LowerSummary::default();
    summary.add(&stats);
    RECORD_CAPTURE.with(|slot| -> Result<()> {
        let mut slot = slot.borrow_mut();
        let c = slot.as_mut().expect("record capture active");
        for r in &stats.factorized {
            c.slot.stats.fc_contract_s += r.contract_seconds;
            c.slot.stats.fc_split_s += r.split_seconds;
            c.slot.stats.fc_tensor_reduce_s += r.tensor_reduce_seconds;
            c.slot.stats.fc_lower_s += r.lower_seconds;
        }
        let term = c.term;
        c.slot.push_term(id, kind, term, loops, capture, summary, "record")?;
        c.slot.stats.boundary_terms += 1;
        if kind == TermKind::K1TreeCut {
            c.slot.stats.k1_boundary += 1;
        }
        Ok(())
    })
}

/// Run `f` (nested GammaLoop work requested from inside a capture call: the
/// soft-side coefficient C_j of an IR hard record) as on the plain leg: the
/// capture window and the record capture are suspended (evaluations and
/// cache lookups are allowed), and its census events are the root's (as the
/// immediate callback's on the plain leg).
fn nested_from_capture<T>(f: impl FnOnce() -> T) -> T {
    // the armed term comes back also when `f` unwinds (lane-r12gl audit)
    struct Rearm(Option<ArmedTerm>);
    impl Drop for Rearm {
        fn drop(&mut self) {
            let armed = self.0.take();
            let _ = ARMED.try_with(|slot| {
                if let Ok(mut slot) = slot.try_borrow_mut() {
                    *slot = armed;
                }
            });
        }
    }
    let _rearm = Rearm(ARMED.with(|slot| slot.borrow_mut().take()));
    suspended(|| super::strict::with_owner(super::strict::Owner::Root, f))
}

/// THE capture point of a claimed root's IR correction (lane-sink cp; the
/// linear form of lane irlin): the IR hard record `record` with `prefactor`
/// is lowered by vakint's staged LINEAR factorised entry
/// (`lower_factorized_closure_staged_linear`): vakint contracts and
/// tensor-reduces it, the soft-side coefficient C_j of every structure T_j
/// (`coefficient`, the immediate callback, computed immediately and cached)
/// is put into the coefficients before lowering, so every captured block
/// carries its C_j. Certificate: the record's coefficients as a root record's
/// ([`record_certificate`]: the prefactor and `ct:` insertions exact with
/// their ε valuation, a skeleton hole of the open necklace term truncated at
/// the request depth; another insertion is refused, R12); C_j, a pole
/// polynomial, is exact. The record's own truncation at `depth`
/// (ε^(extra−1)) is vakint's evaluation order; the capture must be exact
/// through ε^-1 after the product with C_j.
/// Policy `capture_only().allowing(Local)`, strict scope, capture owner,
/// guarded window (suspended while C_j is computed); R10 on spectators and
/// remnant summands, and no renamed open index of the record in them;
/// flavour placeholders renamed back. Kind K3, hook `ir`.
#[allow(clippy::too_many_arguments)]
pub(super) fn capture_record_linear(
    slot: &mut RootSlot,
    term: TermLabel,
    vakint: &Vakint,
    settings: &VakintSettings,
    record: &vakint::p_integral::factorized::FactorizedNumerator,
    prefactor: &Atom,
    flavour: &[(Symbol, Symbol)],
    index_renames: &[(Atom, Atom)],
    id: usize,
    loops: usize,
    depth: usize,
    root_externals: &[usize],
    // the correction's soft pole bound (R*'s forest bound; `None`: no IR
    // soft side known, vakint then refuses a truncated record)
    soft_pole: Option<u32>,
    coefficient: &mut dyn FnMut(&Atom, u32) -> std::result::Result<Atom, String>,
) -> Result<bool> {
    use vakint::stages::InputValidity;
    let kind = TermKind::K3IrOuter;
    let what = format!("graph {} term {term} (IR record {}, {loops} loop(s), depth {depth})", slot.graph, record.label);
    refuse_in_quotient_scope(&what)?;
    let epsilon = vakint_parse!(&settings.epsilon_symbol)
        .map_err(|error| refusal(format!("{what}: the epsilon symbol: {error}")))?
        .get_symbol()
        .ok_or_else(|| refusal(format!("{what}: vakint's epsilon is not a symbol")))?;
    let mut lower = LowerOptions::default();
    lower.remnant = RemnantPolicy::capture_only().allowing(RemnantReason::Local);
    lower.origin = format!("{}/id{id}/{}", slot.label, kind.as_str());
    lower.provenance = slot.provenance.clone();
    // a skeleton hole's `e_j` is truncated at the REQUEST depth T (as in a
    // root record): the open necklace term's holes, by vertex
    let holes = REQUEST.with(|state| {
        state.borrow().as_ref().map(|state| state.necklace_holes.clone()).unwrap_or_default()
    });
    let (certificate, shown) = record_certificate(record, prefactor, epsilon, slot.depth, &holes, &what)?;
    lower.inputs = InputValidity::PerInput(vec![certificate]);
    let records = std::slice::from_ref(record);
    let prefactors = std::slice::from_ref(prefactor);
    let window = LoweringWindow(super::ScopedSlot::enter(
        &ARMED,
        ArmedTerm {
            kind: ArmKind::Lowering(kind),
            depth: slot.depth,
            graph: slot.graph.clone(),
            term,
            origin: format!("{}/ir", slot.label),
            provenance: BTreeMap::new(),
            external: slot.external.clone(),
            lowered: None,
            lower: LowerSummary::default(),
            merge: MergeReport::default(),
        },
    ));
    // C_j goes to vakint as computed: invariants of the record's external
    // legs and of the claimed root's external legs (`root_externals`, the
    // root graph's edge ids) travel as `fc_tensor_*` placeholders
    // (lane-stages/cr); anything
    // else vakint refuses with a named reason, which is a hard error here.
    // The record's flavour symbols (`nf`) are opaque placeholders in vakint
    // (its reader reserves `nf`; uncontracted.rs `rename_flavour`); a C_j
    // carrying n_f (a soft side with a fermion loop: Q L4 1654, 1665) gets the
    // same placeholders, so the capture holds ONE spelling of n_f and the
    // rename back below is a plain rename (it refused "nf already occurs").
    let mut staged = |_record: usize, structure: &Atom, weight: u32| {
        nested_from_capture(|| coefficient(structure, weight)).map(|value| {
            flavour.iter().fold(value, |value, (original, placeholder)| {
                value.replace(Atom::var(*original)).with(Atom::var(*placeholder))
            })
        })
    };
    let lowered = super::strict::with_owner(super::strict::Owner::Pending, || {
        vakint::p_integral::route_census::in_strict_scope(|| {
            idenso::strict::owned_by_vakint(|| {
                vakint::p_integral::factorized::lower_factorized_closure_staged_linear_with_root_externals(
                    vakint,
                    settings,
                    records,
                    prefactors,
                    &lower,
                    root_externals,
                    soft_pole,
                    &mut staged,
                )
            })
        })
    });
    drop(staged);
    let inside = window.close()?;
    super::strict::reassign(super::strict::Owner::Pending, super::strict::Owner::Capture);
    let (mut capture, stats) = lowered.map_err(|error| {
        refusal(format!("{what}: the staged linear factorised lowering refused the record (R1/R3): {error} [certificate {shown}]"))
    })?;
    if inside.is_some() {
        refuse!("{what}: a capture was made inside the IR record lowering window (R5)");
    }
    if stats.accounting.via_ordinary != 0 {
        refuse!("{what}: {} leaf/leaves went through the ordinary path (R2)", stats.accounting.via_ordinary);
    }
    if let Some(reason) = capture
        .remnant()
        .counts
        .keys()
        .chain(stats.remnant_counts.keys())
        .find(|reason| **reason != RemnantReason::Local)
    {
        refuse!("{what}: a remnant of reason {reason:?}; only Local is captured (R2)");
    }
    if let Some(bound) = capture.exact_through_bound()
        && bound < -1
    {
        refuse!("{what}: the capture is exact only through ε^{bound} (< -1) after the product with C_j (R12)");
    }
    for (original, placeholder) in flavour {
        capture
            .rename_head(&Atom::var(*placeholder), &Atom::var(*original))
            .map_err(|error| refusal(format!("{what}: renaming the flavour placeholder back: {error}")))?;
    }
    let mut spectators = BTreeSet::new();
    for row in capture.rows() {
        spectators.insert(row.spectator.clone());
    }
    // the record's renamed open indices (lane nocontract's port names) are
    // closed by the structures T_j, whose scalar C_j replaced them: none may
    // reach a captured atom (R10; the capture cannot rename them back)
    let renamed_in = |atom: &Atom| index_renames.iter().find(|(_, renamed)| atom.as_view().contains(renamed.as_view())).map(|(original, renamed)| format!("{renamed} (for {original})"));
    for atom in &spectators {
        check_record_atom(atom, epsilon, false, Some(&slot.external), &what, "spectator")?;
        if let Some(index) = renamed_in(atom) {
            refuse!("{what}: the renamed open index {index} reaches a spectator (R10)");
        }
    }
    let value = capture.remnant().value.expand();
    let summands = match value.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
        _ if value.is_zero() => Vec::new(),
        _ => vec![value.clone()],
    };
    for summand in &summands {
        check_record_atom(summand, epsilon, true, Some(&slot.external), &what, "remnant summand")?;
        if let Some(index) = renamed_in(summand) {
            refuse!("{what}: the renamed open index {index} reaches a remnant summand (R10)");
        }
    }
    attach_static_scalars(&mut capture, &what)?;
    let mut summary = LowerSummary::default();
    summary.add(&stats);
    for r in &stats.factorized {
        slot.stats.fc_contract_s += r.contract_seconds;
        slot.stats.fc_split_s += r.split_seconds;
        slot.stats.fc_tensor_reduce_s += r.tensor_reduce_seconds;
        slot.stats.fc_lower_s += r.lower_seconds;
    }
    slot.push_term(id, kind, term, loops, capture, summary, "ir")?;
    slot.stats.ir_records_captured += 1;
    Ok(true)
}

/// The owner's static insertion form on the capture route (lane-rows2): a
/// record's hole vertex is `Σ_m ε^(−p) C x^m × T` with `C` an opaque static
/// scalar; the capture keeps `C` opaque in its rows (a channel, never a
/// partition symbol: its colour and n_f stay inside its series) and carries
/// the table `C → (ε^p c_m, exact through p + a)` in its header, which stage
/// e) substitutes ([`vakint::stages::StageHeader::scalars`]). The record's
/// certificate states the hole's truncation ([`record_certificate`]).
fn attach_static_scalars(capture: &mut vakint::stages::LoweredCapture, what: &str) -> Result<()> {
    let mut symbols = BTreeSet::new();
    for row in capture.rows() {
        symbols.extend(super::insertions::static_scalars_in(row.spectator));
        symbols.extend(super::insertions::static_scalars_in(&row.context.head));
    }
    symbols.extend(super::insertions::static_scalars_in(&capture.remnant().value));
    if symbols.is_empty() {
        return Ok(());
    }
    let mut table = BTreeMap::new();
    for symbol in symbols {
        let data = super::insertions::static_scalar_data(symbol)?;
        table.insert(
            symbol.get_name().to_owned(),
            vakint::stages::OpaqueScalar {
                value: data.series.clone(),
                exact_through: i64::from(data.pole) + data.exact_through,
            },
        );
    }
    capture
        .add_opaque_scalars(table)
        .map_err(|error| refusal(format!("{what}: the static insertion scalars' table: {error}")))
}

/// R10 for a record capture's atoms: no vakint `k(·)`, no GammaLoop momentum
/// (edge, vector, loop, external), no UNKNOWN master coefficient, no ε in a
/// spectator, no `log` outside a remnant summand. (The external tensors are
/// content-addressed placeholders `fc_tensor_*` whose table travels in the
/// header and is substituted by `finalize`.)
fn check_record_atom(
    atom: &Atom,
    epsilon: Symbol,
    remnant: bool,
    external: Option<&Atom>,
    what: &str,
    role: &str,
) -> Result<()> {
    if !remnant && atom.contains_symbol(epsilon) {
        refuse!("{what}: the {role} {atom} carries epsilon (R10)");
    }
    if atom.contains_symbol(vakint::truncation_guard::unknown_coefficient_symbol()) {
        refuse!("{what}: the {role} {atom} carries an UNKNOWN master coefficient (R10)");
    }
    let mut bad = None;
    atom.visitor(&mut |view| {
        if bad.is_some() {
            return false;
        }
        if let AtomView::Fun(function) = view {
            let symbol = function.get_symbol();
            if symbol == S.k
                || symbol == GS.emr_mom
                || symbol == GS.emr_vec
                || symbol == GS.loop_mom
                || symbol == GS.external_mom
                || (!remnant && symbol == Symbol::LOG)
            {
                bad = Some(view.to_owned());
                return false;
            }
        }
        true
    });
    if let Some(bad) = bad {
        refuse!("{what}: the {role} {atom} carries {bad} (R10)");
    }
    Ok(())
}

// ---------------------------------------------------------------- necklaces

/// H11: the necklace term `index` of `skeleton_counterterm` begins.
pub(super) fn begin_necklace(index: usize, holes: &[(usize, usize, usize)]) {
    if !requested() {
        return;
    }
    REQUEST.with(|slot| {
        if let Some(state) = slot.borrow_mut().as_mut() {
            state.necklace = index as u32;
            state.necklace_start = Some(state.roots.len());
            state.necklace_holes = holes.to_vec();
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
                // the record captures' tensor table (caller notation)
                for tensor in capture.header().tensors().values() {
                    atoms.insert(tensor.clone());
                }
            }
            state.necklace_holes.clear();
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
    let finished = super::expression::RStarIntegrand::finish_record_value(value.clone(), 0)?;
    let regulated =
        Integrated::regulated_for_expansion_in(&finished, epsilon, "sink_terminal_poles")?;
    Ok(-regulated.series(epsilon, 0, -1)?.to_atom().expand())
}

#[cfg(test)]
pub(super) fn test_state() -> (bool, bool, usize) {
    (requested(), armed(), REQUESTS_ACTIVE.load(Ordering::SeqCst))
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
        },
        || {
            begin_necklace(1, &[]);
            let slot = claim("test", RootClosure::Metric, EdgeIndex::from(edge))?
                .ok_or_else(|| eyre::eyre!("no slot"))?;
            deliver(slot, &Atom::Zero)?;
            end_necklace(restore)
        },
    )?;
    Ok(harvest)
}

/// Tests: [`check_record_atom`].
#[cfg(test)]
pub(super) fn check_atom_for_tests(atom: &Atom, epsilon: Symbol, allow_epsilon: bool) -> Result<()> {
    check_record_atom(atom, epsilon, allow_epsilon, Some(&function!(S.p, 2)), "test", "atom")
}
