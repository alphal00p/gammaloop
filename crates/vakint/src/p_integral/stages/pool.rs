//! Pooled stage d): what the linked vakint offers a pool ([`POOL_CAPABILITY`]).
//!
//! A caller that pools the stage-d requests of several buckets (in process,
//! or through route (B): a PBatch contribution per bucket in round 1, reduced
//! by RustRed's batch runner, consumed in round 2) checks this constant at
//! start, as it checks the other capabilities of the vakint it links. The
//! census keys of the pooled routes are listed in
//! [`crate::p_integral::route_census::SITES`] (`route:vakint_p_pool`,
//! `route:vakint_p_pool_single`, `route:vakint_p_pool_one_by_one`,
//! `fallback:vakint_p_pool_joint`, `route:vakint_p_batch`,
//! `route:vakint_p_batch_single`, `route:vakint_p_batch_one_by_one`,
//! `route:vakint_p_zero_sector_dropped`).
//!
//! The pool itself ([`reduce_pool`], V1 with the call planner V3 and the
//! report V4 of the pooled stage d)): stage d) of several buckets, each
//! member's result equal to its stand-alone [`reduce`](super::reduce) (in value always; in
//! bytes with `Own` guards and every right-hand side on the joint per-input
//! or the one-by-one route, references on the same RustRed and library).
//!
//! BOUND: with [`crate::RustRedPSweepSettings::memory_bound`] every call of
//! the pool is RustRed's memory-bounded call (chunk1). A right-hand side whose
//! result is summed from several chunks gets the united conditions of its
//! chunks, sorted ([`PoolRhsGuards::OwnChunkedSorted`]: value equal, bytes may
//! differ); a key above the bound fails its call ([`PoolError::Call`],
//! [`PoolError::over_bound`]).

// `PoolError` and `PoolOutcome` carry a `StageError` and a member's reduced capture by value (the
// interface the caller builds on); they are made once per pool or member, never in a loop.
#![allow(clippy::result_large_err, clippy::large_enum_variant)]

use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;

use rustred::propagator::library::{PChannelOutcome, PReduction};
use serde::{Deserialize, Serialize};
use symbolica::atom::AtomCore;

use super::{
    LoweredCapture, ReduceOptions, ReduceStats, ReducedCapture, ResourceProbe, ResourceRecord,
    StageError, StageHeader, TerminalContext, add_context, assemble, check_staged_here,
};
use crate::p_integral::route_census::{self, Site};
use crate::rustred_evaluation::p_integral as rr;
use crate::rustred_evaluation::p_pool::{self, MemberState, PoolEngine};
use crate::{Vakint, VakintError, VakintSettings};

/// What the linked vakint offers a pooled stage d) ([`POOL_CAPABILITY`]).
///
/// `non_exhaustive`: a later version adds fields (version 2: the PBatch
/// schema strings of route (B)). Read the fields; to test a check against
/// another value, copy the constant and set its public fields.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct PoolCapability {
    /// 1: the in-process pool (`stages::reduce_pool`, Stage 0 = one member),
    /// the deferred Off request, the census keys of the pooled routes and the
    /// zero-sector drop (present, off by default). 2: in addition the PBatch
    /// unit of route (B) (round 1 writes the contribution, round 2 consumes
    /// the runner's result), with its schema strings.
    pub version: u32,
    /// Joint calls run in RustRed's per-input mode by default
    /// (`PoolGuards::Own`): each right-hand side gets its own terms and its
    /// own nonzero conditions in single-run order, so a member's reduced
    /// capture equals its stand-alone `stages::reduce` (in value always, in
    /// bytes under the conditions of the pool's documentation).
    pub per_input: bool,
    /// Joint calls are RustRed's reported call (no internal retry, no
    /// message on standard error): a typed decline is redone one right-hand
    /// side at a time with the stand-alone requests and counted
    /// (`route:vakint_p_pool_one_by_one`, the reason in the pool report);
    /// every other failure fails the call. No unreported route.
    pub reported: bool,
    /// The in-call memory bound is available
    /// ([`crate::RustRedPSweepSettings::memory_bound`], mapped to RustRed's
    /// chunked calls): `false` in version 1, `true` from the pin with chunk1.
    pub chunked: bool,
    /// Version 2: the route (B) files this vakint writes and reads (round 1
    /// writes the contribution and its index, round 2 consumes the runner's
    /// result and statistics; `FORMAT.md` section 9).
    pub pbatch: Option<PBatchSchemas>,
}

/// The schema strings of route (B) ([`PoolCapability::pbatch`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct PBatchSchemas {
    pub contribution: &'static str,
    pub result: &'static str,
    pub error: &'static str,
    pub stats: &'static str,
    pub index: &'static str,
}

/// The pool capability of this vakint: version 2 (route (B), gate 2), with
/// the in-call memory bound (`chunked`, chunk1).
pub const POOL_CAPABILITY: PoolCapability = PoolCapability {
    version: 2,
    per_input: true,
    reported: true,
    chunked: true,
    pbatch: Some(PBatchSchemas {
        contribution: rustred::propagator::batch::P_BATCH_CONTRIBUTION_SCHEMA,
        result: rustred::propagator::batch::P_BATCH_RESULT_SCHEMA,
        error: rustred::propagator::batch::P_BATCH_ERROR_SCHEMA,
        stats: rustred::propagator::batch::P_BATCH_STATS_SCHEMA,
        index: super::pbatch::PBATCH_INDEX_SCHEMA,
    }),
};

// ---------------------------------------------------------------- V1: the pool

/// One bucket of a pool: its merged capture, kept apart from the others.
#[derive(Clone, Copy, Debug)]
pub struct PoolMember<'a> {
    /// Opaque and unique within the call (e.g. `bucket:<id>`): it appears in
    /// errors, the pool report and the member's share, never in a capture,
    /// an entry, a digest or a RustRed request.
    pub tag: &'a str,
    pub capture: &'a LoweredCapture,
}

/// The guards (nonzero conditions) each right-hand side of a joint call
/// gets ([`PoolOptions::guards`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum PoolGuards {
    /// Its own conditions in single-run order (RustRed's per-input mode):
    /// the member's capture equals its stand-alone reduction.
    #[default]
    Own,
    /// The call's mixed conditions (less memory; the bytes of a member's
    /// capture then depend on its pool mates, not its values).
    Shared,
}

/// What a joint call RustRed declines with a typed reason becomes
/// ([`PoolOptions::on_joint_decline`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum JointDecline {
    /// Each right-hand side of the call is reduced alone with the request
    /// `reduce` sends (`route:vakint_p_pool_one_by_one`, accepted under
    /// strict).
    #[default]
    OneByOne,
    /// The call fails ([`PoolError::Call`]), counted at the fallback site
    /// `fallback:vakint_p_pool_joint` (refused under strict).
    Fail,
}

/// The options of [`reduce_pool`] ([`ReduceOptions::pool`]); ignored by
/// [`reduce`](super::reduce). Start from [`Default`] and use the builders.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct PoolOptions {
    /// The most right-hand sides of one joint call (default 16; `usize::MAX`:
    /// one call per loop count).
    pub max_rhs_per_call: usize,
    /// The most distinct keys of one joint call (default none); a right-hand
    /// side over it goes alone.
    pub max_union_keys_per_call: Option<u64>,
    /// Right-hand sides of fewer loops go alone, as in [`reduce`](super::reduce) (default 2).
    pub min_loops: u8,
    pub guards: PoolGuards,
    pub on_joint_decline: JointDecline,
    /// The bytes of a joint call's resident floor ([`plan_pool`]); none by
    /// default (calibrated by measurement, then set by the caller).
    pub memory_model: Option<PoolMemoryModel>,
}

impl Default for PoolOptions {
    fn default() -> Self {
        Self {
            max_rhs_per_call: 16,
            max_union_keys_per_call: None,
            min_loops: 2,
            guards: PoolGuards::Own,
            on_joint_decline: JointDecline::OneByOne,
            memory_model: None,
        }
    }
}

/// The resident floor of one joint call in bytes ([`plan_pool`]):
/// `base + per_union_key × N + per_rhs_union_key × K × N + per_input_pair ×
/// P` for K right-hand sides, N distinct keys and P input pairs (the dense
/// K × N patches and probe inputs of the joint recording are the K × N
/// term). No default values: the constants come from measurement.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct PoolMemoryModel {
    pub base: u64,
    pub per_union_key: u64,
    pub per_rhs_union_key: u64,
    pub per_input_pair: u64,
}

impl PoolMemoryModel {
    pub fn new(base: u64, per_union_key: u64, per_rhs_union_key: u64, per_input_pair: u64) -> Self {
        Self {
            base,
            per_union_key,
            per_rhs_union_key,
            per_input_pair,
        }
    }

    /// The floor of a call of `rhs` right-hand sides, `union_keys` distinct
    /// keys and `input_pairs` input pairs (saturating).
    pub fn floor(&self, rhs: usize, union_keys: usize, input_pairs: usize) -> u64 {
        let (k, n, p) = (rhs as u64, union_keys as u64, input_pairs as u64);
        self.base
            .saturating_add(self.per_union_key.saturating_mul(n))
            .saturating_add(self.per_rhs_union_key.saturating_mul(k).saturating_mul(n))
            .saturating_add(self.per_input_pair.saturating_mul(p))
    }
}

impl PoolOptions {
    pub fn with_max_rhs_per_call(mut self, max: usize) -> Self {
        self.max_rhs_per_call = max;
        self
    }

    pub fn with_max_union_keys_per_call(mut self, max: Option<u64>) -> Self {
        self.max_union_keys_per_call = max;
        self
    }

    pub fn with_min_loops(mut self, min_loops: u8) -> Self {
        self.min_loops = min_loops;
        self
    }

    pub fn with_guards(mut self, guards: PoolGuards) -> Self {
        self.guards = guards;
        self
    }

    pub fn with_on_joint_decline(mut self, decline: JointDecline) -> Self {
        self.on_joint_decline = decline;
        self
    }

    pub fn with_memory_model(mut self, model: Option<PoolMemoryModel>) -> Self {
        self.memory_model = model;
        self
    }
}

/// The calls [`reduce_pool`] would make ([`plan_pool`]).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub struct PoolPlan {
    pub calls: Vec<PlannedPoolCall>,
}

/// One call of a [`PoolPlan`].
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub struct PlannedPoolCall {
    pub loops: usize,
    /// In the order [`reduce_pool`] gives them to the call.
    pub rhs: Vec<PoolSlot>,
    /// Distinct `(presentation, powers)` keys of its right-hand sides.
    pub union_keys: usize,
    pub input_pairs: usize,
    pub presentations: Vec<u32>,
    /// [`PoolMemoryModel::floor`] when the options have a model.
    pub resident_floor_bytes: Option<u64>,
}

/// The calls [`reduce_pool`] would make for these members and options (V8),
/// from the coefficient fold alone (no RustRed work): per call its loop
/// count, right-hand sides, distinct keys, input pairs, top presentations
/// and, with [`PoolOptions::memory_model`], its resident floor. A member
/// whose sweep would need packages is planned as if it had none (its Off
/// requests are known before its sweeps). Refused as [`reduce_pool`] refuses.
pub fn plan_pool(
    vakint: &Vakint,
    settings: &VakintSettings,
    members: &[PoolMember<'_>],
    options: &ReduceOptions,
) -> Result<PoolPlan, PoolError> {
    let pool = &options.pool;
    refuse(vakint, settings, members, pool)?;
    let to_pool = |error: StageError| PoolError::Refused {
        pool: vec![error],
        members: Vec::new(),
    };
    let handle = vakint.p_library().map_err(|error| to_pool(error.into()))?;
    let engine =
        PoolEngine::new(vakint, settings, &handle, false).map_err(|error| to_pool(error.into()))?;
    refuse_unbounded_chunking(&engine).map_err(to_pool)?;
    let tags: Vec<&str> = members.iter().map(|member| member.tag).collect();
    let mut slots = Vec::new();
    let mut keys: Vec<BTreeSet<(u32, Vec<i64>)>> = Vec::new();
    for (index, member) in members.iter().enumerate() {
        let contexts = member
            .capture
            .groups
            .iter()
            .map(|(context, group)| (context.canonical(), group.folded.clone()))
            .collect();
        let state = engine.prepare(contexts).map_err(|error| PoolError::Member {
            index,
            tag: tags[index].to_owned(),
            error: error.into(),
        })?;
        let texts: Vec<String> = member
            .capture
            .groups
            .keys()
            .map(TerminalContext::canonical)
            .collect();
        for (off, own) in engine.planned_slots(&state) {
            slots.push(Planned {
                member: index,
                context: texts[off.context].clone(),
                channel: channel_key(&off.channel),
                off,
            });
            keys.push(own.into_iter().collect());
        }
    }
    let calls = plan(&slots, &tags, pool, |index| Ok(keys[index].clone()))?;
    Ok(PoolPlan {
        calls: calls
            .into_iter()
            .map(|(loops, rhs)| {
                let union: BTreeSet<&(u32, Vec<i64>)> =
                    rhs.iter().flat_map(|&index| &keys[index]).collect();
                let input_pairs = rhs.iter().map(|&index| slots[index].off.input_pairs).sum();
                PlannedPoolCall {
                    loops,
                    union_keys: union.len(),
                    input_pairs,
                    presentations: union
                        .iter()
                        .map(|(presentation, _)| *presentation)
                        .collect::<BTreeSet<_>>()
                        .into_iter()
                        .collect(),
                    resident_floor_bytes: pool
                        .memory_model
                        .map(|model| model.floor(rhs.len(), union.len(), input_pairs)),
                    rhs: rhs
                        .iter()
                        .map(|&index| pool_slot(&slots, &tags, index))
                        .collect(),
                }
            })
            .collect(),
    })
}

/// The report's record of the planned right-hand side `index`.
fn pool_slot(slots: &[Planned], tags: &[&str], index: usize) -> PoolSlot {
    let slot = &slots[index];
    PoolSlot {
        member: slot.member,
        tag: tags[slot.member].to_owned(),
        context: slot.context.clone(),
        channel: slot.channel.clone(),
        input_pairs: slot.off.input_pairs,
    }
}

/// The result of [`reduce_pool`]: one outcome per member, in member order,
/// and the shared calls once.
#[derive(Debug)]
#[non_exhaustive]
pub struct PooledReduce {
    pub members: Vec<PoolOutcome>,
    /// Not part of any capture, digest or binding.
    pub report: PoolReport,
}

/// One member's outcome.
#[derive(Debug)]
#[non_exhaustive]
pub enum PoolOutcome {
    /// Equal to [`reduce`](super::reduce) of the member alone: in value always, in bytes
    /// with `Own` guards and every right-hand side on the joint per-input or
    /// the one-by-one route (the module's documentation).
    Reduced {
        capture: ReducedCapture,
        stats: ReduceStats,
    },
    /// The member's sweep needs packages: the same error [`reduce`](super::reduce) returns
    /// (a sweep campaign). The member took no part in the shared calls.
    Campaign(StageError),
}

/// The refusals and failures of [`reduce_pool`].
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum PoolError {
    /// Before any work, every offender: `pool` the reasons of the pool
    /// (empty, the settings' staged preconditions, request concurrency above
    /// one, an arithmetic RustRed's joint call refuses), `members` each member
    /// whose header does not match the settings' or whose tag repeats an
    /// earlier one.
    #[error("the pool is refused before any work: {}", refusals(pool, members))]
    Refused {
        pool: Vec<StageError>,
        members: Vec<(usize, String, StageError)>,
    },
    /// The first error of a member's own phase (its coefficient fold, its
    /// table work, its sweeps, a request of its own alone); nothing is
    /// returned for the others.
    #[error("pool member {index} ({tag}): {error}")]
    Member {
        index: usize,
        tag: String,
        error: StageError,
    },
    /// A shared call failed (an engine error, an echo mismatch, a declined
    /// call under [`JointDecline::Fail`], a key above the memory bound in
    /// any request of the call: [`PoolError::over_bound`]); `members` every
    /// member with a right-hand side in the call.
    #[error("a shared call of {loops} loops ({} right-hand sides; members {members:?}) failed: {error}", rhs.len())]
    Call {
        loops: usize,
        rhs: Vec<PoolSlot>,
        members: Vec<usize>,
        error: StageError,
    },
}

impl PoolError {
    /// BOUND: the stop of a [`PoolError::Call`] by the memory bound
    /// ([`crate::RustRedPSweepSettings::memory_bound`]): RustRed's refusal
    /// (the key whose own reduction exceeds the bound, the bound, the
    /// anonymous memory measured at the stop and at the chunk's start).
    pub fn over_bound(&self) -> Option<&rustred::propagator::chunking::PChunkRefusal> {
        match self {
            Self::Call { error, .. } => over_bound_of(error),
            _ => None,
        }
    }
}

/// The over-bound refusal behind a stage error, if any.
fn over_bound_of(error: &StageError) -> Option<&rustred::propagator::chunking::PChunkRefusal> {
    match error {
        StageError::Vakint(VakintError::RustRedEvaluation(error)) => error.chunk_over_bound(),
        _ => None,
    }
}

fn refusals(pool: &[StageError], members: &[(usize, String, StageError)]) -> String {
    pool.iter()
        .map(ToString::to_string)
        .chain(
            members
                .iter()
                .map(|(index, tag, error)| format!("member {index} ({tag}): {error}")),
        )
        .collect::<Vec<_>>()
        .join("; ")
}

/// One right-hand side of the pool: one member's Off request of one context
/// and channel.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
pub struct PoolSlot {
    pub member: usize,
    pub tag: String,
    /// The context's canonical text.
    pub context: String,
    /// vakint's channel order key (loops, head, scale power, spectator).
    pub channel: String,
    pub input_pairs: usize,
}

/// The route of a call or of one right-hand side.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
pub enum PoolRoute {
    /// Reduced in a joint call of two or more right-hand sides.
    Joint,
    /// Alone in its call (or below the loop floor): the request of
    /// [`reduce`](super::reduce).
    #[default]
    Single,
    /// Alone after its joint call was declined (the reason).
    OneByOne { reason: String },
}

/// The guards a right-hand side got.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[non_exhaustive]
pub enum PoolRhsGuards {
    /// Its own, in single-run order.
    #[default]
    Own,
    /// Summed from several chunks of a memory-bounded call
    /// ([`crate::RustRedPSweepSettings::memory_bound`]): the united
    /// conditions of its chunks (a superset of its own), sorted. Value equal
    /// to the unbounded result; bytes may differ.
    OwnChunkedSorted,
    /// The call's mixed set ([`PoolGuards::Shared`]).
    Shared,
}

/// One call of the pool, as made.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub struct PoolCall {
    pub index: usize,
    pub loops: usize,
    /// The top presentations of its right-hand sides.
    pub presentations: Vec<u32>,
    /// Result k answers `rhs[k]`.
    pub rhs: Vec<PoolSlot>,
    /// Distinct keys of the call: RustRed's count of the joint recording
    /// (after its merge) for a joint call that replays, otherwise the
    /// distinct `(presentation, powers)` keys of the call's inputs.
    pub union_keys: usize,
    pub input_pairs: usize,
    pub route: PoolRoute,
    /// Wall and process CPU seconds of the call (all its requests).
    pub seconds: f64,
    pub cpu_seconds: Option<f64>,
    /// The process's peak anonymous resident memory during the call
    /// (`RssAnon`, sampled every 200 ms).
    pub anon_peak_bytes: Option<u64>,
    /// With a memory bound: the largest excess of a chunk's sampled peak
    /// over the bound among the call's requests (RustRed's
    /// `PChunkReport::over_bound_bytes`; such a chunk was halved and redone);
    /// `None` when no request of the call was chunked.
    pub over_bound: Option<u64>,
    /// RustRed's joint recording and per-input guard pass (wall seconds).
    pub walk_seconds: f64,
    pub guard_seconds: f64,
    /// `PReduction.statistics` of the joint run (RustRed copies them into
    /// every result; they are recorded once here, and the request records of
    /// the call's right-hand sides carry none, so that sums do not count them
    /// K times).
    pub rule_applications: usize,
    pub peak_frontier_keys: usize,
    pub terminal_keys: usize,
}

/// One right-hand side of a member, as its share records it.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub struct PoolShareRhs {
    pub tag: String,
    pub context: String,
    pub channel: String,
    pub input_pairs: usize,
    /// RustRed's `p_inputs_digest` of its inputs (hex), checked against the
    /// joint call's echo.
    pub input_digest: String,
    /// `terms_blake3` of its own result (before the channel's other parts).
    pub terms_digest: String,
    pub route: PoolRoute,
    pub guards: PoolRhsGuards,
    /// The index of its call in the report.
    pub call: usize,
}

/// A member's part of the pool ([`ReduceStats::pool`]).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub struct PoolShare {
    pub pool_id: String,
    pub member_index: usize,
    pub members: usize,
    /// Copies of the records of the calls that hold its right-hand sides.
    pub calls: Vec<PoolCall>,
    pub rhs: Vec<PoolShareRhs>,
    /// Σ over its calls of the call's seconds × (its input pairs / the call's).
    pub attributed_seconds: f64,
    /// The member's own census counts: its own phase, and the pooled sites
    /// of its right-hand sides (the members' counts add up to the pool's).
    pub census: BTreeMap<String, u64>,
}

/// The shared calls of a pool, once.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub struct PoolReport {
    /// blake3 of the ordered (tag, lowered-capture fingerprint) of the
    /// members.
    pub pool_id: String,
    pub calls: Vec<PoolCall>,
    /// The census counts of the whole call (for information). Equal to the
    /// sum of the members' shares when every member is `Reduced`; the own
    /// phase of a `Campaign` member is counted here and in no share.
    pub census: BTreeMap<String, u64>,
    pub resources: ResourceRecord,
}

/// The peak of `RssAnon` of this process while a call runs: a thread that
/// reads `/proc/self/status` every 200 ms ([`PoolCall::anon_peak_bytes`]).
struct AnonSampler {
    stop: std::sync::Arc<std::sync::atomic::AtomicBool>,
    thread: Option<std::thread::JoinHandle<Option<u64>>>,
}

fn rss_anon_bytes() -> Option<u64> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    let line = status.lines().find(|line| line.starts_with("RssAnon:"))?;
    let kib: u64 = line.split_whitespace().nth(1)?.parse().ok()?;
    Some(kib * 1024)
}

impl AnonSampler {
    fn start() -> Self {
        let stop = std::sync::Arc::new(std::sync::atomic::AtomicBool::new(false));
        let flag = stop.clone();
        let thread = std::thread::Builder::new()
            .name("vakint-pool-anon".into())
            .spawn(move || {
                let mut peak = rss_anon_bytes();
                while !flag.load(std::sync::atomic::Ordering::Relaxed) {
                    std::thread::park_timeout(std::time::Duration::from_millis(200));
                    peak = peak.max(rss_anon_bytes());
                }
                peak
            })
            .ok();
        Self { stop, thread }
    }

    fn finish(mut self) -> Option<u64> {
        self.stop.store(true, std::sync::atomic::Ordering::Relaxed);
        let thread = self.thread.take()?;
        thread.thread().unpark();
        thread.join().ok().flatten().max(rss_anon_bytes())
    }
}

/// The counts the calling thread added while `work` ran, added to `census`.
fn window<T>(census: &mut BTreeMap<&'static str, u64>, work: impl FnOnce() -> T) -> T {
    let before = route_census::snapshot();
    let value = work();
    for (key, after) in route_census::snapshot() {
        let added = after.saturating_sub(before.get(key).copied().unwrap_or(0));
        if added != 0 {
            *census.entry(key).or_default() += added;
        }
    }
    value
}

/// The `last_stats` seconds (prepare, library) the calling thread added
/// while `work` ran, added to `seconds`.
fn timed<T>(seconds: &mut (f64, f64), work: impl FnOnce() -> T) -> T {
    let before = rr::last_stats();
    let value = work();
    let after = rr::last_stats();
    seconds.0 += (after.prepare_seconds - before.prepare_seconds).max(0.0);
    seconds.1 += (after.library_seconds - before.library_seconds).max(0.0);
    value
}

/// A campaign outcome of a member's phase, or its error.
fn campaign_or(error: VakintError) -> Result<StageError, VakintError> {
    use crate::rustred_evaluation::p_sweep::CampaignOutcome;
    match error.into_campaign() {
        Ok((context, campaign)) => Ok(StageError::from(VakintError::from_campaign(
            context, campaign,
        ))),
        Err(error) => Err(error),
    }
}

/// vakint's channel order key of `channel` (the canonical texts; never Atom
/// order).
fn channel_key(channel: &rr::Channel) -> String {
    format!(
        "{}\u{1f}{}\u{1f}{}\u{1f}{}",
        channel.loops,
        channel.head.to_canonical_string(),
        channel.scale_power,
        channel.coefficient.to_canonical_string()
    )
}

/// One right-hand side to plan: its member, its member-local slot and what
/// orders it.
struct Planned {
    member: usize,
    off: p_pool::OffSlot,
    context: String,
    channel: String,
}

/// The calls of the pool (V3): per loop count, the right-hand sides sorted by
/// (top-presentation set, context text, channel key, tag), cut greedily at
/// `max_rhs_per_call` and the union-key cap (a right-hand side over the cap
/// alone); below the loop floor each alone. Reproducible from the members.
fn plan(
    slots: &[Planned],
    tags: &[&str],
    options: &PoolOptions,
    mut keys: impl FnMut(usize) -> Result<BTreeSet<(u32, Vec<i64>)>, PoolError>,
) -> Result<Vec<(usize, Vec<usize>)>, PoolError> {
    let mut by_loops = BTreeMap::<usize, Vec<usize>>::new();
    for (index, slot) in slots.iter().enumerate() {
        by_loops
            .entry(slot.off.channel.loops)
            .or_default()
            .push(index);
    }
    let max_rhs = options.max_rhs_per_call.max(1);
    let mut calls = Vec::new();
    for (loops, mut group) in by_loops {
        group.sort_by(|&a, &b| {
            let key = |index: usize| {
                let slot = &slots[index];
                (
                    &slot.off.presentations,
                    &slot.context,
                    &slot.channel,
                    tags[slot.member],
                )
            };
            key(a).cmp(&key(b))
        });
        if loops < options.min_loops as usize {
            calls.extend(group.into_iter().map(|index| (loops, vec![index])));
            continue;
        }
        let mut current: Vec<usize> = Vec::new();
        let mut union = BTreeSet::new();
        for index in group {
            let own = match options.max_union_keys_per_call {
                Some(_) => keys(index)?,
                None => BTreeSet::new(),
            };
            if let Some(cap) = options.max_union_keys_per_call
                && own.len() as u64 > cap
            {
                calls.push((loops, vec![index]));
                continue;
            }
            let over_cap = options.max_union_keys_per_call.is_some_and(|cap| {
                union.len() as u64 + own.iter().filter(|key| !union.contains(*key)).count() as u64
                    > cap
            });
            if !current.is_empty() && (current.len() == max_rhs || over_cap) {
                calls.push((loops, std::mem::take(&mut current)));
                union.clear();
            }
            current.push(index);
            union.extend(own);
        }
        if !current.is_empty() {
            calls.push((loops, current));
        }
    }
    Ok(calls)
}

/// Stage d) of several buckets (the pooled stage d): result `i` belongs to
/// `members[i]`.
///
/// Every member's own phase runs first, in member order and as [`reduce`](super::reduce)
/// runs it (the coefficient fold; with the sweep on, its package-first pass,
/// before any member's table work, then its table work and sweeps), each
/// channel's Off request recorded instead of sent. A member whose sweep
/// needs packages leaves the pool with [`PoolOutcome::Campaign`]. The Off
/// requests of the others are planned into calls ([`PoolOptions`]): a call
/// of one right-hand side is the request of [`reduce`](super::reduce)
/// (`route:vakint_p_pool_single`); a call of several is RustRed's reported
/// joint call with per-input guards (`route:vakint_p_pool`), every result's
/// echo (its position and the digest of its inputs) checked; a declined
/// call goes one right-hand side at a time
/// (`route:vakint_p_pool_one_by_one`). Each result goes first into its
/// channel's parts, then the channel's other parts, and the member's capture
/// is assembled as [`reduce`](super::reduce) assembles it.
pub fn reduce_pool(
    vakint: &Vakint,
    settings: &VakintSettings,
    members: &[PoolMember<'_>],
    options: &ReduceOptions,
) -> Result<PooledReduce, PoolError> {
    let pool = &options.pool;
    let probe = ResourceProbe::start();
    refuse(vakint, settings, members, pool)?;
    let to_pool = |error: StageError| PoolError::Refused {
        pool: vec![error],
        members: Vec::new(),
    };
    let handle = vakint.p_library().map_err(|error| to_pool(error.into()))?;
    let _timing = crate::timing::reduce();
    crate::rustred_evaluation::p_relations::install(settings, handle.relations_root.as_deref());
    let any_inputs = members.iter().any(|member| {
        member
            .capture
            .groups
            .values()
            .any(|group| !group.folded.is_empty())
    });
    let engine = PoolEngine::new(vakint, settings, &handle, any_inputs)
        .map_err(|error| to_pool(error.into()))?;
    refuse_unbounded_chunking(&engine).map_err(to_pool)?;
    let p_route = crate::rustred_evaluation::p_route::record_line(&handle.library);
    let tags: Vec<&str> = members.iter().map(|member| member.tag).collect();
    let pool_id = {
        let mut hasher = blake3::Hasher::new();
        for member in members {
            hasher.update(member.tag.as_bytes());
            hasher.update(b"\x1f");
            hasher.update(member.capture.fingerprint().as_bytes());
            hasher.update(b"\n");
        }
        hasher.finalize().to_hex().to_string()
    };
    let count = members.len();
    let mut census: Vec<BTreeMap<&'static str, u64>> = vec![BTreeMap::new(); count];
    let mut seconds: Vec<(f64, f64)> = vec![(0.0, 0.0); count];
    let mut own_seconds = vec![0.0; count];
    let member_error = |index: usize, error: VakintError| PoolError::Member {
        index,
        tag: tags[index].to_owned(),
        error: error.into(),
    };
    // The coefficient fold of every member.
    let mut states: Vec<Option<MemberState>> = Vec::with_capacity(count);
    let mut campaigns: Vec<Option<StageError>> = (0..count).map(|_| None).collect();
    for (index, member) in members.iter().enumerate() {
        let clock = Instant::now();
        let contexts = member
            .capture
            .groups
            .iter()
            .map(|(context, group)| (context.canonical(), group.folded.clone()))
            .collect();
        let state = window(&mut census[index], || {
            timed(&mut seconds[index], || engine.prepare(contexts))
        })
        .map_err(|error| member_error(index, error))?;
        own_seconds[index] += clock.elapsed().as_secs_f64();
        states.push(Some(state));
    }
    // Every member's package-first pass before any member's table work, then
    // each member's table work and sweeps.
    for pass in [MemberPass::PackageFirst, MemberPass::Own] {
        for index in 0..count {
            let Some(state) = states[index].as_mut() else {
                continue;
            };
            let clock = Instant::now();
            let outcome = window(&mut census[index], || {
                timed(&mut seconds[index], || match pass {
                    MemberPass::PackageFirst => engine.package_first(state),
                    MemberPass::Own => engine.member_phase(state),
                })
            });
            own_seconds[index] += clock.elapsed().as_secs_f64();
            if let Err(error) = outcome {
                let campaign = campaign_or(error).map_err(|error| member_error(index, error))?;
                campaigns[index] = Some(campaign);
                states[index] = None;
            }
        }
    }
    // The Off requests and their calls.
    let mut slots = Vec::new();
    for (index, state) in states.iter().enumerate() {
        let Some(state) = state else {
            continue;
        };
        let contexts: Vec<String> = members[index]
            .capture
            .groups
            .keys()
            .map(TerminalContext::canonical)
            .collect();
        for off in engine.off_slots(state) {
            slots.push(Planned {
                member: index,
                context: contexts[off.context].clone(),
                channel: channel_key(&off.channel),
                off,
            });
        }
    }
    let calls = plan(&slots, &tags, pool, |index| {
        let slot = &slots[index];
        let state = states[slot.member].as_ref().expect("a planned member");
        Ok(engine
            .off_keys(state, slot.off.slot)
            .map_err(|error| member_error(slot.member, error))?
            .into_iter()
            .collect())
    })?;
    let mut results: Vec<Vec<Option<p_pool::OffResult>>> = states
        .iter()
        .map(|state| {
            let size = state.as_ref().map_or(0, |state| engine.slot_count(state));
            (0..size).map(|_| None).collect()
        })
        .collect();
    let mut shares: Vec<Vec<PoolShareRhs>> = vec![Vec::new(); count];
    let mut member_calls: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); count];
    let mut attributed = vec![0.0; count];
    let mut report_calls = Vec::with_capacity(calls.len());
    for (call_index, (loops, rhs)) in calls.into_iter().enumerate() {
        let record = run_call(
            &engine,
            &states,
            &slots,
            &tags,
            pool,
            call_index,
            loops,
            &rhs,
            &mut census,
            &mut seconds,
            &mut results,
            &mut shares,
        )?;
        for &index in &rhs {
            let member = slots[index].member;
            member_calls[member].insert(call_index);
            if record.input_pairs > 0 {
                attributed[member] += record.seconds * slots[index].off.input_pairs as f64
                    / record.input_pairs as f64;
            }
        }
        report_calls.push(record);
    }
    // Each member's capture, as `reduce` assembles it.
    let resources = probe.finish();
    let mut outcomes = Vec::with_capacity(count);
    for (index, member) in members.iter().enumerate() {
        if let Some(campaign) = campaigns[index].take() {
            outcomes.push(PoolOutcome::Campaign(campaign));
            continue;
        }
        let state = states[index].take().expect("a member without a campaign");
        let input = member.capture;
        let (reduced, requests) = window(&mut census[index], || {
            engine.finish(
                state,
                input.groups.len(),
                std::mem::take(&mut results[index]),
                own_seconds[index],
            )
        })
        .map_err(|error| member_error(index, error))?;
        let mut stats = ReduceStats {
            contexts: input.groups.len(),
            remnant_dispositions: input.remnant.dispositions.len(),
            p_route: p_route.clone(),
            prepare_seconds: seconds[index].0,
            library_seconds: seconds[index].1,
            resources: resources.clone(),
            ..ReduceStats::default()
        };
        let mut entries = Vec::new();
        for (((position, (context, group)), reduced), requests) in
            input.groups.iter().enumerate().zip(reduced).zip(requests)
        {
            add_context(
                &mut entries,
                &mut stats,
                position,
                context,
                group,
                reduced,
                requests,
            );
        }
        stats.requests = stats.per_request.len();
        stats.pool = Some(PoolShare {
            pool_id: pool_id.clone(),
            member_index: index,
            members: count,
            calls: member_calls[index]
                .iter()
                .map(|&call| report_calls[call].clone())
                .collect(),
            rhs: std::mem::take(&mut shares[index]),
            attributed_seconds: attributed[index],
            census: census[index]
                .iter()
                .map(|(key, count)| ((*key).to_owned(), *count))
                .collect(),
        });
        outcomes.push(PoolOutcome::Reduced {
            capture: assemble(input, settings, entries),
            stats,
        });
    }
    let mut total = BTreeMap::<String, u64>::new();
    for member in &census {
        for (key, count) in member {
            *total.entry((*key).to_owned()).or_default() += count;
        }
    }
    Ok(PooledReduce {
        members: outcomes,
        report: PoolReport {
            pool_id,
            calls: report_calls,
            census: total,
            resources,
        },
    })
}

#[derive(Clone, Copy)]
enum MemberPass {
    PackageFirst,
    Own,
}

/// Every refusal before any work ([`PoolError::Refused`]).
fn refuse(
    vakint: &Vakint,
    settings: &VakintSettings,
    members: &[PoolMember<'_>],
    options: &PoolOptions,
) -> Result<(), PoolError> {
    let mut pool = Vec::new();
    let mut offenders = Vec::new();
    if members.is_empty() {
        pool.push(StageError::Precondition("an empty pool".to_owned()));
    }
    if settings.rustred_p_sweep.pbatch.is_some() {
        pool.push(StageError::Precondition(
            "route (B) (RustRedPSweepSettings::pbatch) is a bucket job's own stage d), never an in-process pool"
                .to_owned(),
        ));
    }
    if let Err(error) = check_staged_here(settings) {
        pool.push(error);
    }
    if settings.p_request_concurrency.max_in_flight > 1 {
        pool.push(StageError::Precondition(format!(
            "request concurrency above one ({} in flight): a pool's calls run one at a time",
            settings.p_request_concurrency.max_in_flight
        )));
    }
    match StageHeader::of(vakint, settings) {
        Ok(header) => {
            for (index, member) in members.iter().enumerate() {
                if let Err(error) = member.capture.header.check_stage(&header, settings) {
                    offenders.push((index, member.tag.to_owned(), error));
                }
            }
        }
        Err(error) => pool.push(error),
    }
    let mut first = BTreeMap::<&str, usize>::new();
    for (index, member) in members.iter().enumerate() {
        match first.get(member.tag) {
            Some(earlier) => offenders.push((
                index,
                member.tag.to_owned(),
                StageError::Precondition(format!(
                    "the tag {:?} repeats member {earlier}'s",
                    member.tag
                )),
            )),
            None => {
                first.insert(member.tag, index);
            }
        }
    }
    // RustRed's joint call takes modular arithmetic only: refused up front
    // for every loop count a call could have.
    let loops: BTreeSet<usize> = members
        .iter()
        .flat_map(|member| member.capture.groups.values())
        .flat_map(|group| group.folded.keys().map(|channel| channel.loops))
        .filter(|&loops| loops >= options.min_loops as usize)
        .filter(|&loops| !p_pool::joint_arithmetic(settings, loops))
        .collect();
    if !loops.is_empty() && options.max_rhs_per_call > 1 {
        pool.push(StageError::Precondition(format!(
            "the pool's joint calls take modular arithmetic only; the settings reduce {loops:?}-loop requests otherwise"
        )));
    }
    if pool.is_empty() && offenders.is_empty() {
        Ok(())
    } else {
        offenders.sort_by_key(|(index, _, _)| *index);
        Err(PoolError::Refused {
            pool,
            members: offenders,
        })
    }
}

/// A chunking of RustRed in force without the settings' memory bound (the
/// library's `set_chunking` or `RUSTRED_P_CHUNK_MEMORY_GB`) is refused: its
/// united conditions may come in chunk order, which depends on measured
/// memory; a pool takes its bound from
/// [`crate::RustRedPSweepSettings::memory_bound`] (sorted conditions).
fn refuse_unbounded_chunking(engine: &PoolEngine<'_>) -> Result<(), StageError> {
    if !engine.bounded() && engine.library().chunking().is_some() {
        return Err(StageError::Precondition(
            "RustRed's chunking is on for the p library (PLibrary::set_chunking or RUSTRED_P_CHUNK_MEMORY_GB) \
             without a memory bound in the settings; a pool takes its bound from RustRedPSweepSettings::memory_bound"
                .to_owned(),
        ));
    }
    Ok(())
}

/// What the last RustRed call on this thread split (chunk1), read only under
/// the settings' bound: whether result `position` is a sum of several
/// chunks, and the excess over the bound.
fn chunked(bounded: bool, position: usize) -> (bool, Option<u64>) {
    match last_report(bounded) {
        Some(report) => (report.is_split(position), Some(report.over_bound_bytes)),
        None => (false, None),
    }
}

/// RustRed's report of the last chunked call on this thread, under the
/// settings' bound only.
fn last_report(bounded: bool) -> Option<rustred::propagator::chunking::PChunkReport> {
    if bounded {
        rustred::propagator::chunking::last_report()
    } else {
        None
    }
}

/// One planned call ([`reduce_pool`]): its results into `results`, its
/// right-hand sides into the members' shares; its record.
#[allow(clippy::too_many_arguments)]
fn run_call(
    engine: &PoolEngine<'_>,
    states: &[Option<MemberState>],
    slots: &[Planned],
    tags: &[&str],
    pool: &PoolOptions,
    call_index: usize,
    loops: usize,
    rhs: &[usize],
    census: &mut [BTreeMap<&'static str, u64>],
    seconds: &mut [(f64, f64)],
    results: &mut [Vec<Option<p_pool::OffResult>>],
    shares: &mut [Vec<PoolShareRhs>],
) -> Result<PoolCall, PoolError> {
    let state = |index: usize| {
        states[slots[index].member]
            .as_ref()
            .expect("a planned member")
    };
    let pool_slot = |index: usize| {
        let slot = &slots[index];
        PoolSlot {
            member: slot.member,
            tag: tags[slot.member].to_owned(),
            context: slot.context.clone(),
            channel: slot.channel.clone(),
            input_pairs: slot.off.input_pairs,
        }
    };
    let members_of = || {
        rhs.iter()
            .map(|&index| slots[index].member)
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>()
    };
    let call_error = |error: StageError| PoolError::Call {
        loops,
        rhs: rhs.iter().map(|&index| pool_slot(index)).collect(),
        members: members_of(),
        error,
    };
    let member_error = |index: usize, error: VakintError| PoolError::Member {
        index: slots[index].member,
        tag: tags[slots[index].member].to_owned(),
        error: error.into(),
    };
    let mut record = PoolCall {
        index: call_index,
        loops,
        presentations: rhs
            .iter()
            .flat_map(|&index| slots[index].off.presentations.iter().copied())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect(),
        rhs: rhs.iter().map(|&index| pool_slot(index)).collect(),
        input_pairs: rhs.iter().map(|&index| slots[index].off.input_pairs).sum(),
        ..PoolCall::default()
    };
    // The inputs of every right-hand side and their digests, before the call.
    let mut inputs = Vec::with_capacity(rhs.len());
    let mut digests = Vec::with_capacity(rhs.len());
    let mut distinct = BTreeSet::new();
    for &index in rhs {
        let off = engine
            .off_inputs(state(index), slots[index].off.slot)
            .map_err(|error| member_error(index, error))?;
        digests.push(rustred::propagator::library::p_inputs_digest(&off));
        distinct.extend(
            off.iter()
                .map(|(presentation, key, _)| (presentation.0, key.powers().to_vec())),
        );
        inputs.push(off);
    }
    // Distinct keys of the call (RustRed's own count replaces it for a
    // joint call that replays).
    record.union_keys = distinct.len();
    drop(distinct);
    let probe = ResourceProbe::start();
    let sampler = AnonSampler::start();
    // One right-hand side alone: the request of `reduce`, also after a
    // declined joint call.
    // A stop by the memory bound fails the call, as in a joint call.
    let alone = |index: usize,
                 site: Site,
                 census: &mut [BTreeMap<&'static str, u64>],
                 seconds: &mut [(f64, f64)]| {
        let member = slots[index].member;
        let result = window(&mut census[member], || {
            timed(&mut seconds[member], || {
                route_census::route(site);
                let result = engine.reduce_alone(state(index), slots[index].off.slot);
                (result, chunked(engine.bounded(), 0))
            })
        });
        match result {
            (Ok((reduction, wall)), chunks) => Ok((reduction, wall, chunks)),
            (Err(error), _) => {
                let error = StageError::from(error);
                Err(if over_bound_of(&error).is_some() {
                    call_error(error)
                } else {
                    PoolError::Member {
                        index: slots[index].member,
                        tag: tags[slots[index].member].to_owned(),
                        error,
                    }
                })
            }
        }
    };
    let note_chunks = |record: &mut PoolCall, (_, over): (bool, Option<u64>)| {
        if let Some(over) = over {
            record.over_bound = Some(record.over_bound.unwrap_or(0).max(over));
        }
    };
    // (result, seconds, call index if joint, summed from several chunks)
    let mut reductions: Vec<(PReduction, f64, Option<u32>, bool)> = Vec::with_capacity(rhs.len());
    let route;
    if rhs.len() == 1 {
        drop(inputs);
        let (reduction, wall, chunks) = alone(rhs[0], Site::PoolSingle, census, seconds)?;
        note_chunks(&mut record, chunks);
        reductions.push((reduction, wall, None, chunks.0));
        route = PoolRoute::Single;
    } else {
        let outcome = engine.try_joint(loops, inputs, pool.guards == PoolGuards::Own);
        let report = last_report(engine.bounded());
        if let Some(report) = &report {
            note_chunks(&mut record, (false, Some(report.over_bound_bytes)));
        }
        match outcome {
            Ok(PChannelOutcome::Replayed(replay)) => {
                record.union_keys = replay.union_keys;
                record.walk_seconds = replay.walk_seconds;
                record.guard_seconds = replay.guard_seconds;
                if replay.results.len() != rhs.len() {
                    return Err(call_error(echo_error(format!(
                        "{} results for {} right-hand sides",
                        replay.results.len(),
                        rhs.len()
                    ))));
                }
                let total: f64 = replay
                    .results
                    .iter()
                    .map(|result| result.replay_seconds)
                    .sum::<f64>()
                    + replay.walk_seconds
                    + replay.guard_seconds;
                // Every echo is checked before anything is counted.
                for (position, result) in replay.results.iter().enumerate() {
                    if result.channel != position || result.inputs_digest != digests[position] {
                        return Err(call_error(echo_error(format!(
                            "result {position} echoes channel {} with inputs digest {}, expected {}",
                            result.channel,
                            result.inputs_digest.to_hex(),
                            digests[position].to_hex()
                        ))));
                    }
                    if result.reduction.dimension != loops as i64 {
                        return Err(call_error(echo_error(format!(
                            "result {position} has dimension {}, the call {loops} loops",
                            result.reduction.dimension
                        ))));
                    }
                }
                for (position, mut result) in replay.results.into_iter().enumerate() {
                    if position == 0 {
                        let statistics = &result.reduction.statistics;
                        record.rule_applications = statistics.work.rule_applications();
                        record.peak_frontier_keys = statistics.progress.peak_frontier_keys;
                        record.terminal_keys = statistics.progress.terminal_keys;
                    }
                    let index = rhs[position];
                    let member = slots[index].member;
                    // RustRed copies the joint run's statistics into every
                    // result: they are the call's (recorded above), not each
                    // request's. Keys outside the certified sets (kept by the
                    // shared-guard mode) are counted as a request counts its
                    // own, per right-hand side.
                    result.reduction.statistics = Default::default();
                    window(&mut census[member], || {
                        route_census::route(Site::PoolJoint);
                        engine.note_outside(
                            &result.reduction,
                            &engine.integrals(state(index), slots[index].off.slot),
                        )
                    })
                    .map_err(|error| member_error(index, error))?;
                    let share = if total > 0.0 {
                        result.replay_seconds
                            + (replay.walk_seconds + replay.guard_seconds) / rhs.len() as f64
                    } else {
                        0.0
                    };
                    seconds[member].1 += share;
                    let split = report
                        .as_ref()
                        .is_some_and(|report| report.is_split(position));
                    reductions.push((result.reduction, share, Some(call_index as u32), split));
                }
                route = PoolRoute::Joint;
            }
            Ok(PChannelOutcome::Declined { reason }) => match pool.on_joint_decline {
                JointDecline::OneByOne => {
                    for &index in rhs {
                        let (reduction, wall, chunks) =
                            alone(index, Site::PoolOneByOne, census, seconds)?;
                        note_chunks(&mut record, chunks);
                        reductions.push((reduction, wall, None, chunks.0));
                    }
                    route = PoolRoute::OneByOne {
                        reason: reason.to_string(),
                    };
                }
                JointDecline::Fail => {
                    for &index in rhs {
                        let member = slots[index].member;
                        window(&mut census[member], || {
                            route_census::count(Site::PoolJointDeclined)
                        });
                    }
                    let error = if route_census::strict() {
                        VakintError::StrictFallback {
                            site: Site::PoolJointDeclined.key(),
                            reason: format!("the joint call was declined: {reason}"),
                        }
                        .into()
                    } else {
                        StageError::Precondition(format!(
                            "the joint call was declined ({reason}) and the pool fails on a decline"
                        ))
                    };
                    return Err(call_error(error));
                }
            },
            Err(error) => {
                let integrals: BTreeSet<String> = rhs
                    .iter()
                    .flat_map(|&index| engine.integrals(state(index), slots[index].off.slot))
                    .collect();
                return Err(call_error(StageError::from(
                    engine.joint_error(error, &integrals),
                )));
            }
        }
    }
    record.anon_peak_bytes = sampler.finish();
    let resources = probe.finish();
    record.seconds = resources.wall_seconds;
    record.cpu_seconds = resources.process_cpu_seconds;
    for ((&index, (reduction, wall, pooled, split)), digest) in
        rhs.iter().zip(reductions).zip(&digests)
    {
        let guards = match (&route, pool.guards, split) {
            (PoolRoute::Joint, PoolGuards::Shared, _) => PoolRhsGuards::Shared,
            (_, _, true) => PoolRhsGuards::OwnChunkedSorted,
            _ => PoolRhsGuards::Own,
        };
        let slot = &slots[index];
        shares[slot.member].push(PoolShareRhs {
            tag: tags[slot.member].to_owned(),
            context: slot.context.clone(),
            channel: slot.channel.clone(),
            input_pairs: slot.off.input_pairs,
            input_digest: digest.to_hex(),
            terms_digest: engine.terms_digest(&reduction),
            route: route.clone(),
            guards,
            call: call_index,
        });
        results[slot.member][slot.off.slot] = Some(p_pool::OffResult {
            reduction,
            seconds: wall,
            pooled,
        });
    }
    record.route = route;
    Ok(record)
}

fn echo_error(detail: String) -> StageError {
    StageError::Precondition(format!("the joint call's echo does not match: {detail}"))
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::p_integral::route_census::SITES;

    /// CAP v2 (`FORMAT.md` 9.6): v1's fields as frozen in
    /// to-beta/POOLED-KEYS-CAP-20261204.md, version 2, the route (B) schema
    /// strings and (BOUND, the pin with chunk1) `chunked`.
    #[test]
    fn the_pool_capability_is_version_two_with_the_route_b_schemas() {
        assert_eq!(
            POOL_CAPABILITY,
            PoolCapability {
                version: 2,
                per_input: true,
                reported: true,
                chunked: true,
                pbatch: Some(PBatchSchemas {
                    contribution: "rustred.p-batch-contribution.v1",
                    result: "rustred.p-batch-result.v1",
                    error: "rustred.p-batch-error.v1",
                    stats: "rustred.p-batch-stats.v1",
                    index: "vakint.p-batch-index.v1",
                }),
            }
        );
        assert!(format!("{POOL_CAPABILITY:?}").starts_with(
            "PoolCapability { version: 2, per_input: true, reported: true, chunked: true, pbatch: Some("
        ));
    }

    /// KEYS as frozen in to-beta/POOLED-KEYS-CAP-20261204.md: every key of
    /// the pooled routes is a census site with its meaning.
    #[test]
    fn every_pooled_key_is_a_census_site() {
        let frozen = [
            "route:vakint_p_pool",
            "route:vakint_p_pool_single",
            "route:vakint_p_pool_one_by_one",
            "fallback:vakint_p_pool_joint",
            "route:vakint_p_batch",
            "route:vakint_p_batch_single",
            "route:vakint_p_batch_one_by_one",
            "route:vakint_p_zero_sector_dropped",
        ];
        for key in frozen {
            let meaning = SITES
                .iter()
                .find(|(site, _)| *site == key)
                .map(|(_, meaning)| *meaning);
            assert!(
                meaning.is_some_and(|meaning| !meaning.is_empty()),
                "{key} is not a census site"
            );
        }
        let pooled = SITES
            .iter()
            .filter(|(key, _)| {
                key.contains("vakint_p_pool")
                    || key.contains("vakint_p_batch")
                    || key.contains("zero_sector")
            })
            .count();
        assert_eq!(pooled, frozen.len(), "a pooled key outside the frozen list");
    }
}
