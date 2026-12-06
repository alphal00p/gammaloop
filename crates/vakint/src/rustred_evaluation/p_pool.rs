//! The engine of the pooled stage d) (`crate::p_integral::stages::reduce_pool`,
//! lane vkpool1): one member's stage d) up to its Off requests (V2), the Off
//! requests alone or in RustRed's reported joint call (R1), and the member's
//! captured entries from their results.
//!
//! A member is one lowered capture (one bucket). Its own phase is exactly
//! what `stages::reduce` does for it, with each channel's Off request
//! recorded instead of sent: with the sweep on, one batch of all its contexts
//! ([`super::p_sweep::package_first`], [`super::p_sweep::member_phase`]);
//! with the sweep off, every channel's inputs are its Off request. The
//! results go back FIRST into each channel's parts ([`super::p_sweep::Deferred::finish`])
//! and through the one assembly of captured entries
//! ([`super::p_integral::captured_channel`]).

use std::collections::{BTreeMap, BTreeSet};

use rustred::algebra::Coefficient;
use rustred::family::IntegralKey;
use rustred::propagator::PresentationId;
use rustred::propagator::error::PError;
use rustred::propagator::library::{PChannelOutcome, PReduction};

use super::MathSpan;
use super::p_data::PLibraryHandle;
use super::p_integral::{
    CapturedRequest, Channel, ChannelReducer, FoldedInputs, PReduceStats, captured_channel,
    channel_inputs, checked_request_options, drop_zero_sector_inputs, epsilon_at_d,
    p_reduction_request, reduce_inputs, request_options, with_stats,
};
use super::p_sweep::{self, Deferred, Early, SweepChannel};
use crate::p_integral::stages::{ReducedChannel, RustRedRequestStats};
use crate::{Vakint, VakintError, VakintSettings};

/// The inputs of one request: `(presentation, key, coefficient)` in order.
pub(crate) type Inputs = Vec<(PresentationId, IntegralKey, Coefficient)>;

/// The stage-d engine of one pool: the settings' request options, the
/// ordered step cache and `ε` at `d`, shared by every member.
pub(crate) struct PoolEngine<'h> {
    settings: &'h VakintSettings,
    reducer: ChannelReducer<'h>,
    epsilon_at_d: Coefficient,
}

/// One member after [`PoolEngine::prepare`]: its channels with their inputs,
/// and how far its own phase went.
pub(crate) struct MemberState {
    route: Route,
}

enum Route {
    /// The sweep on: every context's channels in one batch, as
    /// `reduce_contexts_captured` forms it.
    Swept {
        channels: Vec<(usize, SweepChannel)>,
        phase: Phase,
    },
    /// The sweep off: every channel's inputs are its Off request.
    Plain { requests: Vec<PlainRequest> },
}

enum Phase {
    Prepared,
    Early(Early),
    Deferred(Deferred),
    Spent,
}

struct PlainRequest {
    context: usize,
    channel: Channel,
    integrals: BTreeSet<String>,
    inputs: Inputs,
    zero_sector_dropped: usize,
}

/// One recorded Off request of a member ([`PoolEngine::off_slots`]).
pub(crate) struct OffSlot {
    /// The request's index in the member (the argument of
    /// [`PoolEngine::off_inputs`] and of [`PoolEngine::finish`]'s results).
    pub(crate) slot: usize,
    /// The index of its context in the capture's context order.
    pub(crate) context: usize,
    pub(crate) channel: Channel,
    /// The top presentations of its inputs, ascending.
    pub(crate) presentations: Vec<u32>,
    /// Its `(key, coefficient)` pairs.
    pub(crate) input_pairs: usize,
}

/// The reduction of one Off request and what the pool records with it.
pub(crate) struct OffResult {
    pub(crate) reduction: PReduction,
    /// Wall seconds credited to the request (its share of its call).
    pub(crate) seconds: f64,
    /// The pool's index of its call when it was a joint call.
    pub(crate) pooled: Option<u32>,
}

/// One member's reduced channels and request records per context, as
/// `reduce_folded_channels_captured` and `reduce_contexts_captured` return
/// them.
pub(crate) type MemberReduced = (
    Vec<Vec<(Channel, ReducedChannel)>>,
    Vec<Vec<RustRedRequestStats>>,
);

impl<'h> PoolEngine<'h> {
    /// The engine of `settings` on `handle`'s library; `any_inputs`: some
    /// member has a channel (the step cache is opened only then, as stage d)
    /// opens it).
    pub(crate) fn new(
        vakint: &Vakint,
        settings: &'h VakintSettings,
        handle: &'h PLibraryHandle,
        any_inputs: bool,
    ) -> Result<Self, VakintError> {
        with_stats(|stats| *stats = PReduceStats::default());
        let epsilon = crate::p_integral::stages::settings_symbol(&settings.epsilon_symbol);
        let reducer = ChannelReducer {
            handle,
            options: checked_request_options(settings, &handle.library)?,
            step_cache: if any_inputs {
                vakint.ordered_step_cache(settings, &handle.cache)?
            } else {
                None
            },
            epsilon,
        };
        let context = handle.library.coefficient_context();
        let epsilon_at_d = epsilon_at_d(context, handle, reducer.options.limits.exact_algebra)?;
        Ok(Self {
            settings,
            reducer,
            epsilon_at_d,
        })
    }

    /// Whether the members take the sweep's route ([`p_sweep::active`]).
    pub(crate) fn swept(&self) -> bool {
        p_sweep::active(self.settings)
    }

    /// The number of the member's channels (the size of [`Self::finish`]'s
    /// results).
    pub(crate) fn slot_count(&self, member: &MemberState) -> usize {
        match &member.route {
            Route::Swept { channels, .. } => channels.len(),
            Route::Plain { requests } => requests.len(),
        }
    }

    /// `terms_blake3` of a reduction (the digest a captured entry records).
    pub(crate) fn terms_digest(&self, reduction: &PReduction) -> String {
        super::request_dump::p_output_digest(&self.reducer.handle.library, reduction)
            ["terms_blake3"]
            .as_str()
            .unwrap_or_default()
            .to_owned()
    }

    /// A joint call's error as stage d) reports a request's.
    pub(crate) fn joint_error(&self, error: PError, integrals: &BTreeSet<String>) -> VakintError {
        super::p_integral::reduction_error(error, integrals).into()
    }

    /// The coefficient fold of one member (stage d)'s prepare step): its
    /// contexts in order, each with its canonical text and folded channels.
    pub(crate) fn prepare(
        &self,
        contexts: Vec<(String, BTreeMap<Channel, FoldedInputs>)>,
    ) -> Result<MemberState, VakintError> {
        let drop = self.settings.rustred_p_sweep.zero_sector_drop;
        if self.swept() {
            let mut channels = Vec::new();
            for (index, (context, folded)) in contexts.into_iter().enumerate() {
                for channel in p_sweep::prepare(&self.reducer, folded, &self.epsilon_at_d, drop)? {
                    channels.push((index, channel.with_context(context.clone())));
                }
            }
            return Ok(MemberState {
                route: Route::Swept {
                    channels,
                    phase: Phase::Prepared,
                },
            });
        }
        let context = self.reducer.handle.library.coefficient_context();
        let exact = self.reducer.options.limits.exact_algebra;
        let mut requests = Vec::new();
        for (index, (_, folded)) in contexts.into_iter().enumerate() {
            for (
                channel,
                FoldedInputs {
                    by_basis,
                    integrals,
                },
            ) in folded
            {
                let mut inputs = channel_inputs(
                    context,
                    by_basis,
                    channel.loops,
                    self.reducer.epsilon,
                    &self.epsilon_at_d,
                    exact,
                )?;
                let zero_sector_dropped =
                    drop_zero_sector_inputs(&self.reducer.handle.library, drop, &mut inputs);
                requests.push(PlainRequest {
                    context: index,
                    channel,
                    integrals,
                    inputs,
                    zero_sector_dropped,
                });
            }
        }
        Ok(MemberState {
            route: Route::Plain { requests },
        })
    }

    /// The member's package-first pass (the sweep on; nothing otherwise). A
    /// campaign is returned as the error, as `stages::reduce` returns it.
    pub(crate) fn package_first(&self, member: &mut MemberState) -> Result<(), VakintError> {
        let Route::Swept { channels, phase } = &mut member.route else {
            return Ok(());
        };
        let references: Vec<&SweepChannel> = channels.iter().map(|(_, channel)| channel).collect();
        *phase = Phase::Early(p_sweep::package_first(
            self.settings,
            &self.reducer,
            &references,
        )?);
        Ok(())
    }

    /// The member's own phase after the package-first pass: its table work
    /// and sweeps with its Off requests recorded (the sweep on; nothing
    /// otherwise). A campaign is returned as the error.
    pub(crate) fn member_phase(&self, member: &mut MemberState) -> Result<(), VakintError> {
        let Route::Swept { channels, phase } = &mut member.route else {
            return Ok(());
        };
        let Phase::Early(early) = std::mem::replace(phase, Phase::Spent) else {
            return Err(internal("the member phase before the package-first pass"));
        };
        let references: Vec<&SweepChannel> = channels.iter().map(|(_, channel)| channel).collect();
        *phase = Phase::Deferred(p_sweep::member_phase(
            self.settings,
            &self.reducer,
            &references,
            early,
            None,
            true,
        )?);
        Ok(())
    }

    /// The member's recorded Off requests, in its channel order (contexts in
    /// order, channels in their order).
    pub(crate) fn off_slots(&self, member: &MemberState) -> Vec<OffSlot> {
        let slot = |slot: usize,
                    context: usize,
                    channel: &Channel,
                    (presentations, input_pairs): (Vec<u32>, usize)| OffSlot {
            slot,
            context,
            channel: channel.clone(),
            presentations,
            input_pairs,
        };
        match &member.route {
            Route::Swept {
                channels,
                phase: Phase::Deferred(deferred),
            } => channels
                .iter()
                .enumerate()
                .filter_map(|(index, (context, prepared))| {
                    let shape = deferred.off_shape(index)?;
                    Some(slot(index, *context, &prepared.channel, shape))
                })
                .collect(),
            Route::Swept { .. } => Vec::new(),
            Route::Plain { requests } => requests
                .iter()
                .enumerate()
                .filter(|(_, request)| !request.inputs.is_empty())
                .map(|(index, request)| {
                    let presentations: BTreeSet<u32> = request
                        .inputs
                        .iter()
                        .map(|(presentation, _, _)| presentation.0)
                        .collect();
                    let shape = (presentations.into_iter().collect(), request.inputs.len());
                    slot(index, request.context, &request.channel, shape)
                })
                .collect(),
        }
    }

    /// The member's Off requests as [`Self::off_slots`] will list them after
    /// its own phase, known after [`Self::prepare`] alone (V8, `plan_pool`):
    /// the selection depends only on the policies and the loop floor. With
    /// each request its keys.
    #[allow(clippy::type_complexity)]
    pub(crate) fn planned_slots(&self, member: &MemberState) -> Vec<(OffSlot, Vec<(u32, Vec<i64>)>)> {
        match &member.route {
            Route::Swept { channels, .. } => {
                let references: Vec<&SweepChannel> =
                    channels.iter().map(|(_, channel)| channel).collect();
                p_sweep::planned_off(self.settings, &self.reducer.handle.library, &references)
                    .into_iter()
                    .zip(channels)
                    .enumerate()
                    .filter_map(|(index, (planned, (context, prepared)))| {
                        let (presentations, input_pairs, keys) = planned?;
                        Some((
                            OffSlot {
                                slot: index,
                                context: *context,
                                channel: prepared.channel.clone(),
                                presentations,
                                input_pairs,
                            },
                            keys,
                        ))
                    })
                    .collect()
            }
            Route::Plain { requests } => self
                .off_slots(member)
                .into_iter()
                .map(|slot| {
                    let keys = requests[slot.slot]
                        .inputs
                        .iter()
                        .map(|(presentation, key, _)| (presentation.0, key.powers().to_vec()))
                        .collect();
                    (slot, keys)
                })
                .collect(),
        }
    }

    /// The inputs of the member's planned Off request `slot`
    /// ([`Self::planned_slots`]), known after [`Self::prepare`] alone: the
    /// inputs its own phase will record (route (B) round 1).
    pub(crate) fn planned_inputs(&self, member: &MemberState, slot: usize) -> Result<Inputs, VakintError> {
        match &member.route {
            Route::Swept { channels, .. } => channels
                .get(slot)
                .and_then(|(_, prepared)| {
                    p_sweep::planned_off_inputs(self.settings, &self.reducer.handle.library, prepared)
                })
                .ok_or_else(|| internal("a planned Off request the member does not have")),
            Route::Plain { requests } => requests
                .get(slot)
                .filter(|request| !request.inputs.is_empty())
                .map(|request| request.inputs.clone())
                .ok_or_else(|| internal("a planned Off request the member does not have")),
        }
    }

    /// The census of keys outside the certified sets of a reduction that did
    /// not come from a request of this process (route (B) round 2), as a
    /// request counts its own (a fallback site per key; refused under strict).
    pub(crate) fn note_outside(
        &self,
        reduction: &PReduction,
        integrals: &BTreeSet<String>,
    ) -> Result<(), VakintError> {
        Ok(super::p_integral::note_outside_certified(reduction, integrals)?)
    }

    /// The p library of the engine.
    pub(crate) fn library(&self) -> &rustred::propagator::library::PLibrary {
        &self.reducer.handle.library
    }

    /// BOUND: whether the settings set a memory bound
    /// ([`crate::RustRedPSweepSettings::memory_bound`]).
    pub(crate) fn bounded(&self) -> bool {
        self.reducer.options.chunking.is_some()
    }

    /// The inputs of the member's Off request `slot`, exactly as the request
    /// of `stages::reduce` sends them.
    pub(crate) fn off_inputs(
        &self,
        member: &MemberState,
        slot: usize,
    ) -> Result<Inputs, VakintError> {
        match &member.route {
            Route::Swept {
                channels,
                phase: Phase::Deferred(deferred),
            } => channels
                .get(slot)
                .and_then(|(_, prepared)| deferred.off_inputs(slot, prepared))
                .ok_or_else(|| internal("an Off request the member did not record")),
            Route::Swept { .. } => Err(internal("Off requests before the member phase")),
            Route::Plain { requests } => requests
                .get(slot)
                .map(|request| request.inputs.clone())
                .ok_or_else(|| internal("an Off request the member did not record")),
        }
    }

    /// The keys of the member's Off request `slot` (for the union-key cap).
    pub(crate) fn off_keys(
        &self,
        member: &MemberState,
        slot: usize,
    ) -> Result<Vec<(u32, Vec<i64>)>, VakintError> {
        Ok(self
            .off_inputs(member, slot)?
            .into_iter()
            .map(|(presentation, key, _)| (presentation.0, key.powers().to_vec()))
            .collect())
    }

    /// The member's Off request `slot` alone: exactly the request
    /// `stages::reduce` sends (the request dump, the step cache, the census
    /// of keys outside the certified sets, the coverage policy), with its
    /// wall seconds.
    pub(crate) fn reduce_alone(
        &self,
        member: &MemberState,
        slot: usize,
    ) -> Result<(PReduction, f64), VakintError> {
        let inputs = self.off_inputs(member, slot)?;
        let (channel, integrals) = match &member.route {
            Route::Swept { channels, .. } => {
                let prepared = &channels[slot].1;
                (&prepared.channel, prepared.integrals())
            }
            Route::Plain { requests } => (&requests[slot].channel, &requests[slot].integrals),
        };
        let clock = std::time::Instant::now();
        let reduction = reduce_inputs(&self.reducer, channel, inputs, integrals)?;
        Ok((reduction, clock.elapsed().as_secs_f64()))
    }

    /// The vakint integrals of the member's Off request `slot` (error texts).
    pub(crate) fn integrals(&self, member: &MemberState, slot: usize) -> BTreeSet<String> {
        match &member.route {
            Route::Swept { channels, .. } => channels
                .get(slot)
                .map(|(_, prepared)| prepared.integrals().clone())
                .unwrap_or_default(),
            Route::Plain { requests } => requests
                .get(slot)
                .map(|request| request.integrals.clone())
                .unwrap_or_default(),
        }
    }

    /// RustRed's reported joint call of `channels` (one loop count), the
    /// template the stand-alone request of `loops` loops has (the settings'
    /// arithmetic, scheduler, coverage policy, onto the masters, limits; the
    /// joint walk takes no step cache).
    pub(crate) fn try_joint(
        &self,
        loops: usize,
        channels: Vec<Inputs>,
        per_input: bool,
    ) -> Result<PChannelOutcome, PError> {
        let template = p_reduction_request(&self.reducer.options, loops, Vec::new(), None);
        #[cfg(test)]
        match FAULT.with(std::cell::Cell::get) {
            Some(JointFault::Decline) => {
                return Ok(PChannelOutcome::Declined {
                    reason: rustred::propagator::library::PChannelDecline::MixVanishesAtProbes,
                });
            }
            Some(JointFault::Error) => {
                return Err(PError::Unsupported("an injected engine error".into()));
            }
            Some(JointFault::SwapResults | JointFault::CorruptDigest) | None => {}
        }
        let _math = MathSpan::new();
        let library = &self.reducer.handle.library;
        #[allow(unused_mut)]
        let mut outcome = match self.reducer.options.chunking {
            Some(chunking) => library
                .try_reduce_channels_chunked(channels, template, per_input, chunking)
                .inspect(|_| super::p_integral::count_bounded_call()),
            None => library.try_reduce_channels(channels, template, per_input),
        };
        #[cfg(test)]
        if FAULT.with(std::cell::Cell::get) == Some(JointFault::SwapResults)
            && let Ok(PChannelOutcome::Replayed(replay)) = &mut outcome
            && replay.results.len() >= 2
        {
            replay.results.swap(0, 1);
        }
        #[cfg(test)]
        if FAULT.with(std::cell::Cell::get) == Some(JointFault::CorruptDigest)
            && let Ok(PChannelOutcome::Replayed(replay)) = &mut outcome
            && let Some(last) = replay.results.last_mut()
        {
            last.inputs_digest.0[0] ^= 1;
        }
        if let Ok(PChannelOutcome::Replayed(replay)) = &outcome
            && let Some(first) = replay.results.first()
        {
            // Table steps once per call (a request counts its own).
            super::p_relations::count_table_steps(
                first.reduction.statistics.work.rule_applications() as u64,
            );
        }
        outcome
    }

    /// The member's captured entries and request records per context from
    /// the results of its Off requests (`off[slot]`, `None` exactly where the
    /// member recorded none): each channel's Off result first, then its other
    /// parts, through the one assembly of captured entries. `own_seconds`
    /// (the member's own phase) is recorded with its first request, as
    /// stage d) records the seconds of a whole call.
    pub(crate) fn finish(
        &self,
        member: MemberState,
        contexts: usize,
        mut off: Vec<Option<OffResult>>,
        own_seconds: f64,
    ) -> Result<MemberReduced, VakintError> {
        let mut reduced: Vec<Vec<(Channel, ReducedChannel)>> =
            (0..contexts).map(|_| Vec::new()).collect();
        let mut stats: Vec<Vec<RustRedRequestStats>> = (0..contexts).map(|_| Vec::new()).collect();
        let mut seconds = own_seconds;
        match member.route {
            Route::Swept { channels, phase } => {
                let Phase::Deferred(deferred) = phase else {
                    return Err(internal("finished before the member phase"));
                };
                off.resize_with(channels.len(), || None);
                let mut records = Vec::with_capacity(channels.len());
                let mut reductions = Vec::with_capacity(channels.len());
                for result in off {
                    match result {
                        Some(OffResult {
                            reduction,
                            seconds,
                            pooled,
                        }) => {
                            reductions.push(Some(reduction));
                            records.push((seconds, pooled));
                        }
                        None => {
                            reductions.push(None);
                            records.push((0.0, None));
                        }
                    }
                }
                let merged = deferred.finish(&self.reducer, reductions)?;
                for (((context, prepared), reduction), (off_seconds, pooled)) in
                    channels.into_iter().zip(merged).zip(records)
                {
                    let Some(reduction) = reduction else {
                        continue;
                    };
                    let entry = p_sweep::captured(
                        &self.reducer,
                        prepared,
                        reduction,
                        std::mem::take(&mut seconds) + off_seconds,
                        &mut stats[context],
                    )?;
                    if let Some(record) = stats[context].last_mut() {
                        record.pooled = pooled;
                    }
                    reduced[context].push(entry);
                }
            }
            Route::Plain { requests } => {
                off.resize_with(requests.len(), || None);
                for (request, result) in requests.into_iter().zip(off) {
                    let Some(OffResult {
                        reduction,
                        seconds: off_seconds,
                        pooled,
                    }) = result
                    else {
                        if !request.inputs.is_empty() {
                            return Err(internal("an Off request without its result"));
                        }
                        continue;
                    };
                    let PlainRequest {
                        context,
                        channel,
                        integrals,
                        inputs,
                        zero_sector_dropped,
                    } = request;
                    let entry = captured_channel(
                        self.reducer.handle,
                        CapturedRequest {
                            channel,
                            integrals,
                            input_pairs: inputs.len(),
                            zero_sector_dropped,
                            seconds: std::mem::take(&mut seconds) + off_seconds,
                        },
                        reduction,
                        &mut stats[context],
                    )?;
                    if let Some(record) = stats[context].last_mut() {
                        record.pooled = pooled;
                    }
                    reduced[context].push(entry);
                }
            }
        }
        Ok((reduced, stats))
    }
}

/// Whether the settings reduce a request of `loops` loops in an arithmetic
/// RustRed's joint call takes (`ModularSampled` or `ModularPolynomial`).
pub(crate) fn joint_arithmetic(settings: &VakintSettings, loops: usize) -> bool {
    matches!(
        request_options(settings).arithmetic_for(loops),
        rustred::reduction::OrderedWeightArithmetic::ModularSampled(..)
            | rustred::reduction::OrderedWeightArithmetic::ModularPolynomial(..)
    )
}

/// Tests: a fault of the joint call ([`with_joint_fault`]).
#[cfg(test)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum JointFault {
    /// RustRed declines the call (a typed reason).
    Decline,
    /// The call fails with an engine error.
    Error,
    /// The call is made and its first two results are swapped.
    SwapResults,
    /// The call is made and the LAST result's inputs digest is changed
    /// (its position echo stays right).
    CorruptDigest,
}

#[cfg(test)]
thread_local! {
    static FAULT: std::cell::Cell<Option<JointFault>> = const { std::cell::Cell::new(None) };
}

/// Tests: run `f` with every joint call of this thread faulted by `fault`.
#[cfg(test)]
pub(crate) fn with_joint_fault<R>(fault: JointFault, f: impl FnOnce() -> R) -> R {
    struct Restore(Option<JointFault>);
    impl Drop for Restore {
        fn drop(&mut self) {
            FAULT.with(|cell| cell.set(self.0));
        }
    }
    let _restore = Restore(FAULT.with(|cell| cell.replace(Some(fault))));
    f()
}

fn internal(detail: &str) -> VakintError {
    super::RustRedEvaluationError::InvalidMatchedFamily {
        detail: format!("pooled stage d): {detail}"),
    }
    .into()
}
