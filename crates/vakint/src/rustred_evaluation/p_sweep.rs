//! The tangent-field sweep of the p requests
//! ([`crate::RustRedPSweepSettings`]; `docs/p_integrals.md`, "The sweep").
//!
//! [`reduce_channels`] takes the folded channels of a batch with their exact
//! inputs. A channel holds one spectator monomial, so its inputs are one
//! weighted sum with coefficients in `Q(d)`; they are grouped by top
//! presentation. One sweep serves all channels that have keys of one
//! presentation, a right-hand side per channel. The result is a `PReduction`
//! on the masters, as the tables return it, so the rendering and everything
//! after it are shared. A sweep above the cost limit is written as a campaign
//! package; a result found in the campaign directory is used instead of a run.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::path::{Path, PathBuf};

use rustred::algebra::{Coefficient, CoefficientContext, ExactAlgebraLimits};
use rustred::family::IntegralKey;
use rustred::propagator::PresentationId;
use rustred::propagator::error::PError;
use rustred::propagator::library::{PReduction, PTerm, PUncoveredPolicy};
use rustred::propagator::sweep::{PSweepOptions, PSweepRequest};
use rustred::propagator::sweep_data::PSweepData;
use std::sync::Arc;
use symbolica::atom::AtomCore;

use super::p_integral::{
    Channel, ChannelReducer, Checkpoints, FoldMode, FoldedInputs, channel_inputs, native_terminal,
    reduce_inputs, reduction_error, render, request_options, with_stats,
};
use super::{MathSpan, RustRedEvaluationError};
use crate::p_integral::ReducedPropagatorValue;
use crate::p_integral::stages::{ReducedChannel, ReducedTerm, RustRedRequestStats};
use crate::{RustRedPSweepPolicy, VakintError, VakintSettings};

/// The estimate of a sweep that stays a package, as the caller sees it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PSweepCampaignUnit {
    /// The package directory (`spec.json`, `demand.json`; the result goes to
    /// `result.json`).
    pub directory: PathBuf,
    /// RustRed's digest of the demand.
    pub digest: String,
    pub loops: usize,
    /// The family of the top presentation.
    pub family: String,
    pub right_hand_sides: usize,
    pub keys: usize,
    /// RustRed's estimate of the whole exact result. It is only a guide: it was
    /// found 8 to 16 times too high at three loops and 3 to 4 times too low at
    /// five (`docs/p_integrals.md`, "Measured cost").
    pub estimated_core_seconds: u64,
}

/// The typed outcome of a p evaluation whose sweeps cost more than the limit
/// ([`RustRedEvaluationError::PSweepCampaign`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PSweepCampaign {
    /// [`crate::RustRedPSweepSettings::campaign_directory`].
    pub directory: PathBuf,
    /// The packages without a result.
    pub units: Vec<PSweepCampaignUnit>,
}

impl PSweepCampaign {
    /// Merges another campaign of the same directory into this one: each package
    /// once, compared by its directory, appended in order (contexts or batches
    /// with the same demand share a package).
    pub fn absorb(&mut self, other: PSweepCampaign) {
        for unit in other.units {
            if !self
                .units
                .iter()
                .any(|known| known.directory == unit.directory)
            {
                self.units.push(unit);
            }
        }
    }

    /// The sum of the estimates, in core-hours.
    pub fn estimated_core_hours(&self) -> f64 {
        self.units
            .iter()
            .map(|unit| unit.estimated_core_seconds as f64 / 3600.0)
            .sum()
    }
}

/// An error that can be a sweep campaign outcome ([`Campaigns`]).
pub(crate) trait CampaignOutcome: Sized {
    /// The campaign with its context text, or the error unchanged.
    fn into_campaign(self) -> Result<(String, PSweepCampaign), Self>;
    /// The outcome of `campaign` with this context.
    fn from_campaign(context: String, campaign: PSweepCampaign) -> Self;
}

impl CampaignOutcome for VakintError {
    fn into_campaign(self) -> Result<(String, PSweepCampaign), Self> {
        match self {
            VakintError::RustRedEvaluation(RustRedEvaluationError::PSweepCampaign(campaign)) => {
                Ok((String::new(), *campaign))
            }
            other => Err(other),
        }
    }
    fn from_campaign(_: String, campaign: PSweepCampaign) -> Self {
        RustRedEvaluationError::PSweepCampaign(Box::new(campaign)).into()
    }
}

/// The campaign outcomes of the iterations of one loop: an iteration that
/// ends with a campaign is remembered and the loop goes on, so that one call
/// names every package it needs ([`Self::finish`]); any other error is
/// returned at once, as without it. With the sweep off there is no campaign
/// and every result passes unchanged.
#[derive(Default)]
pub(crate) struct Campaigns(Option<(String, PSweepCampaign)>);

impl Campaigns {
    /// `Some(value)`; `None` for a campaign (remembered: the first context,
    /// the packages of all in loop order, each once); any other error as it is.
    pub(crate) fn note<T, E: CampaignOutcome>(
        &mut self,
        result: Result<T, E>,
    ) -> Result<Option<T>, E> {
        let error = match result {
            Ok(value) => return Ok(Some(value)),
            Err(error) => error,
        };
        let (context, campaign) = error.into_campaign()?;
        match &mut self.0 {
            Some((_, all)) => all.absorb(campaign),
            None => self.0 = Some((context, campaign)),
        }
        Ok(None)
    }

    /// `value` when no iteration ended with a campaign, else the one campaign.
    pub(crate) fn finish<T, E: CampaignOutcome>(self, value: T) -> Result<T, E> {
        match self.0 {
            None => Ok(value),
            Some((context, campaign)) => Err(E::from_campaign(context, campaign)),
        }
    }
}

impl fmt::Display for PSweepCampaign {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            "the sweep of {} p-integral topologies was not run: {} package(s) without a result in {} \
             (estimated {:.2} core-hours; run `rustred tangent-sweep --spec <package>/spec.json` on each, then \
             repeat the evaluation)",
            self.units.len(),
            self.units.len(),
            self.directory.display(),
            self.estimated_core_hours(),
        )?;
        for unit in &self.units {
            write!(
                formatter,
                "\n  {}: {}L {}, {} right-hand side(s), {} keys, {:.2} core-hours",
                unit.directory.display(),
                unit.loops,
                unit.family,
                unit.right_hand_sides,
                unit.keys,
                unit.estimated_core_seconds as f64 / 3600.0,
            )?;
        }
        Ok(())
    }
}

fn invalid(detail: impl Into<String>) -> RustRedEvaluationError {
    RustRedEvaluationError::InvalidMatchedFamily {
        detail: format!("p-integral sweep: {}", detail.into()),
    }
}

/// Whether the sweep is part of the route of these settings.
pub(crate) fn active(settings: &VakintSettings) -> bool {
    settings.rustred_p_sweep.policy != RustRedPSweepPolicy::Off
}

/// What the reduction line of a capture records of the sweep: nothing when
/// it is off (the keys stay as they were), its policy when it is on. The line
/// keeps it, but the reduced fingerprint and the merge of reduced captures
/// leave it out ([`split_route`]: recorded, not digested). The cost limit and
/// the campaign directory change no value.
pub(crate) fn route_line(settings: &VakintSettings) -> String {
    if active(settings) {
        format!(" sweep={:?}", settings.rustred_p_sweep.policy)
    } else {
        String::new()
    }
}

/// A reduction line without the suffix [`route_line`] adds, and the rank of
/// the policy it names (0: none, as with `Off`; 1: `WhenRefused`; 2:
/// `Always`). The sweep's results are exact: the reduced fingerprint and the
/// merge of reduced captures compare the line without it, while the written
/// line keeps it (recorded, not digested, as the RustRed route switches of
/// [`super::p_route`]). A line without the suffix is returned unchanged.
pub(crate) fn split_route(line: &str) -> (&str, u8) {
    for (rank, policy) in [
        (2, RustRedPSweepPolicy::Always),
        (1, RustRedPSweepPolicy::WhenRefused),
    ] {
        if let Some(rest) = line.strip_suffix(format!(" sweep={policy:?}").as_str()) {
            return (rest, rank);
        }
    }
    (line, 0)
}

/// The sweep needs the folded channels with their inputs exact in `d`: a
/// diagnostic fold mode must not silently ignore the setting.
pub(super) fn refuse_without_folding(
    settings: &VakintSettings,
    mode: &str,
) -> Result<(), RustRedEvaluationError> {
    if !active(settings) {
        return Ok(());
    }
    Err(invalid(format!(
        "{mode} keeps no folded channels with exact coefficients; rustred_p_sweep = {:?} needs the default fold",
        settings.rustred_p_sweep.policy
    )))
}

/// Integrals of one presentation with their coefficients.
type Sum = Vec<(IntegralKey, Coefficient)>;

/// The canonical order of right-hand sides: the context's canonical text
/// (empty within one context), then the channel's loops, head, scale power and
/// spectator by canonical text, the same in every process whatever the order
/// in which symbols were registered.
pub(super) type RhsOrder = (String, usize, String, i64, String);

/// A folded channel with its inputs, by top presentation.
pub(super) struct SweepChannel {
    pub(super) channel: Channel,
    parts: BTreeMap<PresentationId, Sum>,
    integrals: BTreeSet<String>,
    order: RhsOrder,
}

impl SweepChannel {
    pub(super) fn new(
        channel: Channel,
        inputs: Vec<(PresentationId, IntegralKey, Coefficient)>,
        integrals: BTreeSet<String>,
    ) -> Result<Self, RustRedEvaluationError> {
        let mut parts = BTreeMap::<PresentationId, Sum>::new();
        for (presentation, key, value) in inputs {
            parts.entry(presentation).or_default().push((key, value));
        }
        let order = (
            String::new(),
            channel.loops,
            channel.head.to_canonical_string(),
            channel.scale_power,
            channel.coefficient.to_canonical_string(),
        );
        Ok(Self {
            channel,
            parts,
            integrals,
            order,
        })
    }

    /// The channel as one of the context with the canonical text `context`
    /// (right-hand sides of several contexts in one unit).
    fn with_context(mut self, context: String) -> Self {
        self.order.0 = context;
        self
    }

    /// The number of inputs.
    fn key_count(&self) -> usize {
        self.parts.values().map(Vec::len).sum()
    }

    /// The inputs as text, for a checkpoint key.
    pub(super) fn key_parts(&self) -> impl Iterator<Item = String> + '_ {
        self.parts.iter().flat_map(|(presentation, sum)| {
            sum.iter()
                .map(move |(key, value)| format!("{} {:?} {}", presentation.0, key.powers(), value))
        })
    }

    fn inputs(
        &self,
        presentations: &[PresentationId],
    ) -> Vec<(PresentationId, IntegralKey, Coefficient)> {
        presentations
            .iter()
            .flat_map(|presentation| {
                self.parts[presentation]
                    .iter()
                    .map(|(key, value)| (*presentation, key.clone(), value.clone()))
            })
            .collect()
    }
}

/// Whether the tables refuse a key that the sweep takes over.
fn is_refusal(error: &VakintError) -> bool {
    matches!(error, VakintError::RustRedEvaluation(error) if error.p_refusal().is_some())
}

/// The parts of a channel that the tables reduced and those they refused.
struct Tables {
    reductions: Vec<PReduction>,
    refused: Vec<PresentationId>,
}

/// [`RustRedPSweepPolicy::WhenRefused`] for one channel: the tables reduce the
/// channel; when they refuse, each presentation apart (the reduction is
/// linear).
fn try_tables(
    strict: &ChannelReducer,
    lenient: &ChannelReducer,
    prepared: &SweepChannel,
) -> Result<Tables, VakintError> {
    let library = &strict.handle.library;
    let mut tables = Tables {
        reductions: Vec::new(),
        refused: Vec::new(),
    };
    let supported = |presentation| library.sweep_supports(presentation).is_ok();
    let mut covered = Vec::new();
    for (&presentation, sum) in &prepared.parts {
        let keys: Vec<IntegralKey> = sum.iter().map(|(key, _)| key.clone()).collect();
        let certain = library
            .sweep_refusal(presentation, &keys)
            .map_err(|error| reduction_error(error, &prepared.integrals))?;
        if certain.is_some() && supported(presentation) {
            tables.refused.push(presentation);
        } else {
            covered.push(presentation);
        }
    }
    if covered.is_empty() {
        return Ok(tables);
    }
    let reduce = |reducer: &ChannelReducer, presentations: &[PresentationId]| {
        reduce_inputs(
            reducer,
            &prepared.channel,
            prepared.inputs(presentations),
            &prepared.integrals,
        )
    };
    match reduce(strict, &covered) {
        Ok(reduction) => {
            tables.reductions.push(reduction);
            return Ok(tables);
        }
        // Not for the sweep: the coverage policy of the settings decides.
        Err(error) if !is_refusal(&error) => {
            if lenient.options.uncovered == PUncoveredPolicy::Reject {
                return Err(error);
            }
        }
        Err(_) => {}
    }
    for presentation in covered {
        match reduce(strict, &[presentation]) {
            Ok(reduction) => tables.reductions.push(reduction),
            Err(error) if is_refusal(&error) && supported(presentation) => {
                tables.refused.push(presentation);
            }
            Err(error) => {
                if lenient.options.uncovered == PUncoveredPolicy::Reject {
                    return Err(error);
                }
                tables.reductions.push(reduce(lenient, &[presentation])?);
            }
        }
    }
    Ok(tables)
}

/// One sweep: the sums of all channels with keys of one presentation.
struct Unit {
    loops: usize,
    presentation: PresentationId,
    /// The channel of each right-hand side.
    channels: Vec<usize>,
    sums: Vec<Sum>,
    integrals: BTreeSet<String>,
}

impl Unit {
    fn keys(&self) -> usize {
        self.sums.iter().map(Vec::len).sum()
    }
}

/// The reductions of folded channels with the sweep ([`reduce_channels`]):
/// the route of `reduce_folded_channels` when it is [`active`]. The fold must
/// be the coefficient fold; `epsilon_at_d` is `ε` at `d`.
#[allow(clippy::too_many_arguments)]
pub(super) fn reduce_folded(
    settings: &VakintSettings,
    reducer: &ChannelReducer,
    folded: BTreeMap<Channel, FoldedInputs>,
    progress: Option<&super::monitor::CallerProgress>,
    mode: FoldMode,
    factored: bool,
    checkpoints: Option<&Checkpoints>,
    epsilon_at_d: &Coefficient,
) -> Result<BTreeMap<(usize, symbolica::atom::Atom), Vec<ReducedPropagatorValue>>, VakintError> {
    if mode != FoldMode::Coefficient {
        refuse_without_folding(settings, "VAKINT_P_FOLD=basis")?;
    }
    let prepared = prepare(reducer, folded, epsilon_at_d)?;
    // Level-1 checkpoints: a channel whose reduced value is stored is neither
    // reduced nor part of a sweep. The policy is part of the key.
    let keys: Vec<Option<String>> = prepared
        .iter()
        .map(|prepared| {
            checkpoints.map(|c| {
                c.key(
                    "sweep-channel",
                    &mut std::iter::once(format!(
                        "{:?} {:?}",
                        settings.rustred_p_sweep.policy, prepared.channel
                    ))
                    .chain(prepared.key_parts()),
                )
            })
        })
        .collect();
    let resumed: Vec<_> = keys
        .iter()
        .map(|key| key.as_ref().and_then(|key| checkpoints?.load(key)))
        .collect();
    let pending: Vec<&SweepChannel> = prepared
        .iter()
        .zip(&resumed)
        .filter_map(|(prepared, value)| value.is_none().then_some(prepared))
        .collect();
    let mut reductions = reduce_channels(settings, reducer, &pending, progress)?.into_iter();
    let mut values = BTreeMap::<_, Vec<ReducedPropagatorValue>>::new();
    for ((prepared, key), resumed) in prepared.into_iter().zip(keys).zip(resumed) {
        let reduced = match resumed {
            Some(value) => value,
            None => {
                let Some(reduction) = reductions.next().flatten() else {
                    continue;
                };
                let rendering = std::time::Instant::now();
                let reduced = render(reducer.handle, &reduction, reducer.epsilon)?;
                with_stats(|stats| stats.render_seconds += rendering.elapsed().as_secs_f64());
                if let (Some(c), Some(key)) = (checkpoints, &key) {
                    c.store(key, &reduced);
                }
                reduced
            }
        };
        if reduced.is_zero() {
            continue;
        }
        let Channel {
            loops,
            head,
            scale_power,
            coefficient,
        } = prepared.channel;
        let value = if factored {
            ReducedPropagatorValue {
                scale_power,
                reduced,
                spectator: Some(coefficient),
            }
        } else {
            ReducedPropagatorValue {
                scale_power,
                reduced: reduced * &coefficient,
                spectator: None,
            }
        };
        values.entry((loops, head)).or_default().push(value);
    }
    if let Some(progress) = progress {
        progress.cohorts(1, 1);
    }
    Ok(values)
}

/// [`reduce_folded`] for the captured route (stage d): the reductions as
/// RustRed returns them, with the request record of every channel that has
/// inputs (`reduce_folded_channels_captured`).
pub(super) fn reduce_folded_captured(
    settings: &VakintSettings,
    reducer: &ChannelReducer,
    folded: BTreeMap<Channel, FoldedInputs>,
    epsilon_at_d: &Coefficient,
    stats: &mut Vec<RustRedRequestStats>,
) -> Result<Vec<(Channel, ReducedChannel)>, VakintError> {
    let prepared = prepare(reducer, folded, epsilon_at_d)?;
    let clock = std::time::Instant::now();
    let references: Vec<&SweepChannel> = prepared.iter().collect();
    let reductions = reduce_channels(settings, reducer, &references, None)?;
    // One sweep serves several channels: the seconds are those of the whole
    // call, recorded with the first channel.
    let mut seconds = clock.elapsed().as_secs_f64();
    let mut reduced = Vec::with_capacity(prepared.len());
    for (prepared, reduction) in prepared.into_iter().zip(reductions) {
        let Some(reduction) = reduction else {
            continue;
        };
        reduced.push(captured(
            reducer,
            prepared,
            reduction,
            std::mem::take(&mut seconds),
            stats,
        )?);
    }
    Ok(reduced)
}

/// [`reduce_folded_captured`] for several contexts at once (stage d): one
/// sweep, and so one package, per (loops, top presentation) ACROSS the
/// contexts, one right-hand side per (context, channel) in the canonical order
/// of (context, channel). `contexts` holds the canonical text of each context
/// and its folded channels; the reductions come back per context.
pub(super) fn reduce_contexts_captured(
    settings: &VakintSettings,
    reducer: &ChannelReducer,
    contexts: Vec<(String, BTreeMap<Channel, FoldedInputs>)>,
    epsilon_at_d: &Coefficient,
    stats: &mut [Vec<RustRedRequestStats>],
) -> Result<Vec<Vec<(Channel, ReducedChannel)>>, VakintError> {
    let count = contexts.len();
    let mut prepared: Vec<(usize, SweepChannel)> = Vec::new();
    for (index, (context, folded)) in contexts.into_iter().enumerate() {
        for channel in prepare(reducer, folded, epsilon_at_d)? {
            prepared.push((index, channel.with_context(context.clone())));
        }
    }
    let clock = std::time::Instant::now();
    let references: Vec<&SweepChannel> = prepared.iter().map(|(_, channel)| channel).collect();
    let reductions = reduce_channels(settings, reducer, &references, None)?;
    // The seconds of the whole call, recorded with the first channel.
    let mut seconds = clock.elapsed().as_secs_f64();
    let mut reduced: Vec<Vec<(Channel, ReducedChannel)>> = (0..count).map(|_| Vec::new()).collect();
    for ((index, prepared), reduction) in prepared.into_iter().zip(reductions) {
        let Some(reduction) = reduction else {
            continue;
        };
        reduced[index].push(captured(
            reducer,
            prepared,
            reduction,
            std::mem::take(&mut seconds),
            &mut stats[index],
        )?);
    }
    Ok(reduced)
}

/// The folded channels with their inputs.
fn prepare(
    reducer: &ChannelReducer,
    folded: BTreeMap<Channel, FoldedInputs>,
    epsilon_at_d: &Coefficient,
) -> Result<Vec<SweepChannel>, VakintError> {
    let context = reducer.handle.library.coefficient_context();
    folded
        .into_iter()
        .map(
            |(
                channel,
                FoldedInputs {
                    by_basis,
                    integrals,
                },
            )| {
                let inputs = channel_inputs(
                    context,
                    by_basis,
                    channel.loops,
                    reducer.epsilon,
                    epsilon_at_d,
                    reducer.options.limits.exact_algebra,
                )?;
                Ok(SweepChannel::new(channel, inputs, integrals)?)
            },
        )
        .collect()
}

/// The captured record of a swept (or table) reduction of one channel: the
/// same fields and digest as a request of `reduce_folded_channels_captured`.
fn captured(
    reducer: &ChannelReducer,
    prepared: SweepChannel,
    reduction: PReduction,
    seconds: f64,
    stats: &mut Vec<RustRedRequestStats>,
) -> Result<(Channel, ReducedChannel), VakintError> {
    let handle = reducer.handle;
    let digest = super::request_dump::p_output_digest(&handle.library, &reduction)["terms_blake3"]
        .as_str()
        .unwrap_or_default()
        .to_owned();
    let input_pairs = prepared.key_count();
    let SweepChannel {
        channel, integrals, ..
    } = prepared;
    let PReduction {
        terms,
        nonzero_conditions,
        statistics,
        outside_certified,
        relation_cache,
        ..
    } = reduction;
    let terms = terms
        .into_iter()
        .map(|term| {
            Ok(ReducedTerm {
                terminal: native_terminal(handle, &term.basis)?,
                tag: term.tag.exponents().to_vec(),
                coefficient: term.coefficient,
            })
        })
        .collect::<Result<Vec<_>, RustRedEvaluationError>>()?;
    let work = statistics.work;
    let progress = &statistics.progress;
    stats.push(RustRedRequestStats {
        context: 0,
        loops: channel.loops,
        scale_power: channel.scale_power,
        input_pairs,
        output_terms: terms.len(),
        nonzero_conditions: nonzero_conditions.len(),
        seconds,
        digest: digest.clone(),
        cache_hits: work.cache_hits(),
        rule_applications: work.rule_applications(),
        coalescing_additions: work.coalescing_additions(),
        cached_integrals: work.cached_integrals(),
        cached_coefficient_terms: work.cached_coefficient_terms(),
        cached_coefficient_bytes: work.cached_coefficient_bytes(),
        completed_phases: progress.completed_phases,
        total_phases: progress.total_phases,
        input_keys: progress.input_keys,
        peak_frontier_keys: progress.peak_frontier_keys,
        terminal_keys: progress.terminal_keys,
        outside_certified: outside_certified.len(),
        relation_shipped_hits: relation_cache.shipped_hits,
        relation_cache_hits: relation_cache.cache_hits,
        relation_misses: relation_cache.misses,
        relation_inserts: relation_cache.inserts,
    });
    Ok((
        channel,
        ReducedChannel {
            terms,
            nonzero_conditions,
            integrals,
            digest,
        },
    ))
}

/// The reductions of `channels`, in their order; `None` for a channel without
/// inputs.
pub(super) fn reduce_channels(
    settings: &VakintSettings,
    reducer: &ChannelReducer,
    channels: &[&SweepChannel],
    progress: Option<&super::monitor::CallerProgress>,
) -> Result<Vec<Option<PReduction>>, VakintError> {
    let library = &reducer.handle.library;
    let policy = settings.rustred_p_sweep.policy;
    let mut options = request_options(settings);
    options.uncovered = PUncoveredPolicy::Reject;
    let strict = ChannelReducer {
        handle: reducer.handle,
        options,
        step_cache: reducer.step_cache.clone(),
        epsilon: reducer.epsilon,
    };
    // Stored data expected (`require_data`): looked up before any table work of
    // this batch, so none found is an error at once. Found data are kept for
    // the sweeps below (`p_sweep_data::stored_data` caches them).
    if settings.rustred_p_sweep.require_data {
        super::p_sweep_data::stored_data(settings, reducer.handle)?;
    }
    let mut parts: Vec<Vec<PReduction>> = Vec::with_capacity(channels.len());
    let mut units = BTreeMap::<(usize, PresentationId), Unit>::new();
    for (index, prepared) in channels.iter().enumerate() {
        if let Some(progress) = progress {
            progress.cohorts(index, channels.len());
        }
        let Tables {
            reductions,
            refused,
        } = match policy {
            // Below the loop floor: the tables alone, as with the sweep off.
            _ if prepared.channel.loops < settings.rustred_p_sweep.min_loops => {
                let all: Vec<PresentationId> = prepared.parts.keys().copied().collect();
                Tables {
                    reductions: if all.is_empty() {
                        Vec::new()
                    } else {
                        vec![reduce_inputs(
                            reducer,
                            &prepared.channel,
                            prepared.inputs(&all),
                            &prepared.integrals,
                        )?]
                    },
                    refused: Vec::new(),
                }
            }
            RustRedPSweepPolicy::Always => {
                let (swept, covered): (Vec<_>, Vec<_>) = prepared
                    .parts
                    .keys()
                    .copied()
                    .partition(|&presentation| library.sweep_supports(presentation).is_ok());
                Tables {
                    reductions: if covered.is_empty() {
                        Vec::new()
                    } else {
                        vec![reduce_inputs(
                            reducer,
                            &prepared.channel,
                            prepared.inputs(&covered),
                            &prepared.integrals,
                        )?]
                    },
                    refused: swept,
                }
            }
            _ => try_tables(&strict, reducer, prepared)?,
        };
        parts.push(reductions);
        let loops = prepared.channel.loops;
        for presentation in refused {
            let unit = units.entry((loops, presentation)).or_insert_with(|| Unit {
                loops,
                presentation,
                channels: Vec::new(),
                sums: Vec::new(),
                integrals: BTreeSet::new(),
            });
            unit.channels.push(index);
            unit.sums.push(prepared.parts[&presentation].clone());
            unit.integrals.extend(prepared.integrals.iter().cloned());
        }
    }
    let mut units: Vec<Unit> = units.into_values().collect();
    for unit in &mut units {
        canonical_rhs(unit, channels);
    }
    for (unit, reductions) in units.iter().zip(sweep_units(settings, reducer, &units)?) {
        for (&channel, reduction) in unit.channels.iter().zip(reductions) {
            parts[channel].push(reduction);
        }
    }
    let context = library.coefficient_context();
    let limits = reducer.options.limits.exact_algebra;
    parts
        .into_iter()
        .map(|reductions| Ok(merge(context, reductions, limits)?))
        .collect()
}

/// The right-hand sides of a unit in the canonical order of their channels
/// ([`RhsOrder`]): the demand, and so its digest, do not depend on the order of
/// the channel map (symbol registration order). The results follow
/// `unit.channels`, so they go back to their channels.
fn canonical_rhs(unit: &mut Unit, channels: &[&SweepChannel]) {
    let mut order: Vec<usize> = (0..unit.channels.len()).collect();
    order.sort_by(|&a, &b| {
        channels[unit.channels[a]]
            .order
            .cmp(&channels[unit.channels[b]].order)
    });
    unit.channels = order.iter().map(|&index| unit.channels[index]).collect();
    let mut sums: Vec<Option<Sum>> = std::mem::take(&mut unit.sums)
        .into_iter()
        .map(Some)
        .collect();
    unit.sums = order
        .iter()
        .map(|&index| sums[index].take().expect("each right-hand side once"))
        .collect();
}

/// A sweep whose terminals need an arity that this build's RustRed does not
/// compile runs for hours and then fails (a five-loop family has 20 slots, the
/// default build stops at 16): refused by name, before anything runs.
fn refuse_missing_arities(
    loops: impl Iterator<Item = usize>,
) -> Result<(), RustRedEvaluationError> {
    let Some(loops) = loops.max() else {
        return Ok(());
    };
    crate::p_integral::ensure_p_family_arities(loops)
        .map_err(|message| invalid(format!("the sweep of {loops}-loop p-integrals: {message}")))
}

/// The sweeps of `units`: results of campaigns are read, the others run when
/// they cost at most the limit. Nothing runs when a package has to be written.
fn sweep_units(
    settings: &VakintSettings,
    reducer: &ChannelReducer,
    units: &[Unit],
) -> Result<Vec<Vec<PReduction>>, VakintError> {
    let library = &reducer.handle.library;
    let sweep = &settings.rustred_p_sweep;
    refuse_missing_arities(units.iter().map(|unit| unit.loops))?;
    let stored = Stored::of(settings, reducer)?;
    let mut results: Vec<Option<Vec<PReduction>>> = Vec::with_capacity(units.len());
    let mut campaign = Vec::new();
    for unit in units {
        let request = sweep_request(settings, &stored, unit);
        let native = |error: PError| reduction_error(error, &unit.integrals);
        let digest = library.sweep_digest(&request).map_err(native)?;
        let directory = sweep
            .campaign_directory
            .as_deref()
            .map(|root| root.join(package_name(library, unit, &digest)));
        if let Some(directory) = directory.as_deref().filter(|path| path.is_dir()) {
            require_certified(settings, unit, directory, &digest)?;
            if let Some(reductions) = stored
                .counted(|| library.sweep_read(&request, directory))
                .map_err(native)?
            {
                with_stats(|stats| stats.sweep_results_read += 1);
                results.push(Some(check(reducer, unit, reductions)?));
                continue;
            }
        }
        // A stored result of this demand is used as it is, whatever it cost.
        if stored.has_result(&digest) {
            results.push(Some(run(settings, &stored, reducer, unit)?));
            continue;
        }
        results.push(None);
        let estimate = library.sweep_estimate(&request).map_err(native)?;
        if estimate.core_hours <= sweep.cost_limit_core_hours && sweep.cost_limit_core_hours > 0.0 {
            continue;
        }
        let Some(directory) = directory else {
            return Err(RustRedEvaluationError::PSweepOverLimit {
                integrals: super::p_integral::named_integrals(&unit.integrals),
                estimated_core_seconds: (estimate.core_hours * 3600.0).ceil() as u64,
                limit_core_seconds: (sweep.cost_limit_core_hours * 3600.0).ceil() as u64,
            }
            .into());
        };
        let package = write_package(reducer, unit, &request, &directory)?;
        campaign.push(PSweepCampaignUnit {
            directory: package.directory,
            digest: package.digest,
            loops: unit.loops,
            family: family(reducer, unit),
            right_hand_sides: unit.sums.len(),
            keys: unit.keys(),
            estimated_core_seconds: (package.estimate.core_hours * 3600.0).ceil() as u64,
        });
    }
    if !campaign.is_empty() {
        return Err(
            RustRedEvaluationError::PSweepCampaign(Box::new(PSweepCampaign {
                directory: sweep.campaign_directory.clone().unwrap_or_default(),
                units: campaign,
            }))
            .into(),
        );
    }
    units
        .iter()
        .zip(results)
        .map(|(unit, result)| match result {
            Some(result) => Ok(result),
            None => run(settings, &stored, reducer, unit),
        })
        .collect()
}

/// The stored data and the cache of the sweeps of one batch
/// ([`super::p_sweep_data`]).
struct Stored {
    data: Option<Arc<PSweepData>>,
    cache: Option<PathBuf>,
}

impl Stored {
    fn of(settings: &VakintSettings, reducer: &ChannelReducer) -> Result<Self, VakintError> {
        Ok(Self {
            data: super::p_sweep_data::stored_data(settings, &reducer.handle)?,
            cache: super::p_sweep_data::cache_root(settings),
        })
    }

    fn has_result(&self, digest: &str) -> bool {
        self.data.as_ref().is_some_and(|data| {
            data.index()
                .results
                .iter()
                .any(|result| result.digest == digest)
        })
    }

    /// Run `work` and count what the stored data served.
    fn counted<T>(&self, work: impl FnOnce() -> T) -> T {
        let before = self.data.as_ref().map(|data| data.statistics());
        let value = work();
        if let (Some(data), Some(before)) = (&self.data, before) {
            let after = data.statistics();
            with_stats(|stats| {
                stats.sweep_stored_results += after.results - before.results;
                stats.sweep_stored_bases += after.bases - before.bases;
                stats.sweep_stored_rows += after.rows - before.rows;
            });
        }
        value
    }
}

fn family(reducer: &ChannelReducer, unit: &Unit) -> String {
    reducer
        .handle
        .library
        .presentation(unit.presentation)
        .family
        .name()
        .to_owned()
}

fn sweep_request<'a>(
    settings: &VakintSettings,
    stored: &Stored,
    unit: &'a Unit,
) -> PSweepRequest<'a> {
    PSweepRequest {
        presentation: unit.presentation,
        rhs: &unit.sums,
        options: PSweepOptions {
            workers: settings.n_cores,
            certificate: true,
            data: stored.data.clone(),
            cache: stored.cache.clone(),
            accept_uncertified: settings.rustred_p_sweep.accept_uncertified,
            ..PSweepOptions::default()
        },
    }
}

/// `5L-<family>-<first 16 digits of the demand's digest>`.
fn package_name(
    library: &rustred::propagator::library::PLibrary,
    unit: &Unit,
    digest: &str,
) -> String {
    format!(
        "{}L-{}-{}",
        unit.loops,
        library.presentation(unit.presentation).family.name(),
        digest.get(..16).unwrap_or(digest)
    )
}

/// Write RustRed's package and, beside it, what vakint knows of the demand
/// (`vakint.json`: information only, nothing reads it back).
fn write_package(
    reducer: &ChannelReducer,
    unit: &Unit,
    request: &PSweepRequest<'_>,
    directory: &Path,
) -> Result<rustred::propagator::sweep::PSweepPackage, VakintError> {
    let library = &reducer.handle.library;
    let family = family(reducer, unit);
    let native = |error| reduction_error(error, &unit.integrals);
    // Written once: a package of the same demand is reported from its files
    // and kept as it is (an operator may have edited its spec).
    let digest = library.sweep_digest(request).map_err(native)?;
    if package_digest(directory).as_deref() == Some(digest.as_str())
        && directory
            .join(rustred::propagator::sweep::SPEC_FILE)
            .is_file()
    {
        return Ok(rustred::propagator::sweep::PSweepPackage {
            digest,
            directory: directory.to_owned(),
            estimate: library.sweep_estimate(request).map_err(native)?,
        });
    }
    let package = library
        .sweep_write(request, directory, &format!("{}L {family}", unit.loops))
        .map_err(native)?;
    let record = serde_json::json!({
        "schema": "vakint.p-sweep-demand.v1",
        "digest": package.digest,
        "library": library.identity(),
        "loops": unit.loops,
        "family": family,
        "right_hand_sides": unit.sums.iter().map(Vec::len).collect::<Vec<_>>(),
        "integrals": unit.integrals,
        "estimated_core_hours": package.estimate.core_hours,
    });
    let path = directory.join("vakint.json");
    serde_json::to_string_pretty(&record)
        .map_err(std::io::Error::other)
        .and_then(|text| std::fs::write(&path, text))
        .map_err(|error| invalid(format!("{}: {error}", path.display())))?;
    Ok(package)
}

/// A campaign result of this demand must be certified at every value it used
/// (the result's statistics: `uncertified` is 0; a RustRed that does not record
/// it gives `certified` and `values`, and a value it does not count as
/// certified is not; a result that records neither counts as not certified),
/// unless the settings accept an uncertified one. Another demand's result is
/// left to RustRed's refusal.
fn require_certified(
    settings: &VakintSettings,
    unit: &Unit,
    directory: &Path,
    digest: &str,
) -> Result<(), VakintError> {
    if settings.rustred_p_sweep.accept_uncertified {
        return Ok(());
    }
    let path = directory.join(rustred::propagator::sweep::RESULT_FILE);
    let Ok(text) = std::fs::read(&path) else {
        return Ok(());
    };
    let Ok(report) = serde_json::from_slice::<rustred::propagator::sweep::SweepReportFile>(&text)
    else {
        // RustRed's reading reports the damage.
        return Ok(());
    };
    if report.digest != digest || report.status != "ok" {
        return Ok(());
    }
    let count = |name: &str| {
        report
            .statistics
            .get(name)
            .and_then(serde_json::Value::as_u64)
            .map(|count| count as usize)
    };
    let values = count("values");
    let uncertified = match (count("uncertified"), values, count("certified")) {
        (Some(uncertified), _, _) => Some(uncertified),
        (None, Some(values), Some(certified)) => Some(values.saturating_sub(certified)),
        // No record of the certification: not certified.
        _ => None,
    };
    if uncertified != Some(0) {
        return Err(RustRedEvaluationError::PSweepUncertified {
            directory: directory.to_owned(),
            uncertified: uncertified.unwrap_or(0),
            values: values.unwrap_or(0),
            integrals: super::p_integral::named_integrals(&unit.integrals),
        }
        .into());
    }
    Ok(())
}

/// The digest the demand of a package directory records, if there is one.
fn package_digest(directory: &Path) -> Option<String> {
    let text = std::fs::read(directory.join(rustred::propagator::sweep::DEMAND_FILE)).ok()?;
    let demand: rustred::propagator::sweep::SweepDemand = serde_json::from_slice(&text).ok()?;
    Some(demand.digest)
}

/// Run one sweep inline.
fn run(
    settings: &VakintSettings,
    stored: &Stored,
    reducer: &ChannelReducer,
    unit: &Unit,
) -> Result<Vec<PReduction>, VakintError> {
    let started = std::time::Instant::now();
    let reductions = {
        let _math = MathSpan::new();
        stored
            .counted(|| {
                reducer
                    .handle
                    .library
                    .sweep_reduce(&sweep_request(settings, stored, unit))
            })
            .map_err(|error| reduction_error(error, &unit.integrals))?
    };
    with_stats(|stats| {
        stats.sweeps += 1;
        stats.sweep_seconds += started.elapsed().as_secs_f64();
    });
    check(reducer, unit, reductions)
}

/// One reduction of the unit's loop count per right-hand side. With the
/// coverage policy `Reject`, a terminal that the sweep left in the sector of a
/// node that is not closed is refused, as the tables refuse its keys.
fn check(
    reducer: &ChannelReducer,
    unit: &Unit,
    reductions: Vec<PReduction>,
) -> Result<Vec<PReduction>, VakintError> {
    if reducer.options.uncovered == PUncoveredPolicy::Reject {
        let library = &reducer.handle.library;
        for term in reductions.iter().flat_map(|reduction| &reduction.terms) {
            if let rustred::propagator::library::PBasis::Residual(id) = term.basis
                && let Some(refusal) = library
                    .residual_terminal(id)
                    .map_err(|error| reduction_error(error, &unit.integrals))?
                    .and_then(|terminal| terminal.retained)
            {
                return Err(reduction_error(refusal, &unit.integrals).into());
            }
        }
    }
    if reductions.len() != unit.sums.len()
        || reductions
            .iter()
            .any(|reduction| reduction.dimension != unit.loops as i64)
    {
        return Err(invalid(format!(
            "{} reductions (dimensions {:?}) for {} right-hand sides of {} loops",
            reductions.len(),
            reductions
                .iter()
                .map(|reduction| reduction.dimension)
                .collect::<Vec<_>>(),
            unit.sums.len(),
            unit.loops
        ))
        .into());
    }
    with_stats(|stats| {
        stats.sweep_sums += unit.sums.len();
        stats.sweep_keys += unit.keys();
    });
    Ok(reductions)
}

/// The sum of the parts of one channel, as one reduction: exact sums per
/// basis element and tag, zeros dropped; the first part's statistics.
fn merge(
    context: &CoefficientContext,
    reductions: Vec<PReduction>,
    limits: ExactAlgebraLimits,
) -> Result<Option<PReduction>, RustRedEvaluationError> {
    let mut reductions = reductions.into_iter();
    let Some(mut total) = reductions.next() else {
        return Ok(None);
    };
    for reduction in reductions {
        for PTerm {
            basis,
            tag,
            coefficient,
        } in reduction.terms
        {
            match total
                .terms
                .iter_mut()
                .find(|term| term.basis == basis && term.tag == tag)
            {
                Some(term) => {
                    term.coefficient = context
                        .try_add(&term.coefficient, &coefficient, limits)
                        .map_err(RustRedEvaluationError::from_native)?;
                }
                None => total.terms.push(PTerm {
                    basis,
                    tag,
                    coefficient,
                }),
            }
        }
        for condition in reduction.nonzero_conditions {
            if !total.nonzero_conditions.contains(&condition) {
                total.nonzero_conditions.push(condition);
            }
        }
        total.outside_certified.extend(reduction.outside_certified);
    }
    total.terms.retain(|term| !term.coefficient.is_zero());
    total.outside_certified.sort();
    total.outside_certified.dedup();
    Ok(Some(total))
}

#[cfg(test)]
#[path = "p_sweep_tests.rs"]
mod tests;
