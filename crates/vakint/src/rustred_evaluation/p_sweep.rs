//! The tangent-field sweep of the p requests
//! ([`crate::RustRedPSweepSettings`]; `docs/p_integrals.md`, "The sweep").
//!
//! [`reduce_channels`] takes the folded channels of a batch with their exact
//! inputs. A channel holds one spectator monomial, so its inputs are one
//! weighted sum with coefficients in `Q(d)`; they are grouped by top
//! presentation. A key takes the policy of the node of its sector
//! (`node_policy`, else the policy of the settings). One sweep serves all
//! channels that have swept keys of one presentation, a right-hand side per
//! channel. The result is a `PReduction`
//! on the masters, as the tables return it, so the rendering and everything
//! after it are shared. A sweep above the cost limit is written as a campaign
//! package; a result found in the campaign directory is used instead of a run.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::path::{Path, PathBuf};

use rustred::algebra::{Coefficient, CoefficientContext, ExactAlgebraLimits};
use rustred::family::IntegralKey;
use rustred::propagator::census::PSectorFate;
use rustred::propagator::error::PError;
use rustred::propagator::library::{PLibrary, PReduction, PTerm, PUncoveredPolicy};
use rustred::propagator::sweep::{PSweepOptions, PSweepRequest};
use rustred::propagator::sweep_data::PSweepData;
use rustred::propagator::{OwnerClassId, PresentationId};
use std::sync::Arc;
use symbolica::atom::AtomCore;

use super::p_integral::{
    CapturedRequest, Channel, ChannelReducer, Checkpoints, FoldMode, FoldedInputs,
    captured_channel, channel_inputs, drop_zero_sector_inputs, reduce_inputs, reduction_error,
    render, request_options, with_stats,
};
use super::{MathSpan, RustRedEvaluationError};
use crate::p_integral::ReducedPropagatorValue;
use crate::p_integral::stages::{ReducedChannel, RustRedRequestStats};
use crate::{RustRedPSweepPolicy, VakintError, VakintSettings};

/// What a campaign package is ([`PSweepCampaignUnit::kind`]).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub enum PSweepUnitKind {
    /// A tangent-sweep package (`spec.json`, `demand.json`; the result goes
    /// to `result.json`): every unit before route (B).
    #[default]
    Sweep,
    /// A route (B) package (`contribution.rpb`, `pbatch-index.json`; the
    /// runner's outcomes in `outcome-<k>/`): `contribution_sha256` is the
    /// sha256 (hex) of `contribution.rpb` as it is on disk.
    PBatch { contribution_sha256: String },
}

/// The estimate of a sweep that stays a package, as the caller sees it.
/// `Default` so that a literal can end with `..Default::default()`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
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
    /// A tangent-sweep package or a route (B) package.
    pub kind: PSweepUnitKind,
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

/// The owner sector of every class of `library`'s census: `(presentation,
/// support)` to the class that owns it.
pub(crate) fn owner_sectors(library: &PLibrary) -> BTreeMap<(PresentationId, u64), OwnerClassId> {
    library
        .census()
        .classes
        .iter()
        .map(|(&class, record)| (record.owner, class))
        .collect()
}

/// The owner class of the sector of the key `powers` on `presentation`, as the
/// reduction finds it. This mirrors RustRed's `PEngine::sector_owner` (with
/// `PEngine::sector`, crate-private in RustRed) on the public census: the
/// support is the slots of positive power together with
/// `Presentation::forced_axes`; an owner sector (`owners`, from
/// [`owner_sectors`]) is its own class, any other sector has the class of its
/// `census.sectors` fate. `None` for a zero sector, a sector the census does
/// not hold (where RustRed reports a malformed library), a presentation the
/// library does not have or a key of another arity.
pub(crate) fn sector_class(
    library: &PLibrary,
    owners: &BTreeMap<(PresentationId, u64), OwnerClassId>,
    presentation: PresentationId,
    powers: &[i64],
) -> Option<OwnerClassId> {
    let shape = library.presentations().get(presentation.0 as usize)?;
    if powers.len() != shape.slots.len() {
        return None;
    }
    let support = powers
        .iter()
        .enumerate()
        .filter(|&(_, &power)| power > 0)
        .fold(shape.forced_axes(), |mask, (slot, _)| mask | 1 << slot);
    if let Some(&class) = owners.get(&(presentation, support)) {
        return Some(class);
    }
    match library.census().sectors.get(&(presentation, support)) {
        Some(PSectorFate::Owner { class, .. }) => Some(*class),
        _ => None,
    }
}

/// The library node of the sector of a key ([`sector_class`], then the
/// class's `node` in the census): the index
/// [`crate::RustRedPSweepSettings::node_policy`] is keyed by.
pub(crate) fn sector_node(
    library: &PLibrary,
    owners: &BTreeMap<(PresentationId, u64), OwnerClassId>,
    presentation: PresentationId,
    powers: &[i64],
) -> Option<usize> {
    let class = sector_class(library, owners, presentation, powers)?;
    let node = library.census().classes.get(&class)?.node?;
    Some(node.0 as usize)
}

/// The policy of each key under the settings: the entry of
/// [`crate::RustRedPSweepSettings::node_policy`] for the node of its sector,
/// else the policy. Without entries no sector is looked up.
pub(super) struct KeyPolicies<'a> {
    settings: &'a crate::RustRedPSweepSettings,
    library: &'a PLibrary,
    owners: Option<BTreeMap<(PresentationId, u64), OwnerClassId>>,
}

impl<'a> KeyPolicies<'a> {
    pub(super) fn new(settings: &'a VakintSettings, library: &'a PLibrary) -> Self {
        let sweep = &settings.rustred_p_sweep;
        Self {
            settings: sweep,
            library,
            owners: (!sweep.node_policy.is_empty()).then(|| owner_sectors(library)),
        }
    }

    /// The node of the key's sector when the map lists it.
    fn listed(&self, presentation: PresentationId, key: &IntegralKey) -> Option<usize> {
        let owners = self.owners.as_ref()?;
        let node = sector_node(self.library, owners, presentation, key.powers())?;
        self.settings
            .node_policy
            .contains_key(&node)
            .then_some(node)
    }

    fn policy(&self, presentation: PresentationId, key: &IntegralKey) -> RustRedPSweepPolicy {
        self.listed(presentation, key)
            .map_or(self.settings.policy, |node| {
                self.settings.node_policy[&node]
            })
    }

    /// The listed nodes of `prepared`'s keys whose policy is not the policy,
    /// as text for its checkpoint key (` node_policy={node: policy, ..}`);
    /// empty without any, so that the key is the one without the map.
    fn overrides(&self, prepared: &SweepChannel) -> String {
        let changed: BTreeMap<usize, RustRedPSweepPolicy> = prepared
            .parts
            .iter()
            .flat_map(|(&presentation, sum)| {
                sum.iter()
                    .filter_map(move |(key, _)| self.listed(presentation, key))
            })
            .map(|node| (node, self.settings.node_policy[&node]))
            .filter(|&(_, policy)| policy != self.settings.policy)
            .collect();
        if changed.is_empty() {
            String::new()
        } else {
            format!(" node_policy={changed:?}")
        }
    }
}

/// The strongest policy in force (`Always` over `WhenRefused` over `Off`):
/// the policy, or an entry of the node map that is stronger.
fn strongest(settings: &VakintSettings) -> RustRedPSweepPolicy {
    let sweep = &settings.rustred_p_sweep;
    let rank = |policy: &RustRedPSweepPolicy| match policy {
        RustRedPSweepPolicy::Off => 0,
        RustRedPSweepPolicy::WhenRefused => 1,
        RustRedPSweepPolicy::Always => 2,
    };
    std::iter::once(sweep.policy)
        .chain(sweep.node_policy.values().copied())
        .max_by_key(rank)
        .unwrap_or(sweep.policy)
}

/// The policy as the texts of errors name it: the policy, with the node map
/// when it has entries.
fn described(settings: &VakintSettings) -> String {
    let sweep = &settings.rustred_p_sweep;
    if sweep.node_policy.is_empty() {
        format!("{:?}", sweep.policy)
    } else {
        format!("{:?} (node_policy {:?})", sweep.policy, sweep.node_policy)
    }
}

/// Whether the sweep is part of the route of these settings: the policy or an
/// entry of the node map is not `Off`.
pub(crate) fn active(settings: &VakintSettings) -> bool {
    strongest(settings) != RustRedPSweepPolicy::Off
}

/// What the reduction line of a capture records of the sweep: nothing when
/// it is off (the keys stay as they were), the strongest policy in force when
/// it is on (the policy without a node map). The line keeps it, but the
/// reduced fingerprint and the merge of reduced captures leave it out
/// ([`split_route`]: recorded, not digested). The cost limit, the campaign
/// directory and the node map change no value.
pub(crate) fn route_line(settings: &VakintSettings) -> String {
    if active(settings) {
        format!(" sweep={:?}", strongest(settings))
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
        "{mode} keeps no folded channels with exact coefficients; rustred_p_sweep = {} needs the default fold",
        described(settings)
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
    /// Input keys the zero-sector drop removed before this channel was formed
    /// ([`crate::RustRedPSweepSettings::zero_sector_drop`]; 0 without it).
    zero_sector_dropped: usize,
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
            zero_sector_dropped: 0,
        })
    }

    /// The channel as one of the context with the canonical text `context`
    /// (right-hand sides of several contexts in one unit).
    pub(super) fn with_context(mut self, context: String) -> Self {
        self.order.0 = context;
        self
    }

    /// The number of inputs.
    fn key_count(&self) -> usize {
        self.parts.values().map(Vec::len).sum()
    }

    /// The vakint integrals of the channel (error texts).
    pub(super) fn integrals(&self) -> &BTreeSet<String> {
        &self.integrals
    }

    /// The inputs as text, for a checkpoint key.
    pub(super) fn key_parts(&self) -> impl Iterator<Item = String> + '_ {
        self.parts.iter().flat_map(|(presentation, sum)| {
            sum.iter()
                .map(move |(key, value)| format!("{} {:?} {}", presentation.0, key.powers(), value))
        })
    }
}

/// Whether the tables refuse a key that the sweep takes over.
fn is_refusal(error: &VakintError) -> bool {
    matches!(error, VakintError::RustRedEvaluation(error) if error.p_refusal().is_some())
}

/// Keys of a channel: per presentation (in the order of its parts) the
/// indices of the chosen keys in its sum (in their order).
type Selection = Vec<(PresentationId, Vec<usize>)>;

/// The inputs of `selection`: by presentation, each in the order of its sum.
fn selected_inputs(
    prepared: &SweepChannel,
    selection: &[(PresentationId, Vec<usize>)],
) -> Vec<(PresentationId, IntegralKey, Coefficient)> {
    selection
        .iter()
        .flat_map(|(presentation, indices)| {
            let sum = &prepared.parts[presentation];
            indices.iter().map(move |&index| {
                let (key, value) = &sum[index];
                (*presentation, key.clone(), value.clone())
            })
        })
        .collect()
}

/// The parts of a channel that the tables reduced and those they refused.
struct Tables {
    reductions: Vec<PReduction>,
    refused: Selection,
}

/// The keys `selection` of `prepared` under `policy`: `Off`, the tables
/// alone; `WhenRefused`, [`try_tables`]; `Always`, the sweep on the
/// presentations it supports, the tables on the others. `lenient` is the
/// caller's reducer.
fn route(
    policy: RustRedPSweepPolicy,
    strict: &ChannelReducer,
    lenient: &ChannelReducer,
    prepared: &SweepChannel,
    selection: Selection,
) -> Result<Tables, VakintError> {
    let tables =
        |selection: &[(PresentationId, Vec<usize>)]| -> Result<Vec<PReduction>, VakintError> {
            Ok(if selection.is_empty() {
                Vec::new()
            } else {
                vec![reduce_inputs(
                    lenient,
                    &prepared.channel,
                    selected_inputs(prepared, selection),
                    &prepared.integrals,
                )?]
            })
        };
    match policy {
        RustRedPSweepPolicy::Off => Ok(Tables {
            reductions: tables(&selection)?,
            refused: Vec::new(),
        }),
        RustRedPSweepPolicy::WhenRefused => try_tables(strict, lenient, prepared, selection),
        RustRedPSweepPolicy::Always => {
            let library = &lenient.handle.library;
            let (swept, covered): (Selection, Selection) = selection
                .into_iter()
                .partition(|(presentation, _)| library.sweep_supports(*presentation).is_ok());
            Ok(Tables {
                reductions: tables(&covered)?,
                refused: swept,
            })
        }
    }
}

/// [`RustRedPSweepPolicy::WhenRefused`] for the keys `selection` of one
/// channel: the tables reduce them; when they refuse, each presentation apart
/// (the reduction is linear).
fn try_tables(
    strict: &ChannelReducer,
    lenient: &ChannelReducer,
    prepared: &SweepChannel,
    selection: Selection,
) -> Result<Tables, VakintError> {
    let library = &strict.handle.library;
    let mut tables = Tables {
        reductions: Vec::new(),
        refused: Vec::new(),
    };
    let supported = |presentation| library.sweep_supports(presentation).is_ok();
    let mut covered = Vec::new();
    for (presentation, indices) in selection {
        let sum = &prepared.parts[&presentation];
        let keys: Vec<IntegralKey> = indices.iter().map(|&index| sum[index].0.clone()).collect();
        let certain = library
            .sweep_refusal(presentation, &keys)
            .map_err(|error| reduction_error(error, &prepared.integrals))?;
        if certain.is_some() && supported(presentation) {
            tables.refused.push((presentation, indices));
        } else {
            covered.push((presentation, indices));
        }
    }
    if covered.is_empty() {
        return Ok(tables);
    }
    let reduce = |reducer: &ChannelReducer, selection: &[(PresentationId, Vec<usize>)]| {
        reduce_inputs(
            reducer,
            &prepared.channel,
            selected_inputs(prepared, selection),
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
    for part in covered {
        let part = std::slice::from_ref(&part);
        match reduce(strict, part) {
            Ok(reduction) => tables.reductions.push(reduction),
            Err(error) if is_refusal(&error) && supported(part[0].0) => {
                tables.refused.push(part[0].clone());
            }
            Err(error) => {
                if lenient.options.uncovered == PUncoveredPolicy::Reject {
                    return Err(error);
                }
                tables.reductions.push(reduce(lenient, part)?);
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
    let prepared = prepare(reducer, folded, epsilon_at_d, false)?;
    // Level-1 checkpoints: a channel whose reduced value is stored is neither
    // reduced nor part of a sweep. The policy is part of the key, with the
    // entries of the node map that change it for keys of the channel.
    let policies = checkpoints.map(|_| KeyPolicies::new(settings, &reducer.handle.library));
    let keys: Vec<Option<String>> = prepared
        .iter()
        .map(|prepared| {
            checkpoints.zip(policies.as_ref()).map(|(c, policies)| {
                c.key(
                    "sweep-channel",
                    &mut std::iter::once(format!(
                        "{:?} {:?}{}",
                        settings.rustred_p_sweep.policy,
                        prepared.channel,
                        policies.overrides(prepared)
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
    let prepared = prepare(
        reducer,
        folded,
        epsilon_at_d,
        settings.rustred_p_sweep.zero_sector_drop,
    )?;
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
        for channel in prepare(
            reducer,
            folded,
            epsilon_at_d,
            settings.rustred_p_sweep.zero_sector_drop,
        )? {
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

/// The folded channels with their inputs; with `zero_sector_drop` (stage d)
/// only, [`crate::RustRedPSweepSettings::zero_sector_drop`]) without the
/// keys of zero sectors ([`drop_zero_sector_inputs`]).
pub(super) fn prepare(
    reducer: &ChannelReducer,
    folded: BTreeMap<Channel, FoldedInputs>,
    epsilon_at_d: &Coefficient,
    zero_sector_drop: bool,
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
                let mut inputs = channel_inputs(
                    context,
                    by_basis,
                    channel.loops,
                    reducer.epsilon,
                    epsilon_at_d,
                    reducer.options.limits.exact_algebra,
                )?;
                let dropped =
                    drop_zero_sector_inputs(&reducer.handle.library, zero_sector_drop, &mut inputs);
                let mut prepared = SweepChannel::new(channel, inputs, integrals)?;
                prepared.zero_sector_dropped = dropped;
                Ok(prepared)
            },
        )
        .collect()
}

/// The captured record of a swept (or table) reduction of one channel: the
/// same fields and digest as a request of `reduce_folded_channels_captured`
/// ([`captured_channel`]).
pub(super) fn captured(
    reducer: &ChannelReducer,
    prepared: SweepChannel,
    reduction: PReduction,
    seconds: f64,
    stats: &mut Vec<RustRedRequestStats>,
) -> Result<(Channel, ReducedChannel), VakintError> {
    let input_pairs = prepared.key_count();
    let SweepChannel {
        channel,
        integrals,
        zero_sector_dropped,
        ..
    } = prepared;
    captured_channel(
        reducer.handle,
        CapturedRequest {
            channel,
            integrals,
            input_pairs,
            zero_sector_dropped,
            seconds,
        },
        reduction,
        stats,
    )
}

/// The reductions of `channels`, in their order; `None` for a channel without
/// inputs.
///
/// The steps a pool shares (V2 of the pooled stage d): the package-first
/// pass ([`package_first`]), the member phase ([`member_phase`]: per channel
/// the keys of the policies `Off`, `WhenRefused`, `Always` in that order, then
/// the sweeps) and the sum ([`Deferred::finish`]). Here each channel's Off
/// request is sent where the loop meets it, the first table call of its
/// channel, as always; a pool records it instead and sends it later, alone
/// or with the Off requests of other channels, its result placed first.
pub(super) fn reduce_channels(
    settings: &VakintSettings,
    reducer: &ChannelReducer,
    channels: &[&SweepChannel],
    progress: Option<&super::monitor::CallerProgress>,
) -> Result<Vec<Option<PReduction>>, VakintError> {
    let early = package_first(settings, reducer, channels)?;
    let deferred = member_phase(settings, reducer, channels, early, progress, false)?;
    let off = (0..channels.len()).map(|_| None).collect();
    deferred.finish(reducer, off)
}

/// The reducer of the `WhenRefused` attempt: `reducer` with the coverage
/// policy `Reject`.
fn strict_reducer<'h>(
    settings: &VakintSettings,
    reducer: &ChannelReducer<'h>,
) -> ChannelReducer<'h> {
    let mut options = request_options(settings);
    options.uncovered = PUncoveredPolicy::Reject;
    ChannelReducer {
        handle: reducer.handle,
        options,
        step_cache: reducer.step_cache.clone(),
        epsilon: reducer.epsilon,
    }
}

/// What [`package_first`] leaves to [`member_phase`]: the policy of every key
/// (per channel and presentation), whether the stored data are consulted, the
/// keys the package-first pass took (per channel and presentation) and its
/// units with their sweeps.
pub(super) struct Early {
    policies: Vec<BTreeMap<PresentationId, Vec<RustRedPSweepPolicy>>>,
    consulted: bool,
    taken: Vec<BTreeMap<PresentationId, BTreeSet<usize>>>,
    units: Vec<Unit>,
    swept: Vec<Vec<PReduction>>,
}

/// The first step of [`reduce_channels`]: the policy of every key, the stored
/// data looked up when they are expected, and the package-first rounds
/// (`package_first`). A campaign of this pass is returned as the error, before
/// any table work.
pub(super) fn package_first(
    settings: &VakintSettings,
    reducer: &ChannelReducer,
    channels: &[&SweepChannel],
) -> Result<Early, VakintError> {
    let library = &reducer.handle.library;
    let sweep = &settings.rustred_p_sweep;
    // The policy of every key, per channel and presentation (the policy for
    // all without a node map: no sector is looked up).
    let key_policies = KeyPolicies::new(settings, library);
    let policies: Vec<BTreeMap<PresentationId, Vec<RustRedPSweepPolicy>>> = channels
        .iter()
        .map(|prepared| {
            prepared
                .parts
                .iter()
                .map(|(&presentation, sum)| {
                    let of_keys = sum
                        .iter()
                        .map(|(key, _)| key_policies.policy(presentation, key))
                        .collect();
                    (presentation, of_keys)
                })
                .collect()
        })
        .collect();
    // The stored data are looked up for this batch when the policy is not
    // `Off` (whatever the loop floor and the node map leave to the tables), or
    // when the batch has a key whose node the map gives a policy that is not
    // `Off`.
    let consulted = sweep.policy != RustRedPSweepPolicy::Off
        || policies
            .iter()
            .flat_map(BTreeMap::values)
            .flatten()
            .any(|&policy| policy != RustRedPSweepPolicy::Off);
    // Stored data expected (`require_data`): looked up before any table work of
    // this batch, so none found is an error at once. Found data are kept for
    // the sweeps below (`p_sweep_data::stored_data` caches them).
    if sweep.require_data && consulted {
        super::p_sweep_data::stored_data(settings, reducer.handle)?;
    }
    // Package-first rounds (`package_first`): the keys whose route is known
    // without table work (the `Always` keys on presentations the sweep
    // supports, the `WhenRefused` keys of a channel and presentation that
    // `sweep_refusal` certainly refuses) form their units first, handled
    // BEFORE any table work. A package among them ends the batch here (the
    // campaign); the table work of the other keys is not done in this round.
    let mut taken = vec![BTreeMap::<PresentationId, BTreeSet<usize>>::new(); channels.len()];
    let mut units = BTreeMap::<(usize, PresentationId), Unit>::new();
    if sweep.package_first && consulted {
        for (index, (prepared, policies)) in channels.iter().zip(&policies).enumerate() {
            if prepared.channel.loops < sweep.min_loops {
                continue;
            }
            for (&presentation, of_keys) in policies {
                if library.sweep_supports(presentation).is_err() {
                    continue;
                }
                let of = |policy| (0..of_keys.len()).filter(move |&key| of_keys[key] == policy);
                let mut chosen: BTreeSet<usize> = of(RustRedPSweepPolicy::Always).collect();
                let when: Vec<usize> = of(RustRedPSweepPolicy::WhenRefused).collect();
                if !when.is_empty() {
                    let sum = &prepared.parts[&presentation];
                    let keys: Vec<IntegralKey> =
                        when.iter().map(|&key| sum[key].0.clone()).collect();
                    let certain = library
                        .sweep_refusal(presentation, &keys)
                        .map_err(|error| reduction_error(error, &prepared.integrals))?;
                    if certain.is_some() {
                        chosen.extend(when);
                    }
                }
                if !chosen.is_empty() {
                    add_rhs(&mut units, index, prepared, presentation, &chosen);
                    taken[index].insert(presentation, chosen);
                }
            }
        }
    }
    let mut units: Vec<Unit> = units.into_values().collect();
    for unit in &mut units {
        canonical_rhs(unit, channels);
    }
    let swept = if units.is_empty() {
        Vec::new()
    } else {
        sweep_units(settings, reducer, &units)?
    };
    Ok(Early {
        policies,
        consulted,
        taken,
        units,
        swept,
    })
}

/// The second step of [`reduce_channels`]: every channel's table work and
/// the sweeps. The keys of each policy in force are taken in the fixed order
/// `Off`, `WhenRefused`, `Always`; the `Off` selection (below the loop floor:
/// every key) is the channel's Off request. Without `defer_off` it is sent
/// there, the first part of its channel ([`reduce_channels`]); with it (V2,
/// a pool) it is RECORDED instead ([`Deferred::off_inputs`]), and a campaign
/// of the sweeps returned as the error means no Off request was sent.
pub(super) fn member_phase(
    settings: &VakintSettings,
    reducer: &ChannelReducer,
    channels: &[&SweepChannel],
    early: Early,
    progress: Option<&super::monitor::CallerProgress>,
    defer_off: bool,
) -> Result<Deferred, VakintError> {
    let sweep = &settings.rustred_p_sweep;
    let strict = strict_reducer(settings, reducer);
    let Early {
        policies,
        consulted,
        taken: early,
        units: early_units,
        swept: early_swept,
    } = early;
    let mut off: Vec<Selection> = Vec::with_capacity(channels.len());
    let mut parts: Vec<Vec<PReduction>> = Vec::with_capacity(channels.len());
    let mut units = BTreeMap::<(usize, PresentationId), Unit>::new();
    for (index, (prepared, policies)) in channels.iter().zip(&policies).enumerate() {
        if let Some(progress) = progress {
            progress.cohorts(index, channels.len());
        }
        // The keys of each policy in force, in a fixed order of the policies;
        // below the loop floor all keys go to the tables, as with the sweep off.
        // Without a node map one policy takes all keys of the channel. Keys
        // already swept in the package-first pass are left out.
        let below_floor = prepared.channel.loops < sweep.min_loops;
        let mut tables = Tables {
            reductions: Vec::new(),
            refused: Vec::new(),
        };
        let mut recorded: Selection = Vec::new();
        for policy in [
            RustRedPSweepPolicy::Off,
            RustRedPSweepPolicy::WhenRefused,
            RustRedPSweepPolicy::Always,
        ] {
            let selection: Selection = policies
                .iter()
                .filter_map(|(&presentation, of_keys)| {
                    let taken = early[index].get(&presentation);
                    let indices: Vec<usize> = (0..of_keys.len())
                        .filter(|&key| {
                            if below_floor {
                                policy == RustRedPSweepPolicy::Off
                            } else {
                                of_keys[key] == policy
                                    && !taken.is_some_and(|taken| taken.contains(&key))
                            }
                        })
                        .collect();
                    (!indices.is_empty()).then_some((presentation, indices))
                })
                .collect();
            if selection.is_empty() {
                continue;
            }
            if defer_off && policy == RustRedPSweepPolicy::Off {
                // The tables alone ([`route`] of `Off`), deferred: recorded.
                recorded = selection;
                continue;
            }
            let part = route(policy, &strict, reducer, prepared, selection)?;
            tables.reductions.extend(part.reductions);
            tables.refused.extend(part.refused);
        }
        off.push(recorded);
        parts.push(tables.reductions);
        // The swept keys of a presentation (its `Always` keys and its refused
        // `WhenRefused` keys) are one right-hand side, in the order of the sum.
        let mut swept = BTreeMap::<PresentationId, BTreeSet<usize>>::new();
        for (presentation, indices) in tables.refused {
            swept.entry(presentation).or_default().extend(indices);
        }
        for (presentation, indices) in swept {
            add_rhs(&mut units, index, prepared, presentation, &indices);
        }
    }
    let mut units: Vec<Unit> = units.into_values().collect();
    for unit in &mut units {
        canonical_rhs(unit, channels);
    }
    // Nothing to sweep and no stored data to consult (every policy in force
    // on this batch is `Off`): `units` is empty.
    debug_assert!(consulted || (units.is_empty() && early_units.is_empty()));
    let swept = if consulted {
        sweep_units(settings, reducer, &units)?
    } else {
        Vec::new()
    };
    for (unit, reductions) in early_units
        .iter()
        .zip(early_swept)
        .chain(units.iter().zip(swept))
    {
        for (&channel, reduction) in unit.channels.iter().zip(reductions) {
            parts[channel].push(reduction);
        }
    }
    Ok(Deferred { off, parts })
}

/// The Off requests [`member_phase`] records for `channels`, known before
/// any work (V8, `plan_pool`): per channel the keys whose policy is `Off`
/// (below the loop floor every key), presentation by presentation, each in
/// the order of its sum. The package-first pass takes `Always` and
/// `WhenRefused` keys only, so it never changes this selection; per channel
/// the top presentations (ascending), the number of inputs and the keys.
#[allow(clippy::type_complexity)]
pub(super) fn planned_off(
    settings: &VakintSettings,
    library: &PLibrary,
    channels: &[&SweepChannel],
) -> Vec<Option<(Vec<u32>, usize, Vec<(u32, Vec<i64>)>)>> {
    let sweep = &settings.rustred_p_sweep;
    let key_policies = KeyPolicies::new(settings, library);
    channels
        .iter()
        .map(|prepared| {
            let below_floor = prepared.channel.loops < sweep.min_loops;
            let mut presentations = BTreeSet::new();
            let mut keys = Vec::new();
            for (&presentation, sum) in &prepared.parts {
                for (key, _) in sum {
                    if below_floor
                        || key_policies.policy(presentation, key) == RustRedPSweepPolicy::Off
                    {
                        presentations.insert(presentation.0);
                        keys.push((presentation.0, key.powers().to_vec()));
                    }
                }
            }
            (!keys.is_empty()).then(|| (presentations.into_iter().collect(), keys.len(), keys))
        })
        .collect()
}

/// The inputs of the Off request [`member_phase`] records for `prepared`,
/// known before any work (route (B) round 1: a sweep campaign of the member
/// phase must not lose them): the keys of [`planned_off`]'s selection,
/// presentation by presentation, each in the order of its sum, exactly as
/// [`Deferred::off_inputs`] gives them; `None` without such a key.
pub(super) fn planned_off_inputs(
    settings: &VakintSettings,
    library: &PLibrary,
    prepared: &SweepChannel,
) -> Option<Vec<(PresentationId, IntegralKey, Coefficient)>> {
    let below_floor = prepared.channel.loops < settings.rustred_p_sweep.min_loops;
    let key_policies = KeyPolicies::new(settings, library);
    let selection: Selection = prepared
        .parts
        .iter()
        .filter_map(|(&presentation, sum)| {
            let indices: Vec<usize> = (0..sum.len())
                .filter(|&key| {
                    below_floor
                        || key_policies.policy(presentation, &sum[key].0)
                            == RustRedPSweepPolicy::Off
                })
                .collect();
            (!indices.is_empty()).then_some((presentation, indices))
        })
        .collect();
    (!selection.is_empty()).then(|| selected_inputs(prepared, &selection))
}

/// A batch after [`member_phase`]: per channel its recorded Off request (the
/// `Off` selection; empty when the channel has no such key) and its other
/// parts in the order the policies made them.
pub(super) struct Deferred {
    off: Vec<Selection>,
    parts: Vec<Vec<PReduction>>,
}

impl Deferred {
    /// The inputs of channel `index`'s Off request, exactly as the request of
    /// the tables sends them ([`selected_inputs`] of the `Off` selection:
    /// presentation by presentation, each in the order of its sum); `None`
    /// when the channel has no `Off` key. `prepared` is `channels[index]` of
    /// [`member_phase`].
    pub(super) fn off_inputs(
        &self,
        index: usize,
        prepared: &SweepChannel,
    ) -> Option<Vec<(PresentationId, IntegralKey, Coefficient)>> {
        let selection = &self.off[index];
        (!selection.is_empty()).then(|| selected_inputs(prepared, selection))
    }

    /// The top presentations (ascending) and the number of inputs of channel
    /// `index`'s Off request, without building it; `None` when the channel
    /// has no `Off` key.
    pub(super) fn off_shape(&self, index: usize) -> Option<(Vec<u32>, usize)> {
        let selection = &self.off[index];
        (!selection.is_empty()).then(|| {
            let presentations: BTreeSet<u32> = selection
                .iter()
                .map(|(presentation, _)| presentation.0)
                .collect();
            let inputs = selection.iter().map(|(_, indices)| indices.len()).sum();
            (presentations.into_iter().collect(), inputs)
        })
    }

    /// The reduction of every channel: `off[i]` (the reduction of
    /// [`Self::off_inputs`] of channel `i`, `None` exactly when it has none)
    /// first, then the channel's other parts, summed by [`merge`]. The Off
    /// part was the first part of the loop of the policies, so the sum is the
    /// one of the undeferred loop.
    pub(super) fn finish(
        self,
        reducer: &ChannelReducer,
        off: Vec<Option<PReduction>>,
    ) -> Result<Vec<Option<PReduction>>, VakintError> {
        if off.len() != self.parts.len()
            || off
                .iter()
                .zip(&self.off)
                .any(|(result, selection)| result.is_some() == selection.is_empty())
        {
            return Err(invalid(format!(
                "{} Off results for {} channels with {} Off requests",
                off.iter().flatten().count(),
                self.parts.len(),
                self.off
                    .iter()
                    .filter(|selection| !selection.is_empty())
                    .count()
            ))
            .into());
        }
        let context = reducer.handle.library.coefficient_context();
        let limits = reducer.options.limits.exact_algebra;
        self.parts
            .into_iter()
            .zip(off)
            .map(|(others, off)| {
                #[cfg(test)]
                if off.is_some() && !others.is_empty() {
                    OFF_FIRST_MERGES.with(|count| count.set(count.get() + 1));
                }
                let reductions = off.into_iter().chain(others).collect();
                Ok(merge(context, reductions, limits)?)
            })
            .collect()
    }
}

#[cfg(test)]
thread_local! {
    /// Tests: channels whose Off result [`Deferred::finish`] merged FIRST
    /// before other parts of the channel (the order that matters).
    static OFF_FIRST_MERGES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Tests: the channels with an Off result merged before other parts since
/// the last call (reset).
#[cfg(test)]
pub(crate) fn take_off_first_merges() -> usize {
    OFF_FIRST_MERGES.with(|count| count.replace(0))
}

/// The keys `indices` of channel `index` on `presentation` (in the order of
/// its sum) as that channel's right-hand side of the unit `(loops,
/// presentation)` of `units`.
fn add_rhs(
    units: &mut BTreeMap<(usize, PresentationId), Unit>,
    index: usize,
    prepared: &SweepChannel,
    presentation: PresentationId,
    indices: &BTreeSet<usize>,
) {
    let loops = prepared.channel.loops;
    let unit = units.entry((loops, presentation)).or_insert_with(|| Unit {
        loops,
        presentation,
        channels: Vec::new(),
        sums: Vec::new(),
        integrals: BTreeSet::new(),
    });
    let sum = &prepared.parts[&presentation];
    unit.channels.push(index);
    unit.sums
        .push(indices.iter().map(|&key| sum[key].clone()).collect());
    unit.integrals.extend(prepared.integrals.iter().cloned());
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
            kind: PSweepUnitKind::Sweep,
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

#[cfg(test)]
#[path = "p_sweep_deferred_tests.rs"]
mod deferred_tests;
