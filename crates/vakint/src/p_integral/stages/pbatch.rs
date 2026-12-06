//! Route (B) of the pooled stage d) in a bucket job (lane vkpool1, B7;
//! `FORMAT.md` section 9): [`reduce`](super::reduce) with
//! [`crate::RustRedPSweepSettings::pbatch`] set.
//!
//! The bucket's Off requests with exactly L loops (L =
//! [`crate::RustRedPSweepSettings::min_loops`], the package loop count) form
//! ONE contribution, written through RustRed's writer into
//! `<campaign>/<L>L-pbatch-<first 16 hex of its digest>/`. The package
//! directory tells the round:
//! - no `outcome-<k>/` in it: ROUND 1. The contribution and `pbatch-index.json`
//!   are written once (an existing equal contribution or index is kept), the
//!   member's own phase runs for its sweep packages, and the call ends with
//!   the campaign (`PSweepCampaign`) holding the PBatch unit beside any sweep
//!   unit;
//! - otherwise ROUND 2. The highest outcome is read by `FORMAT.md` section 1:
//!   a `result.rpb` with its `stats.json`, both checked against the bucket's
//!   own inputs and the expected runner, is consumed (each right-hand side's
//!   result first in its channel's parts, then the channel's own parts);
//!   anything else is a hard stage error, and vakint never reduces those
//!   right-hand sides itself.
//!
//! A result the runner summed from several chunks (`split=1`, under its
//! memory bound) has the terms of the unsplit call and the united guards of
//! its chunks: it is taken only when this vakint takes chunked results
//! ([`super::POOL_CAPABILITY`]`.chunked`), and recorded
//! ([`PBatchShareRhs::split`], [`PBatchShareRhs::cut`]); the reduced
//! capture then differs from [`reduce`](super::reduce)'s only in that
//! channel's nonzero conditions (a superset), never in its terms.
//!
//! Off requests with fewer loops are reduced in the bucket job (today's
//! requests); one with more loops refuses the call.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use rustred::propagator::batch::{
    self, CONTRIBUTION_FILE, ERROR_FILE, PBatchContribution, PBatchOptions, PBatchRhs, PBatchRoute,
    RESULT_FILE, STATS_FILE,
};
use rustred::propagator::library::{PInputsDigest, PReduction, p_inputs_digest};
use serde::{Deserialize, Serialize};
use sha2::Digest as _;
use symbolica::atom::AtomCore;

use super::{
    LoweredCapture, ReduceStats, ReducedCapture, ResourceProbe, StageError, TerminalContext,
    add_context, assemble,
};
use crate::p_integral::route_census::{self, Site};
use crate::rustred_evaluation::p_integral as rr;
use crate::rustred_evaluation::p_pool::{Inputs, OffResult, OffSlot, PoolEngine};
use crate::rustred_evaluation::{PSweepCampaign, PSweepCampaignUnit, PSweepUnitKind};
use crate::rustred_evaluation::{RustRedEvaluationError, p_sweep::CampaignOutcome};
use crate::{Vakint, VakintError, VakintSettings};

/// The index of a package (`FORMAT.md` 9.4): information only, not digested.
pub const PBATCH_INDEX_FILE: &str = "pbatch-index.json";
/// The schema of [`PBATCH_INDEX_FILE`].
pub const PBATCH_INDEX_SCHEMA: &str = "vakint.p-batch-index.v1";

/// What a bucket consumed from route (B) in round 2 ([`ReduceStats::pbatch`]).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub struct PBatchShare {
    /// The contribution digest and the sha256 of `contribution.rpb` on disk.
    pub contribution: String,
    pub contribution_sha256: String,
    /// The outcome read (`outcome-<k>`) and the sha256 of its `result.rpb`.
    pub outcome: String,
    pub result_sha256: String,
    /// The runner the result binds (equal to the expected one).
    pub runner: String,
    pub runner_sha256: String,
    /// Per consumed right-hand side, in contribution order.
    pub rhs: Vec<PBatchShareRhs>,
}

/// One consumed right-hand side ([`PBatchShare::rhs`]).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub struct PBatchShareRhs {
    pub tag: String,
    pub rhs_digest: String,
    /// The runner's route (`joint` / `alone` / `one_by_one`) and its reason.
    pub route: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
    pub input_pairs: u64,
    /// The runner summed this result from several chunks (its `split=1`):
    /// the terms are the unsplit call's, the guards the united set of the
    /// chunks (sorted), a superset of its own. The reduced capture differs
    /// from `reduce`'s only in this channel's nonzero conditions. Absent
    /// from the JSON when false.
    #[serde(default, skip_serializing_if = "is_false")]
    pub split: bool,
    /// The runner's cut of a split result (`stats.json` `rhs[].cut`, gate-2
    /// format part 3), when the file names one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cut: Option<String>,
}

fn is_false(value: &bool) -> bool {
    !*value
}

/// Round 2's rule for a split result (`split=1`): taken (and recorded) when
/// this vakint takes chunked results (`chunked`, the pool capability's),
/// refused otherwise.
pub(super) fn admit_split(split: bool, chunked: bool, k: u64, tag: &str) -> Result<(), StageError> {
    if split && !chunked {
        return Err(refused(format!(
            "outcome-{k}: the result of {tag:?} is split=1 (a sum of chunks with their united \
             guards); this vakint does not take chunked results (POOL_CAPABILITY.chunked is false)"
        )));
    }
    Ok(())
}

/// The `cut` of each `rhs` entry of a `stats.json` (gate-2 format part 3;
/// `None` where an entry names none, or when the file is not readable as
/// JSON here: RustRed's reader has checked it already).
fn stats_cuts(path: &Path, count: usize) -> Vec<Option<String>> {
    let raw: Option<serde_json::Value> = std::fs::read(path)
        .ok()
        .and_then(|bytes| serde_json::from_slice(&bytes).ok());
    (0..count)
        .map(|at| {
            raw.as_ref()
                .and_then(|raw| raw.get("rhs")?.get(at)?.get("cut")?.as_str())
                .map(str::to_owned)
        })
        .collect()
}

fn refused(detail: impl std::fmt::Display) -> StageError {
    StageError::Precondition(format!("route (B): {detail}"))
}

/// One right-hand side of the contribution: its tag, its planned slot and
/// its inputs.
struct Planned {
    tag: String,
    context: String,
    slot: OffSlot,
    inputs: Inputs,
    integrals: BTreeSet<String>,
}

/// vakint's channel order key of `channel` (`FORMAT.md` 9.3).
fn channel_key(channel: &rr::Channel) -> String {
    format!(
        "{}\u{1f}{}\u{1f}{}\u{1f}{}",
        channel.loops,
        channel.head.to_canonical_string(),
        channel.scale_power,
        channel.coefficient.to_canonical_string()
    )
}

/// The sha256 (hex) of a file's bytes as they are on disk.
fn sha256_file(path: &Path) -> Result<String, StageError> {
    let bytes = std::fs::read(path).map_err(|error| refused(format!("{}: {error}", path.display())))?;
    Ok(format!("{:x}", sha2::Sha256::digest(&bytes)))
}

/// The `outcome-<k>` directories of a package, by k.
fn outcomes(directory: &Path) -> Result<BTreeMap<u64, PathBuf>, StageError> {
    let mut found = BTreeMap::new();
    let entries = match std::fs::read_dir(directory) {
        Ok(entries) => entries,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(found),
        Err(error) => return Err(refused(format!("{}: {error}", directory.display()))),
    };
    for entry in entries {
        let entry = entry.map_err(|error| refused(format!("{}: {error}", directory.display())))?;
        let name = entry.file_name();
        let Some(k) = name
            .to_str()
            .and_then(|name| name.strip_prefix("outcome-"))
            .and_then(|k| k.parse::<u64>().ok())
        else {
            continue;
        };
        if entry.path().is_dir() {
            found.insert(k, entry.path());
        }
    }
    Ok(found)
}

/// The outcome to consume by `FORMAT.md` section 1: the highest k must hold
/// `result.rpb` with its `stats.json`; both files in one k, or a result in a
/// k below the highest, is an integrity fault; an `error.json` (REFUSED) or
/// an empty highest outcome (MISSING) is a hard stage error too.
fn outcome_to_consume(
    directory: &Path,
    found: &BTreeMap<u64, PathBuf>,
) -> Result<(u64, PathBuf), StageError> {
    let has = |path: &Path, file: &str| path.join(file).is_file();
    for (k, path) in found {
        if has(path, RESULT_FILE) && has(path, ERROR_FILE) {
            return Err(refused(format!(
                "INTEGRITY: outcome-{k} of {} holds both result.rpb and error.json",
                directory.display()
            )));
        }
    }
    let (&highest, path) = found.iter().next_back().expect("an outcome");
    if let Some((k, _)) = found
        .iter()
        .find(|(k, path)| **k < highest && has(path, RESULT_FILE))
    {
        return Err(refused(format!(
            "INTEGRITY: outcome-{k} of {} holds a result.rpb and outcome-{highest} follows it",
            directory.display()
        )));
    }
    if has(path, ERROR_FILE) {
        let detail = batch::batch_read_error(&path.join(ERROR_FILE))
            .map(|error| format!("{:?} {}: {}", error.reason, error.kind, error.text))
            .unwrap_or_else(|error| error.to_string());
        return Err(refused(format!(
            "REFUSED: {} outcome-{highest} holds error.json ({detail}); the bucket is not reduced here",
            directory.display()
        )));
    }
    if !has(path, RESULT_FILE) {
        return Err(refused(format!(
            "MISSING: the highest outcome outcome-{highest} of {} holds no result.rpb",
            directory.display()
        )));
    }
    if !has(path, STATS_FILE) {
        return Err(refused(format!(
            "outcome-{highest} of {} holds result.rpb without stats.json",
            directory.display()
        )));
    }
    Ok((highest, path.clone()))
}

/// Writes `pbatch-index.json` once (`FORMAT.md` 9.4): an existing one, also
/// one written by a simultaneous writer of the same package, is kept and is
/// never an error.
fn write_index_once(directory: &Path, index: &serde_json::Value) -> Result<(), StageError> {
    let path = directory.join(PBATCH_INDEX_FILE);
    if path.exists() {
        return Ok(());
    }
    let text = serde_json::to_string_pretty(index).map_err(refused)? + "\n";
    let temporary = directory.join(format!(
        "{PBATCH_INDEX_FILE}.tmp.{}.{:?}",
        std::process::id(),
        std::thread::current().id()
    ));
    let io = |error: std::io::Error| refused(format!("{}: {error}", path.display()));
    std::fs::write(&temporary, text).map_err(io)?;
    let linked = std::fs::hard_link(&temporary, &path);
    let _ = std::fs::remove_file(&temporary);
    match linked {
        Ok(()) => Ok(()),
        Err(_) if path.exists() => Ok(()),
        Err(error) => Err(io(error)),
    }
}

/// The census key of a runner route (`FORMAT.md` section 7).
fn route_site(route: PBatchRoute) -> (Site, &'static str) {
    match route {
        PBatchRoute::Joint => (Site::PBatchJoint, "joint"),
        PBatchRoute::Alone => (Site::PBatchSingle, "alone"),
        PBatchRoute::OneByOne => (Site::PBatchOneByOne, "one_by_one"),
    }
}

/// Stage d) of one bucket job on route (B) with loop count `level`
/// (module documentation). `probe` was started by the caller.
pub(super) fn reduce_pbatch(
    vakint: &Vakint,
    settings: &VakintSettings,
    input: &LoweredCapture,
    level: usize,
    probe: ResourceProbe,
) -> Result<(ReducedCapture, ReduceStats), StageError> {
    let sweep = &settings.rustred_p_sweep;
    let expected = sweep.pbatch.as_ref().expect("route (B) is on");
    let campaign_directory = sweep
        .campaign_directory
        .clone()
        .ok_or_else(|| refused("RustRedPSweepSettings::campaign_directory is required"))?;
    let handle = vakint.p_library()?;
    let _timing = crate::timing::reduce();
    crate::rustred_evaluation::p_relations::install(settings, handle.relations_root.as_deref());
    let any_inputs = input.groups.values().any(|group| !group.folded.is_empty());
    let engine = PoolEngine::new(vakint, settings, &handle, any_inputs)?;
    let library = engine.library();
    let texts: Vec<String> = input.groups.keys().map(TerminalContext::canonical).collect();
    let mut state = engine.prepare(
        input
            .groups
            .iter()
            .map(|(context, group)| (context.canonical(), group.folded.clone()))
            .collect(),
    )?;
    // The right-hand sides at L, known before any work.
    let mut planned = Vec::new();
    for (slot, _) in engine.planned_slots(&state) {
        let loops = slot.channel.loops;
        if loops > level {
            return Err(refused(format!(
                "an Off request with {loops} loops, above the campaign's loop count L = {level} \
                 (context {}, channel {})",
                texts[slot.context],
                channel_key(&slot.channel)
            )));
        }
        if loops < level {
            continue;
        }
        let tag = format!("{}\u{1f}{}", texts[slot.context], channel_key(&slot.channel));
        let inputs = engine.planned_inputs(&state, slot.slot)?;
        let integrals = engine.integrals(&state, slot.slot);
        planned.push(Planned {
            tag,
            context: texts[slot.context].clone(),
            slot,
            inputs,
            integrals,
        });
    }
    planned.sort_by(|a, b| a.tag.cmp(&b.tag));
    let mut consumed: BTreeMap<String, (PReduction, PBatchRoute, Option<String>)> = BTreeMap::new();
    let mut share = None;
    if !planned.is_empty() {
        let arithmetic = crate::rustred_evaluation::p_batch::pbatch_arithmetic(settings, level)
            .ok_or_else(|| refused(format!("the {level}-loop requests are not in a modular arithmetic")))?;
        let options = PBatchOptions {
            loops: u8::try_from(level).map_err(|_| refused(format!("L = {level}")))?,
            arithmetic,
            onto_masters: true,
        };
        let contribution = PBatchContribution {
            name: format!("vakint pbatch {level}L"),
            options: options.clone(),
            rhs: planned
                .iter()
                .map(|rhs| PBatchRhs {
                    tag: rhs.tag.clone(),
                    inputs: rhs.inputs.clone(),
                })
                .collect(),
        };
        let native = |error: rustred::propagator::error::PError| refused(error);
        let digest = library.batch_contribution_digest(&contribution).map_err(native)?;
        let directory = campaign_directory.join(format!("{level}L-pbatch-{}", &digest[..16]));
        let found = outcomes(&directory)?;
        if found.is_empty() {
            // ROUND 1.
            std::fs::create_dir_all(&directory)
                .map_err(|error| refused(format!("{}: {error}", directory.display())))?;
            let written = library
                .batch_write_contribution(&contribution, &directory)
                .map_err(native)?;
            if written != digest {
                return Err(refused(format!("the writer returned {written}, not {digest}")));
            }
            write_index_once(&directory, &index(&digest, level, &planned))?;
            let unit = PSweepCampaignUnit {
                directory: directory.clone(),
                digest: digest.clone(),
                loops: level,
                family: families(library, &planned),
                right_hand_sides: planned.len(),
                keys: planned
                    .iter()
                    .flat_map(|rhs| rhs.inputs.iter().map(|(p, key, _)| (p.0, key.powers().to_vec())))
                    .collect::<BTreeSet<_>>()
                    .len(),
                estimated_core_seconds: 0,
                kind: PSweepUnitKind::PBatch {
                    contribution_sha256: sha256_file(&directory.join(CONTRIBUTION_FILE))?,
                },
            };
            // The member's own phase for its sweep packages (beside the unit).
            let mut campaign = PSweepCampaign {
                directory: campaign_directory.clone(),
                units: Vec::new(),
            };
            let own = engine
                .package_first(&mut state)
                .and_then(|()| engine.member_phase(&mut state));
            if let Err(error) = own {
                let (_, sweeps) = error.into_campaign().map_err(StageError::from)?;
                campaign.absorb(sweeps);
            }
            campaign.absorb(PSweepCampaign {
                directory: campaign_directory,
                units: vec![unit],
            });
            return Err(VakintError::from(RustRedEvaluationError::PSweepCampaign(Box::new(campaign))).into());
        }
        // ROUND 2: the highest outcome, checked before anything is merged.
        let (k, outcome) = outcome_to_consume(&directory, &found)?;
        let result_path = outcome.join(RESULT_FILE);
        let (result, _) = library.batch_read_result(&result_path).map_err(native)?;
        if result.contribution != digest {
            return Err(refused(format!(
                "{} answers contribution {}, the bucket's is {digest}",
                result_path.display(),
                result.contribution
            )));
        }
        if result.runner != expected.runner_revision || result.runner_sha256 != expected.runner_sha256 {
            return Err(refused(format!(
                "{} was written by runner {} ({}), the campaign expects {} ({})",
                result_path.display(),
                result.runner,
                result.runner_sha256,
                expected.runner_revision,
                expected.runner_sha256
            )));
        }
        let stats = batch::batch_read_stats(&outcome.join(STATS_FILE)).map_err(native)?;
        let cuts = if result.rhs.iter().any(|answer| answer.split) {
            stats_cuts(&outcome.join(STATS_FILE), stats.rhs.len())
        } else {
            vec![None; stats.rhs.len()]
        };
        if result.rhs.len() != planned.len() || stats.rhs.len() != planned.len() {
            return Err(refused(format!(
                "outcome-{k}: {} results and {} statistics entries for {} right-hand sides",
                result.rhs.len(),
                stats.rhs.len(),
                planned.len()
            )));
        }
        let mut rhs_share = Vec::with_capacity(planned.len());
        let answers = planned.iter().zip(result.rhs).zip(&stats.rhs).zip(cuts);
        for (((rhs, answer), entry), cut) in answers {
            let rhs_digest = library.batch_rhs_digest(&options, &rhs.inputs).map_err(native)?;
            if answer.tag != rhs.tag || answer.rhs_digest != rhs_digest {
                return Err(refused(format!(
                    "outcome-{k}: result {:?} ({}) where the bucket has {:?} ({rhs_digest})",
                    answer.tag, answer.rhs_digest, rhs.tag
                )));
            }
            if entry.tag != rhs.tag || entry.rhs_digest != rhs_digest {
                return Err(refused(format!(
                    "outcome-{k}: stats.json names {:?} ({}) where the bucket has {:?} ({rhs_digest})",
                    entry.tag, entry.rhs_digest, rhs.tag
                )));
            }
            admit_split(answer.split, super::POOL_CAPABILITY.chunked, k, &rhs.tag)?;
            let split = answer.split;
            let reduction = PReduction {
                dimension: level as i64,
                terms: answer.terms,
                nonzero_conditions: answer.guards,
                statistics: Default::default(),
                outside_certified: answer.outside,
                relation_cache: Default::default(),
            };
            let ours = engine.terms_digest(&reduction);
            let theirs = library.batch_terms_digest(&reduction.terms).map_err(native)?;
            if ours != theirs {
                return Err(refused(format!(
                    "outcome-{k}: terms digest {theirs} of {:?} differs from vakint's {ours}",
                    rhs.tag
                )));
            }
            rhs_share.push(PBatchShareRhs {
                tag: rhs.tag.clone(),
                rhs_digest,
                route: route_site(entry.route).1.to_owned(),
                reason: entry.reason.clone(),
                input_pairs: rhs.inputs.len() as u64,
                split,
                cut: if split { cut } else { None },
            });
            consumed.insert(rhs.tag.clone(), (reduction, entry.route, entry.reason.clone()));
        }
        share = Some(PBatchShare {
            contribution: digest.clone(),
            contribution_sha256: sha256_file(&directory.join(CONTRIBUTION_FILE))?,
            outcome: format!("outcome-{k}"),
            result_sha256: sha256_file(&result_path)?,
            runner: result.runner,
            runner_sha256: result.runner_sha256,
            rhs: rhs_share,
        });
    }
    // The member's own phase (a sweep campaign ends the call as in `reduce`),
    // then its Off requests: at L from the result, below L alone.
    let clock = std::time::Instant::now();
    engine.package_first(&mut state)?;
    engine.member_phase(&mut state)?;
    let own_seconds = clock.elapsed().as_secs_f64();
    let mut results: Vec<Option<OffResult>> = (0..engine.slot_count(&state)).map(|_| None).collect();
    let mut seen = 0;
    for slot in engine.off_slots(&state) {
        let reduction = if slot.channel.loops == level {
            let tag = format!("{}\u{1f}{}", texts[slot.context], channel_key(&slot.channel));
            let (reduction, route, _) = consumed
                .remove(&tag)
                .ok_or_else(|| refused(format!("the member's Off request {tag:?} is not in its contribution")))?;
            let ours = p_inputs_digest(&engine.off_inputs(&state, slot.slot)?);
            #[cfg(test)]
            let ours = off_digest_fault(ours);
            if Some(ours) != planned_digest(&planned, &tag) {
                return Err(refused(format!(
                    "the member's Off request {tag:?} differs from its contribution (inputs digest {})",
                    ours.to_hex()
                )));
            }
            engine.note_outside(&reduction, &engine.integrals(&state, slot.slot))?;
            route_census::route(route_site(route).0);
            seen += 1;
            (reduction, 0.0)
        } else {
            engine.reduce_alone(&state, slot.slot)?
        };
        results[slot.slot] = Some(OffResult {
            reduction: reduction.0,
            seconds: reduction.1,
            pooled: None,
        });
    }
    if !consumed.is_empty() || seen != planned.len() {
        return Err(refused(format!(
            "{} right-hand sides of the contribution have no Off request of the member",
            consumed.len()
        )));
    }
    let (reduced, requests) = engine.finish(state, input.groups.len(), results, own_seconds)?;
    let last = rr::last_stats();
    let mut stats = ReduceStats {
        contexts: input.groups.len(),
        remnant_dispositions: input.remnant.dispositions.len(),
        p_route: crate::rustred_evaluation::p_route::record_line(&handle.library),
        prepare_seconds: last.prepare_seconds,
        library_seconds: last.library_seconds,
        ..ReduceStats::default()
    };
    let mut entries = Vec::new();
    for (((index, (context, group)), reduced), requests) in input
        .groups
        .iter()
        .enumerate()
        .zip(reduced)
        .zip(requests)
    {
        add_context(&mut entries, &mut stats, index, context, group, reduced, requests);
    }
    stats.requests = stats.per_request.len();
    stats.pbatch = share;
    let capture = assemble(input, settings, entries);
    stats.resources = probe.finish();
    Ok((capture, stats))
}

#[cfg(test)]
thread_local! {
    static OFF_DIGEST_FAULT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Tests: `work` with every member Off-slot digest of round 2 changed in
/// one bit (the slot then differs from its contribution).
#[cfg(test)]
pub(super) fn with_off_digest_fault<T>(work: impl FnOnce() -> T) -> T {
    OFF_DIGEST_FAULT.with(|fault| fault.set(true));
    let result = work();
    OFF_DIGEST_FAULT.with(|fault| fault.set(false));
    result
}

#[cfg(test)]
fn off_digest_fault(mut digest: PInputsDigest) -> PInputsDigest {
    if OFF_DIGEST_FAULT.with(std::cell::Cell::get) {
        digest.0[0] ^= 1;
    }
    digest
}

/// RustRed's `p_inputs_digest` of the planned right-hand side `tag`.
fn planned_digest(planned: &[Planned], tag: &str) -> Option<PInputsDigest> {
    planned
        .iter()
        .find(|rhs| rhs.tag == tag)
        .map(|rhs| p_inputs_digest(&rhs.inputs))
}

/// The families of the right-hand sides' top presentations, sorted, joined
/// by `+` (`FORMAT.md` 9.2).
fn families(library: &rustred::propagator::library::PLibrary, planned: &[Planned]) -> String {
    planned
        .iter()
        .flat_map(|rhs| rhs.inputs.iter().map(|(presentation, _, _)| *presentation))
        .collect::<BTreeSet<_>>()
        .into_iter()
        .map(|presentation| library.presentation(presentation).family.name().to_owned())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect::<Vec<_>>()
        .join("+")
}

/// `pbatch-index.json` (`FORMAT.md` 9.4).
fn index(digest: &str, level: usize, planned: &[Planned]) -> serde_json::Value {
    serde_json::json!({
        "schema": PBATCH_INDEX_SCHEMA,
        "contribution": digest,
        "loops": level,
        "rhs": planned.iter().map(|rhs| {
            serde_json::json!({
                "tag": rhs.tag,
                "context": rhs.context,
                "channel": {
                    "loops": rhs.slot.channel.loops,
                    "head": rhs.slot.channel.head.to_canonical_string(),
                    "scale_power": rhs.slot.channel.scale_power,
                    "spectator": rhs.slot.channel.coefficient.to_canonical_string(),
                },
                "input_pairs": rhs.inputs.len(),
                "integrals": rhs.integrals,
            })
        }).collect::<Vec<_>>(),
    })
}
