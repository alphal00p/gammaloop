//! Lane vkpool1 (pooled stage d), V2 and V9: the deferred Off request of
//! [`reduce_channels`] and stage d)'s zero-sector drop
//! ([`crate::RustRedPSweepSettings::zero_sector_drop`]).

use std::collections::BTreeMap;
use std::path::PathBuf;

use rustred::family::IntegralKey;
use rustred::propagator::PresentationId;
use symbolica::atom::{Atom, AtomCore};

use super::super::p_integral::{drop_zero_sector_inputs_with, record_sent_requests};
use super::active;
use crate::p_integral::route_census::{self, Site};
use crate::p_integral::stages::{self, LoweredCapture, ReduceOptions, ReduceStats, ReducedCapture};
use crate::utils::vakint_macros::vk_parse;
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions,
    RustRedMasterMode, RustRedPSweepCache, RustRedPSweepData, RustRedPSweepPolicy,
    RustRedPSweepSettings, Vakint, VakintSettings,
};

fn parse(text: &str) -> Atom {
    Vakint::initialize_vakint_symbols();
    vk_parse!(text).unwrap()
}

/// RustRed alone, masters retained, the sweep by `policy` (sweeps run inline,
/// hermetic), with the loop floor `min_loops` and the zero-sector drop.
fn settings(policy: RustRedPSweepPolicy, min_loops: usize, drop: bool) -> VakintSettings {
    let sweep = RustRedPSweepSettings {
        policy,
        cost_limit_core_hours: f64::INFINITY,
        data: RustRedPSweepData::Disabled,
        cache: RustRedPSweepCache::Disabled,
        min_loops,
        zero_sector_drop: drop,
        ..RustRedPSweepSettings::default()
    };
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Retain,
            },
        )]),
        form_exe_path: "/the-sweep-must-not-call-form".into(),
        integral_normalization_factor: LoopNormalizationFactor::GScheme,
        use_dot_product_notation: true,
        n_cores: 1,
        rustred_p_sweep: sweep,
        ..VakintSettings::default()
    }
}

/// Three contexts of the one-loop bubble (closures of different power and
/// mass); `dot(k(1),p(1))` lowers partly onto the scaleless tadpoles of the
/// bubble, keys of zero sectors.
fn capture(engine: &Vakint) -> LoweredCapture {
    use crate::p_integral::stages::{LowerOptions, RemnantPolicy, StageInput};
    use crate::p_integral::{DirectClosureInput, MassiveClosure};
    let input = |numerator: &str| DirectClosureInput {
        topology: parse("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))"),
        routing: vec![
            (parse("k(1)"), parse("k(1)")),
            (parse("p(1)"), parse("p(1)")),
        ],
        numerator: parse(numerator),
    };
    let closure = |power: i64, mass: &str| MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse(mass),
        power,
    };
    let inputs = vec![
        (closure(2, "vkpoolmassa"), input("dot(k(1),p(1))^2")),
        (
            closure(3, "vkpoolmassb"),
            input("dot(k(1),k(1))*dot(k(1),p(1))"),
        ),
        (
            closure(2, "vkpoolmassc"),
            input("dot(k(1),p(1))^3*dot(p(1),p(1))"),
        ),
    ];
    let options = LowerOptions {
        remnant: RemnantPolicy::capture_only(),
        ..LowerOptions::default()
    };
    let lowering = settings(RustRedPSweepPolicy::Off, 0, false);
    stages::lower(engine, &lowering, StageInput::Direct(&inputs), &options)
        .unwrap()
        .0
}

fn reduce(
    engine: &Vakint,
    settings: &VakintSettings,
    capture: &LoweredCapture,
) -> (ReducedCapture, ReduceStats) {
    stages::reduce(engine, settings, capture, &ReduceOptions::default()).unwrap()
}

/// A `RustRedPSweepSettings` with the `Debug` derived as before the field
/// `zero_sector_drop` existed.
mod derived {
    use std::collections::BTreeMap;
    use std::path::PathBuf;

    use crate::{RustRedPSweepCache, RustRedPSweepData, RustRedPSweepPolicy};

    #[derive(Debug)]
    #[allow(dead_code)] // read by the derived `Debug` only
    pub(super) struct RustRedPSweepSettings {
        pub(super) policy: RustRedPSweepPolicy,
        pub(super) cost_limit_core_hours: f64,
        pub(super) campaign_directory: Option<PathBuf>,
        pub(super) accept_uncertified: bool,
        pub(super) data: RustRedPSweepData,
        pub(super) require_data: bool,
        pub(super) cache: RustRedPSweepCache,
        pub(super) min_loops: usize,
        pub(super) node_policy: BTreeMap<usize, RustRedPSweepPolicy>,
        pub(super) package_first: bool,
    }
}

fn derived(settings: &RustRedPSweepSettings) -> derived::RustRedPSweepSettings {
    derived::RustRedPSweepSettings {
        policy: settings.policy,
        cost_limit_core_hours: settings.cost_limit_core_hours,
        campaign_directory: settings.campaign_directory.clone(),
        accept_uncertified: settings.accept_uncertified,
        data: settings.data.clone(),
        require_data: settings.require_data,
        cache: settings.cache.clone(),
        min_loops: settings.min_loops,
        node_policy: settings.node_policy.clone(),
        package_first: settings.package_first,
    }
}

/// V9, Debug-neutral when off: the `Debug` text (plain and pretty) of sweep
/// settings without the drop is the text derived before the field existed;
/// with it, the field is the last one.
#[test]
fn the_debug_text_without_the_zero_sector_drop_is_the_derived_one() {
    let full = RustRedPSweepSettings {
        policy: RustRedPSweepPolicy::WhenRefused,
        cost_limit_core_hours: 0.25,
        campaign_directory: Some(PathBuf::from("/a/campaign")),
        accept_uncertified: true,
        data: RustRedPSweepData::Directory("/a/data".into()),
        require_data: true,
        cache: RustRedPSweepCache::Directory("/a/cache".into()),
        min_loops: 5,
        node_policy: BTreeMap::from([
            (25, RustRedPSweepPolicy::Always),
            (2420, RustRedPSweepPolicy::Off),
        ]),
        package_first: true,
        zero_sector_drop: false,
        pbatch: None,
        memory_bound: None,
    };
    for value in [RustRedPSweepSettings::default(), full.clone()] {
        assert!(!value.zero_sector_drop);
        assert_eq!(format!("{value:?}"), format!("{:?}", derived(&value)));
        assert_eq!(format!("{value:#?}"), format!("{:#?}", derived(&value)));
    }
    let settings = format!("{:?}", VakintSettings::default());
    assert!(!settings.contains("zero_sector_drop"), "{settings}");
    let mut on = full;
    on.zero_sector_drop = true;
    let plain = format!("{:?}", derived(&on));
    assert_eq!(
        format!("{on:?}"),
        format!(
            "{}, zero_sector_drop: true }}",
            plain.strip_suffix(" }").unwrap()
        )
    );
    let pretty = format!("{:#?}", derived(&on));
    assert_eq!(
        format!("{on:#?}"),
        format!(
            "{}    zero_sector_drop: true,\n}}",
            pretty.strip_suffix('}').unwrap()
        )
    );
    assert_ne!(
        on,
        RustRedPSweepSettings {
            zero_sector_drop: false,
            ..on.clone()
        }
    );
}

/// BOUND, Debug-neutral when unset: settings without a memory bound print
/// no `memory_bound`; with one it is the last field, with its public fields.
#[test]
fn the_debug_text_shows_the_memory_bound_only_when_set() {
    let settings = format!("{:?}", VakintSettings::default());
    assert!(!settings.contains("memory_bound"), "{settings}");
    let on = RustRedPSweepSettings {
        memory_bound: Some(crate::RustRedPMemoryBound::from_gib(48.0).with_max_keys(64)),
        ..Default::default()
    };
    let plain = format!("{:?}", derived(&on));
    assert_eq!(
        format!("{on:?}"),
        format!(
            "{}, memory_bound: Some(RustRedPMemoryBound {{ bytes: 51539607552, max_keys: 64 }}) }}",
            plain.strip_suffix(" }").unwrap()
        )
    );
    let chunking = on.memory_bound.as_ref().unwrap().chunking();
    assert_eq!(chunking.memory_bound_bytes, 48 << 30);
    assert_eq!(chunking.max_keys, 64);
    assert!(!chunking.isolate, "chunks in process by default");
    let isolated = crate::RustRedPMemoryBound::from_bytes(7).with_isolation(true);
    assert!(isolated.chunking().isolate);
    assert_eq!(
        format!("{isolated:?}"),
        "RustRedPMemoryBound { bytes: 7, max_keys: 4096, isolate: true }"
    );
    assert_eq!(
        chunking.guards,
        rustred::propagator::chunking::PChunkGuards::Sorted
    );
    assert_eq!(chunking.test_trip_above_keys, None);
    assert_eq!(
        crate::RustRedPMemoryBound::from_bytes(0).bytes,
        1,
        "a bound of at least one byte"
    );
}

/// V9's verdict: `Some(true)` drops, `Some(false)` and a census gap (`None`)
/// keep, in order; off reads nothing and drops nothing; each dropped key is
/// counted at its census site.
#[test]
fn the_zero_sector_drop_keeps_census_gaps_and_counts_each_key() {
    let key = |powers: &[i64]| IntegralKey::try_new(powers.to_vec()).unwrap();
    let inputs = || {
        vec![
            (PresentationId(0), key(&[1, 1]), "nonzero"),
            (PresentationId(0), key(&[1, 0]), "zero"),
            (PresentationId(1), key(&[1, 1]), "gap"),
            (PresentationId(0), key(&[0, 1]), "zero"),
        ]
    };
    let verdict = |presentation: PresentationId, powers: &[i64]| match (presentation.0, powers) {
        (0, [1, 1]) => Some(false),
        (0, _) => Some(true),
        _ => None,
    };
    route_census::take();
    let mut off = inputs();
    let dropped = drop_zero_sector_inputs_with(false, &mut off, |_, _| {
        unreachable!("the drop off reads no verdict")
    });
    assert_eq!((dropped, off.len()), (0, 4));
    assert!(route_census::take().is_empty());
    let mut on = inputs();
    let dropped = drop_zero_sector_inputs_with(true, &mut on, verdict);
    assert_eq!(dropped, 2);
    assert_eq!(
        on.iter().map(|(_, _, name)| *name).collect::<Vec<_>>(),
        ["nonzero", "gap"]
    );
    assert_eq!(
        route_census::take(),
        BTreeMap::from([(Site::ZeroSectorDropped.key(), 2)])
    );
}

/// The entries of a reduced capture by channel: (context, loops, head, scale
/// power, spectator) -> (terms, nonzero conditions in order).
#[allow(clippy::type_complexity)]
fn by_channel(reduced: &ReducedCapture) -> BTreeMap<String, (Vec<String>, Vec<String>)> {
    reduced
        .entries()
        .iter()
        .map(|entry| {
            let mut terms: Vec<String> = entry
                .channel
                .terms
                .iter()
                .map(|term| format!("{:?} {:?} {}", term.terminal, term.tag, term.coefficient))
                .collect();
            terms.sort();
            (
                format!(
                    "{:?} {} {} {} {}",
                    entry.context,
                    entry.loops,
                    entry.head.to_canonical_string(),
                    entry.scale_power,
                    entry.spectator.to_canonical_string()
                ),
                (
                    terms,
                    entry
                        .channel
                        .nonzero_conditions
                        .iter()
                        .map(ToString::to_string)
                        .collect(),
                ),
            )
        })
        .collect()
}

/// V9 on stage d), the sweep off and on: the drop removes keys (each counted
/// at the census site; per request for the requests still sent, a channel
/// left without inputs is not sent), changes no term of any channel with
/// terms and no nonzero condition (in order); a channel left without terms
/// may be absent with the drop. Off, nothing is counted and the statistics'
/// JSON has no such field.
#[test]
fn stage_d_with_the_zero_sector_drop_equals_without_it() {
    let engine = Vakint::new().unwrap();
    let capture = capture(&engine);
    for policy in [RustRedPSweepPolicy::Off, RustRedPSweepPolicy::Always] {
        route_census::take();
        let (without, without_stats) = reduce(&engine, &settings(policy, 0, false), &capture);
        let census = route_census::take();
        assert!(
            !census.contains_key(Site::ZeroSectorDropped.key()),
            "{census:?}"
        );
        assert!(
            without_stats
                .per_request
                .iter()
                .all(|request| request.zero_sector_dropped == 0)
        );
        let json = serde_json::to_string(&without_stats).unwrap();
        assert!(!json.contains("zero_sector_dropped"), "{json}");
        let (with, with_stats) = reduce(&engine, &settings(policy, 0, true), &capture);
        let census = route_census::take();
        let per_request: usize = with_stats
            .per_request
            .iter()
            .map(|request| request.zero_sector_dropped)
            .sum();
        let dropped = census
            .get(Site::ZeroSectorDropped.key())
            .copied()
            .unwrap_or(0) as usize;
        eprintln!(
            "VKPOOL1 V9 {policy:?}: dropped {dropped} keys ({per_request} from requests still sent); \
             pairs {} -> {}; requests {} -> {}",
            without_stats.input_pairs,
            with_stats.input_pairs,
            without_stats.requests,
            with_stats.requests
        );
        assert!(
            per_request > 0,
            "{policy:?}: the fixture has no zero-sector key"
        );
        assert!(per_request <= dropped, "{policy:?}");
        assert_eq!(
            with_stats.input_pairs + dropped,
            without_stats.input_pairs,
            "{policy:?}"
        );
        let (without, with) = (by_channel(&without), by_channel(&with));
        for (channel, (terms, conditions)) in &without {
            match with.get(channel) {
                Some((with_terms, with_conditions)) => {
                    assert_eq!(with_terms, terms, "{policy:?} {channel}");
                    assert_eq!(with_conditions, conditions, "{policy:?} {channel}");
                }
                None => assert!(terms.is_empty(), "{policy:?} {channel}: lost terms"),
            }
        }
        assert!(
            with.keys().all(|channel| without.contains_key(channel)),
            "{policy:?}"
        );
    }
}

/// V2: with the sweep on and every channel below the loop floor, each
/// channel's keys are its Off request (the selection a pool records); it is
/// the request the sweep-off route sends for that channel (the same inputs
/// in the same order, in the same channel order), and the reduced entries
/// are those of the sweep-off route.
#[test]
fn below_the_floor_the_off_request_is_the_sweep_off_request() {
    let engine = Vakint::new().unwrap();
    let capture = capture(&engine);
    let ((off, _), sent_off) = record_sent_requests(|| {
        reduce(
            &engine,
            &settings(RustRedPSweepPolicy::Off, 0, false),
            &capture,
        )
    });
    let floored = settings(RustRedPSweepPolicy::Always, 2, false);
    assert!(active(&floored));
    let ((floor, _), sent_floor) = record_sent_requests(|| reduce(&engine, &floored, &capture));
    assert_eq!(last_sweeps(), 0, "below the floor nothing is swept");
    assert!(!sent_off.is_empty());
    assert_eq!(sent_floor, sent_off);
    assert_eq!(by_channel(&floor), by_channel(&off));
}

fn last_sweeps() -> usize {
    super::super::p_integral::last_stats().sweeps
}
