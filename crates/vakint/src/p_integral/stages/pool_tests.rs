//! V6 of the pooled stage d) (lane vkpool1): the in-process pool
//! ([`super::reduce_pool`]) against stand-alone [`super::reduce`].

#![allow(clippy::result_large_err)]

use std::collections::{BTreeMap, BTreeSet};
use std::sync::LazyLock;

use symbolica::atom::Atom;

use super::{
    JointDecline, LowerOptions, LoweredCapture, PoolError, PoolMember, PoolOptions, PoolOutcome,
    PoolRhsGuards, PoolRoute, PooledReduce, ReduceOptions, ReduceStats, ReducedCapture,
    RemnantPolicy, StageError, StageInput, lower, reduce, reduce_pool,
};
use crate::p_integral::route_census::{self, Site};
use crate::p_integral::{DirectClosureInput, MassiveClosure};
use crate::rustred_evaluation::p_pool::{JointFault, with_joint_fault};
use crate::utils::vakint_macros::vk_parse;
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, PRequestConcurrency,
    RustRedEvaluationError, RustRedEvaluationOptions, RustRedMasterMode, RustRedPSweepCache,
    RustRedPSweepData, RustRedPSweepPolicy, Vakint, VakintError, VakintSettings,
};

static VAKINT: LazyLock<Vakint> = LazyLock::new(|| Vakint::new().unwrap());

const BUBBLE: &str = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))";
const KITE: &str = "topo(prop(1,edge(2,4),k(1),0,1)*prop(2,edge(3,4),k(2),0,1)*prop(3,edge(4,1),k(1)+k(2),0,1)*prop(4,edge(3,2),k(1)+p(1),0,1)*prop(5,edge(1,3),k(1)+k(2)+p(1),0,1))";
const NESTED: &str = "topo(prop(1,edge(0,3),k(1),0,1)*prop(2,edge(0,1),p(1)-k(1),0,1)*prop(3,edge(3,1),k(2),0,1)*prop(4,edge(3,1),k(1)-k(2),0,1))";

fn parse(text: &str) -> Atom {
    Vakint::initialize_vakint_symbols();
    vk_parse!(text).unwrap()
}

/// RustRed alone (symbolic masters), MSbar, the sweep off.
fn settings() -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            },
        )]),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        n_cores: 1,
        number_of_terms_in_epsilon_expansion: 5,
        use_dot_product_notation: true,
        ..Default::default()
    }
}

/// [`settings`] with the sweep by `policy` (inline up to `limit`, hermetic),
/// its loop floor and package-first rounds.
fn swept(
    policy: RustRedPSweepPolicy,
    limit: f64,
    directory: Option<&std::path::Path>,
    min_loops: usize,
    package_first: bool,
) -> VakintSettings {
    let mut settings = settings();
    let sweep = &mut settings.rustred_p_sweep;
    sweep.policy = policy;
    sweep.cost_limit_core_hours = limit;
    sweep.campaign_directory = directory.map(std::path::Path::to_path_buf);
    sweep.data = RustRedPSweepData::Disabled;
    sweep.cache = RustRedPSweepCache::Disabled;
    sweep.min_loops = min_loops;
    sweep.package_first = package_first;
    settings
}

fn closure(power: i64, mass_squared: &str) -> MassiveClosure {
    MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse(mass_squared),
        power,
    }
}

fn direct(topology: &str, numerator: &str, loops: usize) -> DirectClosureInput {
    let mut routing = (1..=loops)
        .map(|i| (parse(&format!("k({i})")), parse(&format!("k({i})"))))
        .collect::<Vec<_>>();
    routing.push((parse("p(1)"), parse("p(1)")));
    DirectClosureInput {
        topology: parse(topology),
        routing,
        numerator: parse(numerator),
    }
}

/// Bucket `variant`'s capture: one- and two-loop channels in several
/// contexts (closures of different power and mass), lowered with `settings`.
fn bucket(settings: &VakintSettings, variant: usize) -> LoweredCapture {
    let mass = |name: &str| format!("vkp{variant}{name}");
    let mut inputs = vec![
        (
            closure(1, &mass("a")),
            direct(KITE, "dot(k(1),p(1))*dot(k(2),k(2))", 2),
        ),
        (
            closure(2, &mass("a")),
            direct(NESTED, "dot(k(1),k(2))*dot(k(1),p(1))+ε*dot(p(1),p(1))", 2),
        ),
        (
            closure(2, &mass("b")),
            direct(BUBBLE, "dot(k(1),p(1))^2", 1),
        ),
        (
            closure(3, &mass("b")),
            direct(BUBBLE, "dot(k(1),k(1))*dot(k(1),p(1))", 1),
        ),
    ];
    if variant % 2 == 1 {
        inputs.push((
            closure(1, &mass("a")),
            direct(KITE, "dot(k(1),k(2))/(3-2*ε)", 2),
        ));
    }
    if variant % 3 == 2 {
        inputs.push((
            closure(2, &mass("c")),
            direct(BUBBLE, "dot(k(1),p(1))^3*dot(p(1),p(1))", 1),
        ));
    }
    let options = LowerOptions {
        remnant: RemnantPolicy::capture_only(),
        inputs: super::InputValidity::AllExact,
        ..LowerOptions::default()
    };
    lower(&VAKINT, settings, StageInput::Direct(&inputs), &options)
        .unwrap()
        .0
}

fn vks(capture: &ReducedCapture) -> Vec<u8> {
    let mut bytes = Vec::new();
    capture.write(&mut bytes).unwrap();
    bytes
}

/// The pool options of the tests: one-loop right-hand sides pooled too.
fn options(pool: PoolOptions) -> ReduceOptions {
    ReduceOptions::default().with_pool(pool)
}

fn pooled() -> PoolOptions {
    PoolOptions::default().with_min_loops(1)
}

fn reduced(outcome: &PoolOutcome) -> (&ReducedCapture, &ReduceStats) {
    match outcome {
        PoolOutcome::Reduced { capture, stats } => (capture, stats),
        PoolOutcome::Campaign(error) => panic!("a campaign: {error}"),
    }
}

fn run(
    settings: &VakintSettings,
    buckets: &[(&str, &LoweredCapture)],
    pool: PoolOptions,
) -> Result<PooledReduce, PoolError> {
    let members: Vec<PoolMember<'_>> = buckets
        .iter()
        .map(|&(tag, capture)| PoolMember { tag, capture })
        .collect();
    reduce_pool(&VAKINT, settings, &members, &options(pool))
}

/// Each member equals its stand-alone `reduce` byte for byte (.vks and
/// fingerprint), and its statistics' JSON has no `pool` key there.
fn assert_members_equal_singles(
    settings: &VakintSettings,
    buckets: &[(&str, &LoweredCapture)],
    result: &PooledReduce,
) {
    assert_eq!(result.members.len(), buckets.len());
    for ((tag, capture), outcome) in buckets.iter().zip(&result.members) {
        let (single, single_stats) =
            reduce(&VAKINT, settings, capture, &ReduceOptions::default()).unwrap();
        let (pooled, pooled_stats) = reduced(outcome);
        assert_eq!(vks(pooled), vks(&single), "{tag}: the bytes differ");
        assert_eq!(pooled.fingerprint(), single.fingerprint(), "{tag}");
        let json = serde_json::to_string(&single_stats).unwrap();
        assert!(
            !json.contains("\"pool\"") && !json.contains("\"pooled\""),
            "{json}"
        );
        let share = pooled_stats.pool.as_ref().expect("a pool share");
        assert!(
            share.rhs.iter().map(|rhs| rhs.input_pairs).sum::<usize>() <= pooled_stats.input_pairs,
            "{tag}: the Off requests are a part of the inputs"
        );
        assert_eq!(pooled_stats.input_pairs, single_stats.input_pairs, "{tag}");
        assert_eq!(pooled_stats.requests, single_stats.requests, "{tag}");
    }
}

/// N = 1 (Stage 0): the member equals `reduce` byte for byte, the sweep off
/// and on (with package-first rounds), and its right-hand sides went through
/// joint calls.
#[test]
fn one_member_equals_reduce_byte_for_byte() {
    for (name, settings) in [
        ("sweep off", settings()),
        (
            "sweep on, two-loop floor, package first",
            swept(RustRedPSweepPolicy::Always, f64::INFINITY, None, 2, true),
        ),
    ] {
        let capture = bucket(&settings, 0);
        route_census::take();
        let result = run(&settings, &[("bucket:0", &capture)], pooled()).unwrap();
        let census = route_census::take();
        eprintln!(
            "VKPOOL1 N=1 {name}: calls {:?}",
            result
                .report
                .calls
                .iter()
                .map(|call| (call.loops, call.rhs.len(), call.route.clone()))
                .collect::<Vec<_>>()
        );
        let (_, stats) = reduced(&result.members[0]);
        let joint: usize = result
            .report
            .calls
            .iter()
            .filter(|call| call.route == PoolRoute::Joint)
            .map(|call| call.rhs.len())
            .sum();
        assert!(joint >= 2, "{name}: no joint call");
        assert_eq!(
            census.get(Site::PoolJoint.key()).copied().unwrap_or(0),
            joint as u64,
            "{name}"
        );
        let share = stats.pool.as_ref().unwrap();
        assert_eq!(
            share
                .census
                .get(Site::PoolJoint.key())
                .copied()
                .unwrap_or(0),
            joint as u64
        );
        assert_members_equal_singles(&settings, &[("bucket:0", &capture)], &result);
    }
}

/// N = 3 against the singles; the members' census counts add up to the
/// pool's; every echo names its own member.
#[test]
fn three_members_equal_their_singles_and_their_census_adds_up() {
    let settings = settings();
    let captures: Vec<LoweredCapture> = (0..3).map(|variant| bucket(&settings, variant)).collect();
    let buckets: Vec<(&str, &LoweredCapture)> = ["bucket:a", "bucket:b", "bucket:c"]
        .into_iter()
        .zip(&captures)
        .collect();
    route_census::take();
    let result = run(&settings, &buckets, pooled()).unwrap();
    let thread = route_census::take();
    let mut sum = BTreeMap::<String, u64>::new();
    for outcome in &result.members {
        for (key, count) in &reduced(outcome).1.pool.as_ref().unwrap().census {
            *sum.entry(key.clone()).or_default() += count;
        }
    }
    assert_eq!(sum, result.report.census);
    assert_eq!(
        thread
            .iter()
            .map(|(key, count)| ((*key).to_owned(), *count))
            .collect::<BTreeMap<_, _>>(),
        sum
    );
    assert!(result.report.calls.iter().any(|call| {
        call.rhs
            .iter()
            .map(|rhs| rhs.member)
            .collect::<BTreeSet<_>>()
            .len()
            > 1
    }));
    for (index, outcome) in result.members.iter().enumerate() {
        let share = reduced(outcome).1.pool.as_ref().unwrap();
        assert_eq!(share.member_index, index);
        assert!(share.rhs.iter().all(|rhs| rhs.tag == buckets[index].0));
    }
    assert_members_equal_singles(&settings, &buckets, &result);
}

/// Two tags of one capture: identical bytes and digests (the tag enters no
/// capture, digest or request).
#[test]
fn two_tags_give_identical_bytes() {
    let settings = settings();
    let capture = bucket(&settings, 1);
    let first = run(&settings, &[("bucket:x", &capture)], pooled()).unwrap();
    let second = run(&settings, &[("another tag", &capture)], pooled()).unwrap();
    let (a, _) = reduced(&first.members[0]);
    let (b, _) = reduced(&second.members[0]);
    assert_eq!(vks(a), vks(b));
    assert_eq!(a.fingerprint(), b.fingerprint());
}

/// Shuffled members: the same calls (right-hand sides by tag, context and
/// channel, in order).
#[test]
fn shuffled_members_give_the_same_calls() {
    let settings = settings();
    let captures: Vec<LoweredCapture> = (0..3).map(|variant| bucket(&settings, variant)).collect();
    let calls = |order: [usize; 3]| {
        let tags = ["t0", "t1", "t2"];
        let buckets: Vec<(&str, &LoweredCapture)> = order
            .iter()
            .map(|&index| (tags[index], &captures[index]))
            .collect();
        run(&settings, &buckets, pooled().with_max_rhs_per_call(3))
            .unwrap()
            .report
            .calls
            .into_iter()
            .map(|call| {
                call.rhs
                    .into_iter()
                    .map(|rhs| (rhs.tag, rhs.context, rhs.channel))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(calls([0, 1, 2]), calls([2, 0, 1]));
}

/// A call of one right-hand side is `reduce`'s request: `_single` per
/// right-hand side, bytes equal.
#[test]
fn a_call_of_one_rhs_is_the_single_request() {
    let settings = settings();
    let capture = bucket(&settings, 2);
    route_census::take();
    let result = run(
        &settings,
        &[("one", &capture)],
        pooled().with_max_rhs_per_call(1),
    )
    .unwrap();
    let census = route_census::take();
    assert!(
        result
            .report
            .calls
            .iter()
            .all(|call| call.route == PoolRoute::Single)
    );
    assert_eq!(
        census.get(Site::PoolSingle.key()).copied(),
        Some(result.report.calls.len() as u64)
    );
    assert!(!census.contains_key(Site::PoolJoint.key()));
    assert_members_equal_singles(&settings, &[("one", &capture)], &result);
}

/// Refused before any work, listing every offender: two headers of other
/// settings, a repeated tag, an empty pool, request concurrency.
#[test]
fn refused_lists_every_offender() {
    let settings = settings();
    let good = bucket(&settings, 0);
    let other = VakintSettings {
        integral_normalization_factor: LoopNormalizationFactor::GScheme,
        ..settings.clone()
    };
    let bad = bucket(&other, 0);
    match run(
        &settings,
        &[("a", &good), ("b", &bad), ("a", &good), ("c", &bad)],
        pooled(),
    ) {
        Err(PoolError::Refused { pool, members }) => {
            assert!(pool.is_empty(), "{pool:?}");
            assert_eq!(
                members
                    .iter()
                    .map(|(index, _, _)| *index)
                    .collect::<Vec<_>>(),
                [1, 2, 3]
            );
        }
        other => panic!("expected a refusal, got {other:?}"),
    }
    match run(&settings, &[], pooled()) {
        Err(PoolError::Refused { pool, members }) => {
            assert_eq!(pool.len(), 1);
            assert!(members.is_empty());
        }
        other => panic!("expected a refusal, got {other:?}"),
    }
    let mut concurrent = settings.clone();
    concurrent.p_request_concurrency.max_in_flight = 4;
    match run(&concurrent, &[("a", &good)], pooled()) {
        Err(PoolError::Refused { pool, .. }) => assert!(
            pool.iter()
                .any(|error| error.to_string().contains("concurrency")),
            "{pool:?}"
        ),
        other => panic!("expected a refusal, got {other:?}"),
    }
}

/// A declined joint call (injected) goes one right-hand side at a time with
/// the default option, counted `_one_by_one`, accepted under strict, and the
/// bytes stay those of `reduce`.
#[test]
fn a_declined_call_goes_one_by_one_also_under_strict() {
    let settings = settings();
    let capture = bucket(&settings, 1);
    route_census::take();
    let result = with_joint_fault(JointFault::Decline, || {
        route_census::in_strict_scope(|| run(&settings, &[("d", &capture)], pooled()))
    })
    .unwrap();
    let census = route_census::take();
    let one_by_one: usize = result
        .report
        .calls
        .iter()
        .filter(|call| matches!(call.route, PoolRoute::OneByOne { .. }))
        .map(|call| call.rhs.len())
        .sum();
    assert!(one_by_one >= 2);
    assert_eq!(
        census.get(Site::PoolOneByOne.key()).copied(),
        Some(one_by_one as u64)
    );
    assert!(!census.contains_key(Site::PoolJoint.key()));
    assert_members_equal_singles(&settings, &[("d", &capture)], &result);
}

/// `JointDecline::Fail`: the decline counts the fallback site per
/// right-hand side; the call fails, under strict with the strict refusal.
#[test]
fn fail_on_decline_counts_the_fallback_and_is_a_call_error() {
    let settings = settings();
    let capture = bucket(&settings, 1);
    let fail = pooled().with_on_joint_decline(JointDecline::Fail);
    for strict in [false, true] {
        route_census::take();
        let outcome = with_joint_fault(JointFault::Decline, || {
            let _scope = route_census::StrictScope::set(strict);
            run(&settings, &[("f", &capture)], fail.clone())
        });
        let census = route_census::take();
        match outcome {
            Err(PoolError::Call {
                rhs,
                members,
                error,
                ..
            }) => {
                assert_eq!(members, [0]);
                assert_eq!(
                    census.get(Site::PoolJointDeclined.key()).copied(),
                    Some(rhs.len() as u64)
                );
                let strict_error = matches!(
                    error,
                    StageError::Vakint(VakintError::StrictFallback { .. })
                );
                assert_eq!(strict_error, strict || route_census::strict(), "{error}");
            }
            other => panic!("expected a call error, got {other:?}"),
        }
    }
}

/// An engine error of a joint call (injected) is a call error, not a
/// one-by-one route.
#[test]
fn an_engine_error_is_a_call_error() {
    let settings = settings();
    let capture = bucket(&settings, 1);
    route_census::take();
    let outcome = with_joint_fault(JointFault::Error, || {
        run(&settings, &[("e", &capture)], pooled())
    });
    let census = route_census::take();
    assert!(
        matches!(outcome, Err(PoolError::Call { .. })),
        "{outcome:?}"
    );
    assert!(!census.contains_key(Site::PoolOneByOne.key()));
}

/// G5: two results swapped (injected after the call) fail the echo.
#[test]
fn swapped_results_fail_the_echo() {
    let settings = settings();
    let capture = bucket(&settings, 1);
    let outcome = with_joint_fault(JointFault::SwapResults, || {
        run(&settings, &[("s", &capture)], pooled())
    });
    match outcome {
        Err(PoolError::Call { error, .. }) => {
            assert!(error.to_string().contains("echo"), "{error}")
        }
        other => panic!("expected an echo failure, got {other:?}"),
    }
}

/// A member whose sweep needs packages is a campaign outcome; the others
/// complete and equal their singles.
#[test]
fn a_campaign_member_leaves_the_others_complete() {
    let directory = tempfile::tempdir().unwrap();
    // Two-loop channels are swept (limit 0: packages); one-loop ones stay
    // with the tables below the sweep's floor? No: the floor is 2, so the
    // one-loop-only member never sweeps.
    let settings = swept(
        RustRedPSweepPolicy::Always,
        0.0,
        Some(directory.path()),
        2,
        true,
    );
    let with_two_loops = bucket(&settings, 0);
    let one_loop_only = {
        let inputs = vec![
            (
                closure(2, "vkpcampb"),
                direct(BUBBLE, "dot(k(1),p(1))^2", 1),
            ),
            (
                closure(3, "vkpcampb"),
                direct(BUBBLE, "dot(k(1),k(1))*dot(k(1),p(1))", 1),
            ),
        ];
        let options = LowerOptions {
            remnant: RemnantPolicy::capture_only(),
            inputs: super::InputValidity::AllExact,
            ..LowerOptions::default()
        };
        lower(&VAKINT, &settings, StageInput::Direct(&inputs), &options)
            .unwrap()
            .0
    };
    let result = run(
        &settings,
        &[("campaign", &with_two_loops), ("tables", &one_loop_only)],
        pooled(),
    )
    .unwrap();
    assert!(matches!(result.members[0], PoolOutcome::Campaign(_)));
    assert!(
        result
            .report
            .calls
            .iter()
            .all(|call| call.rhs.iter().all(|rhs| rhs.member == 1))
    );
    let (pooled, _) = reduced(&result.members[1]);
    let (single, _) = reduce(
        &VAKINT,
        &settings,
        &one_loop_only,
        &ReduceOptions::default(),
    )
    .unwrap();
    assert_eq!(vks(pooled), vks(&single));
}

/// V2: the Off requests a pool records are the requests `reduce` sends
/// (test recorder `record_sent_requests`): with calls of one right-hand side
/// the pool sends the same request inputs, the sweep off and on (two-loop
/// channels swept inline, one-loop channels below the sweep's floor).
#[test]
fn the_recorded_off_requests_are_the_requests_reduce_sends() {
    use crate::rustred_evaluation::p_integral::record_sent_requests;
    for settings in [
        settings(),
        swept(RustRedPSweepPolicy::Always, f64::INFINITY, None, 2, true),
    ] {
        let capture = bucket(&settings, 1);
        let (_, mut single) = record_sent_requests(|| {
            reduce(&VAKINT, &settings, &capture, &ReduceOptions::default()).unwrap()
        });
        let (_, mut pooled) = record_sent_requests(|| {
            run(
                &settings,
                &[("r", &capture)],
                pooled().with_max_rhs_per_call(1),
            )
            .unwrap()
        });
        assert!(!single.is_empty());
        single.sort();
        pooled.sort();
        assert_eq!(pooled, single);
    }
}

/// The library nodes of the `loops`-loop keys of `capture` (ascending).
fn nodes_of(capture: &LoweredCapture, loops: usize) -> Vec<usize> {
    use crate::rustred_evaluation::p_sweep::{owner_sectors, sector_node};
    let handle = VAKINT.p_library().unwrap();
    let library = &handle.library;
    let owners = owner_sectors(library);
    let mut nodes = BTreeSet::new();
    for group in capture.groups.values() {
        for (channel, folded) in &group.folded {
            if channel.loops != loops {
                continue;
            }
            for keys in folded.by_basis.values() {
                for (presentation, powers) in keys.keys() {
                    if let Some(node) = sector_node(library, &owners, *presentation, powers) {
                        nodes.insert(node);
                    }
                }
            }
        }
    }
    nodes.into_iter().collect()
}

/// N = 1 with a node map (the sweep `Always`, one two-loop node `Off`,
/// another `WhenRefused`, package-first rounds): channels with an Off part
/// beside swept parts; the member equals `reduce` byte for byte.
#[test]
fn one_member_with_a_node_map_equals_reduce_byte_for_byte() {
    let plain = settings();
    let capture = bucket(&plain, 3);
    let nodes = nodes_of(&capture, 2);
    eprintln!("VKPOOL1 two-loop nodes {nodes:?}");
    assert!(nodes.len() >= 2, "{nodes:?}");
    let mut mapped = swept(RustRedPSweepPolicy::Always, f64::INFINITY, None, 0, true);
    mapped.rustred_p_sweep.node_policy = BTreeMap::from([
        (nodes[0], RustRedPSweepPolicy::Off),
        (nodes[1], RustRedPSweepPolicy::WhenRefused),
    ]);
    let capture = bucket(&mapped, 3);
    crate::rustred_evaluation::p_sweep::take_off_first_merges();
    let result = run(&mapped, &[("mapped", &capture)], pooled()).unwrap();
    let merged = crate::rustred_evaluation::p_sweep::take_off_first_merges();
    assert!(merged > 0, "no channel merged an Off result before swept parts");
    eprintln!(
        "VKPOOL1 node map: calls {:?}",
        result
            .report
            .calls
            .iter()
            .map(|call| (call.loops, call.rhs.len(), call.route.clone()))
            .collect::<Vec<_>>()
    );
    assert!(!result.report.calls.is_empty(), "no Off request");
    assert_members_equal_singles(&mapped, &[("mapped", &capture)], &result);
}

/// Error attribution: a member whose own phase fails (its sweep above the
/// cost limit without a campaign directory) fails the pool as
/// `PoolError::Member` naming it; nothing is returned for the others.
#[test]
fn a_member_phase_error_names_its_member() {
    // Two-loop channels swept with a limit of 0 and no campaign directory: an
    // error, not a campaign; one-loop channels stay below the sweep's floor.
    let settings = swept(RustRedPSweepPolicy::Always, 0.0, None, 2, false);
    let one_loop_only = {
        let inputs = vec![(closure(2, "vkpattrb"), direct(BUBBLE, "dot(k(1),p(1))^2", 1))];
        let options = LowerOptions {
            remnant: RemnantPolicy::capture_only(),
            inputs: super::InputValidity::AllExact,
            ..LowerOptions::default()
        };
        lower(&VAKINT, &settings, StageInput::Direct(&inputs), &options)
            .unwrap()
            .0
    };
    let with_two_loops = bucket(&settings, 0);
    match run(
        &settings,
        &[("fine", &one_loop_only), ("failing", &with_two_loops)],
        pooled(),
    ) {
        Err(PoolError::Member { index, tag, error }) => {
            assert_eq!((index, tag.as_str()), (1, "failing"), "{error}");
        }
        other => panic!("expected a member error, got {other:?}"),
    }
}

/// V8: `plan_pool` gives the calls `reduce_pool` makes (right-hand sides by
/// tag, context and channel, with their input pairs, in order), the sweep
/// off and with a node map, from the coefficient fold alone; with a memory
/// model every call has its floor.
#[test]
fn plan_pool_gives_the_calls_of_reduce_pool() {
    use super::{PoolMemoryModel, PoolSlot, plan_pool};
    let plain = settings();
    let nodes = nodes_of(&bucket(&plain, 0), 2);
    let mut mapped = swept(RustRedPSweepPolicy::Always, f64::INFINITY, None, 0, true);
    mapped.rustred_p_sweep.node_policy = BTreeMap::from([
        (nodes[0], RustRedPSweepPolicy::Off),
        (nodes[1], RustRedPSweepPolicy::WhenRefused),
    ]);
    let model = PoolMemoryModel::new(1000, 10, 3, 1);
    let shape = |rhs: &[PoolSlot]| {
        rhs.iter()
            .map(|slot| {
                (
                    slot.tag.clone(),
                    slot.context.clone(),
                    slot.channel.clone(),
                    slot.input_pairs,
                )
            })
            .collect::<Vec<_>>()
    };
    for settings in [plain, mapped] {
        let captures: Vec<LoweredCapture> =
            (0..3).map(|variant| bucket(&settings, variant)).collect();
        let buckets: Vec<(&str, &LoweredCapture)> =
            ["a", "b", "c"].into_iter().zip(&captures).collect();
        let pool = pooled()
            .with_max_rhs_per_call(4)
            .with_memory_model(Some(model));
        let members: Vec<PoolMember<'_>> = buckets
            .iter()
            .map(|&(tag, capture)| PoolMember { tag, capture })
            .collect();
        let plan = plan_pool(&VAKINT, &settings, &members, &options(pool.clone())).unwrap();
        let result = run(&settings, &buckets, pool).unwrap();
        assert!(!plan.calls.is_empty());
        assert_eq!(
            plan.calls
                .iter()
                .map(|call| (call.loops, shape(&call.rhs)))
                .collect::<Vec<_>>(),
            result
                .report
                .calls
                .iter()
                .map(|call| (call.loops, shape(&call.rhs)))
                .collect::<Vec<_>>()
        );
        for call in &plan.calls {
            assert!(call.union_keys <= call.input_pairs);
            assert_eq!(
                call.resident_floor_bytes,
                Some(model.floor(call.rhs.len(), call.union_keys, call.input_pairs))
            );
        }
    }
}

/// The echo: a joint result whose inputs digest alone is wrong (its
/// position right) fails the call before any `route:vakint_p_pool` is
/// counted.
#[test]
fn a_wrong_inputs_digest_alone_fails_the_echo_before_any_count() {
    let settings = settings();
    let capture = bucket(&settings, 1);
    route_census::take();
    let outcome = with_joint_fault(JointFault::CorruptDigest, || {
        run(&settings, &[("d", &capture)], pooled())
    });
    let census = route_census::take();
    match outcome {
        Err(PoolError::Call { error, .. }) => {
            assert!(error.to_string().contains("inputs digest"), "{error}")
        }
        other => panic!("expected an echo failure, got {other:?}"),
    }
    assert!(!census.contains_key(Site::PoolJoint.key()), "{census:?}");
}

/// Two members with the same requests (one capture under two tags): each
/// right-hand side is reduced for each member (no de-duplication in
/// process), a call holds both copies, and both members equal their single.
#[test]
fn two_members_with_the_same_requests_each_get_their_own() {
    let settings = settings();
    let capture = bucket(&settings, 2);
    let buckets = [("first", &capture), ("second", &capture)];
    let result = run(&settings, &buckets, pooled()).unwrap();
    assert!(result.report.calls.iter().any(|call| {
        call.rhs.iter().any(|a| {
            call.rhs.iter().any(|b| {
                a.tag != b.tag && a.context == b.context && a.channel == b.channel
            })
        })
    }));
    let (first, _) = reduced(&result.members[0]);
    let (second, _) = reduced(&result.members[1]);
    assert_eq!(vks(first), vks(second));
    assert_members_equal_singles(&settings, &buckets, &result);
}

/// [`settings`] with the in-process memory bound `bound`.
fn bounded(bound: crate::RustRedPMemoryBound) -> VakintSettings {
    let mut settings = settings();
    settings.rustred_p_sweep.memory_bound = Some(bound);
    settings
}

/// The terms digest, route and guards of every right-hand side of a pool,
/// by (tag, context, channel).
#[allow(clippy::type_complexity)]
fn rhs_of(result: &PooledReduce) -> BTreeMap<(String, String, String), (String, PoolRhsGuards)> {
    result
        .members
        .iter()
        .flat_map(|outcome| reduced(outcome).1.pool.as_ref().unwrap().rhs.clone())
        .map(|rhs| {
            (
                (rhs.tag, rhs.context, rhs.channel),
                (rhs.terms_digest, rhs.guards),
            )
        })
        .collect()
}

/// BOUND: a key whose own reduction is above the memory bound (RustRed's
/// test trip: every chunk of a key or more reads as above it) fails its
/// call with a typed `PoolError::Call` naming the bound, on the joint route
/// and on the single one (never a member's error); stage d) alone returns
/// the typed vakint error.
#[test]
fn a_key_above_the_memory_bound_fails_its_call_typed() {
    let bound = crate::RustRedPMemoryBound::from_gib(4096.0).with_test_trip_above_keys(0);
    let settings = bounded(bound.clone());
    let captures: Vec<LoweredCapture> = (0..2).map(|variant| bucket(&settings, variant)).collect();
    let buckets = [("a", &captures[0]), ("b", &captures[1])];
    for (name, pool) in [
        ("joint", pooled()),
        ("single", pooled().with_max_rhs_per_call(1)),
    ] {
        match run(&settings, &buckets, pool) {
            Err(error @ PoolError::Call { .. }) => {
                let refusal = error.over_bound().expect("an over-bound stop");
                // The trip is simulated: the refusal names the key and the
                // bound; its measured memory is the real one (below the bound).
                assert_eq!(refusal.bound_bytes, bound.bytes, "{name}");
                assert!(!refusal.powers.is_empty(), "{name}: {refusal:?}");
                let PoolError::Call { rhs, members, .. } = &error else {
                    unreachable!()
                };
                assert!(!rhs.is_empty() && !members.is_empty(), "{name}");
            }
            other => panic!("{name}: expected an over-bound call, got {other:?}"),
        }
    }
    match reduce(&VAKINT, &settings, &captures[0], &ReduceOptions::default()) {
        Err(StageError::Vakint(VakintError::RustRedEvaluation(error))) => {
            let refusal = error.chunk_over_bound().expect("the typed refusal");
            assert_eq!(refusal.bound_bytes, bound.bytes);
        }
        other => panic!("expected the typed over-bound error, got {other:?}"),
    }
}

/// BOUND: with a bound no test reaches and one key per chunk, every
/// right-hand side has the terms of the unbounded pool (joint and single
/// calls); a result summed from several chunks says so in its guards
/// (`OwnChunkedSorted`), every call records its excess over the bound (none).
#[test]
fn a_bound_with_room_keeps_every_term() {
    let plain = settings();
    let room = bounded(crate::RustRedPMemoryBound::from_gib(4096.0).with_max_keys(1));
    let captures: Vec<LoweredCapture> = (0..2).map(|variant| bucket(&plain, variant)).collect();
    let buckets = [("a", &captures[0]), ("b", &captures[1])];
    for (name, pool) in [
        ("joint", pooled()),
        ("single", pooled().with_max_rhs_per_call(1)),
    ] {
        let reference = run(&plain, &buckets, pool.clone()).unwrap();
        let chunked = run(&room, &buckets, pool).unwrap();
        let (expected, got) = (rhs_of(&reference), rhs_of(&chunked));
        assert_eq!(
            expected.keys().collect::<Vec<_>>(),
            got.keys().collect::<Vec<_>>(),
            "{name}"
        );
        for (key, (terms, guards)) in &got {
            assert_eq!(terms, &expected[key].0, "{name}: {key:?}");
            assert_eq!(expected[key].1, PoolRhsGuards::Own, "{name}: {key:?}");
            assert!(
                matches!(guards, PoolRhsGuards::Own | PoolRhsGuards::OwnChunkedSorted),
                "{name}: {key:?} {guards:?}"
            );
        }
        assert!(
            got.values()
                .any(|(_, guards)| *guards == PoolRhsGuards::OwnChunkedSorted),
            "{name}: no right-hand side was split"
        );
        assert!(
            chunked
                .report
                .calls
                .iter()
                .all(|call| call.over_bound == Some(0)),
            "{name}"
        );
        assert!(
            reference
                .report
                .calls
                .iter()
                .all(|call| call.over_bound.is_none()),
            "{name}"
        );
    }
}

/// BOUND: a bound with isolation (each chunk in a forked child) is refused,
/// typed and before any plan or request, under vakint's own request
/// concurrency above one (4 in flight) where a concurrent plan is really
/// taken: stage d) of several requests, and the inline path of ONE closure
/// with several channels (`evaluate_direct_batch` reduces closure by
/// closure); and while a vakint monitor runs. The same bound in process runs
/// concurrently and keeps the terms. Cores: min(available, 4) where the
/// Symbolica licence gives at least two of them, otherwise ONE (without a
/// licence Symbolica refuses more threads, `InvalidNCores`). The concurrent
/// plan is asserted on two or more cores; on one core the plan arm is skipped
/// (said in the output). The refusals are asserted in every case: they depend
/// on the request concurrency only, not on the cores or the plan.
#[test]
fn isolation_is_refused_under_request_concurrency() {
    let available = std::thread::available_parallelism()
        .map_or(1, std::num::NonZeroUsize::get)
        .min(4);
    let licensed = symbolica::license::LicenseManager::max_threads(available) >= 2;
    let cores = if licensed { available } else { 1 };
    let concurrent = |isolate: bool| {
        let mut settings = bounded(
            crate::RustRedPMemoryBound::from_gib(4096.0)
                .with_max_keys(1)
                .with_isolation(isolate),
        );
        settings.n_cores = cores;
        settings.p_request_concurrency = PRequestConcurrency::in_flight(4);
        settings
    };
    let refused = |error: &VakintError| {
        matches!(
            error,
            VakintError::RustRedEvaluation(RustRedEvaluationError::PBoundIsolationRefused {
                max_in_flight: 4
            })
        )
    };
    let plan = |settings: &VakintSettings, requests: usize, arm: &str| {
        let planned =
            crate::rustred_evaluation::p_concurrency::request_plan(settings, requests).is_some();
        if cores >= 2 {
            assert!(planned, "a concurrent plan {arm}");
        } else {
            eprintln!(
                "VKPOOL1 {arm}: one core (available {available}, licensed {licensed}), the plan arm is skipped"
            );
        }
        eprintln!(
            "VKPOOL1 isolation refusal {arm}: cores {cores} of {available}, licensed {licensed}, plan taken {planned}"
        );
    };
    let forked = concurrent(true);
    let capture = bucket(&forked, 0);
    let requests: usize = capture
        .groups
        .values()
        .map(|group| group.folded.len())
        .sum();
    assert!(requests >= 2, "{requests}");
    plan(&forked, requests, "at stage d)");
    match reduce(&VAKINT, &forked, &capture, &ReduceOptions::default()) {
        Err(StageError::Vakint(error)) if refused(&error) => {}
        other => panic!("stage d): expected the isolation refusal, got {other:?}"),
    }
    // The inline path: ONE closure whose numerator gives several channels
    // (scale powers and a non-rational coefficient), counted on its lowering.
    let inline = vec![(
        closure(2, "vkpisoa"),
        direct(
            BUBBLE,
            "dot(k(1),p(1))^2+dot(k(1),k(1))+vkpisoc*dot(k(1),p(1))",
            1,
        ),
    )];
    let lowered = lower(
        &VAKINT,
        &forked,
        StageInput::Direct(&inline),
        &LowerOptions {
            remnant: RemnantPolicy::capture_only(),
            ..LowerOptions::default()
        },
    )
    .unwrap()
    .0;
    let channels: usize = lowered
        .groups
        .values()
        .map(|group| group.folded.len())
        .sum();
    assert!(channels >= 2, "one closure with {channels} channels");
    plan(&forked, channels, "inline");
    match crate::p_integral::MassiveClosure::evaluate_direct_batch(&VAKINT, &forked, &inline) {
        Err(error) if refused(&error) => {}
        other => panic!("inline: expected the isolation refusal, got {other:?}"),
    }
    // In process the same concurrency runs and keeps the terms.
    let (in_process, _) = reduce(
        &VAKINT,
        &concurrent(false),
        &capture,
        &ReduceOptions::default(),
    )
    .unwrap();
    let (plain, _) = reduce(&VAKINT, &settings(), &capture, &ReduceOptions::default()).unwrap();
    for (a, b) in in_process.entries().iter().zip(plain.entries()) {
        assert_eq!(a.channel.terms, b.channel.terms);
    }
    // While a vakint monitor runs: refused, also one request at a time.
    let alone = bounded(crate::RustRedPMemoryBound::from_gib(4096.0).with_isolation(true));
    let snapshot = tempfile::tempdir().unwrap();
    let options = crate::RustRedMonitorOptions {
        progress_snapshot: Some(snapshot.path().join("snapshot.json")),
        ..Default::default()
    };
    let monitored = crate::RustRedMonitorScope::run(&options, |_| {
        reduce(&VAKINT, &alone, &capture, &ReduceOptions::default())
    });
    match monitored {
        Err(StageError::Vakint(VakintError::RustRedEvaluation(
            RustRedEvaluationError::PBoundIsolationUnderMonitor,
        ))) => {}
        other => panic!("monitored: expected the refusal, got {other:?}"),
    }
}

/// BOUND follow-up: vakint's own bounded calls and their split results are
/// census sites (`route:vakint_p_bounded_call`, `route:vakint_p_bounded_split`),
/// counted for a pool and for stage d) alone: none without a bound; with one
/// key per chunk, at least one call per pool call and at least one split
/// result per right-hand side whose guards say it was split; with the
/// default key cap (a call within the caps is one chunk), calls and no split.
/// Each site is the one its assertions see: they fail with it removed.
#[test]
fn bounded_calls_and_their_splits_are_counted() {
    let plain = settings();
    let captures: Vec<LoweredCapture> = (0..2).map(|variant| bucket(&plain, variant)).collect();
    let check = || {
        let buckets = [("a", &captures[0]), ("b", &captures[1])];
        // (pool calls, pool splits, split right-hand sides, pool calls
        // recorded, stage d) calls, stage d) splits)
        let counted = |settings: &VakintSettings| {
            route_census::take();
            let pool = run(settings, &buckets, pooled()).unwrap();
            let in_pool = route_census::take();
            reduce(&VAKINT, settings, &captures[0], &ReduceOptions::default()).unwrap();
            let in_reduce = route_census::take();
            let site = |counts: &BTreeMap<&'static str, u64>, site: Site| {
                counts.get(site.key()).copied().unwrap_or(0)
            };
            let split_rhs = rhs_of(&pool)
                .values()
                .filter(|(_, guards)| *guards == PoolRhsGuards::OwnChunkedSorted)
                .count() as u64;
            (
                site(&in_pool, Site::BoundedCall),
                site(&in_pool, Site::BoundedSplit),
                split_rhs,
                pool.report.calls.len() as u64,
                site(&in_reduce, Site::BoundedCall),
                site(&in_reduce, Site::BoundedSplit),
            )
        };
        let (calls, splits, split_rhs, _, reduce_calls, reduce_splits) = counted(&plain);
        assert_eq!(
            (calls, splits, split_rhs, reduce_calls, reduce_splits),
            (0, 0, 0, 0, 0)
        );
        let one_key = bounded(crate::RustRedPMemoryBound::from_gib(4096.0).with_max_keys(1));
        let (calls, splits, split_rhs, recorded, reduce_calls, reduce_splits) = counted(&one_key);
        eprintln!(
            "VKPOOL1 one key per chunk: pool {calls} bounded calls ({recorded} recorded), {splits} split results \
             ({split_rhs} split right-hand sides); stage d) {reduce_calls} calls, {reduce_splits} split results"
        );
        assert!(calls >= recorded && recorded > 0);
        assert!(split_rhs > 0 && splits >= split_rhs);
        assert!(reduce_calls > 0 && reduce_splits > 0);
        let default_cap = bounded(crate::RustRedPMemoryBound::from_gib(4096.0));
        let (calls, splits, split_rhs, recorded, reduce_calls, reduce_splits) =
            counted(&default_cap);
        eprintln!(
            "VKPOOL1 default key cap: pool {calls} bounded calls ({recorded} recorded), {splits} split results; \
             stage d) {reduce_calls} calls, {reduce_splits} split results"
        );
        assert!(calls >= recorded && recorded > 0 && reduce_calls > 0);
        assert_eq!((splits, split_rhs, reduce_splits), (0, 0, 0));
    };
    check();
    for site in [Site::BoundedCall, Site::BoundedSplit] {
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            route_census::with_site_removed(site, check)
        }));
        route_census::take();
        assert!(
            outcome.is_err(),
            "{site:?}: the test passes with the site removed"
        );
    }
}

/// BOUND follow-up: a hook registered with `register_memory_release_hook` is
/// the one RustRed calls between the in-process chunks of a bounded request,
/// and vakint's own registration (at the first bounded request) does not
/// replace it. The test's hook forwards to vakint's own choice where it has
/// one (mimalloc's collect), so other tests of the process see no change.
#[test]
fn a_registered_release_hook_runs_between_chunks() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    static CALLS: AtomicUsize = AtomicUsize::new(0);
    fn hook() {
        CALLS.fetch_add(1, Ordering::SeqCst);
        #[cfg(all(feature = "mimalloc", not(feature = "external-global-allocator")))]
        crate::mimalloc_collect();
    }
    crate::register_memory_release_hook(hook);
    let capture = bucket(&settings(), 0);
    let before = CALLS.load(Ordering::SeqCst);
    let one_key = bounded(crate::RustRedPMemoryBound::from_gib(4096.0).with_max_keys(1));
    reduce(&VAKINT, &one_key, &capture, &ReduceOptions::default()).unwrap();
    let calls = CALLS.load(Ordering::SeqCst) - before;
    eprintln!("VKPOOL1 release hook: {calls} calls in one bounded stage d)");
    assert!(calls > 0);
}
