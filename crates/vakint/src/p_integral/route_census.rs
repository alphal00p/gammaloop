//! One strict switch and per-thread route counters for the p-integral paths
//! (skeleton mode: "no fallbacks").
//!
//! Every place of the p-integral pipeline where an attempted route declines
//! and another route would take the term over is a *fallback site*. Each site
//! calls [`fallback`]: it is counted, and inside a strict scope it returns a
//! [`VakintError::StrictFallback`] naming the site and the reason of the
//! decline instead of letting the other route run. Two other kinds of site are
//! only counted, never refused:
//!
//! * `route:` a classification made before any attempt (e.g. "this pattern
//!   carries an analytic weight, so it takes the analytic path") or the
//!   denominator of a fallback site (the term took the first route);
//! * `widen:` a numeric widening that cannot change a value (a machine-integer
//!   read that overflowed and is redone over exact rationals).
//!
//! **One documented exception: the one-by-one route of a pooled stage d).**
//! `route:vakint_p_pool_one_by_one` and `route:vakint_p_batch_one_by_one`
//! count a retry after an attempt, which the rule above makes a fallback
//! site: a joint call of several right-hand sides that RustRed declines with a
//! typed reason (its reported joint call, no internal retry) is redone one
//! right-hand side at a time, each with exactly the request `stages::reduce`
//! sends for it alone. They are `route:` sites by design, and strict accepts
//! them: the retry is exact (the single request), visible (counted per
//! right-hand side, the reason in the pool report or the runner's
//! statistics) and never hides an error (any failure other than the typed
//! decline fails the call). The pool option `JointDecline::Fail` counts the
//! same event at the fallback site `fallback:vakint_p_pool_joint` instead.
//!
//! **Strict.** [`strict`] is true inside [`in_strict_scope`] /
//! [`StrictScope::enter`] on the calling thread, or everywhere when the
//! environment variable `VAKINT_STRICT=1` ([`STRICT_ENV`]) is set (read once
//! per process). The older `VAKINT_P_DIRECT_STRICT=1` and
//! [`crate::p_integral::BoundaryOptions::strict`] keep their old, narrower
//! meaning (the boundary's pattern declines only, with their old error).
//! The scope is per thread and restored when it is left, also by unwinding;
//! vakint's own worker threads (`rustred_evaluation::map_ordered`)
//! inherit it and hand their counts back to the caller's thread.
//!
//! **Counters.** Always on (one thread-local add per event), independent of
//! strict. [`take`] returns the non-zero counts of the calling thread and
//! resets them; [`reset`] only resets; [`snapshot`] only reads. [`SITES`]
//! lists every key with its meaning.
use std::{cell::Cell, collections::BTreeMap, marker::PhantomData};

use crate::VakintError;

macro_rules! sites {
    ($($variant:ident => $key:literal, $meaning:literal;)*) => {
        /// A counted site of the p-integral pipeline ([`SITES`]).
        #[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub enum Site {
            $($variant,)*
        }

        /// Every counter key (`fallback:`, `route:` or `widen:` prefix) and
        /// what it counts.
        pub const SITES: &[(&str, &str)] = &[$(($key, $meaning),)*];

        const ALL: &[Site] = &[$(Site::$variant,)*];

        impl Site {
            /// The counter key of this site.
            pub const fn key(self) -> &'static str {
                match self {
                    $(Site::$variant => $key,)*
                }
            }
        }
    };
}

sites! {
    DirectClosureDeclined => "fallback:vakint_direct_closure_declined",
        "MassiveClosure::evaluate_direct_batch: the direct reader declined a closure (the reason names the step); the other route evaluates numerator*topo expanded through MassiveClosure::evaluate_batch";
    LoweringLegacy => "fallback:vakint_lowering_legacy",
        "MassiveClosure::evaluate_direct_batch with VAKINT_LOWERING=legacy: the batch goes to the expanded ordinary path without trying the direct reader";
    DirectSumDeclined => "fallback:vakint_direct_sum_declined",
        "MassiveClosure::evaluate_direct_sum(_modes): a closure the direct reader declines (the reason names the step) is evaluated alone on the expanded ordinary path";
    BoundaryPatternDeclined => "fallback:vakint_boundary_pattern_declined",
        "RemainderBoundary: the direct reader declined a pattern without an analytic weight; the other route expands that pattern's numerator on the ordinary path";
    RequestDeclined => "fallback:vakint_request_declined",
        "fold_request: the direct reader declined a plain p-integral request (e.g. a negative line power); the other route is the ordinary split, lowering and fold";
    RequestDirectOff => "fallback:vakint_request_direct_off",
        "fold_request with VAKINT_P_DIRECT_REQUESTS=off: the request goes to the ordinary split without trying the direct reader";
    PartsExpanded => "fallback:vakint_parts_expanded",
        "parts::numerator_parts: the grouped split is not admitted (or swallowed an error); the other route expands the whole numerator";
    SeriesGeneric => "fallback:vakint_series_generic",
        "laurent::monomial_term: the exact RationalSeries declined (syntax or size caps); the other route is Symbolica's generic series/valuation";
    RustRedOutsideCertified => "fallback:vakint_rustred_outside_certified",
        "a RustRed p reduction reached keys outside the certified sets (counted per distinct key of one RustRed call): RustRed's own outside-set rules and recipes took them";
    VacuumAliasLacksData => "fallback:vakint_vacuum_alias_lacks_data",
        "MasterCatalog::finalize (vacuum RustRed): the alias pass (authenticated basis aliases) lacks master data, and the direct pass's value would be used";
    MasterTransportSkipped => "fallback:vakint_master_transport_skipped",
        "five_loop master transport (transport_rustred_master_term, transport_four_loop_master): a non-resource error is swallowed and the term left to the ordinary matcher";
    ConstantDefinitionLegacy => "fallback:vakint_constant_definition_legacy",
        "MasterCatalog::constant_definition: the definition of a finite constant without a recorded symbolic definition is the one rebuilt from legacy metadata at data load (counted, and refused under strict, when the definition is asked for)";
    PoolJointDeclined => "fallback:vakint_p_pool_joint",
        "stages::reduce_pool with JointDecline::Fail (not the default): a joint call RustRed declined with a typed reason, counted once per right-hand side of that call; refused under strict, otherwise the call fails (PoolError::Call)";
    BoundaryPatternDirect => "route:vakint_boundary_pattern_direct",
        "RemainderBoundary: a pattern lowered by the direct reader (the denominator of the boundary sites)";
    StagedZeroCoefficientPattern => "route:vakint_staged_zero_coefficient_pattern",
        "lower_factorized_closure_staged_linear: a boundary pattern every coefficient of which (C_j times the term's) is exactly 0 after D -> 4 - 2eps, dropped before lowering (counted per pattern: the immediate linear entry lowers it as 0 * S_j, one route:vakint_boundary_pattern_direct more)";
    StagedExactZeroPattern => "route:vakint_staged_exact_zero_pattern",
        "the staged closure entry: a loop-free pattern whose input assembles to exactly 0 in a record with a truncated certificate, dropped (F21; its omitted tail is covered by the record's declared bound a - L, owners' static rule)";
    BoundaryAnalyticWeight => "route:vakint_boundary_analytic_weight",
        "RemainderBoundary: a pattern with an analytic weight (an ep(..) marker or an eps-dependent momentum power) evaluated on the analytic raised-cut path";
    BoundaryLoopFree => "route:vakint_boundary_loop_free",
        "RemainderBoundary::evaluate: a loop-free pattern (a one-loop remainder cut at its closing line) closed exactly (MassiveClosure::evaluate_loop_free); it has no key plan, so the direct reader's lowering does not apply";
    DirectClosure => "route:vakint_direct_closure",
        "MassiveClosure::evaluate_direct_batch: a closure evaluated by the direct reader";
    DirectClosureAnalytic => "route:vakint_direct_closure_analytic",
        "MassiveClosure::evaluate_direct_batch / evaluate_direct_sum(_modes): a closure with an analytic weight (an ep(..) marker or an eps-dependent momentum power) evaluated on the analytic raised-cut path (MassiveClosure::evaluate_raised_direct), as RemainderBoundary does; strict classifies it before any attempt of the direct reader";
    DirectSumDirect => "route:vakint_direct_sum_direct",
        "MassiveClosure::evaluate_direct_sum(_modes): a closure lowered by the direct reader (the denominator of fallback:vakint_direct_sum_declined)";
    ChannelReplay => "route:vakint_channel_replay",
        "reduce_folded_channels with VAKINT_P_CHANNEL_REPLAY=1, not strict: a group of channels reduced together by RustRed's channel replay (RustRed's own retry with one reduction per channel, on a failed zero check, cannot be observed from vakint)";
    ChannelReplayOffStrict => "route:vakint_channel_replay_off_strict",
        "reduce_folded_channels with VAKINT_P_CHANNEL_REPLAY=1 under strict: a group of channels the replay would have reduced together, reduced one channel at a time instead (the route of RustRed's replay retry, taken directly)";
    ChannelResumed => "route:vakint_channel_resumed",
        "reduce_folded_channels with checkpoints: a channel value taken from a level-1 checkpoint (not reduced in this call, so its RustRed route is not checked here)";
    RequestDirect => "route:vakint_request_direct",
        "fold_request: a plain request lowered by the direct reader (memo hits are not counted)";
    RaisedCut => "route:vakint_raised_cut",
        "MassiveClosure::raised_cut: a cut with an analytic weight evaluated as an integer-family reduction with a raised scale (classified by its marker before any other route)";
    RadialAnalytic => "route:vakint_radial_analytic",
        "MassiveClosure::analytic_radial_terms: a value with an analytic power of the closing square (classified by its marker before the integer-power reading)";
    FinalizeFactored => "route:vakint_finalize_factored",
        "MassiveClosure::finalize_with_catalogue: a value with a spectator (no epsilon tag, no residual, master mode not Retain) whose spectator has the form of the factored domain (laurent::Spectator::admits: no Gamma or exp, denominators a polynomial in epsilon times a monomial in epsilon-free symbols and calls, an overall phase), decided before any expansion: masters and spectator expanded apart; a decline there is an error naming the request";
    FinalizeJoint => "route:vakint_finalize_joint",
        "MassiveClosure::finalize_with_catalogue: a value with a spectator outside the factored domain by its form (a symbolic sum in a denominator, an exponential), decided before any expansion: the product expanded jointly (lane vsr-d: before, every value with a spectator tried the factored route first and fell back, fallback:vakint_finalize_joint_expansion)";
    PoolJoint => "route:vakint_p_pool",
        "stages::reduce_pool (in process): a right-hand side (one member's Off request of one context and channel) reduced in a joint call of two or more right-hand sides (RustRed's reported joint call, per-input guards); counted once per right-hand side, credited to its member";
    PoolSingle => "route:vakint_p_pool_single",
        "stages::reduce_pool (in process): a right-hand side reduced in a call of its own (the only right-hand side of its call, or below the pool's loop floor): exactly the request stages::reduce sends; counted once per right-hand side, credited to its member";
    PoolOneByOne => "route:vakint_p_pool_one_by_one",
        "stages::reduce_pool (in process), JointDecline::OneByOne (the default): a right-hand side of a joint call RustRed declined with a typed reason, reduced alone with the request stages::reduce sends (accepted under strict: the module's documented exception); counted once per right-hand side, credited to its member";
    PBatchJoint => "route:vakint_p_batch",
        "route (B), round 2: a consumed right-hand side of the bucket's PBatch contribution whose runner route (stats.json) is Joint (reduced in a joint call); counted once per consumed right-hand side, credited to the consuming bucket";
    PBatchSingle => "route:vakint_p_batch_single",
        "route (B), round 2: a consumed right-hand side whose runner route (stats.json) is Alone (planned in a call of its own); counted once per consumed right-hand side, credited to the consuming bucket";
    PBatchOneByOne => "route:vakint_p_batch_one_by_one",
        "route (B), round 2: a consumed right-hand side whose runner route (stats.json) is OneByOne (reduced alone after its joint call was declined or failed; the module's documented exception); counted once per consumed right-hand side, credited to the consuming bucket. A spool hit, a de-duplicated or a copied entry reports its entry's original route";
    ZeroSectorDropped => "route:vakint_p_zero_sector_dropped",
        "stage d) with RustRedPSweepSettings::zero_sector_drop on (off by default): an input key whose sector the library's census gives the fate Zero, dropped before any RustRed call (a key without a census entry is kept); counted once per dropped key";
    BoundedCall => "route:vakint_p_bounded_call",
        "BOUND (RustRedPSweepSettings::memory_bound set; never counted without it): a RustRed call of vakint's own made as RustRed's chunked call under the bound (one request: reduce_chunked; the channels of one call: reduce_channels_chunked; a pool's joint call: try_reduce_channels_chunked, a typed decline included); counted once per call that returned, whatever its chunks (in this process or forked). Route (B)'s calls are the runner's: its split results are recorded in its stats.json and the bucket's share (PBatchShareRhs split / cut), not here";
    BoundedSplit => "route:vakint_p_bounded_split",
        "BOUND: a result of a bounded call that is a sum of several chunks (RustRed's PChunkReport::split: positions of the call's channels, 0 for a request). Its terms are those of the unsplit call, exactly; its nonzero conditions are the union of its chunks' (a superset of the unsplit call's, sorted), so it holds where all of them are nonzero. A route, not a fallback, and accepted under strict: the chunks are the bound the caller set, no term changes (a chunk the bound stopped is halved and redone inside RustRed, exactly), and a key that alone exceeds the bound fails the call (typed). Counted once per split result";
    ReadI128ToRational => "widen:vakint_read_i128_to_rational",
        "p_lowering: the machine-integer (i128) numerator read overflowed or met a non-integer, and the same numerator was read over exact rationals";
    SlotsIntegerToRational => "widen:vakint_slots_integer_to_rational",
        "p_lowering: a bucket's machine-integer slot substitution was not possible, and it was substituted over exact rationals";
    SplitNumericToAtom => "widen:vakint_split_numeric_to_atom",
        "parts: the machine-rational loop polynomial of a split overflowed or met unsupported input, and the same polynomial was formed over Symbolica atoms";
}

const COUNT: usize = ALL.len();

thread_local! {
    static STRICT: Cell<bool> = const { Cell::new(false) };
    static COUNTS: [Cell<u64>; COUNT] = const { [const { Cell::new(0) }; COUNT] };
}

/// The environment variable that makes every thread of the process strict
/// (the value `1`). Not `VAKINT_P_DIRECT_STRICT`, which keeps its old meaning
/// ([`crate::p_integral::BoundaryOptions::strict`]).
pub const STRICT_ENV: &str = "VAKINT_STRICT";

/// Whether a value of [`STRICT_ENV`] asks for strict mode (the value `1`).
fn strict_from_env(value: Option<&std::ffi::OsStr>) -> bool {
    value.is_some_and(|value| value == "1")
}

/// [`STRICT_ENV`], read once per process.
fn strict_environment() -> bool {
    static STRICT_ENVIRONMENT: std::sync::LazyLock<bool> =
        std::sync::LazyLock::new(|| strict_from_env(std::env::var_os(STRICT_ENV).as_deref()));
    *STRICT_ENVIRONMENT
}

/// Whether the calling thread is strict: inside a strict scope, or
/// `VAKINT_STRICT=1` in the environment ([`STRICT_ENV`]).
pub fn strict() -> bool {
    STRICT.with(Cell::get) || strict_environment()
}

/// Whether the calling thread is inside a strict scope (the environment
/// variable not considered).
pub fn in_scope() -> bool {
    STRICT.with(Cell::get)
}

/// A strict scope on the calling thread, left when the guard is dropped
/// (also by unwinding); the previous state is restored, so scopes nest. Not
/// `Send`: the scope belongs to the thread that entered it.
#[must_use = "the strict scope ends when the guard is dropped"]
pub struct StrictScope {
    previous: bool,
    _thread: PhantomData<*const ()>,
}

impl StrictScope {
    /// Enter strict mode on the calling thread until the guard is dropped.
    pub fn enter() -> Self {
        Self::set(true)
    }

    /// Set the calling thread's strict flag to `strict` until the guard is
    /// dropped (`false` lifts an enclosing scope; the environment variable
    /// still applies).
    pub fn set(strict: bool) -> Self {
        Self {
            previous: STRICT.with(|flag| flag.replace(strict)),
            _thread: PhantomData,
        }
    }
}

impl Drop for StrictScope {
    fn drop(&mut self) {
        STRICT.with(|flag| flag.set(self.previous));
    }
}

/// Run `f` in a strict scope on the calling thread (restored afterwards, also
/// when `f` unwinds).
pub fn in_strict_scope<T>(f: impl FnOnce() -> T) -> T {
    let _scope = StrictScope::enter();
    f()
}

fn add(site: Site, n: u64) {
    #[cfg(test)]
    if removed(site) {
        return;
    }
    let _ = COUNTS.try_with(|counts| {
        let cell = &counts[site as usize];
        cell.set(cell.get().wrapping_add(n));
    });
}

/// The non-zero counts of the calling thread, without resetting them.
pub fn snapshot() -> BTreeMap<&'static str, u64> {
    COUNTS.with(|counts| {
        ALL.iter()
            .zip(counts)
            .filter(|(_, count)| count.get() != 0)
            .map(|(site, count)| (site.key(), count.get()))
            .collect()
    })
}

/// The non-zero counts of the calling thread since the last [`take`] or
/// [`reset`]; the counts are reset.
pub fn take() -> BTreeMap<&'static str, u64> {
    COUNTS.with(|counts| {
        ALL.iter()
            .zip(counts)
            .filter_map(|(site, count)| {
                let n = count.replace(0);
                (n != 0).then(|| (site.key(), n))
            })
            .collect()
    })
}

/// Reset the counts of the calling thread.
pub fn reset() {
    COUNTS.with(|counts| counts.iter().for_each(|count| count.set(0)));
}

/// A classification or a first-route outcome: counted only.
pub(crate) fn route(site: Site) {
    add(site, 1);
}

/// [`route`] of `n` events (nothing for `n = 0`).
pub(crate) fn route_n(site: Site, n: u64) {
    if n != 0 {
        add(site, n);
    }
}

/// A numeric widening that cannot change a value: counted only.
pub(crate) fn widen(site: Site) {
    add(site, 1);
}

/// A fallback event counted where it cannot be refused (the caller has made
/// sure it is not strict there, or refuses it elsewhere).
pub(crate) fn count(site: Site) {
    add(site, 1);
}

/// An attempted route declined and `site` would take another route: counted
/// (`n` events); when strict, the error naming the site and `reason`.
pub(crate) fn fallback_n(
    site: Site,
    n: u64,
    reason: impl FnOnce() -> String,
) -> Result<(), VakintError> {
    #[cfg(test)]
    if removed(site) {
        return Ok(());
    }
    add(site, n);
    if strict() {
        return Err(VakintError::StrictFallback {
            site: site.key(),
            reason: reason(),
        });
    }
    Ok(())
}

/// [`fallback_n`] of one event.
pub(crate) fn fallback(site: Site, reason: impl FnOnce() -> String) -> Result<(), VakintError> {
    fallback_n(site, 1, reason)
}

/// The strict flag of a thread, carried to a worker thread that does part of
/// its work ([`Inherited::run`]); the worker's counts go back to the caller
/// ([`merge`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Inherited {
    strict: bool,
}

/// Counts of one worker, merged into the caller's thread by [`merge`].
pub(crate) type Counts = [u64; COUNT];

impl Inherited {
    /// The calling thread's strict scope (not the environment variable,
    /// which every thread reads itself).
    pub(crate) fn capture() -> Self {
        Self { strict: in_scope() }
    }

    /// Run `f` on this (worker) thread with the captured strict flag; the
    /// counts `f` adds are returned, and the thread's own counts are left as
    /// they were.
    pub(crate) fn run<R>(self, f: impl FnOnce() -> R) -> (R, Counts) {
        let before = COUNTS.with(|counts| {
            let mut before = [0; COUNT];
            for (slot, count) in before.iter_mut().zip(counts) {
                *slot = count.replace(0);
            }
            before
        });
        struct Restore(Counts);
        impl Drop for Restore {
            fn drop(&mut self) {
                COUNTS.with(|counts| {
                    for (count, before) in counts.iter().zip(self.0) {
                        count.set(count.get().wrapping_add(before));
                    }
                });
            }
        }
        let restore = Restore(before);
        let value = {
            let _scope = StrictScope::set(self.strict);
            f()
        };
        let added = COUNTS.with(|counts| {
            let mut added = [0; COUNT];
            for (slot, count) in added.iter_mut().zip(counts) {
                *slot = count.replace(0);
            }
            added
        });
        drop(restore);
        (value, added)
    }
}

/// Add a worker's counts to the calling thread's.
pub(crate) fn merge(counts: &Counts) {
    for (site, n) in ALL.iter().zip(counts) {
        if *n != 0 {
            add(*site, *n);
        }
    }
}

#[cfg(test)]
thread_local! {
    /// Tests only: the site whose calls act as if they were deleted from the
    /// sources ([`with_site_removed`]).
    static REMOVED: Cell<Option<Site>> = const { Cell::new(None) };
}

#[cfg(test)]
fn removed(site: Site) -> bool {
    REMOVED.try_with(Cell::get).ok().flatten() == Some(site)
}

/// Tests only: run `f` on the calling thread as if every call of `site`
/// ([`fallback`], [`route`], [`widen`], [`count`]) were deleted from the
/// sources: nothing is counted and nothing refused there. A site test run in
/// it must fail (the red run of that one site).
#[cfg(test)]
pub(crate) fn with_site_removed<R>(site: Site, f: impl FnOnce() -> R) -> R {
    struct Restore(Option<Site>);
    impl Drop for Restore {
        fn drop(&mut self) {
            REMOVED.with(|removed| removed.set(self.0));
        }
    }
    let _restore = Restore(REMOVED.with(|removed| removed.replace(Some(site))));
    f()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keys_are_unique_and_prefixed() {
        let mut keys = std::collections::BTreeSet::new();
        for (index, (key, meaning)) in SITES.iter().enumerate() {
            assert_eq!(ALL[index].key(), *key);
            assert!(keys.insert(*key), "{key} twice");
            assert!(
                ["fallback:vakint_", "route:vakint_", "widen:vakint_"]
                    .iter()
                    .any(|prefix| key.starts_with(prefix)),
                "{key}"
            );
            assert!(!meaning.is_empty());
        }
    }

    #[test]
    fn fallback_counts_outside_and_refuses_inside_the_strict_scope() {
        std::thread::spawn(|| {
            // A fresh thread: the environment variable may be set by the
            // caller of the test binary; this test needs it unset.
            if strict_environment() {
                return;
            }
            assert!(take().is_empty());
            fallback(Site::PartsExpanded, || {
                unreachable!("no reason outside strict")
            })
            .unwrap();
            route(Site::RaisedCut);
            widen(Site::ReadI128ToRational);
            assert!(!strict());
            let error = in_strict_scope(|| {
                assert!(strict());
                fallback(Site::PartsExpanded, || "the reason".into())
            })
            .unwrap_err();
            assert!(!strict());
            let text = error.to_string();
            assert!(text.contains("fallback:vakint_parts_expanded"), "{text}");
            assert!(text.contains("the reason"), "{text}");
            assert!(matches!(
                error,
                VakintError::StrictFallback {
                    site: "fallback:vakint_parts_expanded",
                    ..
                }
            ));
            assert_eq!(
                snapshot(),
                BTreeMap::from([
                    ("fallback:vakint_parts_expanded", 2),
                    ("route:vakint_raised_cut", 1),
                    ("widen:vakint_read_i128_to_rational", 1),
                ])
            );
            assert_eq!(take().len(), 3);
            assert!(take().is_empty());
            route(Site::DirectClosure);
            reset();
            assert!(snapshot().is_empty());
        })
        .join()
        .unwrap();
    }

    #[test]
    fn the_scope_is_restored_on_unwinding_nests_and_stays_on_its_thread() {
        std::thread::spawn(|| {
            assert!(!in_scope());
            let unwound = std::panic::catch_unwind(|| {
                in_strict_scope(|| {
                    assert!(in_scope());
                    panic!("inside the scope");
                })
            });
            assert!(unwound.is_err());
            assert!(!in_scope(), "the scope leaked past an unwind");
            in_strict_scope(|| {
                {
                    let _lifted = StrictScope::set(false);
                    assert!(!in_scope());
                    in_strict_scope(|| assert!(in_scope()));
                    assert!(!in_scope());
                }
                assert!(in_scope());
                // Another thread does not see this scope, nor its counts.
                route(Site::RequestDirect);
                std::thread::spawn(|| {
                    assert!(!in_scope());
                    assert!(snapshot().is_empty());
                })
                .join()
                .unwrap();
            });
            assert!(!in_scope());
            assert_eq!(take(), BTreeMap::from([("route:vakint_request_direct", 1)]));
        })
        .join()
        .unwrap();
    }

    #[test]
    fn inherited_scopes_carry_the_flag_and_return_the_counts() {
        std::thread::spawn(|| {
            route(Site::RaisedCut);
            let inherited = in_strict_scope(Inherited::capture);
            let ((), counts) = std::thread::spawn(move || {
                route(Site::DirectClosure); // the worker's own, kept
                let result = inherited.run(|| {
                    assert!(in_scope());
                    route(Site::RadialAnalytic);
                    route(Site::RadialAnalytic);
                });
                assert!(!in_scope());
                assert_eq!(take(), BTreeMap::from([("route:vakint_direct_closure", 1)]));
                result
            })
            .join()
            .unwrap();
            merge(&counts);
            assert_eq!(
                take(),
                BTreeMap::from([
                    ("route:vakint_radial_analytic", 2),
                    ("route:vakint_raised_cut", 1)
                ])
            );
        })
        .join()
        .unwrap();
    }

    #[test]
    fn the_environment_value_one_means_strict() {
        assert!(strict_from_env(Some("1".as_ref())));
        for value in ["0", "", "true", "yes", "11"] {
            assert!(!strict_from_env(Some(value.as_ref())), "{value}");
        }
        assert!(!strict_from_env(None));
    }
}

#[cfg(test)]
#[path = "route_census_tests.rs"]
mod site_tests;
