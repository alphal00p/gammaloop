//! Skeleton-mode strictness and the per-thread fallback census
//! (beta results/skeleton-mode, orchestrator instruction "no fallbacks").
//!
//! Inside [`in_strict_scope`] every site that would take an alternative
//! route after a decline, a non-admission, a size or memory threshold or a
//! caught error calls [`fallback`], which returns a hard error naming the
//! site; outside the scope it only counts. Sites whose route is fixed by the
//! kind of term (not a fallback) call [`route`], which only counts. The
//! counts of the current thread are read and reset with [`take_census`]
//! (beta stores them per graph next to the performance rows).
//!
//! The implementation lives in `idenso::strict`, so that idenso,
//! feynkit-graph and gammalooprs (and vakint, when it adopts it) share one
//! flag and one census per thread.
//!
//! vakint keeps its own per-thread strict flag and counters
//! (`vakint::p_integral::route_census`, lane vakint-single-route):
//! [`in_strict_scope`] enters both scopes and [`take_census`] merges vakint's
//! `fallback:vakint_*`, `route:vakint_*` and `widen:vakint_*` counts into
//! this census. `GAMMALOOP_VAKINT_STRICT=count` keeps vakint out of the
//! strict scope (its counts are still merged), for diagnosis only.
pub use idenso::strict::{fallback, replay, route, strict};

/// Run `f` with skeleton-mode strictness on this thread (restored on
/// unwind), in idenso's scope and in vakint's.
pub fn in_strict_scope<T>(f: impl FnOnce() -> T) -> T {
    idenso::strict::in_strict_scope(|| {
        if std::env::var("GAMMALOOP_VAKINT_STRICT").as_deref() == Ok("count") {
            f()
        } else {
            vakint::p_integral::route_census::in_strict_scope(f)
        }
    })
}

/// The counts of this thread since the last call, then reset: idenso's
/// census and vakint's route census, summed over owners (see
/// [`take_census_by_owner`]; vakint's reduce-call pseudo-key is not in this sum).
pub fn take_census() -> std::collections::BTreeMap<String, u64> {
    let mut census = std::collections::BTreeMap::new();
    for (_, keys) in take_census_by_owner() {
        for (key, count) in keys {
            if key != REDUCE_CALLS {
                *census.entry(key).or_default() += count;
            }
        }
    }
    census
}

/// The owner of census events (terminal sink r7, review 8 finding 7): who
/// caused a census event on this thread. [`Owner::Root`] is the default (the
/// evaluation's own work); the others are scopes entered with [`with_owner`]:
/// a counterterm-cache fill (a UV child Δ, [`Owner::Child`]; an insertion,
/// [`Owner::Insertion`]), an IR quotient counterterm ([`Owner::Quotient`]),
/// and a terminal capture call of the sink ([`Owner::Capture`]: the H6
/// lowering, the H8a flush). Nested scopes own their events (innermost wins).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Owner {
    Root,
    Child,
    Insertion,
    Quotient,
    Capture,
    /// The soft-side coefficients C_j of the linear IR form (lane irlin),
    /// computed immediately by design inside vakint's linear entries on both
    /// legs; how often vakint asks for a structure differs between the
    /// immediate and the staged entry, so these counts are not compared.
    Soft,
    /// A capture call whose outcome is not known yet (reassigned to
    /// `Capture` or `Aborted` by [`reassign`]).
    Pending,
    /// A capture call that stopped before capturing anything (an IR hard
    /// term with a non-scalar C_j): its work was done, then the term was
    /// evaluated immediately.
    Aborted,
    /// A claimed root's terminal work that is NOT deferred (a declined
    /// record on today's path, an IR outer integral): evaluated immediately
    /// on the sink leg, by the root on the plain leg.
    Immediate,
}

impl Owner {
    pub fn as_str(self) -> &'static str {
        match self {
            Owner::Root => "root",
            Owner::Child => "child",
            Owner::Insertion => "insertion",
            Owner::Quotient => "quotient",
            Owner::Capture => "capture",
            Owner::Soft => "soft",
            Owner::Pending => "pending",
            Owner::Aborted => "aborted",
            Owner::Immediate => "immediate",
        }
    }
}

/// The pseudo-key of vakint's reduce-call counter in the owned census
/// (`vakint::timing::reduce_calls`, entries into a `timing::reduce()` scope).
pub const REDUCE_CALLS: &str = "timing:vakint_reduce_calls";

thread_local! {
    static OWNER: std::cell::Cell<Owner> = const { std::cell::Cell::new(Owner::Root) };
    static OWNED: std::cell::RefCell<std::collections::BTreeMap<Owner, std::collections::BTreeMap<String, u64>>> =
        const { std::cell::RefCell::new(std::collections::BTreeMap::new()) };
    static REDUCE_MARK: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

/// Move this thread's pending idenso and vakint counts (and the reduce calls
/// since the last mark) to `owner`.
fn drain_into(owner: Owner) {
    let mut pending = idenso::strict::take_census();
    for (key, count) in vakint::p_integral::route_census::take() {
        *pending.entry(key.to_owned()).or_default() += count;
    }
    let now = vakint::timing::reduce_calls();
    let reduce = now.saturating_sub(REDUCE_MARK.with(|mark| mark.replace(now)));
    if reduce > 0 {
        pending.insert(REDUCE_CALLS.to_owned(), reduce);
    }
    if pending.is_empty() {
        return;
    }
    let _ = OWNED.try_with(|owned| {
        if let Ok(mut owned) = owned.try_borrow_mut() {
            let map = owned.entry(owner).or_default();
            for (key, count) in pending {
                *map.entry(key).or_default() += count;
            }
        }
    });
}

/// Run `f` with census events owned by `owner` (restored on unwind).
pub fn with_owner<T>(owner: Owner, f: impl FnOnce() -> T) -> T {
    struct Restore(Owner);
    impl Drop for Restore {
        fn drop(&mut self) {
            let inner = OWNER.with(|o| o.get());
            drain_into(inner);
            OWNER.with(|o| o.set(self.0));
        }
    }
    let outer = OWNER.with(|o| o.get());
    drain_into(outer);
    OWNER.with(|o| o.set(owner));
    let _restore = Restore(outer);
    f()
}

/// Move everything owned by `from` to `to` (a pending capture's outcome).
pub fn reassign(from: Owner, to: Owner) {
    drain_into(OWNER.with(|o| o.get()));
    let _ = OWNED.try_with(|owned| {
        if let Ok(mut owned) = owned.try_borrow_mut()
            && let Some(moved) = owned.remove(&from)
        {
            let map = owned.entry(to).or_default();
            for (key, count) in moved {
                *map.entry(key).or_default() += count;
            }
        }
    });
}

/// The owned counts of this thread since the last call, then reset: per
/// owner (`root`, `child`, `insertion`, `quotient`, `capture`), idenso's and
/// vakint's census keys and [`REDUCE_CALLS`].
pub fn take_census_by_owner() -> std::collections::BTreeMap<&'static str, std::collections::BTreeMap<String, u64>> {
    drain_into(OWNER.with(|o| o.get()));
    OWNED
        .with(|owned| std::mem::take(&mut *owned.borrow_mut()))
        .into_iter()
        .map(|(owner, keys)| (owner.as_str(), keys))
        .collect()
}

/// A census kept per owner: what [`take_owned`] returns and [`replay_owned`]
/// adds back (the counterterm cache keeps a fill's census in this form so
/// that a served hit replays it under the owners of the fill).
pub type OwnedCensus = std::collections::BTreeMap<Owner, std::collections::BTreeMap<String, u64>>;

/// The owned counts of this thread since the last call, then reset, keyed by
/// [`Owner`] (the form [`replay_owned`] takes).
pub fn take_owned() -> OwnedCensus {
    drain_into(OWNER.with(|o| o.get()));
    OWNED.with(|owned| std::mem::take(&mut *owned.borrow_mut()))
}

/// Add an owned census (from [`take_owned`]) to this thread's counts, each
/// event under the owner it was recorded with.
pub fn replay_owned(census: &OwnedCensus) {
    drain_into(OWNER.with(|o| o.get()));
    let _ = OWNED.try_with(|owned| {
        if let Ok(mut owned) = owned.try_borrow_mut() {
            for (owner, keys) in census {
                let map = owned.entry(*owner).or_default();
                for (key, count) in keys {
                    *map.entry(key.clone()).or_default() += count;
                }
            }
        }
    });
}
