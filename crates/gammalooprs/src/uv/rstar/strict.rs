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
pub use idenso::strict::{fallback, route, strict};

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
/// census and vakint's route census.
pub fn take_census() -> std::collections::BTreeMap<String, u64> {
    let mut census = idenso::strict::take_census();
    for (key, count) in vakint::p_integral::route_census::take() {
        *census.entry(key.to_owned()).or_default() += count;
    }
    census
}
