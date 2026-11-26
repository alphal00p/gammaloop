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
pub use idenso::strict::{fallback, in_strict_scope, replay, route, strict, take_census};
