//! THE CARRIER of the bd prunes. `Brst::bd_image_certified` makes a certified prune; a closing that must CARRY its
//! prunes (the direct closing's step path) opens [`collect_bd_prunes`] on its thread, and the innermost collector
//! receives every bd prune made on that thread, in call order, as a [`BoundPrune`] bound `"fields"`
//! ([`record_bd_prune`]). A non-closing entry (a library entry, a binary's command, a test) opens
//! [`bd_prunes_not_carried`] instead: its prunes are made and not recorded. With neither, a `bd_image` REFUSES by the
//! name [`BD_PRUNES_NOT_COLLECTED`] (fail closed); a collector anywhere on the thread's stack receives the prune even
//! under a not-carried scope opened inside it (a callee cannot undercut the closing's scope).
//!
//! THE THREAD RULE: the scopes are thread-local stacks, like [`super::ScopeGuard`]'s. A `bd_image` on ANOTHER thread
//! inside a scope sees no scope there and refuses; its check is `bd_image_certified`'s FIRST statement, before
//! [`super::exclusive`], so it refuses instead of waiting on the lock its joiner holds. THE LIMIT: a worker WITH a
//! scope of its own, joined by a thread that holds `exclusive()`, passes the check and then waits on the lock; no
//! certified call may run on such a worker.
//!
//! CACHES: a cached value whose first computation calls `bd_image` gives its prunes only to the scope active at that
//! FIRST call (`LoadedOrder::couplings`, `order_loop/order_step.rs`).

use std::cell::RefCell;

use super::{BD_PRUNES_NOT_COLLECTED, BoundPrune};

thread_local! {
    /// The collectors held on this thread, innermost last; each holds the prunes it received, in call order.
    static COLLECTORS: RefCell<Vec<Vec<BoundPrune>>> = const { RefCell::new(Vec::new()) };
    /// The not-carried scopes held on this thread, innermost last (their sites).
    static NOT_CARRIED: RefCell<Vec<&'static str>> = const { RefCell::new(Vec::new()) };
}

/// Pops this thread's innermost collector on drop: on `Ok`, on `Err` and while unwinding.
struct PopCollector;

impl Drop for PopCollector {
    fn drop(&mut self) {
        COLLECTORS.with(|c| {
            c.borrow_mut().pop();
        });
    }
}

/// Pops this thread's innermost not-carried scope on drop.
struct PopNotCarried;

impl Drop for PopNotCarried {
    fn drop(&mut self) {
        NOT_CARRIED.with(|n| {
            n.borrow_mut().pop();
        });
    }
}

/// THE COLLECTOR (form (B)): runs `f` with a new, empty collector innermost on this thread's stack and returns `f`'s
/// value with the bd prunes made on this thread inside it, in CALL order (nested collectors keep their own). The
/// collector is popped by a guard on `Ok`, on `Err` (its prunes are discarded with the failed call) and while
/// unwinding. The merge and the order by input are the carrier's.
///
/// THE NAMED LIMIT: a caller that discards an inner collector's returned list loses those prunes (as specified). The
/// attribute below makes a statement that discards the whole result warn.
///
/// # Errors
///
/// `f`'s error.
#[must_use = "the prunes of this scope go to this caller only"]
pub fn collect_bd_prunes<R, E>(
    f: impl FnOnce() -> Result<R, E>,
) -> Result<(R, Vec<BoundPrune>), E> {
    COLLECTORS.with(|c| c.borrow_mut().push(Vec::new()));
    let _pop = PopCollector;
    let value = f()?;
    let prunes = COLLECTORS.with(|c| {
        c.borrow_mut()
            .last_mut()
            .map(std::mem::take)
            .unwrap_or_default()
    });
    Ok((value, prunes))
}

/// THE NOT-CARRIED SCOPE: runs `f` under a named, thread-local scope declaring that bd prunes made inside it are NOT
/// carried: a `bd_image` passes and nothing is recorded, unless a collector is held on this thread (then the innermost
/// collector receives the prune). `site` names the entry (`"<file>:<fn>"`). Popped by a guard, also on `Err` and while
/// unwinding.
///
/// # Errors
///
/// `f`'s error.
pub fn bd_prunes_not_carried<R, E>(
    site: &'static str,
    f: impl FnOnce() -> Result<R, E>,
) -> Result<R, E> {
    NOT_CARRIED.with(|n| n.borrow_mut().push(site));
    let _pop = PopNotCarried;
    f()
}

/// Whether a `bd_image` may run on this thread (a collector or a not-carried scope is held). Reads ONLY the
/// thread-local stacks: no lock, no cache (`bd_image_certified`'s first statement).
pub(crate) fn bd_scope_held() -> bool {
    COLLECTORS.with(|c| !c.borrow().is_empty()) || NOT_CARRIED.with(|n| !n.borrow().is_empty())
}

/// The innermost collector on this thread receives `prune`, bound `"fields"` (its producers' fields are its
/// invocation's); with no collector, nothing is recorded. Touches only the thread-local sink. Called by
/// `bd_image_certified` after `prune_certified` returns.
///
/// # Errors
///
/// [`BoundPrune::fields`]'s (`ReceiptRefused`: a prune with no producers' fields), which `bd_image_certified` returns as
/// `ActionError::Certificate`.
pub(crate) fn record_bd_prune(prune: &crate::brst::CertifiedPrune) -> Result<(), String> {
    if !COLLECTORS.with(|c| !c.borrow().is_empty()) {
        return Ok(());
    }
    let bound = BoundPrune::fields(prune.clone())?;
    COLLECTORS.with(|c| {
        if let Some(sink) = c.borrow_mut().last_mut() {
            sink.push(bound);
        }
    });
    Ok(())
}

/// The by-name refusal of form (B) for a carried path (the direct closing calls it at the entry of step 8, check 9
/// and step 13): `Ok` when a collector is held on this thread (a not-carried scope alone does not count). Takes no
/// lock.
///
/// # Errors
///
/// `"<BD_PRUNES_NOT_COLLECTED>: <site> … (refused)"` ([`BD_PRUNES_NOT_COLLECTED`]) with no collector on this thread.
pub fn require_bd_collector(site: &str) -> Result<(), String> {
    if COLLECTORS.with(|c| !c.borrow().is_empty()) {
        Ok(())
    } else {
        Err(format!(
            "{BD_PRUNES_NOT_COLLECTED}: {site}: no collect_bd_prunes scope is held on this thread (refused)"
        ))
    }
}
