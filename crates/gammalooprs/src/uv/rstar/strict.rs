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
use std::cell::{Cell, RefCell};
use std::collections::BTreeMap;

use eyre::{Result, eyre};

thread_local! {
    static STRICT: Cell<bool> = const { Cell::new(false) };
    static CENSUS: RefCell<BTreeMap<String, u64>> = const { RefCell::new(BTreeMap::new()) };
}

/// Run `f` with skeleton-mode strictness on this thread (restored on unwind).
pub fn in_strict_scope<T>(f: impl FnOnce() -> T) -> T {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            STRICT.with(|slot| slot.set(self.0));
        }
    }
    let _restore = Restore(STRICT.with(|slot| slot.replace(true)));
    f()
}

/// Whether the current thread is inside a strict skeleton-mode scope.
pub fn strict() -> bool {
    STRICT.with(|slot| slot.get())
}

fn count(key: String) {
    CENSUS.with(|census| *census.borrow_mut().entry(key).or_default() += 1);
}

/// A fallback site was reached: counted as `fallback:<site>`; inside the
/// strict scope a hard error naming the site and `detail`.
pub fn fallback(site: &str, detail: impl FnOnce() -> String) -> Result<()> {
    count(format!("fallback:{site}"));
    if strict() {
        return Err(eyre!(
            "skeleton mode is strict: fallback site `{site}` reached ({}); no alternative route is taken",
            detail()
        ));
    }
    Ok(())
}

/// A route fixed by the kind of term (classification, not a fallback):
/// counted as `route:<what>`.
pub fn route(what: &str) {
    count(format!("route:{what}"));
}

/// The counts of this thread since the last call, then reset.
pub fn take_census() -> BTreeMap<String, u64> {
    CENSUS.with(|census| std::mem::take(&mut *census.borrow_mut()))
}
