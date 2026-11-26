//! Skeleton-mode strictness and the per-thread fallback census (beta
//! results/skeleton-mode, owners' instruction "no fallbacks").
//!
//! One flag and one census shared by every crate of an R* evaluation:
//! idenso, feynkit-graph, gammalooprs (which re-exports this module as
//! `gammalooprs::uv::rstar::strict`) and any other crate that depends on
//! idenso (vakint can adopt it without a new dependency).
//!
//! Inside [`in_strict_scope`] every site that would take an alternative
//! route after a decline, a non-admission, a size or memory threshold or a
//! caught error calls [`fallback`], which returns a hard error naming the
//! site; outside the scope it only counts. Sites whose route is fixed by the
//! kind of term (not a fallback) call [`route`], which only counts. The
//! counts of the current thread are read and reset with [`take_census`]
//! (beta stores them per evaluation next to the performance rows).
//!
//! The flag and the census are thread-local: work an evaluation hands to
//! another thread is neither strict nor counted, and a counterterm-cache hit
//! does not replay the counts of the work that filled the entry.
use std::cell::{Cell, RefCell};
use std::collections::BTreeMap;

use eyre::Result;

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

/// The hard error of a fallback site reached inside the strict scope
/// ([`fallback`]). Typed, so that a guard that classifies errors (budget or
/// not) can recognise a nested refusal and return it unchanged
/// ([`is_fallback`]).
#[derive(Debug)]
pub struct FallbackError {
    site: String,
    detail: String,
}

impl FallbackError {
    /// The site name (the census key without `fallback:`).
    pub fn site(&self) -> &str {
        &self.site
    }
}

impl std::fmt::Display for FallbackError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "skeleton mode is strict: fallback site `{}` reached ({}); no alternative route is taken",
            self.site, self.detail
        )
    }
}

impl std::error::Error for FallbackError {}

/// Whether `error` (or a cause in its chain) is a strict fallback refusal.
pub fn is_fallback(error: &eyre::Report) -> bool {
    error.chain().any(|cause| cause.is::<FallbackError>())
}

/// A fallback site was reached: counted as `fallback:<site>`; inside the
/// strict scope a hard error naming the site and `detail` ([`FallbackError`]).
pub fn fallback(site: &str, detail: impl FnOnce() -> String) -> Result<()> {
    count(format!("fallback:{site}"));
    if strict() {
        return Err(eyre::Report::new(FallbackError {
            site: site.to_owned(),
            detail: detail(),
        }));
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fallback_counts_outside_and_errors_inside_the_strict_scope() {
        let _ = take_census();
        assert!(fallback("site", || "detail".into()).is_ok());
        let error = in_strict_scope(|| fallback("site", || "detail".into())).unwrap_err();
        assert!(error.to_string().contains("`site`"));
        assert!(is_fallback(&error));
        assert!(is_fallback(&error.wrap_err("while testing")));
        assert!(!is_fallback(&eyre::eyre!("fallback site `site` reached")));
        assert!(!strict());
        route("kind");
        let census = take_census();
        assert_eq!(census.get("fallback:site"), Some(&2));
        assert_eq!(census.get("route:kind"), Some(&1));
        assert!(take_census().is_empty());
    }
}
