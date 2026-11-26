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
//! another thread is neither strict nor counted. A counterterm-cache hit
//! replays the counts of the work that filled the entry ([`replay`], beta R2
//! audit finding 4: warm entries carried fewer route entries than cold ones)
//! and counts `route:counterterm_cache_hit` besides.
//!
//! Tensor contraction (idenso, beta R2 audit finding 4 / review 1b finding
//! 7): an input the factorized contractor excludes by its kind before any
//! work (preflight) takes the counted ordered route
//! (`route:idenso_contract_ordered`); an admitted factorization whose plan
//! declines as a whole keeps none of its work, and the ordered route then
//! starts from the unchanged source under its own key
//! (`route:idenso_contract_ordered:declined_plan`); an admitted
//! factorization that keeps the work of some components and would rewrite
//! the refused ones by the ordered reducer is a fallback
//! (`fallback:idenso_factorized_component_ordered`): a hard error inside the
//! strict scope, raised by the planner's caller ([`defer`]).
use std::cell::{Cell, RefCell};
use std::collections::BTreeMap;

use eyre::Result;

thread_local! {
    static STRICT: Cell<bool> = const { Cell::new(false) };
    static CENSUS: RefCell<BTreeMap<String, u64>> = const { RefCell::new(BTreeMap::new()) };
    static VAKINT_OWNED: Cell<usize> = const { Cell::new(0) };
    static SITE: Cell<&'static str> = const { Cell::new("unlabelled") };
    static KIND: Cell<&'static str> = const { Cell::new("none") };
    static ENTRY_DEPTH: Cell<usize> = const { Cell::new(0) };
    static REASSEMBLY: Cell<usize> = const { Cell::new(0) };
}

/// Run `f` as work owned by vakint (lane nocontract): every idenso
/// contraction or simplification entered inside is vakint's own (its stage
/// a / b) and is not counted as a GammaLoop-side contraction.
pub fn owned_by_vakint<T>(f: impl FnOnce() -> T) -> T {
    struct Restore;
    impl Drop for Restore {
        fn drop(&mut self) {
            VAKINT_OWNED.with(|slot| slot.set(slot.get() - 1));
        }
    }
    VAKINT_OWNED.with(|slot| slot.set(slot.get() + 1));
    let _restore = Restore;
    f()
}

/// Run `f` as the CALLER's work while inside [`owned_by_vakint`] (lane irlin:
/// a callback vakint makes into the caller, e.g. the soft side of an IR
/// correction computed per structure): its idenso entries are counted as the
/// caller's again (`route:gl_contract:*`), as outside vakint.
pub fn owned_by_caller<T>(f: impl FnOnce() -> T) -> T {
    struct Restore(usize, usize);
    impl Drop for Restore {
        fn drop(&mut self) {
            VAKINT_OWNED.with(|slot| slot.set(self.0));
            REASSEMBLY.with(|slot| slot.set(self.1));
        }
    }
    let _restore = Restore(
        VAKINT_OWNED.with(|slot| slot.replace(0)),
        REASSEMBLY.with(|slot| slot.replace(0)),
    );
    f()
}

/// Run `f` as the REASSEMBLY of a value vakint returned (lane nocontract):
/// the caller has checked that the value holds no repeated or dummy index, so
/// the idenso entries inside only restore notation; they are counted as
/// `route:gl_reassembly:<kind>:<site>` instead of `gl_contract`.
pub fn as_reassembly<T>(f: impl FnOnce() -> T) -> T {
    struct Restore;
    impl Drop for Restore {
        fn drop(&mut self) {
            REASSEMBLY.with(|slot| slot.set(slot.get() - 1));
        }
    }
    REASSEMBLY.with(|slot| slot.set(slot.get() + 1));
    let _restore = Restore;
    f()
}

/// Whether the current thread is inside [`owned_by_vakint`].
pub fn vakint_owned() -> bool {
    VAKINT_OWNED.with(|slot| slot.get() > 0)
}

/// Run `f` with `site` as the label of every GammaLoop-side contraction
/// entered inside (the innermost label wins; restored on unwind).
pub fn in_contraction_site<T>(site: &'static str, f: impl FnOnce() -> T) -> T {
    struct Restore(&'static str);
    impl Drop for Restore {
        fn drop(&mut self) {
            SITE.with(|slot| slot.set(self.0));
        }
    }
    let _restore = Restore(SITE.with(|slot| slot.replace(site)));
    f()
}

/// Run `f` with `kind` as the term kind of every GammaLoop-side contraction
/// entered inside (root, child, ir_hard, quotient, ...; innermost wins).
pub fn in_contraction_kind<T>(kind: &'static str, f: impl FnOnce() -> T) -> T {
    struct Restore(&'static str);
    impl Drop for Restore {
        fn drop(&mut self) {
            KIND.with(|slot| slot.set(self.0));
        }
    }
    let _restore = Restore(KIND.with(|slot| slot.replace(kind)));
    f()
}

/// A scoped [`in_contraction_kind`] label (restored on drop).
#[must_use]
pub struct KindGuard(&'static str);

impl Drop for KindGuard {
    fn drop(&mut self) {
        KIND.with(|slot| slot.set(self.0));
    }
}

/// Label the GammaLoop-side contractions of the rest of the scope with `kind`.
pub fn kind_guard(kind: &'static str) -> KindGuard {
    KindGuard(KIND.with(|slot| slot.replace(kind)))
}

/// A scoped [`in_contraction_site`] label (restored on drop).
#[must_use]
pub struct SiteGuard(&'static str);

impl Drop for SiteGuard {
    fn drop(&mut self) {
        SITE.with(|slot| slot.set(self.0));
    }
}

/// Label the GammaLoop-side contractions of the rest of the scope with `site`.
pub fn site_guard(site: &'static str) -> SiteGuard {
    SiteGuard(SITE.with(|slot| slot.replace(site)))
}

/// The idenso contraction / simplification entry was reached (lane
/// nocontract): outside [`owned_by_vakint`] it is a contraction on the
/// GammaLoop (or beta) side, counted as `route:gl_contract:<kind>:<site>`
/// with the innermost [`in_contraction_kind`] and [`in_contraction_site`]
/// labels. The owners' rule: these keys must
/// read zero once every kind is handed to vakint.
/// Also times the outermost GammaLoop-side entry: its wall time in
/// microseconds is added to `time_us:gl_contract:<kind>:<site>` when the
/// returned guard drops.
pub fn contraction_entry() -> ContractionTimer {
    if vakint_owned() {
        return ContractionTimer(None);
    }
    let site = SITE.with(|slot| slot.get());
    let kind = KIND.with(|slot| slot.get());
    let class = if REASSEMBLY.with(|slot| slot.get() > 0) {
        "gl_reassembly"
    } else {
        "gl_contract"
    };
    let key = format!("{class}:{kind}:{site}");
    count(format!("route:{key}"));
    let outermost = ENTRY_DEPTH.with(|depth| {
        depth.set(depth.get() + 1);
        depth.get() == 1
    });
    ContractionTimer(Some((outermost.then(std::time::Instant::now), key)))
}

/// The guard of [`contraction_entry`].
#[must_use]
pub struct ContractionTimer(Option<(Option<std::time::Instant>, String)>);

impl Drop for ContractionTimer {
    fn drop(&mut self) {
        if let Some((started, key)) = self.0.take() {
            ENTRY_DEPTH.with(|depth| depth.set(depth.get().saturating_sub(1)));
            if let Some(started) = started {
                let micros = u64::try_from(started.elapsed().as_micros()).unwrap_or(u64::MAX);
                CENSUS.with(|census| {
                    *census.borrow_mut().entry(format!("time_us:{key}")).or_default() += micros
                });
            }
        }
    }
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

/// Add `census` to the counts of this thread (a counterterm-cache hit
/// replays the census of the work that filled the entry).
pub fn replay(census: &BTreeMap<String, u64>) {
    CENSUS.with(|counts| {
        let mut counts = counts.borrow_mut();
        for (key, n) in census {
            *counts.entry(key.clone()).or_default() += n;
        }
    });
}

thread_local! {
    static DEFERRED: RefCell<Option<eyre::Report>> = const { RefCell::new(None) };
}

/// Keep a strict refusal raised where no error can propagate (a planner
/// returning `Option`) for the caller that can return it
/// ([`take_deferred`]). The first stands: it is the cause; the declines it
/// provokes in enclosing scopes do not replace it.
pub fn defer(refusal: eyre::Report) {
    DEFERRED.with(|slot| {
        let mut slot = slot.borrow_mut();
        if slot.is_none() {
            *slot = Some(refusal);
        }
    });
}

/// The refusal kept by [`defer`] since the last call, then cleared.
pub fn take_deferred() -> Option<eyre::Report> {
    DEFERRED.with(|slot| slot.borrow_mut().take())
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
        replay(&census);
        replay(&census);
        let twice = take_census();
        assert_eq!(twice.get("fallback:site"), Some(&4));
        assert_eq!(twice.get("route:kind"), Some(&2));
        defer(in_strict_scope(|| fallback("first", || "x".into())).unwrap_err());
        defer(eyre::eyre!("second"));
        let deferred = take_deferred().expect("deferred");
        assert!(is_fallback(&deferred) && deferred.to_string().contains("`first`"));
        assert!(take_deferred().is_none());
        let _ = take_census();
    }
}
