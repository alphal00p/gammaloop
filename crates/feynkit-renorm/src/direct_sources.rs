//! The SOURCES of the direct method from the action.
//!
//! `a^(1)` is the regular evanescent part of `S(S)` at order 1 computed from the action: with the true counterterms
//! `C^(1) = deltaS^(1) + DeltaS^(1)` of the order-1 store, `S(S)` at order 1 is the tree side the order loop writes,
//! `[b_d deltaS^(1) + b_d DeltaS^(1)]` with `d = 4 - 2 eps` expanded against every pole order
//! ([`crate::tree_side::tree_series`]: at order 1 there is no quadratic piece `[S_q(C)]^(1)`). Its pole part is the
//! tree side of the pole identity; its REGULAR part is `eps^0, eps^1, ...`. The source is
//!
//! ```text
//! a^(1)[0] = E [T^(1)]_(eps^0)        (the hatted part: the four-dimensional part P[T^(1)]_0 restores the physical
//!                                      breaking, b DeltaS^(1) = -X_1, and is not a source)
//! a^(1)[n] = [T^(1)]_(eps^n), n >= 1   (explicit eps^n terms, kept whole through eps^upto)
//! ```
//!
//! in the units `(1/(16 pi^2))^1` (no loop factor). `E = 1 - P` is [`crate::functional::Density::evanescent`]; `P` with
//! `d -> 4` is [`crate::functional::Density::four_dimensional_limit`] (the restoring solve's `P`). This is exactly the
//! TREE PART of B\*'s `hatDelta1` (`hatDelta<l>[n] = sum_(r-k=n) c1[r, k] + [tree]_(eps^n)`, the hatted part for `n =
//! 0`; check C10 (b), [`crate::tree_side::check_tree_parts`]), which is why it is compared with the stored rules class
//! by class ([`compare_with_store`]).
//!
//! The checks of the sources, each decided by THE zero decision of the crate ([`crate::orders::certified_zero`]) and
//! required to be AGREED (the dimension rule and the exact reduction both decided and agree; a decision of one alone is
//! refused as undecided):
//! - N1 ([`check_n1`]): `P a^(1)[0] = 0` (evanescent at `eps^0`);
//! - P-B ([`eps_terms`]): every class of `a^(1)[n]`, `n >= 1`, that is not zero (the explicit `eps^n` terms);
//! - the equality with a store's `hatDelta1` per class ([`compare_with_store`]);
//! - the supports of the B\*-only rules ([`on_classes`]).

use std::collections::{BTreeMap, BTreeSet};

use crate::{
    brst::{Brst, without_loop_factor},
    functional::LocalFunctional,
    spec::Model,
    store::{OrderStore, Role, StoreEntry},
    tree_side::{singular_of, tree_series, with_loop_factor},
};

/// The name of the direct source's store entry and model operator (one place).
pub const A1_ENTRY: &str = "a1";

/// The entries of the order-1 composition a direct insertion store is written from (`writer::full_store`; the B\*
/// entries [`BSTAR_ENTRIES`] dropped from it).
pub const COMPOSITION: [&str; 6] = ["S0", "Delta1", "deltaS1", "DeltaS1", "bd_deltaS1", "bd_DeltaS1"];

/// The B\* entries the direct insertion model never carries: removed from the store the direct model is written
/// from.
pub const BSTAR_ENTRIES: [&str; 4] = ["hatDelta1", "E1", "Lambda1", "deltaS1_eta"];

/// `a^(1)`: `n -> a^(1)[n]` (coefficient of `eps^n`, no loop factor), computed through `eps^upto`.
#[derive(Clone, Debug)]
pub struct SourceSeries {
    /// `n -> a^(1)[n]`; a missing `n <= upto` is a computed zero.
    pub terms: BTreeMap<u32, LocalFunctional>,
    /// The highest power computed.
    pub upto: u32,
}

impl SourceSeries {
    /// `a^(1)[n]` (zero when not present and `n <= upto`; `None` above `upto`).
    #[must_use]
    pub fn get(&self, n: u32) -> Option<LocalFunctional> {
        (n <= self.upto).then(|| self.terms.get(&n).cloned().unwrap_or_default())
    }
}

/// One zero decision as reported: the object, whether it is zero, and the rule's record.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Decided {
    /// What was decided.
    pub what: String,
    /// Zero.
    pub zero: bool,
    /// The decision's record ([`crate::dirac_basis::ZeroDecision::record`]); `"zero as it stands"` for a functional
    /// without a term.
    pub record: String,
}

fn err(what: &str, e: impl std::fmt::Display) -> String {
    format!("{what}: {e}")
}

fn integrate(d: crate::functional::Density, what: &str) -> Result<LocalFunctional, String> {
    LocalFunctional::integrate(d).map_err(|e| err(what, e))
}

/// THE zero decision, agreed (dimension rule and exact reduction), or refused as undecided.
///
/// # Errors
///
/// `Undecided` (one rule alone decided), the decision's own refusals.
pub fn decide(model: &Model, f: &LocalFunctional, what: &str) -> Result<Decided, String> {
    if f.is_zero() {
        return Ok(Decided {
            what: what.to_owned(),
            zero: true,
            record: "zero as it stands (no term)".into(),
        });
    }
    let d = crate::orders::certified_zero(model, f).map_err(|e| err(what, e))?;
    let zero = d.agreed().ok_or_else(|| {
        format!(
            "Undecided: {what}: the dimension rule and the exact reduction did not both decide ({}; interim rule: refused)",
            d.record()
        )
    })?;
    Ok(Decided {
        what: what.to_owned(),
        zero,
        record: d.record(),
    })
}

/// `f` restricted to the leg class `class`.
///
/// # Errors
///
/// The functional layer's.
pub fn restrict(f: &LocalFunctional, class: &[String]) -> Result<LocalFunctional, String> {
    let d = f
        .density()
        .restricted(class)
        .map_err(|e| err(&format!("class {class:?}"), e))?;
    integrate(d, &format!("class {class:?}"))
}

/// The depth a source `a^(j)` must be computed to for a store of target `target`: `a^(j)` sits in graphs of up to
/// `target - j` loops (poles to `eps^-(target - j)`), so it is kept through `eps^(target - j)`
/// (`required_depth(target, j) = target - j`).
#[must_use]
pub fn required_depth(target: u32, j: u32) -> u32 {
    target.saturating_sub(j)
}

fn need_depth(upto: u32, target: u32, j: u32, what: &str) -> Result<(), String> {
    if upto < required_depth(target, j) {
        return Err(format!(
            "InsufficientDepth: {what} through eps^{upto}, a store of target {target} needs a^({j}) through eps^{} (an uncomputed order is never read as zero; refused)",
            required_depth(target, j)
        ));
    }
    Ok(())
}

/// `a^(1)` from the order-1 store `store` through `eps^upto`: [`sources_a`] at `j = 1` (kept with its signature:
/// `direct_qual::graphs` calls it).
///
/// # Errors
///
/// As [`sources_a`].
pub fn sources_a1(model: &Model, store: &OrderStore, upto: u32) -> Result<SourceSeries, String> {
    sources_a(model, store, 1, upto)
}

/// `a^(j)` from the store `store` (its true counterterms of orders `<= j`: `deltaS<i>`, `DeltaS<i>`, `i <= j`)
/// through `eps^upto`, at least through the depth its target needs ([`required_depth`]); THE library function of the
/// source. With `T_full^(j) = b_d deltaS^(j) + b_d DeltaS^(j) + [S_q(C)]^(j)` ([`tree_series`] with the restoring
/// vertex of order `j`):
///
/// ```text
/// a^(j)[0] = E [T_full^(j)]_(eps^0),   a^(j)[n] = [T_full^(j)]_(eps^n), n >= 1 (whole)
/// ```
///
/// in the units `(1/(16 pi^2))^j` (NO loop factor: the stored value is `tree_side::with_loop_factor` of it). EVERY
/// slot `0..=upto` is kept, a zero as `LocalFunctional::default()` (no slot is dropped).
///
/// # Errors
///
/// `InsufficientDepth`; `NoSingularCounterterm`, `NoRestoringCounterterm` (no `deltaS<j>`, no `DeltaS<j>` at key
/// `(0, 0)`), the tree side's and the projection's refusals.
pub fn sources_a(model: &Model, store: &OrderStore, j: u32, upto: u32) -> Result<SourceSeries, String> {
    sources_a_full(model, store, j, upto).map(|(a, _)| a)
}

/// [`sources_a`] with the tree side `T_full^(j)` through `eps^upto` it was made from (the direct step decides its
/// source projection `P[T_full^(j)]_0 + calX_j = 0` on that same object).
///
/// # Errors
///
/// As [`sources_a`].
pub fn sources_a_full(
    model: &Model,
    store: &OrderStore,
    j: u32,
    upto: u32,
) -> Result<(SourceSeries, crate::tree_side::TreeSeries), String> {
    if j == 0 {
        return Err("a^(0) does not exist (a source has order j >= 1; refused)".into());
    }
    need_depth(upto, store.target(), j, &format!("a^({j}) asked"))?;
    let brst = Brst::new(model);
    let singular = singular_of(model, store, j).map_err(|e| err(&format!("deltaS{j}"), e))?;
    if singular.is_empty() {
        return Err(format!("NoSingularCounterterm: the store has no deltaS{j} (a^({j}) is computed from the action's true counterterms; refused)"));
    }
    let ds = store
        .entry(&format!("DeltaS{j}"))
        .and_then(|e| e.laurent.get(&(0, 0)).cloned())
        .ok_or_else(|| format!("NoRestoringCounterterm: the store has no DeltaS{j} at key (0, 0) (refused)"))?;
    let ds = without_loop_factor(model.fields(), &ds, j).map_err(|e| err(&format!("DeltaS{j}"), e))?;
    let upto_i = i32::try_from(upto).map_err(|e| err("upto", e))?;
    let tree = tree_series(model, &brst, j, store, Some(&singular), Some(&ds), upto_i)
        .map_err(|e| err(&format!("the tree side of order {j}"), e))?;
    let mut terms = BTreeMap::new();
    for n in 0..=upto {
        let t = tree
            .get(n as i32)
            .ok_or_else(|| format!("the tree side at eps^{n} was not computed"))?;
        let a = if n == 0 {
            let e = t
                .density()
                .evanescent(model.fields())
                .map_err(|e| err("E [T]_0", e))?;
            integrate(e, "E [T]_0")?
        } else {
            t
        };
        terms.insert(n, a);
    }
    Ok((SourceSeries { terms, upto }, tree))
}

/// N1: `P a^(1)[0] = 0` (four-dimensional part with `d -> 4`), by the agreed zero decision.
///
/// # Errors
///
/// `N1Fails` naming the classes where `P a^(1)[0]` is not zero; `Undecided`; the layers'.
pub fn check_n1(model: &Model, a: &SourceSeries) -> Result<Vec<Decided>, String> {
    let a0 = a.get(0).unwrap_or_default();
    let p = a0
        .density()
        .four_dimensional_limit(model.fields())
        .map_err(|e| err("P a^(1)[0]", e))?;
    let p = integrate(p, "P a^(1)[0]")?;
    let mut out = Vec::new();
    let mut bad = Vec::new();
    for (class, piece) in p.by_class().map_err(|e| err("P a^(1)[0]", e))? {
        let d = decide(model, &piece, &format!("N1: P a^(1)[0] on {class:?}"))?;
        if !d.zero {
            bad.push(class);
        }
        out.push(d);
    }
    if !bad.is_empty() {
        return Err(format!(
            "N1Fails: P a^(1) is not zero at eps^0 on the classes {bad:?} (a^(1) is not evanescent; refused)"
        ));
    }
    Ok(out)
}

/// P-B: per `n = 1..=upto` and per class, the agreed decision on `a^(1)[n]` (a non-zero one is an explicit `eps^n`
/// term of the source).
///
/// # Errors
///
/// `Undecided`; the layers'.
pub fn eps_terms(model: &Model, a: &SourceSeries) -> Result<Vec<(u32, Decided)>, String> {
    let mut out = Vec::new();
    for n in 1..=a.upto {
        let f = a.get(n).unwrap_or_default();
        for (class, piece) in f.by_class().map_err(|e| err(&format!("a^(1)[{n}]"), e))? {
            out.push((n, decide(model, &piece, &format!("P-B: a^(1)[{n}] on {class:?}"))?));
        }
    }
    Ok(out)
}

/// The comparison of `a^(1)[n]` with a store's `hatDelta1` at key `(n, 0)` (no loop factor) on one class.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RuleVerdict {
    /// The class (field names as [`LocalFunctional::by_class`] gives them).
    pub class: Vec<String>,
    /// The power of `eps`.
    pub n: u32,
    /// `a^(1)[n]` on the class is not zero.
    pub source_nonzero: bool,
    /// The stored `hatDelta1[n]` on the class is not zero.
    pub stored_nonzero: bool,
    /// The decision on the difference (zero: equal).
    pub difference: Decided,
}

/// `a^(1)` against `hatDelta1` of `store` class by class for `n = 0..=n_max` (every class either side has a term
/// on), by the agreed zero decision on the difference. `hatDelta1[n]` is the remainder's key `(n, 0)` (the store's
/// convention for a bookkeeping-B\* remainder, certified to the depth `T - L` of its window). The comparison stays
/// inside both windows: `n_max` at most the source's computed depth and the entry's certified depth, and no stored
/// key outside `(0..=n_max, 0)`.
///
/// # Errors
///
/// `NoHatDelta1` (the store has none); `OutOfWindowComparison`; `Undecided`; the layers'.
pub fn compare_with_store(
    model: &Model,
    a: &SourceSeries,
    store: &OrderStore,
    n_max: u32,
) -> Result<Vec<RuleVerdict>, String> {
    let hat = store
        .entry("hatDelta1")
        .ok_or("NoHatDelta1: the store has no hatDelta1 to compare with (refused)")?;
    let depth = hat.window(store.target()).depth;
    if n_max > a.upto || depth.is_none_or(|d| i64::from(n_max) > d) {
        return Err(format!(
            "OutOfWindowComparison: n up to {n_max}, the source is computed through eps^{} and the stored hatDelta1 is certified to depth {depth:?} (refused)",
            a.upto
        ));
    }
    if let Some(k) = hat.keys().into_iter().find(|k| k.1 != 0 || k.0 > n_max) {
        return Err(format!(
            "OutOfWindowComparison: the stored hatDelta1 has the key {k:?}, outside the compared keys (0..={n_max}, 0) (refused)"
        ));
    }
    // every reference key of the compared window must be PRESENT (an explicit zero counts, a missing key is never read
    // as zero), as the lower-store admission requires
    let mut out = Vec::new();
    for n in 0..=n_max {
        let reference = hat.laurent.get(&(n, 0)).ok_or_else(|| {
            format!(
                "MissingReferenceKey: the stored hatDelta1 has no key ({n}, 0) in the compared window (0..={n_max}, 0) (a missing key is not a zero; refused)"
            )
        })?;
        let stored = without_loop_factor(model.fields(), reference, 1)
            .map_err(|e| err(&format!("hatDelta1[{n}]"), e))?;
        let mine = a.get(n).ok_or_else(|| format!("OutOfWindowComparison: a^(1)[{n}] was not computed"))?;
        let s = stored.by_class().map_err(|e| err("hatDelta1", e))?;
        let m = mine.by_class().map_err(|e| err("a^(1)", e))?;
        let classes: BTreeSet<Vec<String>> = s.keys().chain(m.keys()).cloned().collect();
        for class in classes {
            let x = m.get(&class).cloned().unwrap_or_default();
            let y = s.get(&class).cloned().unwrap_or_default();
            let diff = integrate(x.density() - y.density(), "a^(1) - hatDelta1")?;
            let what = format!("a^(1)[{n}] - hatDelta1[{n}] on {class:?}");
            out.push(RuleVerdict {
                n,
                source_nonzero: !decide(model, &x, &format!("a^(1)[{n}] on {class:?}"))?.zero,
                stored_nonzero: !decide(model, &y, &format!("hatDelta1[{n}] on {class:?}"))?.zero,
                difference: decide(model, &diff, &what)?,
                class,
            });
        }
    }
    Ok(out)
}

/// `a^(1)[n]`, `n = 0..=upto`, on each of `classes`: the agreed decision (a non-zero one is a term of the source on
/// that support).
///
/// # Errors
///
/// `Undecided`; the layers'.
pub fn on_classes(
    model: &Model,
    a: &SourceSeries,
    classes: &[Vec<String>],
) -> Result<Vec<(u32, Decided)>, String> {
    let mut out = Vec::new();
    for c in classes {
        for n in 0..=a.upto {
            let f = restrict(&a.get(n).unwrap_or_default(), c)?;
            out.push((n, decide(model, &f, &format!("a^(1)[{n}] on {c:?}"))?));
        }
    }
    Ok(out)
}

/// The leg classes of the B\* rules the direct model drops (the pure loop share of `hatDelta1`): `W gh_W`, `G gh_G`,
/// `B gh_B`, sorted.
pub const BSTAR_ONLY_SUPPORTS: [[&str; 2]; 3] = [["W", "gh_W"], ["G", "gh_G"], ["B", "gh_B"]];

/// The outcome of [`sources_run`]: the report (without the files' header) and the direct insertion store, made only
/// when it may be published.
#[derive(Debug)]
pub struct SourcesRun {
    /// The report: definition, sources, N1, P-B, the equality diagnostics, the B\*-only supports, `pass`.
    pub report: serde_json::Value,
    /// The direct insertion store ([`direct_store`] of the base with the source): `None` when N1 fails, the two
    /// sources differ, or the store refuses.
    pub store: Option<OrderStore>,
}

/// The direct source from the action and its checks, then the direct insertion store: `a^(1)` from the accepted
/// order-1 store `store` and from `base` (the store the B\* insertion model was written from; both of one target)
/// through `eps^upto` (at least the target's depth, [`required_depth`]); N1; P-B (every explicit `eps^n` term); the
/// equality with each store's `hatDelta1` to its certified depth (a DIAGNOSTIC: reported, not required); `a^(1)` on
/// the B\*-only supports ([`BSTAR_ONLY_SUPPORTS`]). The store is made only if N1 holds and the two sources are equal
/// by the agreed zero decision (the source belongs to the base's action); otherwise the report says why and no store
/// exists. `pass`: N1 holds, the sources are equal, the store is made.
///
/// # Errors
///
/// `TargetsDiffer`; the refusals of [`sources_a1`], [`decide`], [`eps_terms`], [`compare_with_store`],
/// [`on_classes`].
pub fn sources_run(model: &Model, store: &OrderStore, base: &OrderStore, upto: u32) -> Result<SourcesRun, String> {
    // a non-closing entry (the binary's `direct-sources`, a development tool): its prunes are made and not carried, in
    // the not-carried scope
    crate::certificate::bd_prunes_not_carried("direct_sources.rs:sources_run", || sources_run_in(model, store, base, upto))
}

fn sources_run_in(model: &Model, store: &OrderStore, base: &OrderStore, upto: u32) -> Result<SourcesRun, String> {
    use serde_json::json;
    if store.target() != base.target() {
        return Err(format!(
            "TargetsDiffer: the store has target {}, the base store {} (refused)",
            store.target(),
            base.target()
        ));
    }
    let src = sources_a1(model, store, upto)?;
    let src_base = sources_a1(model, base, upto)?;
    let mut same = Vec::new();
    let mut sources_equal = true;
    for n in 0..=upto {
        let (x, y) = (src.get(n).unwrap_or_default(), src_base.get(n).unwrap_or_default());
        let diff = integrate(x.density() - y.density(), "a^(1) from the store minus from the base store")?;
        let d = decide(model, &diff, &format!("a^(1)[{n}] from the store minus from the base store"))?;
        sources_equal &= d.zero;
        same.push(json!({"n": n, "equal": d.zero, "record": d.record}));
    }
    let dec = |d: &Decided| json!({"what": d.what, "zero": d.zero, "record": d.record});
    let (n1_ok, n1) = match check_n1(model, &src) {
        Ok(v) => (true, json!({"pass": true, "classes": v.iter().map(dec).collect::<Vec<_>>()})),
        Err(e) => (false, json!({"pass": false, "refusal": e})),
    };
    let pb = eps_terms(model, &src)?;
    let pb_nonzero: Vec<serde_json::Value> =
        pb.iter().filter(|(_, d)| !d.zero).map(|(n, d)| json!({"n": n, "decision": dec(d)})).collect();
    let verdicts = |v: &[RuleVerdict]| -> Vec<serde_json::Value> {
        v.iter()
            .map(|r| {
                json!({"class": r.class, "n": r.n, "source_nonzero": r.source_nonzero,
                    "stored_nonzero": r.stored_nonzero, "equal": r.difference.zero, "record": r.difference.record})
            })
            .collect()
    };
    let n_cmp = required_depth(store.target(), 1);
    // the equality is a DIAGNOSTIC: a comparison its reference cannot support (a missing key) is reported as refused,
    // never read as equal and never fatal to the source
    let unequal = |v: &[RuleVerdict]| v.iter().filter(|r| !r.difference.zero).count();
    let diagnostic = |st: &OrderStore| -> serde_json::Value {
        match compare_with_store(model, &src, st, n_cmp) {
            Ok(v) => json!({"verdicts": verdicts(&v), "unequal": unequal(&v)}),
            Err(e) => json!({"refusal": e}),
        }
    };
    let (eq_store, eq_base) = (diagnostic(store), diagnostic(base));
    let bstar_only: Vec<Vec<String>> =
        BSTAR_ONLY_SUPPORTS.iter().map(|c| c.iter().map(|x| (*x).to_owned()).collect()).collect();
    let on_bstar_only = on_classes(model, &src, &bstar_only)?;
    let bstar_only_terms = on_bstar_only.iter().filter(|(_, d)| !d.zero).count();
    let (made, direct_json) = if !n1_ok {
        (None, json!({"not_published": "N1 fails: no direct insertion store is made"}))
    } else if !sources_equal {
        (
            None,
            json!({"not_published": "the source from the store differs from the source from the base store (it does not belong to the base's action): no direct insertion store is made"}),
        )
    } else {
        match direct_store(model, base, &src) {
            Ok(st) => {
                let entries: Vec<String> = st.entries().iter().map(|e| e.name.clone()).collect();
                (Some(st), json!({"entries": entries}))
            }
            Err(e) => (None, json!({"refusal": e})),
        }
    };
    let pass = n1_ok && sources_equal && made.is_some();
    let report = json!({
        "definition": "a^(1)[0] = E [b_d deltaS1 + b_d DeltaS1]_(eps^0); a^(1)[n] = [b_d deltaS1 + b_d DeltaS1]_(eps^n), n >= 1; no loop factor (feynkit_renorm::direct_sources)",
        "upto": upto, "required_depth": required_depth(store.target(), 1), "target": store.target(),
        "source_terms": src.terms.iter().filter(|(_, f)| !f.is_zero()).map(|(n, _)| n).collect::<Vec<_>>(),
        "same_source_from_both_stores": same, "sources_equal": sources_equal,
        "n1": n1,
        "pb": {"decided": pb.len(), "nonzero": pb_nonzero},
        "equality": {"diagnostic": "reported, not required (a difference is a finding)", "n_max": n_cmp,
            "with_store": eq_store, "with_base_store": eq_base},
        "bstar_only_supports": {"classes": bstar_only, "terms": bstar_only_terms,
            "decisions": on_bstar_only.iter().map(|(n, d)| json!({"n": n, "decision": dec(d)})).collect::<Vec<_>>()},
        "direct_store": direct_json,
        "pass": pass,
    });
    Ok(SourcesRun { report, store: made })
}

/// The store the DIRECT order-2 insertion model is written from (only with the source computed to the target's depth,
/// [`required_depth`]): `base` (the store the B\* model was written from: `S0`, `Delta1`, the counterterms and their
/// `b_d` images) without the B\* entries [`BSTAR_ENTRIES`], with the entry [`A1_ENTRY`] (role `breaking`, loop order
/// 1, key `(0, 0)`: `a^(1)[0]` with the loop factor of order 1) added. An explicit `eps^n` term of the source (`n >=
/// 1`) is refused: the model writer writes powers of `eps` into the couplings' Laurent blocks, which the direct
/// engine refuses (`CouplingWithEpsilon`); a source with such terms needs them in the vertex numerator (not built:
/// refused by name, never dropped). The source must be THE source of `base` (this public boundary validates it): N1
/// holds, and `a^(1)` computed from `base` equals it at every computed power by the agreed zero decision.
///
/// # Errors
///
/// `InsufficientDepth`; `EpsTermInSource`; `N1Fails`; `SourceNotOfBase`; the store's refusals.
pub fn direct_store(model: &Model, base: &OrderStore, a: &SourceSeries) -> Result<OrderStore, String> {
    // every order the target needs computed before the explicit powers are inspected
    need_depth(a.upto, base.target(), 1, "the source written")?;
    // the base is a COMPOSITION at order 1, the one `writer::full_store` makes for the order step: the tree
    // action, the tree breaking, the counterterms of order 1 and their b_d images; the B* entries are dropped
    // below; nothing else and nothing of loop order >= 2 (a2 is not built)
    let names: BTreeSet<&str> = base.entries().iter().map(|e| e.name.as_str()).collect();
    let missing: Vec<&str> = COMPOSITION.iter().copied().filter(|n| !names.contains(n)).collect();
    let other: Vec<&str> =
        names.iter().copied().filter(|n| !COMPOSITION.contains(n) && !BSTAR_ENTRIES.contains(n)).collect();
    let higher: Vec<&str> =
        base.entries().iter().filter(|e| e.loop_order >= 2).map(|e| e.name.as_str()).collect();
    if !missing.is_empty() || !other.is_empty() || !higher.is_empty() {
        return Err(format!(
            "BaseNotAComposition: the base store lacks {missing:?}, holds other entries {other:?} and entries of loop order >= 2 {higher:?} (a direct insertion store is written only from the order-1 composition {COMPOSITION:?}; refused)"
        ));
    }
    if let Some(n) = a.terms.iter().find(|(n, f)| **n >= 1 && !f.is_zero()).map(|(n, _)| n) {
        return Err(format!(
            "EpsTermInSource: a^(1) has an explicit eps^{n} term; writing it INTO THE VERTEX NUMERATOR is not built (the writer would put it into a coupling, which the direct engine refuses), and none exists on the one-family action (P-B: no explicit eps^n term through eps^2); refused, never dropped"
        ));
    }
    // the source is validated here, at the public boundary
    check_n1(model, a)?;
    let own = sources_a1(model, base, a.upto)?;
    for n in 0..=a.upto {
        let (x, y) = (a.get(n).unwrap_or_default(), own.get(n).unwrap_or_default());
        let diff = integrate(x.density() - y.density(), "the source minus the base's own")?;
        if !decide(model, &diff, &format!("a^(1)[{n}] given minus the base's own"))?.zero {
            return Err(format!(
                "SourceNotOfBase: the source given differs from a^(1) computed from the base store at eps^{n} (a direct insertion store is written only with the base's own source; refused)"
            ));
        }
    }
    let st = |e: crate::store::StoreError| e.to_string();
    let mut out = OrderStore::new(base.model(), base.target()).map_err(st)?;
    for b in base.basis() {
        out.add_basis(b.clone(), model.fields()).map_err(st)?;
    }
    for entry in base.entries() {
        if BSTAR_ENTRIES.contains(&entry.name.as_str()) {
            continue;
        }
        out.add(entry.clone()).map_err(st)?;
        if let Some(cs) = base.remainder_classes().get(&entry.name) {
            out.record_classes(&entry.name, cs, model.fields()).map_err(st)?;
        }
        if let Some(n) = base.restoring_normalisation(&entry.name) {
            out.set_restoring_normalisation(&entry.name, n.clone()).map_err(st)?;
        }
        if let Some(r) = base.restoring_rule(&entry.name) {
            out.set_restoring_rule(&entry.name, r).map_err(st)?;
        }
    }
    let a0 = with_loop_factor(model, &a.get(0).unwrap_or_default(), 1).map_err(|e| err("a^(1)[0]", e))?;
    let entry = StoreEntry::new(
        A1_ENTRY,
        1,
        Role::Breaking,
        [((0u32, 0i32), a0)],
        "the direct source a^(1): the regular evanescent part of S(S) at order 1 from the action (feynkit_renorm::direct_sources)",
    )
    .map_err(st)?;
    out.add(entry).map_err(st)?;
    Ok(out)
}
