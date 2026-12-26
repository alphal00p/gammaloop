//! Steps 11 to 13 of the direct step: the restoring solve with its outcome matched by variant
//! ([`super::solve::solve_outcome`]) and its two obligations (strict normalisation, verification; recorded by the
//! solve's emitter, owed), the residual `b DeltaS^(l) + X_l = 0` decided per class by the module, the order's own
//! entries `deltaS<l>`, `DeltaS<l>` with check 8b on the new `DeltaS<l>`, and the source `a<l>` (`l < T`) from
//! `T_full^(l)` with its source projection decided on that same `T_full^(l)[0]`, its slot erasures (`TreeSideErasure`,
//! a discard), N1 on the entry as read back after a native write, and its explicit `eps^n` terms (a classification:
//! kept and counted).

use std::collections::BTreeMap;

use serde_json::{Value, json};

use super::admission::{check_8b, check_n1};
use super::close::{RestoringInput, four_dim};
use super::decide::{Ask, Decider};
use super::{DirectClosingError as E, Res, layer, restoring_name, rule_text, singular_name, source_name};
use crate::certificate::Boundary;
use crate::functional::LocalFunctional;
use crate::matching::OrderContext;
use crate::store::{Normalisation, OrderStore, Role, StoreEntry};

/// The primes of the restoring solve (as `order_l::solve_on`).
pub(crate) const SOLVE_PRIMES: usize = 6;

/// What step 11 solved.
pub(crate) struct Solved {
    /// `DeltaS^(l)` without the loop factor.
    pub functional: LocalFunctional,
    /// The normalisation rule's text the solve applied.
    pub rule: String,
}

/// Step 11: ONE call of the restoring solve on `X_l` (six primes, the standard normalisation with its fallback, typed
/// result), its outcome matched by variant before any string conversion. The two decisions the solve makes (strict
/// normalisation with existence and uniqueness; its verification on independent samples) are obligations of the
/// module formed BEFORE the call with `X_l` as operand (`StrictNormalisation`; `OrderCheck`, stage
/// `restoring_verification`): their records are the solve's emitter's, and until it exists the release gate refuses
/// them `UnaccountedDecision`. No record is made for them here, and no test double makes one (`X_l` is non-zero, so
/// the gate admits no exact or modular record for it as formed). Returns the existence record (on success AND
/// refusal) and the solution.
pub(crate) fn solve(ctx: &OrderContext, dec: &mut Decider<'_>, x: &RestoringInput) -> (Value, Res<Solved>) {
    let l = ctx.order;
    let strict = dec.oblige(
        &Ask::new(Boundary::StrictNormalisation, "restoring_solve", "strict normalisation, existence and uniqueness", "(0, 0)", None),
        &[],
        &x.x,
    );
    let verification = dec.oblige(
        &Ask::new(Boundary::OrderCheck, "restoring_verification", "the solve's verification on independent samples", "(0, 0)", None),
        &[],
        &x.x,
    );
    let (rule, solved) = match crate::order_loop::restoring_solve_typed(ctx, &x.x, None, SOLVE_PRIMES) {
        Ok(v) => v,
        Err(e) => {
            let e = layer(&format!("order {l}, the restoring solve"), e);
            return (json!({"outcome": "not_run", "text": e.to_string()}), Err(e));
        }
    };
    let (record, outcome) = super::solve::solve_outcome(l, solved);
    let rs = match outcome {
        Ok(rs) => rs,
        Err(e) => return (record, Err(e)),
    };
    let functional = match rs.functional(ctx) {
        Ok(f) => f,
        Err(e) => return (record, Err(layer(&format!("order {l}, the restoring counterterm"), e))),
    };
    // no record for the two obligations here, in tests as in production: they are the emitter's, owed, and
    // the release refuses `UnaccountedDecision` at each
    let _ = (strict, verification);
    (record, Ok(Solved { functional, rule }))
}

/// Step 12: the residual `b DeltaS^(l) + X_l = 0` formed by the module, split by class, EACH class decided by the
/// module (`OrderCheck`, stage `residual`; not `order_loop::restoring_residual_check`). Returns the record.
///
/// # Errors
///
/// `ResidualFails` naming the classes; the operator's (`Layer`) and the decider's.
#[cfg(test)]
pub(crate) fn residual(ctx: &OrderContext, dec: &mut Decider<'_>, delta: &LocalFunctional, x: &RestoringInput) -> Res<Value> {
    residual_in(ctx, dec, delta, x, &super::scope::StepScope::full(), ("residual", "b DeltaS + X = 0"))
}

/// [`residual`] decided on the step's stage scope's classes (every class under `full`), under the decider's `(stage,
/// check)` (the step's `("residual", ...)`; the post-solve stage-4 check's own).
///
/// # Errors
///
/// As [`residual`].
pub(crate) fn residual_in(
    ctx: &OrderContext,
    dec: &mut Decider<'_>,
    delta: &LocalFunctional,
    x: &RestoringInput,
    scope: &super::scope::StepScope,
    (stage, check): (&str, &str),
) -> Res<Value> {
    let l = ctx.order;
    let fields = ctx.model.fields();
    let what = format!("order {l}, the residual b DeltaS^({l}) + X_{l}");
    let b = ctx.brst.b().map_err(|e| layer(&what, e))?;
    let bd = b.apply(fields, delta.density()).map_err(|e| layer(&what, e))?;
    let r = LocalFunctional::integrate(&bd + x.x.density()).map_err(|e| layer(&what, e))?;
    let r = if scope.is_restricted() { scope.restrict(&r, &format!("{what} in scope"))? } else { r };
    let ask = Ask::new(Boundary::OrderCheck, stage, check, "(0, 0)", None);
    let decided = dec.decide_by_class(&ask, &r, &what)?;
    let bad: Vec<String> = decided.iter().filter(|(_, z)| !z).map(|(c, _)| c.join(" ")).collect();
    if !bad.is_empty() {
        return Err(E::ResidualFails(format!(
            "order {l}: b DeltaS^({l}) + X_{l} != 0 on the classes {bad:?} (decided per class by the module; refused)"
        )));
    }
    Ok(json!({"check": "residual", "classes_decided_zero": decided.len(), "structurally_empty": decided.is_empty()}))
}

/// The order's counterterm entries `deltaS<l>` (every pole key `(0, -j)`, `j = 1..=l`, a zero stored) and
/// `DeltaS<l>` (key `(0, 0)`), loop factors written (`order_loop::counterterm_entries`), added to `store`, with
/// `DeltaS<l>`'s normalisation record `Strict` and its rule text EXACTLY [`rule_text`]; then check 8b on the new
/// `DeltaS<l>` (four-dimensional, decided per class, `Vanishes`, stage `deltaS_four_dim`). Returns the record.
///
/// # Errors
///
/// `DeltaSNotFourDimensional`; the store's (`Layer`); the decider's.
pub(crate) fn own_entries(
    ctx: &OrderContext,
    dec: &mut Decider<'_>,
    store: &mut OrderStore,
    singular: &BTreeMap<u32, LocalFunctional>,
    delta: &LocalFunctional,
) -> Res<Value> {
    let l = ctx.order;
    let model = ctx.model;
    let what = format!("order {l}, the order's entries");
    for e in crate::order_loop::counterterm_entries(model, l, singular, delta).map_err(|e| layer(&what, e))? {
        store.add(e).map_err(|e| layer(&what, e))?;
    }
    let name = restoring_name(l);
    store.set_restoring_normalisation(&name, Normalisation::Strict).map_err(|e| layer(&what, e))?;
    store.set_restoring_rule(&name, &rule_text(l)).map_err(|e| layer(&what, e))?;
    let stored = store
        .entry(&name)
        .map(|e| e.coefficient((0, 0)))
        .ok_or_else(|| E::Layer(format!("{what}: {name} was not stored (refused)")))?;
    let classes = check_8b(model, l, &stored, dec)?;
    Ok(json!({"entries": [singular_name(l), name], "check_8b_classes_decided": classes}))
}

/// What step 13 made.
pub(crate) struct Source {
    /// `a<l>`, loop factor written, every key `(0, n)`, `n = 0..=T-l`.
    pub entry: StoreEntry,
    /// What was decided and counted.
    pub report: Value,
}

/// Step 13 (`l < T`): the source `a<l>` through `eps^(T-l)` from `T_full^(l)` (`direct_sources::sources_a_full` on
/// `store`, which holds the true counterterms of orders `<= l`, behind the certified prune), then on THAT
/// `T_full^(l)[0]` the source projection `P[T_full^(l)]_0 + calX_l = 0` decided per class (`OrderCheck`, stage
/// `source_projection`); each slot's classes decided (`TreeSideErasure`, a discard: a zero class erased, a non-zero
/// one kept; a slot with no term produced counted, never decided); N1 `P a^(l)[0] = 0` on the entry AS READ BACK after
/// a native write, loop factor stripped (`Vanishes`, stage `n1`); the explicit `eps^n` terms of the kept slots decided
/// per class (`Vanishes`, stage `eps_terms`, a classification: a non-zero one is a kept term, counted).
///
/// # Errors
///
/// `SourceProjectionFails`; `N1Fails`; the layers', the prune list's and the decider's.
#[cfg(test)]
pub(crate) fn source(ctx: &OrderContext, dec: &mut Decider<'_>, store: &OrderStore, calx: &LocalFunctional) -> Res<Source> {
    source_in(ctx, dec, store, calx, &super::scope::StepScope::full())
}

/// [`source`] with its source projection decided on the step's stage scope's classes (every class under `full`).
/// The source `a<l>` itself comes from the action and does not depend on the scope.
///
/// # Errors
///
/// As [`source`].
pub(crate) fn source_in(
    ctx: &OrderContext,
    dec: &mut Decider<'_>,
    store: &OrderStore,
    calx: &LocalFunctional,
    scope: &super::scope::StepScope,
) -> Res<Source> {
    let (l, t) = (ctx.order, store.target());
    let model = ctx.model;
    let name = source_name(l);
    let what = format!("order {l}, step 13, the source {name}");
    if l >= t {
        return Err(E::Layer(format!("{what}: no source of order {l} at target {t} (l = T writes none; refused)")));
    }
    let upto = t - l;
    // its tree side T_full^(l) reaches Brst::bd_image: inside the collector, into the step's prune list
    let (a, tfull) = super::prunes::collected(&mut dec.prunes, || {
        crate::direct_sources::sources_a_full(model, store, l, upto).map_err(|e| layer(&what, e))
    })?;
    // the source projection, on THAT T_full^(l)[0]
    let t0 = tfull
        .get(0)
        .ok_or_else(|| E::Layer(format!("{what}: T_full^({l}) at eps^0 was not computed (refused)")))?;
    let p = four_dim(ctx, &t0, &format!("{what}: P[T_full^({l})]_0"))?;
    let proj = LocalFunctional::integrate(p.density() + calx.density()).map_err(|e| layer(&what, e))?;
    let proj = if scope.is_restricted() { scope.restrict(&proj, &format!("{what}: in scope"))? } else { proj };
    let ask = Ask::new(Boundary::OrderCheck, "source_projection", "P[T_full]_0 + calX = 0", "(0, 0)", Some(0));
    let decided = dec.decide_by_class(&ask, &proj, &format!("{what}: P[T_full^({l})]_0 + calX_{l}"))?;
    let bad: Vec<String> = decided.iter().filter(|(_, z)| !z).map(|(c, _)| c.join(" ")).collect();
    if !bad.is_empty() {
        return Err(E::SourceProjectionFails(format!(
            "order {l}: P[T_full^({l})]_0 + calX_{l} != 0 on the classes {bad:?} (P(b_d DeltaS^({l})) is not b DeltaS^({l}) there: the source would carry a four-dimensional term; refused)"
        )));
    }
    let projection = json!({"check": "source projection", "classes_decided_zero": decided.len()});
    // the slots: erasures of the classes the tree side produced, a slot with no term counted
    let mut kept: BTreeMap<u32, LocalFunctional> = BTreeMap::new();
    let mut slots = Vec::new();
    let (mut never, mut erased, mut kept_classes) = (0usize, 0usize, 0usize);
    for n in 0..=upto {
        let raw = a
            .get(n)
            .ok_or_else(|| E::Layer(format!("{what}: a^({l})[{n}] was not computed (refused)")))?;
        let k = if raw.is_zero() {
            never += 1;
            LocalFunctional::default()
        } else {
            let ask = Ask::new(Boundary::TreeSideErasure, "source_slot", &format!("{name} slot"), &format!("(0, {n})"), Some(i64::from(n)));
            let (decided, k) = dec.discard_by_class(&ask, &raw, &format!("{what}: a^({l})[{n}]"))?;
            erased += decided.iter().filter(|(_, z)| *z).count();
            kept_classes += decided.iter().filter(|(_, z)| !z).count();
            k
        };
        let stored = crate::tree_side::with_loop_factor(model, &k, l).map_err(|e| layer(&what, e))?;
        slots.push(((0u32, n as i32), stored));
        kept.insert(n, k);
    }
    let entry = StoreEntry::new(
        &name,
        l,
        Role::Breaking,
        slots,
        "the direct source a^(l): E [T_full^(l)]_(eps^0) and [T_full^(l)]_(eps^n), n >= 1 (direct_closing, step 13)",
    )
    .map_err(|e| layer(&what, e))?;
    // N1 on the entry as read back after a native write (loop factor stripped)
    let mut with = store.clone();
    with.add(entry.clone()).map_err(|e| layer(&what, e))?;
    let text = with.to_native_json().map_err(|e| layer(&format!("{what}: the native write"), e))?;
    let back = OrderStore::from_json(model, &text).map_err(|e| layer(&format!("{what}: the read-back"), e))?;
    let read = back
        .entry(&name)
        .map(|e| e.coefficient((0, 0)))
        .ok_or_else(|| E::Layer(format!("{what}: {name} not read back (refused)")))?;
    let stripped = crate::brst::without_loop_factor(model.fields(), &read, l).map_err(|e| layer(&what, e))?;
    let n1 = check_n1(model, l, &stripped, dec)?;
    // the explicit eps^n terms of the kept slots (a classification; a non-zero one is a kept term)
    let mut eps_terms = Vec::new();
    for n in 1..=upto {
        let f = kept.get(&n).cloned().unwrap_or_default();
        let ask = Ask::new(Boundary::Vanishes, "eps_terms", "explicit eps^n term", &format!("(0, {n})"), Some(i64::from(n)));
        let decided = dec.decide_by_class(&ask, &f, &format!("{what}: a^({l})[{n}] (an explicit eps^{n} term)"))?;
        let terms: Vec<String> = decided.iter().filter(|(_, z)| !z).map(|(c, _)| c.join(" ")).collect();
        eps_terms.push(json!({"n": n, "classes_decided": decided.len(), "kept_terms": terms}));
    }
    let report = json!({
        "entry": name,
        "slots": upto + 1,
        "slots_zero_before_reduction": never,
        "classes_erased": erased,
        "classes_kept": kept_classes,
        "source_projection": projection,
        "n1_read_back_classes_decided": n1,
        "explicit_eps_terms": eps_terms,
    });
    Ok(Source { entry, report })
}

#[cfg(test)]
mod tests;
