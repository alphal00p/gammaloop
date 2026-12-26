//! The tree side of the order-`l` identities, the tree classes `T_L`, the remainders formed from fitted functionals,
//! and the checks C6, C10 (b) and C11 on a store of functionals.
//!
//! The plain layer ([`crate::remainders`], [`crate::checks`]) works on exact
//! rational coordinates on basis elements. This module is its counterpart for
//! values that are local functionals (fits, `b_d` images, the quadratic
//! Slavnov-Taylor pieces): every identity is decided by the certified zero
//! test ([`crate::orders::certified_zero`]: two primes, independent samples,
//! the exact decision), never by text.
//!
//! | object | function | refuses |
//! |---|---|---|
//! | `[V_(b_d deltaS^(l)) + V_([S_q(C)]^(l)) (+ V_(b_d DeltaS^(l)))]_(eps^e)` in `d = 4 - 2 eps` | [`tree_series`] | an order below 1; a `d` that enters non-polynomially; a power of `pi` left in `[S_q(C)]^(l)` |
//! | `T_L` | [`tree_classes`] | a tree side shallower than `T - L` |
//! | `E<L>`, `deltaS<L>_eta`, `hatDelta<L>`, `Lambda<L>` from functionals | [`ghost0_entries`], [`ghost1_entries`] | keys outside the ultraviolet range; a non-local monomial; a failing pole identity; `P D_0 != 0`; a tree shallower than `T - L` |
//! | C6 on a functional store | [`check_stored_identities`] | `E<L>` without `deltaS<L>_eta`, `hatDelta<L>` without `Lambda<L>`; `E<L>[n] != -sum_(r-k=n) deltaS<L>_eta[(r, -k)]` in some channel; a monomial not admitted at the entry's order |
//! | C10 (b) on a functional store | [`check_tree_parts`] | a missing tree side of an order with `hatDelta<L>`; a tree shallower than `T - L`; `hatDelta<L>[n]` minus its loop part not equal to the tree coefficient on a recorded class (hatted part for `n = 0`) |
//! | C11 on functional stores | [`check_prefix`] | a lower new target; a key outside either store's window; a missing entry; a key of the old window whose value changed |

use std::collections::{BTreeMap, BTreeSet};

use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    symbol,
};

use crate::{
    brst::{Brst, without_loop_factor},
    checks::check_bstar_keys,
    classes::spinor_chirality,
    exact::{FieldArray, PrimeField},
    fields::{Chirality, Space},
    fingerprint::Fingerprinter,
    functional::{Density, LocalFunctional, heads},
    matching::{ClassData, OrderContext},
    orders::{
        ClassKeyBound, FitOptions, KeyTextBound, LocalMatch, TermBound, all_order,
        elements as all_order_elements, match_local,
    },
    quadratic::{CountertermEntry, quadratic_pieces},
    readout::Readout,
    readout::RATIONAL,
    remainders::{BstarError, ClassKey, auxiliary_window, key_skeleton},
    spec::Model,
    store::{Bookkeeping, LaurentKey, OrderStore, Role, StoreEntry},
};

type Result<T> = std::result::Result<T, BstarError>;

fn input(msg: impl Into<String>) -> BstarError {
    BstarError::Input(msg.into())
}

/// The regulator `eps` of `d = 4 - 2 eps` (a symbol of this module; `direct_closing` scans for it, check 8b).
pub(crate) fn eps() -> Symbol {
    symbol!("feynkit_renorm::tree_side::eps")
}

fn pi_unit(order: u32) -> Atom {
    (Atom::num(16) * Atom::var(Symbol::PI).pow(Atom::num(2))).pow(Atom::num(-i64::from(order)))
}

fn sum(parts: &[&LocalFunctional]) -> Result<LocalFunctional> {
    let mut d = Density::zero();
    for p in parts {
        d = &d + p.density();
    }
    LocalFunctional::integrate(d).map_err(|e| input(e.to_string()))
}

fn minus(a: &LocalFunctional, b: &LocalFunctional) -> Result<LocalFunctional> {
    LocalFunctional::integrate(a.density() - b.density()).map_err(|e| input(e.to_string()))
}

fn negated(a: &LocalFunctional) -> Result<LocalFunctional> {
    LocalFunctional::integrate(-a.density()).map_err(|e| input(e.to_string()))
}

/// Zero by the certified test (a functional with no term is zero at once).
fn zero(model: &Model, f: &LocalFunctional, what: &str) -> Result<bool> {
    zero_counted(model, f, what, None)
}

/// The rule key under which the tree side's own zero decisions inside the
/// order formation are counted in the run record ([`FormedOrder::zero_decisions`]):
/// `tree side: <rule>`, apart from the fits' decisions.
pub const TREE_SIDE_RULE: &str = "tree side: ";

/// [`zero`], counting a decision that was taken (a functional that is zero as
/// it stands takes none) under `tree side: <rule>` in `counts`.
fn zero_counted(
    model: &Model,
    f: &LocalFunctional,
    what: &str,
    counts: Option<&mut crate::dirac_basis::ZeroDecisionCounts>,
) -> Result<bool> {
    // the written-zero short cut behind the field check (orders::written_zero) the step's fields
    // (orders::step_zero_fields), named in the record and the count key
    let fields = crate::orders::step_zero_fields(model);
    if crate::orders::written_zero(model, f, &fields)
        .map_err(|e| input(format!("{what}: zero test: {e}")))?
    {
        return Ok(true);
    }
    use crate::dirac_basis::ZeroDecision;
    let d = crate::orders::certified_zero_in(
        model,
        f,
        &crate::dirac_basis::DecisionRule::interim(),
        None,
        &fields,
    )
    .map_err(|e| input(format!("{what}: zero test: {e}")))?;
    if let Some(c) = counts {
        // fields other than the standard pair are named (a numeric model's keys are unchanged); a model with a
        // symbolic multiplicity decides in the four fields of the one function (exact::decision_fields), which are
        // named (a key per rule, the same for a zero and a non-zero decision)
        let on = if model.is_symbolic() {
            format!(" on p = {:?}", crate::exact::decision_fields().iter().map(|f| f.field.p()).collect::<Vec<u64>>())
        } else if fields.is_standard() {
            String::new()
        } else {
            format!(" on p = {:?}", fields.primes())
        };
        c.add_rule(&format!("{TREE_SIDE_RULE}{}{on}", d.rule()));
    }
    match d {
        ZeroDecision::Exact { zero, .. }
        | ZeroDecision::Dimensions { zero, .. }
        | ZeroDecision::Numbers { zero, .. } => Ok(zero),
        // a check does not run on the dimensions' decision alone: refused
        d @ ZeroDecision::DimensionsAfterRefusal { .. } => Err(input(format!(
            "{what}: zero test: refused ({})",
            d.record()
        ))),
    }
}

fn eps_power(view: AtomView, e: Symbol) -> Option<i32> {
    match view {
        AtomView::Num(_) => Some(0),
        AtomView::Var(v) if v.get_symbol() == e => Some(1),
        AtomView::Pow(p) => {
            let (b, x) = p.get_base_exp();
            if matches!(b, AtomView::Var(v) if v.get_symbol() == e) {
                format!("{x}").parse().ok()
            } else {
                None
            }
        }
        _ => None,
    }
}

fn has_symbol(view: AtomView, s: Symbol) -> bool {
    let mut found = false;
    view.visitor(&mut |a| {
        if let AtomView::Var(v) = a
            && v.get_symbol() == s
        {
            found = true;
        }
        !found
    });
    found
}

/// `f` with `d = 4 - 2 eps`, as `{e: coefficient of eps^e}` times `eps^shift`
/// (zero coefficients omitted). Refuses a `d` that enters non-polynomially.
///
/// # Errors
///
/// [`BstarError::Input`].
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fields::Space, functional::{Density, LocalFunctional, Occurrence, fresh, heads}};
/// use symbolica::atom::Atom;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let f = model.fields();
/// let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
/// // (d - 4) B_mu B_mu = -2 eps B_mu B_mu
/// let c = Atom::var(heads().d) - Atom::num(4);
/// let x = LocalFunctional::integrate(Density::monomial(f, c * heads().g.call((&mu, &nu)),
///     vec![Occurrence::new("B", vec![mu]), Occurrence::new("B", vec![nu])])?)?;
/// let by = feynkit_renorm::tree_side::eps_coefficients(&model, &x, -1)?;
/// assert_eq!(by.keys().copied().collect::<Vec<_>>(), vec![0]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn eps_coefficients(
    model: &Model,
    f: &LocalFunctional,
    shift: i32,
) -> Result<BTreeMap<i32, LocalFunctional>> {
    let fields = model.fields();
    let d = heads().d;
    let e = eps();
    let x = Atom::var(e);
    let expr = f
        .density()
        .expression()
        .replace_map(|view, _, out| {
            if let AtomView::Var(v) = view
                && v.get_symbol() == d
            {
                **out = Atom::num(4) - Atom::num(2) * Atom::var(e);
            }
        })
        .expand();
    let mut out: BTreeMap<i32, Density> = BTreeMap::new();
    if expr.is_zero() {
        return Ok(BTreeMap::new());
    }
    for (mono, c) in expr.coefficient_list::<u16>(std::slice::from_ref(&x)) {
        let k = eps_power(mono.as_view(), e).ok_or_else(|| {
            input(format!(
                "the dimension d enters non-polynomially: eps monomial {mono}"
            ))
        })?;
        if has_symbol(c.as_view(), e) {
            return Err(input(format!(
                "the dimension d enters non-polynomially (a coefficient keeps eps: {c})"
            )));
        }
        let g = Density::from_expression(fields, &c).map_err(|err| input(err.to_string()))?;
        let slot = out.entry(k + shift).or_insert_with(Density::zero);
        *slot = &*slot + &g;
    }
    let mut res = BTreeMap::new();
    for (k, dens) in out {
        let g = LocalFunctional::integrate(dens).map_err(|err| input(err.to_string()))?;
        if !g.is_zero() {
            res.insert(k, g);
        }
    }
    Ok(res)
}

/// The tree side `{e: functional}` of [`tree_series`], with the power `upto`
/// it was expanded to: an absent `e <= upto` is a computed zero; an
/// `e > upto` was not computed.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TreeSeries {
    /// `e -> [..]_(eps^e)`, in `(1/(16 pi^2))^l` units (no loop factor).
    pub terms: BTreeMap<i32, LocalFunctional>,
    /// The highest power of `eps` computed.
    pub upto: i32,
}

impl TreeSeries {
    /// The coefficient of `eps^e`: `Some(zero)` for a computed zero, `None`
    /// for a power that was not computed (`e > upto`).
    pub fn get(&self, e: i32) -> Option<LocalFunctional> {
        if e > self.upto {
            None
        } else {
            Some(self.terms.get(&e).cloned().unwrap_or_default())
        }
    }
}

/// The singular counterterm `{j: C_j}` of `deltaS<order>` of `store`, without
/// its loop factor (`deltaS^(l) = (1/(16 pi^2))^l sum_j C_j eps^-j`); an
/// absent entry is zero.
///
/// # Errors
///
/// A key with a power of `eta`, a non-negative power of `eps`, a power of `pi`
/// left after the loop factor.
pub fn singular_of(
    model: &Model,
    store: &OrderStore,
    order: u32,
) -> Result<BTreeMap<u32, LocalFunctional>> {
    let mut out = BTreeMap::new();
    let Some(entry) = store.entry(&format!("deltaS{order}")) else {
        return Ok(out);
    };
    for ((r, e), f) in &entry.laurent {
        if *r != 0 || *e >= 0 {
            return Err(input(format!(
                "deltaS{order}: key ({r}, {e}) is not a pole of the singular counterterm"
            )));
        }
        let g = without_loop_factor(model.fields(), f, order).map_err(|x| input(x.to_string()))?;
        out.insert((-*e) as u32, g);
    }
    Ok(out)
}

/// The counterterms `deltaS<L>`, `DeltaS<L>` of `store` for `L < order`,
/// without their loop factors, as the quadratic pieces read them.
fn lower_counterterms(
    model: &Model,
    store: &OrderStore,
    order: u32,
) -> Result<Vec<CountertermEntry>> {
    let mut out = Vec::new();
    for l in 1..order {
        for (stem, role) in [("deltaS", "ct_singular"), ("DeltaS", "ct_finite")] {
            let name = format!("{stem}{l}");
            let Some(e) = store.entry(&name) else {
                continue;
            };
            if e.bookkeeping != Bookkeeping::Common || !e.vertex {
                return Err(input(format!(
                    "{name}: a counterterm of every bookkeeping and a vertex is required for [S_q(C)]"
                )));
            }
            let mut laurent = Vec::new();
            for ((r, k), f) in &e.laurent {
                let g = without_loop_factor(model.fields(), f, l)
                    .map_err(|x| input(format!("{name}: {x}")))?;
                laurent.push(((*r, i64::from(*k)), g));
            }
            out.push(CountertermEntry::new(&name, l as usize, role, laurent));
        }
    }
    Ok(out)
}

/// `{e: [V_(b_d deltaS^(l)) + V_([S_q(C)]^(l)) (+ V_(b_d
/// DeltaS^(l)))]_(eps^e)}`, `-l <= e <= upto`, in `(1/(16 pi^2))^l` units: the
/// tree side of the order-`l` identities, with the explicit `d` of `b_d` and of
/// the coefficients expanded as `d = 4 - 2 eps` against every pole order.
/// `singular`: `{j: C_j}` (default: `deltaS<l>` of `store`, [`singular_of`]);
/// `[S_q(C)]^(l)` from the lower orders of `store`; `restoring`: `DeltaS^(l)`
/// without its loop factor (its `b_d` is added).
///
/// # Errors
///
/// An order below 1; a `d` that enters non-polynomially; a power of `pi` left
/// in `[S_q(C)]^(l)`; the layers below.
pub fn tree_series(
    model: &Model,
    brst: &Brst,
    order: u32,
    store: &OrderStore,
    singular: Option<&BTreeMap<u32, LocalFunctional>>,
    restoring: Option<&LocalFunctional>,
    upto: i32,
) -> Result<TreeSeries> {
    if order < 1 {
        return Err(input(format!("the tree side has order >= 1, got {order}")));
    }
    let own;
    let singular = match singular {
        Some(s) => s,
        None => {
            own = singular_of(model, store, order)?;
            &own
        }
    };
    let mut pieces: Vec<(LocalFunctional, i32)> = Vec::new();
    for (j, c) in singular {
        let img = brst
            .bd_image(c)
            .map_err(|x| input(format!("b_d C_{j}: {x}")))?;
        pieces.push((img, -(*j as i32)));
    }
    let entries = lower_counterterms(model, store, order)?;
    let q = quadratic_pieces(brst, &entries, order as usize)
        .map_err(|x| input(format!("[S_q(C)]^({order}): {x}")))?;
    for (e, f) in q {
        if has_symbol(f.density().expression().as_view(), Symbol::PI) {
            return Err(input(format!(
                "[S_q(C)]^({order}) at eps^{e}: the loop factor (1/(16 pi^2))^{order} does not cancel"
            )));
        }
        pieces.push((f, e as i32));
    }
    if let Some(ds) = restoring {
        let img = brst
            .bd_image(ds)
            .map_err(|x| input(format!("b_d DeltaS^({order}): {x}")))?;
        pieces.push((img, 0));
    }
    let mut acc: BTreeMap<i32, Density> = BTreeMap::new();
    for (f, shift) in &pieces {
        for (e, g) in eps_coefficients(model, f, *shift)? {
            if e <= upto {
                let slot = acc.entry(e).or_insert_with(Density::zero);
                *slot = &*slot + g.density();
            }
        }
    }
    let mut terms = BTreeMap::new();
    for (e, d) in acc {
        if e < -(order as i32) {
            continue;
        }
        let g = LocalFunctional::integrate(d).map_err(|x| input(x.to_string()))?;
        if !g.is_zero() {
            terms.insert(e, g);
        }
    }
    Ok(TreeSeries { terms, upto })
}

fn restrict(f: &LocalFunctional, class: &[String]) -> Result<LocalFunctional> {
    let d = f
        .density()
        .restricted(class)
        .map_err(|e| input(e.to_string()))?;
    LocalFunctional::integrate(d).map_err(|e| input(e.to_string()))
}

fn hatted(model: &Model, f: &LocalFunctional) -> Result<LocalFunctional> {
    let d = f
        .density()
        .evanescent(model.fields())
        .map_err(|e| input(e.to_string()))?;
    LocalFunctional::integrate(d).map_err(|e| input(e.to_string()))
}

/// The classes `T_L` is tested on (C10 (2)): the model's FULL class list of ghost number 1,
/// [`crate::orders::model_fit_classes`] (the class list of a run). It was `leg_classes(model, 1, physical =
/// false)`, which misses the classes only the all-order enumeration adds (seen by the reader of class
/// records): a non-zero tree side there was never tested.
///
/// # Errors
///
/// [`BstarError::Input`]: the enumeration's refusals.
pub fn tree_side_classes(model: &Model) -> Result<Vec<Vec<String>>> {
    crate::orders::model_fit_classes(model, 1).map_err(|e| input(e.to_string()))
}

/// The tree side `tree` restricted to `class` at `eps^n`, `0 <= n <= target - order` (hatted part for `n = 0`),
/// each decided by the certified zero test: `(n, zero)`; with `first`, it stops at the first non-zero power.
///
/// # Errors
///
/// [`BstarError::Input`]: a tree side shallower than `target - order`; the zero test's refusals.
pub fn tree_side_on_class(
    model: &Model,
    tree: &TreeSeries,
    order: u32,
    target: u32,
    class: &[String],
    first: bool,
    counts: &mut crate::dirac_basis::ZeroDecisionCounts,
) -> Result<Vec<(i64, bool)>> {
    let depth = i64::from(target) - i64::from(order);
    if i64::from(tree.upto) < depth {
        return Err(input(format!(
            "T_{order}: the tree side was expanded to eps^{} only; T_L needs eps^n for n <= {depth}",
            tree.upto
        )));
    }
    let mut out = Vec::new();
    for n in 0..=depth.max(-1) {
        let Some(f) = tree.terms.get(&(n as i32)) else {
            out.push((n, true));
            continue;
        };
        let mut part = restrict(f, class)?;
        if n == 0 {
            part = hatted(model, &part)?;
        }
        let zero = zero_counted(
            model,
            &part,
            &format!("T_{order}, class {class:?}, eps^{n}"),
            Some(&mut *counts),
        )?;
        out.push((n, zero));
        if first && !zero {
            break;
        }
    }
    Ok(out)
}

/// `T_L`: the ghost-number-1 classes of [`tree_side_classes`] (the model's full class list) on which `tree` is
/// non-zero at `eps^n`, `0 <= n <= target - order` (hatted part for `n = 0`), by the certified zero test
/// ([`tree_side_on_class`]). A tree side shallower than `target - order` is refused (a class non-zero only at a
/// deeper power would be missed).
///
/// # Errors
///
/// [`BstarError::Input`].
pub fn tree_classes(
    model: &Model,
    tree: &TreeSeries,
    order: u32,
    target: u32,
) -> Result<Vec<Vec<String>>> {
    tree_classes_counted(model, tree, order, target, &mut Default::default())
}

/// [`tree_classes`], counting its zero decisions in `counts`
/// ([`TREE_SIDE_RULE`]).
///
/// # Errors
///
/// As [`tree_classes`].
pub fn tree_classes_counted(
    model: &Model,
    tree: &TreeSeries,
    order: u32,
    target: u32,
    counts: &mut crate::dirac_basis::ZeroDecisionCounts,
) -> Result<Vec<Vec<String>>> {
    let depth = i64::from(target) - i64::from(order);
    if i64::from(tree.upto) < depth {
        return Err(input(format!(
            "T_{order}: the tree side was expanded to eps^{} only; T_L needs eps^n for n <= {depth}",
            tree.upto
        )));
    }
    let mut out = Vec::new();
    for c in tree_side_classes(model)? {
        let parts = tree_side_on_class(model, tree, order, target, &c, true, counts)?;
        if parts.iter().any(|(_, zero)| !zero) {
            out.push(c);
        }
    }
    Ok(out)
}

// ------------------------------------------------------------------------------------------ formation

/// Class sums of one order as functionals: channel -> key `(r, k)` -> value
/// (a vertex functional in `(1/(16 pi^2))^l` units).
pub type FunctionalChannels = BTreeMap<String, BTreeMap<ClassKey, LocalFunctional>>;

fn check_keys(
    keys: &FunctionalChannels,
    order: u32,
    target: u32,
    ghost: crate::constants::Ghost,
    what: &str,
) -> Result<()> {
    let bad: Vec<ClassKey> = keys
        .values()
        .flat_map(|per| per.keys())
        .filter(|(_, k)| !(1..=order).contains(k))
        .copied()
        .collect();
    if !bad.is_empty() {
        return Err(input(format!(
            "{what}: ultraviolet class keys (r, k) have r >= 0 and 1 <= k <= {order} at order {order}, got {bad:?}"
        )));
    }
    // C5 per key under the tagged class rule of this ghost number (crate::constants::ClassAdmission)
    let adm = crate::constants::ClassAdmission {
        order,
        scheme: crate::constants::Scheme::Tagged,
        ghost,
    };
    let window: BTreeSet<ClassKey> = auxiliary_window(order, target)?.into_iter().collect();
    for (name, per) in keys {
        if name == RATIONAL {
            continue;
        }
        for (rk, v) in per {
            if !(window.contains(rk) || rk.0 < rk.1) || v.is_zero() {
                continue;
            }
            // the class key's coordinates read as the admission's i32 by name (never truncated, never skipped)
            let (Ok(r), Ok(k)) = (i32::try_from(rk.0), i32::try_from(rk.1)) else {
                return Err(input(format!("{what}: the class key ({}, {}) does not fit i32", rk.0, rk.1)));
            };
            let admitted = adm
                .admits(name, r, k)
                .map_err(|e| input(format!("{what}: {e}")))?;
            if !admitted {
                let allowed: Vec<&str> = crate::constants::DECLARED
                    .iter()
                    .filter(|d| adm.admits(d.name, r, k).unwrap_or(false))
                    .map(|d| d.name)
                    .collect();
                return Err(BstarError::NonLocal(format!(
                    "{what}: the monomial {name:?} at key ({}, {}) is not admitted at order {order}, ghost number {ghost} (allowed there: {allowed:?}): a non-local remainder",
                    rk.0, rk.1
                )));
            }
        }
    }
    Ok(())
}

fn key_sum(
    per: &BTreeMap<ClassKey, LocalFunctional>,
    pred: impl Fn(i64, i64) -> bool,
) -> Result<LocalFunctional> {
    let parts: Vec<&LocalFunctional> = per
        .iter()
        .filter(|((r, k), _)| pred(i64::from(*r), i64::from(*k)))
        .map(|(_, v)| v)
        .collect();
    sum(&parts)
}

fn entry(
    name: String,
    order: u32,
    role: Role,
    vertex: bool,
    laurent: BTreeMap<LaurentKey, LocalFunctional>,
    model: &Model,
) -> Result<StoreEntry> {
    let unit = pi_unit(order);
    let mut out = Vec::new();
    for (k, v) in laurent {
        let d = v
            .density()
            .scale(model.fields(), &unit)
            .map_err(|e| input(e.to_string()))?;
        out.push((
            k,
            LocalFunctional::integrate(d).map_err(|e| input(e.to_string()))?,
        ));
    }
    let mut e = StoreEntry::new(
        &name,
        order,
        role,
        out,
        "formed from fitted functionals",
    )
    .map_err(|e| input(e.to_string()))?;
    e.bookkeeping = Bookkeeping::B;
    e.vertex = vertex;
    e.check().map_err(|x| input(x.to_string()))?;
    Ok(e)
}

/// The channels a store entry may carry: rational only (named constants are
/// not written; [`crate::writer`]).
fn rational_only(keys: &FunctionalChannels, what: &str) -> Result<()> {
    let other: Vec<&String> = keys
        .iter()
        .filter(|(t, per)| *t != RATIONAL && per.values().any(|v| !v.is_zero()))
        .map(|(t, _)| t)
        .collect();
    if other.is_empty() {
        Ok(())
    } else {
        Err(input(format!(
            "{what}: store entries take the rational channel only, got {other:?}"
        )))
    }
}

/// The breaking on ghost-number-0 class sums given as functionals: the entries
/// `E<l>` (keys `(n, 0)`, `0 <= n <= T - l`, `E[n] = sum_(r-k=n) c0[r, k]`) and
/// `deltaS<l>_eta` (every key `(r, -k)` of the auxiliary window, `-c0[r, k]`),
/// with the loop factor `(1/(16 pi^2))^l` written out.
///
/// # Errors
///
/// `T <= l` (no entry is written); keys outside the ultraviolet range; a
/// non-local monomial; a transcendental channel (not written).
pub fn ghost0_entries(
    model: &Model,
    keys: &FunctionalChannels,
    order: u32,
    target: u32,
) -> Result<Vec<StoreEntry>> {
    if order < 1 || target <= order {
        return Err(input(format!(
            "E{order}: a B* entry of order {order} is written only for a target T > {order} (the target is {target})"
        )));
    }
    check_keys(keys, order, target, crate::constants::Ghost::Zero, "E")?;
    rational_only(keys, &format!("E{order}"))?;
    let empty = BTreeMap::new();
    let per = keys.get(RATIONAL).unwrap_or(&empty);
    let mut e = BTreeMap::new();
    for n in 0..=target - order {
        e.insert((n, 0), key_sum(per, |r, k| r - k == i64::from(n))?);
    }
    let mut aux = BTreeMap::new();
    for (r, k) in auxiliary_window(order, target)? {
        let v = per.get(&(r, k)).cloned().unwrap_or_default();
        aux.insert((r, -(k as i32)), negated(&v)?);
    }
    Ok(vec![
        entry(format!("E{order}"), order, Role::CtFinite, true, e, model)?,
        entry(
            format!("deltaS{order}_eta"),
            order,
            Role::CtSingular,
            false,
            aux,
            model,
        )?,
    ])
}

/// The breaking on ghost-number-1 class sums given as functionals and the tree
/// side `tree` ([`tree_series`]): the pole identity `D_(-j) = 0`, `j = 1..l`,
/// in every channel (certified zero test; never dropped); `hatDelta<l>[n] =
/// sum_(r-k=n) c1[r, k] + [tree]_(eps^n)`, `0 <= n <= T - l`, with `P D_0 = 0`
/// (the four-dimensional part of `hatDelta<l>[0]` is zero, never dropped);
/// `Lambda<l>` on the auxiliary window. The tree must be expanded to at least
/// `eps^(T - l)`.
///
/// # Errors
///
/// As [`ghost0_entries`]; [`BstarError::Identity`] for a failing pole
/// identity or `P D_0 != 0`.
pub fn ghost1_entries(
    model: &Model,
    keys: &FunctionalChannels,
    tree: &TreeSeries,
    order: u32,
    target: u32,
) -> Result<Vec<StoreEntry>> {
    ghost1_entries_counted(model, keys, tree, order, target, &mut Default::default())
}

/// [`ghost1_entries`], counting its zero decisions (the pole identity,
/// `P D_0 = 0`) in `counts` ([`TREE_SIDE_RULE`]).
///
/// # Errors
///
/// As [`ghost1_entries`].
pub fn ghost1_entries_counted(
    model: &Model,
    keys: &FunctionalChannels,
    tree: &TreeSeries,
    order: u32,
    target: u32,
    counts: &mut crate::dirac_basis::ZeroDecisionCounts,
) -> Result<Vec<StoreEntry>> {
    if order < 1 || target <= order {
        return Err(input(format!(
            "hatDelta{order}: a B* entry of order {order} is written only for a target T > {order} (the target is {target})"
        )));
    }
    let depth = target - order;
    if tree.upto < depth as i32 {
        let missing: Vec<i64> = (i64::from(tree.upto).max(-1) + 1..=i64::from(depth)).collect();
        return Err(input(format!(
            "hatDelta: the tree side was expanded to eps^{} only; hatDelta*[n] needs its tree part at eps^n for n <= {depth} (missing n = {missing:?})",
            tree.upto
        )));
    }
    check_keys(keys, order, target, crate::constants::Ghost::One, "hatDelta")?;
    let empty = BTreeMap::new();
    let mut chans: Vec<&String> = keys.keys().collect();
    let rational = RATIONAL.to_owned();
    if !keys.contains_key(RATIONAL) {
        chans.push(&rational);
    }
    for t in chans {
        let per = keys.get(t).unwrap_or(&empty);
        for j in 1..=order {
            let mut d = key_sum(per, |r, k| k - r == i64::from(j))?;
            if t == RATIONAL
                && let Some(v) = tree.terms.get(&-(j as i32))
            {
                d = sum(&[&d, v])?;
            }
            if !zero_counted(
                model,
                &d,
                &format!("hatDelta{order}, eps^-{j}"),
                Some(&mut *counts),
            )? {
                return Err(BstarError::Identity(format!(
                    "hatDelta{order}: the pole identity fails at eps^-{j} (channel {t:?}): sum_(k-r={j}) c1[r, k] + [V_T]_(eps^-{j}) is not zero (never dropped)"
                )));
            }
        }
    }
    rational_only(keys, &format!("hatDelta{order}"))?;
    let per = keys.get(RATIONAL).unwrap_or(&empty);
    let mut hat = BTreeMap::new();
    for n in 0..=depth {
        let lp = key_sum(per, |r, k| r - k == i64::from(n))?;
        let tr = tree.get(n as i32).unwrap_or_default();
        hat.insert((n, 0), sum(&[&lp, &tr])?);
    }
    let d0 = &hat[&(0, 0)];
    let phys = LocalFunctional::integrate(
        d0.density()
            .physical(model.fields())
            .map_err(|e| input(e.to_string()))?,
    )
    .map_err(|e| input(e.to_string()))?;
    if !zero_counted(
        model,
        &phys,
        &format!("hatDelta{order}, key (0, 0)"),
        Some(&mut *counts),
    )? {
        return Err(BstarError::Identity(format!(
            "hatDelta{order}: key (0, 0): P D_0 is not zero (X_{order} + b DeltaS^({order}) != 0; never dropped)"
        )));
    }
    let mut aux = BTreeMap::new();
    for (r, k) in auxiliary_window(order, target)? {
        aux.insert(
            (r, -(k as i32)),
            per.get(&(r, k)).cloned().unwrap_or_default(),
        );
    }
    Ok(vec![
        entry(
            format!("hatDelta{order}"),
            order,
            Role::Breaking,
            true,
            hat,
            model,
        )?,
        entry(
            format!("Lambda{order}"),
            order,
            Role::Breaking,
            false,
            aux,
            model,
        )?,
    ])
}

// ------------------------------------------------------------------------------------------ glue

/// The class keys `(r, k)` that the formation of order `order` at target
/// `target` reads, for both ghost numbers: the auxiliary window (it holds the
/// pole keys `k - r >= 1`, the keys `r - k = n`, `0 <= n <= T - L`, of the
/// remainders and of the auxiliary entries).
///
/// # Errors
///
/// [`BstarError::Input`] for `T <= L` (nothing is formed).
pub fn formation_keys(order: u32, target: u32) -> Result<Vec<ClassKey>> {
    let keys = auxiliary_window(order, target)?;
    if keys.is_empty() {
        return Err(input(format!(
            "order {order}: no B* entry is formed for the target {target}"
        )));
    }
    Ok(keys)
}

/// One [`LocalMatch`] per class key: the readout `c[r, k]` of `data`
/// ([`Readout::kf`]) fitted on the all-order basis of ghost number `ghost`
/// ([`all_order`]) on `classes` (default: [`crate::orders::fit_classes`];
/// with an explicit list, the elements on none of its classes are left out
/// of the fit), every channel of the order.
///
/// # Errors
///
/// [`BstarError::Input`] naming the key and the ghost number (the fit's
/// refusals: a class the elements do not cover, a non-admitted monomial, a
/// failed verification).
pub fn fit_keys(
    ctx: &OrderContext,
    data: &dyn ClassData,
    ghost: i32,
    keys: &[ClassKey],
    classes: &crate::orders::ClassSelection,
    opts: &FitOptions,
) -> Result<BTreeMap<ClassKey, LocalMatch>> {
    let basis = all_order(ctx, ghost).map_err(|e| input(format!("ghost number {ghost}: {e}")))?;
    fit_keys_with_basis(ctx, data, ghost, keys, classes, all_order_elements(&basis), opts)
}

/// [`fit_keys`] on GIVEN columns `els` (elements of a basis of ghost number `ghost`) instead of the all-order basis:
/// the fit of the direct closing, whose columns `direct_closing::fit_basis` selects (the full all-order basis, or
/// its barred selection on physical-only ghost-one data). [`fit_keys`] is its call with the elements of
/// [`all_order`]: the same fit, the same columns.
///
/// # Errors
///
/// As [`fit_keys`].
pub fn fit_keys_with_basis(
    ctx: &OrderContext,
    data: &dyn ClassData,
    ghost: i32,
    keys: &[ClassKey],
    classes: &crate::orders::ClassSelection,
    mut els: Vec<crate::matching::Element>,
    opts: &FitOptions,
) -> Result<BTreeMap<ClassKey, LocalMatch>> {
    if let crate::orders::ClassSelection::Subset { classes: cls, .. } = classes {
        // a named subset: the elements on none of those classes are not in the fit
        let given: BTreeSet<Vec<String>> = cls.iter().cloned().map(sorted_class).collect();
        els.retain(|e| {
            e.classes
                .iter()
                .any(|c| given.contains(&sorted_class(c.clone())))
        });
    }
    // the data's form decides the readout of a key: on direct data (0, 0) is `constant()` (crate::direct)
    let form = data
        .form()
        .map_err(|e| input(format!("ghost number {ghost}: {e}")))?;
    let mut out = BTreeMap::new();
    for &(r, k) in keys {
        let what = format!("key ({r}, {k}), ghost number {ghost}");
        let ro = Readout::of_key(form, r as i32, k as i32)
            .map_err(|e| input(format!("{what}: {e}")))?;
        let m = match_local(ctx, data, &[ro], &els, classes, opts)
            .map_err(|e| input(format!("{what}: {e}")))?;
        out.insert((r, k), m);
    }
    Ok(out)
}

/// The key-text bound of the forest data of `classes`: every key `c[r, k]` the run delivers for a
/// class ([`crate::forest_keys::RecordSource::package_atoms`]) counted on its text (exact
/// reduction, [`crate::dirac_basis::declaration_from_keys`]), the maximal bounds per class
/// ([`crate::orders::BoundSet`], never the componentwise maximum), each with the first key that
/// carries it; and the number of keys per bound. Wrap the class data in
/// [`crate::orders::KeyTextData`] with it: the per-key fits then record the bound and its source
/// ("key text"), and a class the dimensions up to the fingerprinter's limit do not decide is
/// refused by name.
///
/// # Errors
///
/// [`BstarError::Input`] naming the class: a class the run did not generate, a
/// record that does not parse, a key the reduction refuses.
pub fn forest_key_text_bound(
    model: &Model,
    src: &crate::forest_keys::RecordSource<'_>,
    classes: &[Vec<String>],
    by: &str,
) -> Result<(KeyTextBound, BTreeMap<TermBound, usize>)> {
    let mut out: BTreeMap<Vec<String>, ClassKeyBound> = BTreeMap::new();
    let mut by_bound: BTreeMap<TermBound, usize> = BTreeMap::new();
    for c in classes {
        let name = c.join(" ");
        let legs = crate::functional::standard_legs(model.fields(), c)
            .map_err(|e| input(format!("class {name}: legs: {e}")))?;
        let atoms = src
            .package_atoms(c, &legs)
            .map_err(|e| input(format!("class {name}: key text: {e}")))?;
        let mut cb = ClassKeyBound {
            bounds: crate::orders::BoundSet::default(),
            keys: 0,
        };
        for (pos, (r, k), a) in &atoms {
            let b = crate::dirac_basis::declaration_from_keys(std::slice::from_ref(a), by)
                .map_err(|e| input(format!("class {name}, record {pos}, key ({r}, {k}): {e}")))?
                .bound;
            *by_bound.entry(b).or_insert(0) += 1;
            // the maximal bounds of the class's keys, each with its first key
            cb.bounds
                .insert(b, Some(format!("record {pos}, key ({r}, {k})")));
            cb.keys += 1;
        }
        out.insert(sorted_class(c.clone()), cb);
    }
    Ok((
        KeyTextBound {
            classes: out,
            by: by.to_owned(),
        },
        by_bound,
    ))
}

fn sorted_class(mut c: Vec<String>) -> Vec<String> {
    c.sort();
    c
}

fn canonical_classes(classes: impl IntoIterator<Item = Vec<String>>) -> Vec<Vec<String>> {
    let set: BTreeSet<Vec<String>> = classes
        .into_iter()
        .map(|mut c| {
            c.sort();
            c
        })
        .collect();
    set.into_iter().collect()
}

/// The glue from the fits to the formation: `matches` (one [`LocalMatch`] of
/// the single readout `c[r, k]` per key `(r, k)`) as [`FunctionalChannels`]
/// (`channel -> (r, k) -> LocalMatch::functional`), with the classes the data
/// were read on (every key's, canonical; computed zeros included).
///
/// # Errors
///
/// [`BstarError::Input`]: a match made from a subset of the classes;
/// a match whose readout is not `c[r, k]` of its key;
/// matches of several ghost numbers; the functional layer.
pub fn key_channels(
    ctx: &OrderContext,
    matches: &BTreeMap<ClassKey, LocalMatch>,
) -> Result<(FunctionalChannels, Vec<Vec<String>>)> {
    key_channels_in(ctx, matches, crate::direct::DataForm::Tagged)
}

/// [`key_channels`] of fits of data of form `form`: each match must read the readout [`fit_keys`] reads its key by
/// on such data ([`Readout::of_key`]: on direct data the key `(0, 0)` is `constant()`), the same in both places.
///
/// # Errors
///
/// As [`key_channels`].
pub fn key_channels_in(
    ctx: &OrderContext,
    matches: &BTreeMap<ClassKey, LocalMatch>,
    form: crate::direct::DataForm,
) -> Result<(FunctionalChannels, Vec<Vec<String>>)> {
    let (out, classes, _) = channels_of(ctx, matches, false, form)?;
    Ok((out, classes))
}

/// [`key_channels`] for a READOUT on a named subset of the classes (the
/// per-class readouts and the partial closing of the loop): a match made
/// from a subset is read, and its mark is returned (`key (r, k): <the
/// subset's record>`, one per marked key) for the caller to carry in its
/// result. Never the content of a complete store: [`form_order`] and
/// [`key_channels`] still refuse such matches.
///
/// # Errors
///
/// As [`key_channels`], without the refusal of a subset.
pub fn key_channels_marked(
    ctx: &OrderContext,
    matches: &BTreeMap<ClassKey, LocalMatch>,
) -> Result<(FunctionalChannels, Vec<Vec<String>>, Vec<String>)> {
    channels_of(ctx, matches, true, crate::direct::DataForm::Tagged)
}

/// Whether [`channels`] reads a fit made from a named subset of the classes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Subsets {
    /// A fit made from a subset is refused: it is never the content of a complete order.
    Refuse,
    /// Read, its mark returned (a readout on a named subset, never a closing).
    Read,
}

/// THE glue from the fits to the readouts of the direct closing: [`key_channels_in`] with the treatment of subset
/// fits named ([`Subsets`]); it reads the matches and forms no column. Returns the channels, the classes read
/// (canonical) and the subset marks (empty with [`Subsets::Refuse`]).
///
/// # Errors
///
/// As [`key_channels`] (with [`Subsets::Read`], without the refusal of a subset).
pub fn channels(
    ctx: &OrderContext,
    matches: &BTreeMap<ClassKey, LocalMatch>,
    form: crate::direct::DataForm,
    subsets: Subsets,
) -> Result<(FunctionalChannels, Vec<Vec<String>>, Vec<String>)> {
    channels_of(ctx, matches, subsets == Subsets::Read, form)
}

fn channels_of(
    ctx: &OrderContext,
    matches: &BTreeMap<ClassKey, LocalMatch>,
    read_subsets: bool,
    form: crate::direct::DataForm,
) -> Result<(FunctionalChannels, Vec<Vec<String>>, Vec<String>)> {
    let mut out: FunctionalChannels = BTreeMap::new();
    let mut classes: Vec<Vec<String>> = Vec::new();
    let mut ghosts = BTreeSet::new();
    let mut marks = Vec::new();
    for (&(r, k), m) in matches {
        // a fit made from a subset of the classes is never the content of a complete store
        if let Some(sub) = &m.subset {
            if !read_subsets {
                return Err(input(format!(
                    "key ({r}, {k}): a fit made from a {sub} is not a complete store (refused)"
                )));
            }
            marks.push(format!("key ({r}, {k}): {sub}"));
        }
        // the readout fit_keys reads this key by on data of this form (crate::direct: (0, 0) of direct data is
        // constant()); the same function in both places
        let want = Readout::of_key(form, r as i32, k as i32).map_err(|e| input(e.to_string()))?;
        if m.readouts != [want] {
            return Err(input(format!(
                "key ({r}, {k}): the match reads {:?}, not c[{r}, {k}] alone (refused)",
                m.readouts
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
            )));
        }
        for c in &m.classes {
            ghosts.insert(
                crate::matching::ghost_number(ctx.model, c)
                    .map_err(|e| input(format!("key ({r}, {k}): {e}")))?,
            );
        }
        for ch in m.channels.keys() {
            let f = m
                .functional(ctx, ch)
                .map_err(|e| input(format!("key ({r}, {k}), channel {ch:?}: {e}")))?;
            out.entry(ch.clone()).or_default().insert((r, k), f);
        }
        classes.extend(m.classes.iter().cloned());
    }
    if ghosts.len() > 1 {
        return Err(input(format!(
            "the matches hold classes of several ghost numbers {ghosts:?} (refused)"
        )));
    }
    Ok((out, canonical_classes(classes), marks))
}

/// The B\* entries of one order formed from fits of a real run
/// ([`form_order`]): the entries, the classes to record per entry, the tree
/// side and `T_L`.
#[derive(Clone, Debug)]
pub struct FormedOrder {
    /// `E<L>`, `deltaS<L>_eta`, `hatDelta<L>`, `Lambda<L>`.
    pub entries: Vec<StoreEntry>,
    /// `E<L>` -> the ghost-0 classes read; `hatDelta<L>` -> the ghost-1
    /// classes read together with `T_L` (canonical).
    pub classes: BTreeMap<String, Vec<Vec<String>>>,
    /// The tree side, to `eps^(T - L)`.
    pub tree: TreeSeries,
    /// `T_L`.
    pub tree_classes: Vec<Vec<String>>,
    /// The order `L`.
    pub order: u32,
    /// The decisions of the per-key fits read (each key of data delivered with
    /// key text: [`crate::orders::KEYS_BY_DIMENSIONS`]), under the selection
    /// of [`OrderContext::decision_rule`]; written by [`FormedOrder::record`].
    pub zero_decisions: crate::dirac_basis::ZeroDecisionCounts,
}

impl crate::dirac_basis::MatchDecisions for FormedOrder {
    fn decision_order(&self) -> u32 {
        self.order
    }
    fn zero_decision_counts(&self) -> crate::dirac_basis::ZeroDecisionCounts {
        self.zero_decisions.clone()
    }
}

impl FormedOrder {
    /// Adds the entries to `store`, records their classes and the zero
    /// decisions ([`OrderStore::record_match_decisions`]; returned: the run
    /// report's lines). The store's
    /// remainder classes are vertex classes (at least two legs): a one-leg
    /// class read (e.g. `gh_B`, a computed zero) is left out of the record
    /// only when the entry has no term on it; a term on it is refused.
    ///
    /// # Errors
    ///
    /// The store's refusals; an entry with a term on a one-leg class.
    pub fn record(&self, store: &mut OrderStore, model: &Model) -> Result<Vec<String>> {
        for e in &self.entries {
            store.add(e.clone()).map_err(|e| input(e.to_string()))?;
        }
        for (name, cs) in &self.classes {
            let (multi, single): (Vec<Vec<String>>, Vec<Vec<String>>) =
                cs.iter().cloned().partition(|c| c.len() >= 2);
            if !single.is_empty()
                && let Some(e) = self.entries.iter().find(|e| &e.name == name)
            {
                for key in e.laurent.keys() {
                    let by = e
                        .coefficient(*key)
                        .by_class()
                        .map_err(|x| input(format!("{name} {key:?}: {x}")))?;
                    let nonzero: BTreeSet<Vec<String>> = by
                        .into_iter()
                        .filter(|(_, f)| !f.is_zero())
                        .map(|(c, _)| sorted_class(c))
                        .collect();
                    for c in &single {
                        if nonzero.contains(&sorted_class(c.clone())) {
                            return Err(input(format!(
                                "{name} {key:?}: a term on the one-leg class {c:?} (not a vertex class of the store): refused"
                            )));
                        }
                    }
                }
            }
            store
                .record_classes(name, &multi, model.fields())
                .map_err(|e| input(format!("{name}: {e}")))?;
        }
        store
            .record_match_decisions(self)
            .map_err(|e| input(e.to_string()))
    }
}

/// The breaking on the fits of a real run: the per-key fits `ghost0`, `ghost1`
/// ([`fit_keys`]; every key of [`formation_keys`] required, an absent key is
/// refused, never zero) through [`key_channels`] into [`ghost0_entries`], the
/// tree side [`tree_series`] to `eps^(T - L)` (`singular`, `restoring` and the
/// lower orders of `store` as there) into [`ghost1_entries`] (the pole identity
/// and `P D_0 = 0` decided there), and `T_L` ([`tree_classes`]). The order is
/// `ctx.order`.
///
/// # Errors
///
/// A missing key; the refusals of the steps.
pub fn form_order(
    ctx: &OrderContext,
    ghost0: &BTreeMap<ClassKey, LocalMatch>,
    ghost1: &BTreeMap<ClassKey, LocalMatch>,
    store: &OrderStore,
    singular: Option<&BTreeMap<u32, LocalFunctional>>,
    restoring: Option<&LocalFunctional>,
    target: u32,
) -> Result<FormedOrder> {
    let l = ctx.order;
    let model = ctx.model;
    // a fit made from a subset of the classes never closes an order
    for (g, m) in [(0, ghost0), (1, ghost1)] {
        let subsets: Vec<String> = m
            .iter()
            .filter_map(|(k, x)| x.subset.as_ref().map(|s| format!("key {k:?}: {s}")))
            .collect();
        if !subsets.is_empty() {
            return Err(input(format!(
                "order {l}, ghost number {g}: fits made from a subset of the classes cannot close an order: {} (refused)",
                subsets.join("; ")
            )));
        }
    }
    let keys = formation_keys(l, target)?;
    for (g, m) in [(0, ghost0), (1, ghost1)] {
        let missing: Vec<&ClassKey> = keys.iter().filter(|k| !m.contains_key(k)).collect();
        if !missing.is_empty() {
            return Err(input(format!(
                "order {l}, ghost number {g}: no fit of the class keys {missing:?}; the formation at target {target} reads every key of the window (refused, never zero)"
            )));
        }
    }
    let (c0, cl0) = key_channels(ctx, ghost0)?;
    let (c1, cl1) = key_channels(ctx, ghost1)?;
    let mut entries = ghost0_entries(model, &c0, l, target)?;
    let tree = tree_series(
        model,
        &ctx.brst,
        l,
        store,
        singular,
        restoring,
        (target - l) as i32,
    )?;
    // the tree side's own zero decisions (pole identity, P D_0 = 0, T_L) are
    // counted apart from the fits' as `tree side: <rule>`
    let mut zero_decisions = crate::dirac_basis::ZeroDecisionCounts::of(&ctx.decision_rule, []);
    entries.extend(ghost1_entries_counted(
        model,
        &c1,
        &tree,
        l,
        target,
        &mut zero_decisions,
    )?);
    let tl = tree_classes_counted(model, &tree, l, target, &mut zero_decisions)?;
    let hat = canonical_classes(cl1.into_iter().chain(tl.iter().cloned()));
    for m in ghost0.values().chain(ghost1.values()) {
        if let Some(rule) = m
            .dimensions
            .data_bound
            .as_ref()
            .and_then(crate::orders::BoundRecord::decision)
        {
            zero_decisions.add_rule(rule);
        }
    }
    Ok(FormedOrder {
        entries,
        classes: BTreeMap::from([(format!("E{l}"), cl0), (format!("hatDelta{l}"), hat)]),
        tree,
        tree_classes: tl,
        order: l,
        zero_decisions,
    })
}

// ------------------------------------------------------------------------------------------ components

fn project_axis(a: &FieldArray, axis: usize, proj: &FieldArray, field: &PrimeField) -> FieldArray {
    let shape = a.shape().to_vec();
    let mut out = FieldArray::zeros(&shape);
    let total: usize = shape.iter().product();
    let dim = shape[axis];
    let mut idx = vec![0usize; shape.len()];
    for flat in 0..total {
        let mut rest = flat;
        for (d, s) in shape.iter().enumerate().rev() {
            idx[d] = rest % s;
            rest /= s;
        }
        let x = a.get(&idx);
        if x == 0 {
            continue;
        }
        let b = idx[axis];
        let mut tgt = idx.clone();
        for row in 0..dim {
            let pv = proj.get(&[row, b]);
            if pv != 0 {
                tgt[axis] = row;
                let v = field.add(out.get(&tgt), field.mul(pv, x));
                out.set(&tgt, v);
            }
        }
    }
    out
}

fn component_of(model: &Model, f: &LocalFunctional, class: &[String]) -> Result<String> {
    let fe = |e: crate::fingerprint::FingerprintError| input(e.to_string());
    let fp = Fingerprinter::new(model, PrimeField::standard(), 6).map_err(fe)?;
    let smp = fp.samples(class, 3, 97).map_err(fe)?;
    let fields = model.fields();
    let mut spinor: Vec<(usize, String, Chirality, Vec<usize>)> = Vec::new();
    for (i, leg) in smp.legs().iter().enumerate() {
        let fi = fields
            .get(&leg.field)
            .ok_or_else(|| input(format!("unknown field {}", leg.field)))?;
        let axes: Vec<usize> = fi
            .slots
            .iter()
            .enumerate()
            .filter(|(_, s)| s.space == Space::Spinor)
            .map(|(a, _)| a + 1)
            .collect();
        if !axes.is_empty() {
            let c = spinor_chirality(model, fi).map_err(|e| input(e.to_string()))?;
            spinor.push((i, leg.field.clone(), c, axes));
        }
    }
    if spinor.is_empty() {
        return Ok("the class (no fermion leg)".into());
    }
    let n = smp.n();
    let moms: Vec<Vec<Vec<u64>>> = (0..n)
        .map(|j| {
            smp.legs()
                .iter()
                .map(|leg| {
                    let m = &smp.momenta()[&leg.momentum];
                    (0..m.shape()[1]).map(|mu| m.get(&[j, mu])).collect()
                })
                .collect()
        })
        .collect();
    let (pl, pr) = fp.representation().projectors();
    let s = spinor.len();
    for mask in 0..(1usize << s) {
        let mut pols = smp.polarisations().to_vec();
        let mut names = Vec::new();
        for (pos, (i, name, c, axes)) in spinor.iter().enumerate() {
            let sterile = (mask >> (s - 1 - pos)) & 1 == 1;
            let c = if sterile { c.opposite() } else { *c };
            let proj = if c == Chirality::Left { pl } else { pr };
            for &ax in axes {
                pols[*i] = project_axis(&pols[*i], ax, proj, fp.field());
            }
            names.push(format!(
                "{name}: {}",
                if sterile { "sterile" } else { "physical" }
            ));
        }
        let projected = fp
            .explicit_samples(class, &moms, pols, Some(smp.parameters().clone()))
            .map_err(fe)?;
        if fp
            .functional(f, &projected)
            .map_err(fe)?
            .iter()
            .any(|&x| x != 0)
        {
            return Ok(names.join(", "));
        }
    }
    Ok("a component the chirality projections do not separate".into())
}

/// The first chiral component (physical / sterile per fermion leg, in the
/// order of the class's legs) on which `f` does not vanish on `class`
/// (samples in `D = 6` projected leg by leg with `P_L` / `P_R`, as the
/// oracle's `_component`); a failure to decide is named in the text.
pub fn chiral_component(model: &Model, f: &LocalFunctional, class: &[String]) -> String {
    component_of(model, f, class).unwrap_or_else(|e| format!("not determined ({e})"))
}

// ------------------------------------------------------------------------------------------ checks

/// The store coordinates of a slot that THE STORE rule reads ([`crate::constants::admitted_in_store`]): the entry's
/// role and bookkeeping, and the store key.
pub type StoreSlot = (Role, Bookkeeping, LaurentKey);

/// A stored coefficient without its loop factor, split by the named constants
/// it carries (linear in each): `{channel: functional}`; C5: a constant that
/// THE STORE rule does not admit in the slot `slot` at `loop_order`
/// ([`crate::constants::admitted_in_store`]) is refused naming `what`.
///
/// # Errors
///
/// [`BstarError::Insertability`].
pub fn unit_channels(
    model: &Model,
    f: &LocalFunctional,
    loop_order: u32,
    slot: StoreSlot,
    what: &str,
) -> Result<BTreeMap<String, LocalFunctional>> {
    unit_channels_typed(model, f, loop_order, slot, what).map_err(BstarError::from)
}

/// Why [`unit_channels_typed`] refused, TYPED (the direct closing's C5 names its refusal by this variant, never by the
/// text); each carries the [`BstarError`] that [`unit_channels`] returns, text unchanged.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum UnitChannelsRefusal {
    /// C5: named constants not admitted at the order.
    NotAdmitted(BstarError),
    /// Every other refusal (the loop factor, the admitted set, the density).
    Layer(BstarError),
}

impl From<UnitChannelsRefusal> for BstarError {
    fn from(r: UnitChannelsRefusal) -> Self {
        match r {
            UnitChannelsRefusal::NotAdmitted(e) | UnitChannelsRefusal::Layer(e) => e,
        }
    }
}

/// [`unit_channels`] with its refusal TYPED ([`UnitChannelsRefusal`]): the same split, the same texts.
///
/// # Errors
///
/// [`UnitChannelsRefusal::NotAdmitted`]; [`UnitChannelsRefusal::Layer`].
pub fn unit_channels_typed(
    model: &Model,
    f: &LocalFunctional,
    loop_order: u32,
    slot: StoreSlot,
    what: &str,
) -> std::result::Result<BTreeMap<String, LocalFunctional>, UnitChannelsRefusal> {
    let layer = UnitChannelsRefusal::Layer;
    let ins = |m: String| BstarError::Insertability(format!("{what}: {m}"));
    let g = without_loop_factor(model.fields(), f, loop_order).map_err(|e| layer(ins(e.to_string())))?;
    let expr = g.density().expression().expand();
    // The constants by identity, not by prefix: the native check (no float, no foreign constant, no unknown store
    // scalar), linear in the declared constants, each channel a declared constant's store symbol (a model parameter
    // merely named `zeta...` is a parameter), admitted in the slot by THE STORE rule
    let refused = |e: crate::constants::ConstantError| UnitChannelsRefusal::NotAdmitted(ins(format!("{e} (C5)")));
    crate::constants::check_native(&expr, "the coefficient").map_err(refused)?;
    let declared = crate::constants::in_store(&expr);
    if !declared.is_empty() {
        crate::constants::split_linear(&expr).map_err(refused)?;
    }
    let present: BTreeMap<String, Symbol> =
        declared.into_iter().map(|d| (d.name.to_owned(), d.store_symbol())).collect();
    let (role, bookkeeping, key) = slot;
    let admitted = crate::constants::admitted_in_store(role, bookkeeping, loop_order, key);
    let bad: Vec<&String> = present
        .keys()
        .filter(|t| !admitted.iter().any(|d| d.name == t.as_str()))
        .collect();
    if !bad.is_empty() {
        return Err(UnitChannelsRefusal::NotAdmitted(ins(format!(
            "the constants {bad:?} are not admitted in the store key {key:?} of role {}, bookkeeping {}, loop order {loop_order} (feynkit_renorm::constants::STORE_ADMISSIONS; C5, non-local)",
            role.as_str(),
            bookkeeping.as_str()
        ))));
    }
    let at = |one: Option<Symbol>| -> Atom {
        expr.replace_map(|view, _, out| {
            if let AtomView::Var(v) = view
                && present.values().any(|s| *s == v.get_symbol())
            {
                **out = Atom::num(i64::from(Some(v.get_symbol()) == one));
            }
        })
    };
    let fl = |a: &Atom| -> Result<LocalFunctional> {
        LocalFunctional::integrate(
            Density::from_expression(model.fields(), a).map_err(|e| ins(e.to_string()))?,
        )
        .map_err(|e| ins(e.to_string()))
    };
    let base = fl(&at(None)).map_err(layer)?;
    let mut out = BTreeMap::new();
    for (t, s) in &present {
        let part = minus(&fl(&at(Some(*s))).map_err(layer)?, &base).map_err(layer)?;
        out.insert(t.clone(), part);
    }
    out.insert(RATIONAL.to_owned(), base);
    Ok(out)
}

fn ins(msg: String) -> BstarError {
    BstarError::Insertability(msg)
}

/// C6 on a store of functionals: C5 on every coefficient of a B\* entry; for
/// every `L <= T - 1`: `hatDelta<L>` needs `Lambda<L>`, `E<L>` needs
/// `deltaS<L>_eta`, and `E<L>[n] + sum_(r-k=n) deltaS<L>_eta[(r, -k)]` is zero
/// in every channel for `0 <= n <= T - L` (certified zero test).
///
/// # Errors
///
/// [`BstarError::Insertability`] naming the entry, key and channel.
pub fn check_stored_identities(model: &Model, store: &OrderStore) -> Result<()> {
    let t = store.target();
    for e in store.entries() {
        if crate::checks::bstar_name(&e.name).is_some() {
            for (k, f) in &e.laurent {
                unit_channels(
                    model,
                    f,
                    e.loop_order,
                    (e.role, e.bookkeeping, *k),
                    &format!("entry '{}', key {k:?}", e.name),
                )?;
            }
        }
    }
    for l in 1..t {
        if store.entry(&format!("hatDelta{l}")).is_some()
            && store.entry(&format!("Lambda{l}")).is_none()
        {
            return Err(ins(format!(
                "the store has hatDelta{l} but no Lambda{l} (its auxiliary keys)"
            )));
        }
        let Some(e) = store.entry(&format!("E{l}")) else {
            continue;
        };
        let aux = store.entry(&format!("deltaS{l}_eta")).ok_or_else(|| {
            ins(format!(
                "the store has E{l} but no deltaS{l}_eta (its auxiliary keys)"
            ))
        })?;
        for n in 0..=t - l {
            let mut parts = vec![e.coefficient((n, 0))];
            for (rk, f) in &aux.laurent {
                if i64::from(rk.0) + i64::from(rk.1) == i64::from(n) {
                    parts.push(f.clone());
                }
            }
            let refs: Vec<&LocalFunctional> = parts.iter().collect();
            let total = sum(&refs)?;
            let what = format!("entry 'E{l}', key ({n}, 0)");
            for (ch, g) in unit_channels(model, &total, l, (e.role, e.bookkeeping, (n, 0)), &what)? {
                if !zero(model, &g, &what)? {
                    return Err(ins(format!(
                        "{what}, channel {ch:?}: E{l}[{n}] differs from -sum_(r-k={n}) deltaS{l}_eta[(r, -k)] (a truncated or shifted E{l}; C6)"
                    )));
                }
            }
        }
    }
    Ok(())
}

/// C10 (b) on a store of functionals: for every `L <= T - 1` with `hatDelta<L>`
/// stored, every class recorded for it and every `0 <= n <= T - L`:
/// `hatDelta<L>[n]` minus its loop part (the `Lambda<L>` keys with `r - k =
/// n`), in loop-factor units, equals `trees[L]` at `eps^n` on the class (hatted
/// part for `n = 0`), by the certified zero test. A missing tree side of such
/// an order, or one shallower than `T - L`, is refused (a check that lacks an
/// input refuses).
///
/// # Errors
///
/// [`BstarError::Coverage`] naming the order, class, key, the part
/// (four-dimensional or hatted) and the chiral component
/// ([`chiral_component`]) that differs; a store with `hatDelta<L>` and no
/// recorded class of it is refused.
pub fn check_tree_parts(
    model: &Model,
    store: &OrderStore,
    trees: &BTreeMap<u32, TreeSeries>,
) -> Result<()> {
    let t = store.target();
    let cov = BstarError::Coverage;
    for l in 1..t {
        let Some(hat) = store.entry(&format!("hatDelta{l}")) else {
            continue;
        };
        let tree = trees.get(&l).ok_or_else(|| {
            cov(format!(
                "order {l}: the tree side is not given; C10 (b) cannot run on hatDelta{l} (refused)"
            ))
        })?;
        if i64::from(tree.upto) < i64::from(t - l) {
            return Err(cov(format!(
                "order {l}: the tree side was expanded to eps^{} only; C10 (b) needs eps^n for n <= {} (refused)",
                tree.upto,
                t - l
            )));
        }
        let lam = store.entry(&format!("Lambda{l}"));
        let classes = store
            .remainder_classes()
            .get(&format!("hatDelta{l}"))
            .cloned()
            .unwrap_or_default();
        if classes.is_empty() {
            return Err(cov(format!(
                "order {l}: the store records no class of hatDelta{l}; C10 (b) has nothing to run on (refused)"
            )));
        }
        for c in &classes {
            for n in 0..=t - l {
                let mut total = hat.coefficient((n, 0));
                if let Some(lam) = lam {
                    for (rk, f) in &lam.laurent {
                        if i64::from(rk.0) + i64::from(rk.1) == i64::from(n) {
                            total = minus(&total, f)?;
                        }
                    }
                }
                let total = without_loop_factor(model.fields(), &total, l)
                    .map_err(|e| cov(format!("order {l}, key ({n}, 0): {e}")))?;
                let total = minus(&total, &tree.get(n as i32).unwrap_or_default())?;
                let part = restrict(&total, c)?;
                let what = format!("order {l}, class {c:?}, key ({n}, 0)");
                let hatted_part = hatted(model, &part)?;
                if !zero(model, &hatted_part, &what)? {
                    return Err(cov(format!(
                        "{what}: hatDelta{l} minus its loop part differs from the tree coefficient at eps^{n} on the hatted part, component {} (C10 (b))",
                        chiral_component(model, &hatted_part, c)
                    )));
                }
                if n > 0 {
                    let phys = minus(&part, &hatted_part)?;
                    if !zero(model, &phys, &what)? {
                        return Err(cov(format!(
                            "{what}: hatDelta{l} minus its loop part differs from the tree coefficient at eps^{n} on the four-dimensional part, component {} (C10 (b))",
                            chiral_component(model, &phys, c)
                        )));
                    }
                }
            }
        }
    }
    Ok(())
}

/// C11 on stores of functionals: `new` (rebuilt for a target `>= old.target()`)
/// agrees with `old` on every key of the certified window of `old` (an absent
/// key is a zero), for every entry of `old`; both stores hold only keys of
/// their windows ([`check_bstar_keys`] at their own targets). Values are
/// compared in loop-factor units by the certified zero test.
///
/// # Errors
///
/// [`BstarError::Insertability`] naming the entry and the key.
pub fn check_prefix(model: &Model, old: &OrderStore, new: &OrderStore) -> Result<()> {
    if new.target() < old.target() {
        return Err(ins(format!(
            "C11: the new store has target {} < {}",
            new.target(),
            old.target()
        )));
    }
    for (which, st) in [("old", old), ("new", new)] {
        check_bstar_keys(&key_skeleton(st), true).map_err(|e| {
            ins(format!(
                "C11: the {which} store (target {}): {e}",
                st.target()
            ))
        })?;
    }
    let t = old.target();
    for e in old.entries() {
        let f = new.entry(&e.name).ok_or_else(|| {
            ins(format!(
                "C11: entry '{}' of the old store is missing in the new one",
                e.name
            ))
        })?;
        let l = e.loop_order;
        let mut window: BTreeSet<LaurentKey> = if e.bookkeeping == Bookkeeping::B && e.vertex {
            (0..=t.saturating_sub(l))
                .filter(|_| t >= l)
                .map(|n| (n, 0))
                .collect()
        } else if e.bookkeeping == Bookkeeping::B {
            if t > l {
                auxiliary_window(l, t)?
                    .into_iter()
                    .map(|(r, k)| (r, -(k as i32)))
                    .collect()
            } else {
                BTreeSet::new()
            }
        } else {
            e.laurent.keys().chain(f.laurent.keys()).copied().collect()
        };
        window.extend(e.laurent.keys().copied());
        for key in window {
            let d = minus(&e.coefficient(key), &f.coefficient(key))?;
            let d = without_loop_factor(model.fields(), &d, l)
                .map_err(|x| ins(format!("C11: entry '{}', key {key:?}: {x}", e.name)))?;
            if !zero(model, &d, &format!("C11: entry '{}', key {key:?}", e.name))? {
                return Err(ins(format!(
                    "C11: entry '{}', key {key:?}: the store rebuilt for target {} differs from the store of target {t} (a prefix is required)",
                    e.name,
                    new.target()
                )));
            }
        }
    }
    Ok(())
}

/// The store's loop-factor helper for tests and callers: `f` times
/// `(1/(16 pi^2))^order`.
///
/// # Errors
///
/// The functional layer.
pub fn with_loop_factor(model: &Model, f: &LocalFunctional, order: u32) -> Result<LocalFunctional> {
    let d = f
        .density()
        .scale(model.fields(), &pi_unit(order))
        .map_err(|e| input(e.to_string()))?;
    LocalFunctional::integrate(d).map_err(|e| input(e.to_string()))
}
