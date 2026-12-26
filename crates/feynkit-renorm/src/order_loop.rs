//! The order loop: for `L = 1, ..., T` in turn, the order-`L` matching of the class sums (`deltaS^(L) = -pole(j)` on
//! ghost number 0; the breaking read-off `X_L = P sum_(r = k >= 1) c1[r, k] + P [tree]_(eps^0)` on ghost number 1)
//! joined with the remainders of that order (`E<L>`, `deltaS<L>_eta`, `hatDelta<L>`, `Lambda<L>` for `L <= T - 1`),
//! written into the store of target `T` that the next order inserts, and the checks that close the order.
//!
//! Two layers, one algebra:
//!
//! | layer | data | entry points |
//! |---|---|---|
//! | plain (exact rational coordinates; the toy families) | class sums per order with their insertions | [`order_loop`], [`order_loop_from`], [`admit_plain_lower`], [`loop_store`], [`order_loop_with_prefixes`] |
//! | functional (fits of forest numbers) | per-key fits of one order ([`fit_order`]) and the store of the orders below | [`admit_lower_store`], [`singular_readout`], [`counterterm_entries`], [`restoring_input`], [`wess_zumino_check`], [`restoring_solve`], `loop_order_step`, `loop_order_step_solving` (crate-private), [`insertion_requirement`], [`insertion_store`], [`write_order_model`], [`check_insertion_model`] |
//!
//! The loop does not integrate: the class sums of order `L` come from the forest with the insertion model of order `L`
//! (made by the driver from the store this loop wrote at order `L - 1`). The restoring counterterm `DeltaS^(L)` is
//! solved by the loop (`loop_order_step_solving`: `X_L` from the fits and the tree side without `b_d DeltaS^(L)`
//! ([`restoring_input`]), then the port's restoring solve `b DeltaS^(L) = -X_L` in `D = 4` with the normalisation
//! conditions ([`restoring_solve`])); `loop_order_step` still takes it as an input (a caller with its own value). Both
//! CLOSERS are crate-private (made exact: no public function closes an order on fit maps without the same-call model
//! admission): they are reached only through `mu_ladder::order_l::order_step` (run records, the model admission of the
//! same call) and `mu_ladder::order_l::solve_order` (synthetic `KeyData`).
//!
//! Every input that is absent is refused by name, never taken as zero: a
//! missing lower-order record, a store of another target or holding an order
//! not below the current one, a window shallower than `T - L`, a missing
//! restoring counterterm, a missing class key.

use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
};

use sha2::{Digest, Sha256};

use crate::direct::DataForm;
use crate::{
    checks::{bstar_name, check_bstar_keys, check_prefix, check_stored_identities},
    functional::{Density, LocalFunctional},
    matching::{ClassData, FunctionalData, OrderContext},
    orders::{ClassSelection, FitOptions, LocalMatch},
    remainders::{
        BstarError, Channels, ClassKey, Coords, Element, PlainEntry, PlainStore, RATIONAL, add,
        auxiliary_window, ghost0_remainders, ghost1_remainders, key_skeleton, plain_bstar_entries,
        total,
    },
    spec::Model,
    st_solve::{
        Mode, Normalisation, RestoringResult, StError, solve_restoring, standard_normalisation,
    },
    store::{LaurentKey, OrderStore, Role, StoreEntry},
    tree_side::{
        FormedOrder, TreeSeries, check_tree_parts, fit_keys, form_order, formation_keys,
        key_channels_in, key_channels_marked, tree_series, with_loop_factor,
    },
    writer::{WriterOptions, insertion_model},
};

mod order_step;
pub use order_step::{
    BASES_SAMPLING, BasesPaths, CheckOutcome, Couplings, FittedOrder, HandOver, KeyBoundCount, LoadedOrder,
    OrderStepInputs, OrderStepRefusal, OrderStepReport, RefusalStage, RestoringRankSummary,
    basis_element, basis_from_json, bind_bases_digests, check_bases_sampling, check_selection, check_sets_completeness, close_selection,
    fit_selection, load_order_step, native_context, order_step, order_step_on, proven_zero_claims,
    read_context, read_context_digested, read_input_text, singular_basis_from_json,
};

type Result<T> = std::result::Result<T, BstarError>;

fn input(msg: impl Into<String>) -> BstarError {
    BstarError::Input(msg.into())
}

/// The class sums of one class of the loop.
#[derive(Clone, Debug)]
pub struct LoopClass {
    /// A name (for messages and results).
    pub name: String,
    /// The loop order of the sums.
    pub order: u32,
    /// The ghost number (0 or 1).
    pub ghost: i32,
    /// `channel -> (r, k) -> coordinates` (vertex functions in loop-factor units).
    pub keys: Channels,
    /// Ghost number 1: the tree side `e -> [V_T + V_(b_d DeltaS)]_(eps^e)`
    /// (poles included), expanded to `tree_upto`.
    pub tree: BTreeMap<i32, Coords>,
    /// The highest power of `eps` of `tree` (ghost number 1).
    pub tree_upto: i32,
}

/// What the loop computed at one order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct OrderStep {
    /// The order.
    pub order: u32,
    /// Ghost-0 class -> `j -> deltaS^(L)` coefficient of `eps^-j` (rational channel).
    pub singular: BTreeMap<String, BTreeMap<u32, Coords>>,
    /// Ghost-1 class -> `X_L` (four-dimensional coordinates).
    pub breaking: BTreeMap<String, Coords>,
    /// The entries formed at this order.
    pub entries: Vec<String>,
}

/// The loop's result at one target.
#[derive(Clone, Debug)]
pub struct LoopResult {
    /// The target `T`.
    pub target: u32,
    /// One step per order `1..=T`.
    pub steps: Vec<OrderStep>,
    /// The B\* entries of the orders `L <= T - 1`.
    pub entries: Vec<PlainEntry>,
}

fn four_dimensional(c: &Coords, hatted: &dyn Fn(&str) -> bool) -> Coords {
    c.iter()
        .filter(|(n, _)| !hatted(n))
        .map(|(n, v)| (n.clone(), v.clone()))
        .collect()
}

/// The order loop at target `target` from order 1 ([`order_loop_from`]
/// without a lower store).
///
/// # Errors
///
/// As [`order_loop_from`].
pub fn order_loop(
    classes: &[LoopClass],
    target: u32,
    hatted: &dyn Fn(&str) -> bool,
    solve: &Solve,
) -> Result<LoopResult> {
    order_loop_from(None, classes, 1, target, hatted, solve)
}

/// The restoring step of a ghost-number-1 class (the projected solve, an
/// input of the loop): `(class, X_L) -> [V_(b_d DeltaS^(L))]_(eps^e)` for
/// `e = 0..=T - L` (absent powers: computed zeros). On the exact toy
/// families `b_d` acts as the identity on the four-dimensional coordinates:
/// `{0: -X_L}` ([`toy_solve`]).
pub type Solve = dyn Fn(&str, &Coords) -> Result<BTreeMap<i32, Coords>>;

/// The solve of the exact toy families: `b_d DeltaS^(L) = -X_L` at `eps^0`.
///
/// # Errors
///
/// None.
pub fn toy_solve(_class: &str, x: &Coords) -> Result<BTreeMap<i32, Coords>> {
    Ok(BTreeMap::from([(0, crate::remainders::neg(x))]))
}

/// The loop order an entry's NAME states (a B\* name, `deltaS<l>`, `DeltaS<l>`), if any.
pub(crate) fn order_of_entry(name: &str) -> Option<u32> {
    bstar_name(name).map(|(l, _)| l).or_else(|| {
        ["deltaS", "DeltaS"].iter().find_map(|p| {
            name.strip_prefix(p)
                .filter(|t| !t.is_empty() && t.bytes().all(|b| b.is_ascii_digit()))
                .and_then(|t| t.parse().ok())
        })
    })
}

/// The keys of the window of a B\* entry of order `l` at target `t`: `(n, 0)`, `n <= T - L`, of a
/// vertex (`E<L>`, `hatDelta<L>`); `(r, -k)` of the auxiliary window of an auxiliary entry
/// (`deltaS<L>_eta`, `Lambda<L>`).
fn window_keys(l: u32, t: u32, vertex: bool) -> Result<Vec<LaurentKey>> {
    if vertex {
        Ok((0..=t.saturating_sub(l)).map(|n| (n, 0)).collect())
    } else {
        Ok(auxiliary_window(l, t)?
            .into_iter()
            .map(|(r, k)| (r, -(k as i32)))
            .collect())
    }
}

/// The names of the B\* entries a class of order `l` and ghost number `g`
/// writes at a target above `l`.
fn bstar_entries_of(l: u32, g: i32) -> [String; 2] {
    if g == 0 {
        [format!("E{l}"), format!("deltaS{l}_eta")]
    } else {
        [format!("hatDelta{l}"), format!("Lambda{l}")]
    }
}

/// The admission of the store of the orders below `from` (plain layer), as the
/// loop resumes at order `from` of target `target`: the store's target is
/// `target` ("a store of the wrong target"); it holds no entry of an order `>=
/// from` ("a store of the wrong order"); every class of an order `L < from` has
/// its B\* entries in it ("missing lower-order record"); every B\* entry holds
/// every key of its window at depth `T - L` ("window too shallow").
///
/// # Errors
///
/// [`BstarError::Input`] naming the refusal, the entry and the keys.
pub fn admit_plain_lower(
    lower: &PlainStore,
    classes: &[LoopClass],
    from: u32,
    target: u32,
) -> Result<()> {
    if lower.target != target {
        return Err(input(format!(
            "a store of the wrong target: the store of the orders below {from} has target {}, the loop runs at target {target} (refused)",
            lower.target
        )));
    }
    for e in &lower.entries {
        if e.loop_order >= from || order_of_entry(&e.name).is_some_and(|l| l >= from) {
            return Err(input(format!(
                "a store of the wrong order: entry '{}' of loop order {} in the store of the orders below {from} (refused)",
                e.name, e.loop_order
            )));
        }
    }
    let mut missing = Vec::new();
    for c in classes
        .iter()
        .filter(|c| c.order < from && c.order < target)
    {
        for name in bstar_entries_of(c.order, c.ghost) {
            if lower.entry(&name).is_none() {
                missing.push(format!("{name} (class {})", c.name));
            }
        }
    }
    if !missing.is_empty() {
        return Err(input(format!(
            "missing lower-order record: {missing:?} absent from the store of the orders below {from} (refused, never zero)"
        )));
    }
    for e in &lower.entries {
        if let Some((l, vertex)) = bstar_name(&e.name) {
            let want = window_keys(l, target, vertex)?;
            let absent: Vec<&LaurentKey> =
                want.iter().filter(|k| !e.laurent.contains_key(k)).collect();
            if !absent.is_empty() {
                return Err(input(format!(
                    "window too shallow: entry '{}' of order {l} lacks the keys {absent:?} of its window at depth T - L = {} (refused)",
                    e.name,
                    target - l
                )));
            }
        }
    }
    Ok(())
}

/// The order loop at target `target`, orders `from..=target` (module
/// documentation), resumed on `lower` (the entries of the orders below
/// `from`, admitted by [`admit_plain_lower`]; `None` only for `from = 1`).
/// `hatted(name)` says whether a coordinate is on a hatted element. The
/// result holds the entries of `lower` and of the orders computed here.
///
/// # Errors
///
/// [`BstarError::Input`]: a target below 1, `from` outside `1..=target`, a
/// class of an order outside `1..=target`, two classes of one order and ghost
/// number, a resumption without a lower store, the refusals of
/// [`admit_plain_lower`]; the refusals of [`ghost0_remainders`],
/// [`ghost1_remainders`] (the pole identity, C5) and [`plain_bstar_entries`]
/// (`P D_0 != 0`).
pub fn order_loop_from(
    lower: Option<&PlainStore>,
    classes: &[LoopClass],
    from: u32,
    target: u32,
    hatted: &dyn Fn(&str) -> bool,
    solve: &Solve,
) -> Result<LoopResult> {
    if target < 1 {
        return Err(input("the order loop needs a target T >= 1"));
    }
    if !(1..=target).contains(&from) {
        return Err(input(format!(
            "the loop at target {target} resumes at an order in 1..={target}, got {from}"
        )));
    }
    let mut seen: BTreeMap<(u32, i32), &str> = BTreeMap::new();
    for c in classes {
        if !(1..=target).contains(&c.order) {
            return Err(input(format!(
                "{}: order {} outside 1..={target} (the loop at target {target} reads orders 1..=T only)",
                c.name, c.order
            )));
        }
        if !(0..=1).contains(&c.ghost) {
            return Err(input(format!(
                "{}: ghost number {} (0 or 1)",
                c.name, c.ghost
            )));
        }
        if let Some(other) = seen.insert((c.order, c.ghost), &c.name) {
            return Err(input(format!(
                "{} and {other}: two classes of order {} and ghost number {} (their entries would collide; sum them first)",
                c.name, c.order, c.ghost
            )));
        }
    }
    let mut entries: Vec<PlainEntry> = match (lower, from) {
        (None, 1) => Vec::new(),
        (None, _) => {
            return Err(input(format!(
                "missing lower-order record: the loop resumes at order {from} without the store of the orders below (refused)"
            )));
        }
        (Some(s), _) => {
            admit_plain_lower(s, classes, from, target)?;
            s.entries.clone()
        }
    };
    let mut steps = Vec::new();
    for l in from..=target {
        let mut step = OrderStep {
            order: l,
            ..OrderStep::default()
        };
        for c in classes.iter().filter(|c| c.order == l) {
            if c.ghost == 0 {
                let g0 = ghost0_remainders(&c.keys, l, target)
                    .map_err(|e| input(format!("{} (order {l}): {e}", c.name)))?;
                step.singular.insert(
                    c.name.clone(),
                    g0.delta_s.get(RATIONAL).cloned().unwrap_or_default(),
                );
                if l < target {
                    let es = plain_bstar_entries(Some(&g0), None, hatted)?;
                    step.entries.extend(es.iter().map(|e| e.name.clone()));
                    entries.extend(es);
                }
            } else {
                let per = c.keys.get(RATIONAL).cloned().unwrap_or_default();
                let diag = total(per.iter().filter(|((r, k), _)| r == k).map(|(_, v)| v));
                let t0 = c.tree.get(&0).ok_or_else(|| {
                    input(format!(
                        "{} (order {l}): no tree side at eps^0 (the read-off X_{l} needs it; refused, never zero)",
                        c.name
                    ))
                })?;
                let x = four_dimensional(&add(&diag, t0), hatted);
                let mut tree = c.tree.clone();
                for (e, v) in solve(&c.name, &x)? {
                    let t = tree.entry(e).or_default();
                    *t = add(t, &v);
                }
                step.breaking.insert(c.name.clone(), x);
                if l < target {
                    let g1 =
                        ghost1_remainders(&c.keys, &tree, l, target, c.tree_upto).map_err(|e| {
                            match e {
                                BstarError::Identity(m) => {
                                    BstarError::Identity(format!("{} (order {l}): {m}", c.name))
                                }
                                other => input(format!("{} (order {l}): {other}", c.name)),
                            }
                        })?;
                    let es = plain_bstar_entries(None, Some(&g1), hatted)?;
                    step.entries.extend(es.iter().map(|e| e.name.clone()));
                    entries.extend(es);
                }
            }
        }
        steps.push(step);
    }
    Ok(LoopResult {
        target,
        steps,
        entries,
    })
}

/// The plain store of a loop result on `basis`, checked: the key windows of
/// every B\* entry (C4, [`check_bstar_keys`] at the top target) and C6
/// ([`check_stored_identities`]).
///
/// # Errors
///
/// The store's and the checks' refusals.
pub fn loop_store(result: &LoopResult, basis: &BTreeMap<String, Element>) -> Result<PlainStore> {
    let store = PlainStore::new(result.target, result.entries.clone(), basis.clone())?;
    check_bstar_keys(&store, true)?;
    check_stored_identities(&store)?;
    Ok(store)
}

/// The loop at `target` and at every lower target `T' >= 2` down to `from`,
/// each store a prefix of the next (C11, [`check_prefix`]); returns the store
/// of `target` with its result.
///
/// # Errors
///
/// As [`order_loop`], [`loop_store`] and [`check_prefix`].
pub fn order_loop_with_prefixes(
    classes: &[LoopClass],
    from: u32,
    target: u32,
    hatted: &dyn Fn(&str) -> bool,
    solve: &Solve,
    basis: &BTreeMap<String, Element>,
) -> Result<(LoopResult, PlainStore)> {
    let mut old: Option<PlainStore> = None;
    let mut last = None;
    for t in from.max(2)..=target {
        let inside: Vec<LoopClass> = classes.iter().filter(|c| c.order <= t).cloned().collect();
        let mut trimmed = inside;
        for c in &mut trimmed {
            // the tree side to the depth of this target only
            let depth = i64::from(t) - i64::from(c.order);
            c.tree.retain(|e, _| i64::from(*e) <= depth.max(0));
            if c.ghost == 1 && c.order < t {
                c.tree_upto = depth as i32;
            }
        }
        let r = order_loop(&trimmed, t, hatted, solve)?;
        let s = loop_store(&r, basis)?;
        if let Some(o) = &old {
            check_prefix(o, &s)?;
        }
        old = Some(s.clone());
        last = Some((r, s));
    }
    last.ok_or_else(|| input(format!("no target between {from} and {target}")))
}

// ------------------------------------------------------------------------------------------ functional layer

/// A zero decision the order's closing consumed, kept typed with the fields it was taken in: what was decided (the
/// check, naming its class), the decision of the rule ([`crate::dirac_basis::ZeroDecision`]; `None` for a written zero,
/// decided by the short cut behind the field check), which carries the primes of its fields ([`ClosingZero::primes`]).
/// A successful decision is never reduced to a bare boolean before its caller has it; the record call of the boundary
/// certification is made there.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ClosingZero {
    /// What was decided (the check, naming its class).
    pub what: String,
    /// The class the decision is of, structurally (set by the Wess-Zumino check; empty at the other sites: the
    /// publication compares it, never the text of `what`).
    pub class: Vec<String>,
    /// The typed decision (`None`: a written zero).
    pub decision: Option<crate::dirac_basis::ZeroDecision>,
}

impl ClosingZero {
    /// Whether it decided zero.
    pub fn zero(&self) -> bool {
        self.decision
            .as_ref()
            .is_none_or(crate::dirac_basis::ZeroDecision::zero)
    }

    /// The primes of the fields the decision was taken in, the decision's own
    /// ([`crate::dirac_basis::ZeroDecision::fields`], set where they were evaluated); none for a written zero
    /// (decided as written, exactly).
    pub fn primes(&self) -> Vec<u64> {
        self.decision
            .as_ref()
            .map(|d| d.fields().primes().to_vec())
            .unwrap_or_default()
    }

    /// The record: what was decided, the decision's own record and the fields.
    pub fn record(&self) -> String {
        format!(
            "{}: {} [fields p = {:?}]",
            self.what,
            self.decision.as_ref().map_or_else(
                || "zero (written)".to_owned(),
                crate::dirac_basis::ZeroDecision::record
            ),
            self.primes()
        )
    }

    /// The record as JSON: `what`, `zero`, `decision` (`null` for a written zero), `primes`.
    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({"what": self.what, "zero": self.zero(),
            "decision": self.decision.as_ref().map(crate::dirac_basis::ZeroDecision::record),
            "primes": self.primes()})
    }
}

/// The certified zero decision of the port, in one place, returned TYPED with
/// its fields ([`ClosingZero`]). Every use is a check, and a check does not
/// run on a decision the dimensions took alone (the exact reduction refused it
/// by name): such a decision is refused.
fn decided_zero(model: &Model, f: &LocalFunctional, what: &str) -> Result<ClosingZero> {
    use crate::dirac_basis::ZeroDecision;
    // the written-zero short cut behind the field check (orders::written_zero) the step's fields:
    // the standard pair of a numeric model, after the reconstructions' window for a symbolic one
    // (orders::step_zero_fields), named in the decision's record
    let fields = crate::orders::step_zero_fields(model);
    if crate::orders::written_zero(model, f, &fields)
        .map_err(|e| input(format!("{what}: zero test: {e}")))?
    {
        return Ok(ClosingZero {
            what: what.to_owned(),
            class: Vec::new(),
            decision: None,
        });
    }
    // The decision's boundary record (ng_cert::record_hook) carries this typed decision's identity (`what`,
    // naming its class); a symbolic model's decision is taken in every field of the one function and its record
    // names them (published_zero_decisions refuses one that does not)
    match crate::ng_cert::with_identity(what, || {
        crate::orders::certified_zero_in(
            model,
            f,
            &crate::dirac_basis::DecisionRule::interim(),
            None,
            &fields,
        )
    })
    .map_err(|e| input(format!("{what}: zero test: {e}")))?
    {
        // the port's typed outcome under its interim rule: the dimension rule decided and the exact
        // reduction agreed (`Dimensions`), the exact rule decided (`Exact`), numbers only (`Numbers`)
        d @ (ZeroDecision::Dimensions { .. }
        | ZeroDecision::Exact { .. }
        | ZeroDecision::Numbers { .. }) => Ok(ClosingZero {
            what: what.to_owned(),
            class: Vec::new(),
            decision: Some(d),
        }),
        d @ ZeroDecision::DimensionsAfterRefusal { .. } => Err(input(format!(
            "{what}: zero test: refused ({})",
            d.record()
        ))),
    }
}

/// The primes of the fields of every zero decision of a closing (the one function, [`crate::exact::decision_fields`]).
fn decision_primes() -> Vec<u64> {
    crate::exact::decision_fields().iter().map(|f| f.field.p()).collect()
}

/// The published zero decisions of a closing, per class, as JSON, after the
/// boundary check (COMPLETENESS): `expected` are the classes the closing must
/// hold a record of (the classes of the Wess-Zumino image,
/// [`wess_zumino_classes`], computed apart from the decisions); an expected
/// class without a record is `ZeroRecordMissing`, a record of a class not
/// expected `ZeroRecordExtra`, a class twice `ZeroRecordDuplicate`; every class
/// has its own record (the record's check names the class:
/// `ZeroRecordMissing`); a decided record's decision was cross-checked by both
/// rules (`Dimensions` or `Exact`; a decision by numbers or by the dimensions
/// alone: `ZeroRecordNotCertified`), decided zero (`ZeroRecordNonZero`) and
/// carries the fields of the one function ([`crate::exact::decision_fields`])
/// as the fields it was taken in (the decision's own,
/// [`crate::dirac_basis::ZeroDecision::fields`]: `ZeroRecordFields`); a written
/// zero (no decision) is exact and takes no field.
///
/// # Errors
///
/// The refusals above, by name, naming the class or the record.
pub fn published_zero_decisions(
    model: &Model,
    expected: &[Vec<String>],
    records: &[(Vec<String>, ClosingZero)],
) -> Result<serde_json::Value> {
    let fields = decision_primes();
    let mut seen: BTreeSet<&Vec<String>> = BTreeSet::new();
    let mut out = Vec::with_capacity(records.len());
    for (class, r) in records {
        if !seen.insert(class) {
            return Err(input(format!(
                "ZeroRecordDuplicate: the class {} has two records (refused)",
                class_text(class)
            )));
        }
        if !expected.contains(class) {
            return Err(input(format!(
                "ZeroRecordExtra: a record of the class {}, which the closing does not expect (refused)",
                class_text(class)
            )));
        }
        if r.class != *class {
            return Err(input(format!(
                "ZeroRecordMissing: the class {} has no record of its own (the record {:?}; refused)",
                class_text(class),
                r.what
            )));
        }
        if let Some(d) = &r.decision
            && d.agreed().is_none()
        {
            return Err(input(format!(
                "ZeroRecordNotCertified: {} (model {}): the decision ({}) was not cross-checked by both rules (refused)",
                r.what,
                model.name(),
                d.rule()
            )));
        }
        if !r.zero() {
            return Err(input(format!(
                "ZeroRecordNonZero: {} (a closing publishes the zero decisions it consumed; refused)",
                r.record()
            )));
        }
        if let Some(d) = &r.decision
            && d.fields().primes() != fields.as_slice()
        {
            return Err(input(format!(
                "ZeroRecordFields: {} (model {}): the decision was taken in the fields p = {:?}, not those of the one function {fields:?} (refused)",
                r.what,
                model.name(),
                d.fields().primes()
            )));
        }
        let mut v = r.to_json();
        v["class"] = serde_json::json!(class);
        out.push(v);
    }
    if let Some(c) = expected.iter().find(|c| !seen.contains(c)) {
        return Err(input(format!(
            "ZeroRecordMissing: the expected class {} has no record ({} expected, {} records; refused)",
            class_text(c),
            expected.len(),
            records.len()
        )));
    }
    Ok(serde_json::Value::Array(out))
}

fn summed(parts: &[&LocalFunctional]) -> Result<LocalFunctional> {
    let mut d = Density::zero();
    for p in parts {
        d = &d + p.density();
    }
    LocalFunctional::integrate(d).map_err(|e| input(e.to_string()))
}

fn negated(f: &LocalFunctional) -> Result<LocalFunctional> {
    LocalFunctional::integrate(-f.density()).map_err(|e| input(e.to_string()))
}

/// The entries a store of the orders below `order` must hold for every
/// lower order `L'`: the counterterms `deltaS<L'>`, `DeltaS<L'>` and the B\*
/// entries `E<L'>`, `deltaS<L'>_eta`, `hatDelta<L'>`, `Lambda<L'>` (each
/// `L' < order <= T` has `L' <= T - 1`; the names of [`order_entries`]).
pub fn lower_entries(order: u32) -> Vec<String> {
    (1..order).flat_map(entry_names).collect()
}

/// The names of the entries of loop order `l`: the counterterms, then the B\*
/// entries of ghost number 0 and 1 ([`bstar_entries_of`]).
fn entry_names(l: u32) -> [String; 6] {
    let [e, eta] = bstar_entries_of(l, 0);
    let [hat, lambda] = bstar_entries_of(l, 1);
    [format!("deltaS{l}"), format!("DeltaS{l}"), e, eta, hat, lambda]
}

/// What an entry of an order holds: the part of the formation that writes it
/// ([`order_entries`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OrderEntryKind {
    /// The singular counterterm `deltaS<L>`: `-pole(j)` of the ghost-number-0
    /// class sums ([`singular_readout`], [`counterterm_entries`]).
    Singular,
    /// The restoring counterterm `DeltaS<L>` ([`counterterm_entries`]).
    Restoring,
    /// A B\* remainder (a vertex entry) of ghost number `ghost`: `E<L>` (0),
    /// `hatDelta<L>` (1) ([`crate::tree_side::ghost0_entries`],
    /// [`crate::tree_side::ghost1_entries`]).
    Remainder {
        /// The ghost number of its classes.
        ghost: i32,
    },
    /// A B\* auxiliary entry of ghost number `ghost`: `deltaS<L>_eta` (0),
    /// `Lambda<L>` (1).
    Auxiliary {
        /// The ghost number of its classes.
        ghost: i32,
    },
}

/// One entry an order writes ([`order_entries`]): its name, what it holds and
/// every Laurent key the order writes into it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrderEntry {
    /// The name.
    pub name: String,
    /// What it holds.
    pub kind: OrderEntryKind,
    /// Its keys `(r, e)`.
    pub keys: Vec<LaurentKey>,
}

/// The entries of loop order `l` that a store of target `t` holds, each with
/// every Laurent key the order loop writes into it: the order's own definition,
/// read off the formation: the counterterms of [`counterterm_entries`],
/// `deltaS<l>` on the poles `(0, -j)`, `1 <= j <= l` (every one required,
/// [`singular_readout`]), and `DeltaS<l>` on `(0, 0)`; for `t > l` the B\*
/// entries of [`bstar_entries_of`] on their windows ([`window_keys`]: a
/// remainder on `(n, 0)`, `n <= t - l`, an auxiliary entry on the auxiliary
/// window). The names are those of [`lower_entries`].
///
/// # Errors
///
/// `l` outside `1..=t`.
pub fn order_entries(l: u32, t: u32) -> Result<Vec<OrderEntry>> {
    if !(1..=t).contains(&l) {
        return Err(input(format!(
            "order {l} outside 1..={t} (the entries of an order of a store of target {t})"
        )));
    }
    let [singular, restoring, e, eta, hat, lambda] = entry_names(l);
    let li = i32::try_from(l).map_err(|e| input(e.to_string()))?;
    let mut out = vec![
        OrderEntry {
            name: singular,
            kind: OrderEntryKind::Singular,
            keys: (1..=li).map(|j| (0, -j)).collect(),
        },
        OrderEntry {
            name: restoring,
            kind: OrderEntryKind::Restoring,
            keys: vec![(0, 0)],
        },
    ];
    if t > l {
        for (name, ghost, vertex) in [(e, 0, true), (eta, 0, false), (hat, 1, true), (lambda, 1, false)] {
            let kind = if vertex {
                OrderEntryKind::Remainder { ghost }
            } else {
                OrderEntryKind::Auxiliary { ghost }
            };
            out.push(OrderEntry {
                name,
                kind,
                keys: window_keys(l, t, vertex)?,
            });
        }
    }
    Ok(out)
}

/// The admission of the store of the orders below `order` at target `target`
/// (functional layer): the store's target is `target` ("a store of the wrong
/// target"); no entry of loop order `>= order` ("a store of the wrong order");
/// every entry of [`lower_entries`] present ("missing lower-order record";
/// [`crate::tree_side::singular_of`] would read an absent `deltaS<L'>` as
/// zero); every B\* entry holds every key of its window at depth `T - L'` and
/// no key outside it ("window too shallow"); then [`check_lower_insertable`]
/// (C10 (a) against the model's enumeration, the per-class fit records rules 1
/// and 2, C4).
///
/// # Errors
///
/// [`BstarError::Input`] naming the refusal and the entry.
pub fn admit_lower_store(model: &Model, store: &OrderStore, order: u32, target: u32) -> Result<()> {
    if !(1..=target).contains(&order) {
        return Err(input(format!(
            "order {order} outside 1..={target} (the loop at target {target})"
        )));
    }
    if store.target() != target {
        return Err(input(format!(
            "a store of the wrong target: the store of the orders below {order} has target {}, the loop runs at target {target} (refused)",
            store.target()
        )));
    }
    for e in store.entries() {
        if e.loop_order >= order || order_of_entry(&e.name).is_some_and(|l| l >= order) {
            return Err(input(format!(
                "a store of the wrong order: entry '{}' of loop order {} in the store of the orders below {order} (refused)",
                e.name, e.loop_order
            )));
        }
    }
    let missing: Vec<String> = lower_entries(order)
        .into_iter()
        .filter(|n| store.entry(n).is_none())
        .collect();
    if !missing.is_empty() {
        return Err(input(format!(
            "missing lower-order record: {missing:?} absent from the store of the orders below {order} (refused, never zero)"
        )));
    }
    for e in store.entries() {
        if let Some((l, vertex)) = bstar_name(&e.name) {
            e.check_window(target)
                .map_err(|x| input(format!("window of '{}': {x}", e.name)))?;
            let want = window_keys(l, target, vertex)?;
            let absent: Vec<&LaurentKey> =
                want.iter().filter(|k| !e.laurent.contains_key(k)).collect();
            if !absent.is_empty() {
                return Err(input(format!(
                    "window too shallow: entry '{}' of order {l} lacks the keys {absent:?} of its window at depth T - L = {} (refused)",
                    e.name,
                    target - l
                )));
            }
        }
    }
    check_lower_insertable(model, store, order)
}

/// The vertex classes of the model's enumeration of ghost number `ghost`
/// ([`crate::orders::model_fit_classes`]: the fit classes, which do not depend
/// on the order) that a B\* remainder records: at least two legs, no antighost
/// or auxiliary leg (C10 (c)); sorted field names.
///
/// # Errors
///
/// The enumeration's refusals.
pub fn enumerated_vertex_classes(model: &Model, ghost: i32) -> Result<BTreeSet<Vec<String>>> {
    use crate::fields::FieldKind;
    // the enumeration takes seconds; it is kept per model (compared by value) and ghost number
    type Cache = std::sync::Mutex<Vec<(Model, i32, BTreeSet<Vec<String>>)>>;
    static CACHE: std::sync::OnceLock<Cache> = std::sync::OnceLock::new();
    let cache = CACHE.get_or_init(|| std::sync::Mutex::new(Vec::new()));
    if let Some((_, _, c)) = cache
        .lock()
        .map_err(|_| input("the enumeration cache is poisoned"))?
        .iter()
        .find(|(m, g, _)| *g == ghost && m == model)
    {
        return Ok(c.clone());
    }
    let all = crate::orders::model_fit_classes(model, ghost).map_err(|e| {
        input(format!(
            "the model's enumeration of ghost number {ghost}: {e}"
        ))
    })?;
    let out = all
        .into_iter()
        .filter(|c| c.len() >= 2)
        .filter(|c| {
            !c.iter().any(|x| {
                matches!(
                    model.fields().get(x).map(|i| i.kind),
                    Some(FieldKind::Antighost | FieldKind::Auxiliary)
                )
            })
        })
        .map(|c| sorted_names(&c))
        .collect::<BTreeSet<Vec<String>>>();
    cache
        .lock()
        .map_err(|_| input("the enumeration cache is poisoned"))?
        .push((model.clone(), ghost, out.clone()));
    Ok(out)
}

/// Whether the store of the orders below `next` may be inserted at order
/// `next` (fail closed; the admission [`admit_lower_store`] and the writer
/// [`write_order_model`] both call it): every entry of [`lower_entries`]
/// present ("missing lower-order record"), then
///
/// * C10 (a) against the model's enumeration: for every `L < next` the class
///   list of `E<L>` is the set of ghost-number-0 vertex classes and that of
///   `hatDelta<L>` the set of ghost-number-1 vertex classes of
///   [`enumerated_vertex_classes`] (computed zeros included); a class of the
///   enumeration without a computed class is refused by name (never read as
///   zero), and so is a recorded class outside it (a class list that differs
///   from the model's);
/// * [`OrderStore::check_insertable_records`] (strict): every recorded class of
///   a B\* vertex entry has its fit record (verified with two or more fit
///   dimensions and a verification dimension outside them, or exact) and its
///   rule-1 record, every remainder holds every key of its window, every
///   `DeltaS<L>` its strict normalisation record.
///
/// # Errors
///
/// [`BstarError::Input`] naming every class and entry at fault.
pub fn check_lower_insertable(model: &Model, store: &OrderStore, next: u32) -> Result<()> {
    let missing: Vec<String> = lower_entries(next)
        .into_iter()
        .filter(|n| store.entry(n).is_none())
        .collect();
    if !missing.is_empty() {
        return Err(input(format!(
            "missing lower-order record: {missing:?} absent from the store of the orders below {next} (refused, never zero)"
        )));
    }
    let mut bad = Vec::new();
    if next >= 2 {
        let need = [
            enumerated_vertex_classes(model, 0)?,
            enumerated_vertex_classes(model, 1)?,
        ];
        for l in 1..next {
            for (g, name) in [(0usize, format!("E{l}")), (1, format!("hatDelta{l}"))] {
                let have: BTreeSet<Vec<String>> = store
                    .remainder_classes()
                    .get(&name)
                    .into_iter()
                    .flatten()
                    .map(|c| sorted_names(c))
                    .collect();
                let absent: Vec<String> =
                    need[g].difference(&have).map(|c| class_text(c)).collect();
                if !absent.is_empty() {
                    bad.push(format!(
                        "C10 (a): {} of the {} ghost-number-{g} vertex classes of the model's enumeration have no computed {name} class: [{}]",
                        absent.len(),
                        need[g].len(),
                        absent.join(", ")
                    ));
                }
                let extra: Vec<String> = have.difference(&need[g]).map(|c| class_text(c)).collect();
                if !extra.is_empty() {
                    bad.push(format!(
                        "C10 (a): {name} records classes outside the model's enumeration: [{}]",
                        extra.join(", ")
                    ));
                }
            }
        }
    }
    // C10 (c): no B* entry holds a term on a class with an antighost or auxiliary leg
    for e in store.entries() {
        if bstar_name(&e.name).is_none() {
            continue;
        }
        for (key, f) in &e.laurent {
            for (c, part) in f
                .by_class()
                .map_err(|x| input(format!("{}: {x}", e.name)))?
            {
                if !part.is_zero() && c.iter().any(|x| antighost_or_auxiliary(model, x)) {
                    bad.push(format!(
                        "C10 (c): {} {key:?} has a term on the class {} (an antighost or auxiliary leg; never stored)",
                        e.name,
                        class_text(&sorted_names(&c))
                    ));
                }
            }
        }
    }
    if let Err(e) = store.check_insertable_records(false) {
        bad.push(format!("C4 / rules 1 and 2: {e}"));
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(input(format!(
            "the store of the orders below {next} is not insertable at order {next} (refused): {}",
            bad.join("; ")
        )))
    }
}

fn antighost_or_auxiliary(model: &Model, field: &str) -> bool {
    use crate::fields::FieldKind;
    matches!(
        model.fields().get(field).map(|i| i.kind),
        Some(FieldKind::Antighost | FieldKind::Auxiliary)
    )
}

/// C10 (c) at the formation: the parts of B\* entries on classes with an
/// antighost or auxiliary leg are not stored (the antighost equation fixes
/// them; no stored remainder has such a leg). Removes them from `entries` and
/// returns them by name (`entry key class`), so that the order records what it
/// did not store.
///
/// # Errors
///
/// The functionals' refusals.
pub fn without_antighost_classes(model: &Model, entries: &mut [StoreEntry]) -> Result<Vec<String>> {
    let mut dropped = Vec::new();
    for e in entries.iter_mut() {
        if bstar_name(&e.name).is_none() {
            continue;
        }
        let name = e.name.clone();
        for (key, f) in e.laurent.iter_mut() {
            let mut keep = Density::zero();
            let mut any = false;
            for (c, part) in f.by_class().map_err(|x| input(format!("{name}: {x}")))? {
                if c.iter().any(|x| antighost_or_auxiliary(model, x)) {
                    if !part.is_zero() {
                        dropped.push(format!("{name} {key:?} {}", class_text(&sorted_names(&c))));
                        any = true;
                    }
                } else {
                    keep = &keep + part.density();
                }
            }
            if any {
                *f = LocalFunctional::integrate(keep).map_err(|x| input(x.to_string()))?;
            }
        }
    }
    Ok(dropped)
}

/// The per-class fit record of a remainder class read by the fits `fits`
/// (one [`LocalMatch`] per key, each with its dimension set): every key whose
/// fit read the class enters. The fit dimensions are the union of the keys'
/// fit dimensions, the verification dimensions the intersection of the keys'
/// verification dimensions; the class is verified only if every key's fit was
/// verified and decided, there are two or more fit dimensions and a common
/// verification dimension outside them exists (then the largest), else
/// "fitted, not verified" (refused at insertion). The rule-1 record carries
/// every key's record. `None`: no fit read the class.
pub fn class_fit_record(
    what: &str,
    class: &[String],
    fits: &BTreeMap<ClassKey, LocalMatch>,
) -> Option<crate::store::ClassRecord> {
    use crate::store::{ClassRecord, ClassStatus};
    let class = sorted_names(class);
    let mut fit: BTreeSet<u32> = BTreeSet::new();
    let mut verification: Option<BTreeSet<u32>> = None;
    let mut verified = true;
    let mut decided = true;
    let mut per_key = serde_json::Map::new();
    for (key, m) in fits {
        if !m.classes.iter().any(|c| sorted_names(c) == class) {
            continue;
        }
        let r = m
            .dimensions
            .record(&format!("{what}, key ({}, {})", key.0, key.1));
        let dims = |v: &[usize]| -> BTreeSet<u32> {
            v.iter().filter_map(|d| u32::try_from(*d).ok()).collect()
        };
        fit.extend(dims(&r.fit));
        let v = dims(&r.verification);
        verification = Some(match verification {
            None => v,
            Some(w) => w.intersection(&v).copied().collect(),
        });
        verified &= r.status == "verified";
        decided &= r.decided;
        per_key.insert(format!("({}, {})", key.0, key.1), r.to_json().to_serde());
    }
    let verification = verification?;
    let vdim = verification
        .iter()
        .copied()
        .filter(|d| !fit.contains(d))
        .max();
    let ok = verified && decided && vdim.is_some() && fit.len() >= 2;
    let status = if ok {
        ClassStatus::Verified
    } else {
        ClassStatus::Unverified
    };
    let rule1 = serde_json::json!({
        "what": what,
        "fit": fit.iter().collect::<Vec<_>>(),
        "verification": verification.iter().collect::<Vec<_>>(),
        "decided": decided,
        "status": status.as_str(),
        "keys": per_key,
    });
    Some(ClassRecord {
        fit_dimensions: fit.into_iter().collect(),
        verification_dimension: if ok { vdim } else { None },
        status,
        rule1: Some(rule1),
    })
}

/// Records the per-class fit records of the remainders `E<L>` (ghost-number-0
/// fits) and `hatDelta<L>` (ghost-number-1 fits) of order `l` in `store`
/// ([`class_fit_record`] on every class the store lists for the entry). A
/// listed class that no fit read gets no record: the store is then refused
/// at insertion by name ("not recorded"), never passed.
///
/// # Errors
///
/// The store's refusals.
pub fn record_order_fits(
    store: &mut OrderStore,
    l: u32,
    ghost0: &BTreeMap<ClassKey, LocalMatch>,
    ghost1: &BTreeMap<ClassKey, LocalMatch>,
) -> Result<()> {
    for (name, fits) in [(format!("E{l}"), ghost0), (format!("hatDelta{l}"), ghost1)] {
        let classes = store
            .remainder_classes()
            .get(&name)
            .cloned()
            .unwrap_or_default();
        for c in classes {
            let what = format!("{name} {}", class_text(&c));
            if let Some(rec) = class_fit_record(&what, &c, fits) {
                store
                    .set_class_record(&name, &c, &rec)
                    .map_err(|e| input(format!("{what}: {e}")))?;
            }
        }
    }
    Ok(())
}

/// The class keys the loop reads at order `order`, target `target`: the
/// auxiliary window ([`formation_keys`]) for `L < T`; the poles `(r, k)`,
/// `r < k <= L`, at `L = T`.
///
/// # Errors
///
/// An order outside `1..=target`.
pub fn order_keys(order: u32, target: u32) -> Result<Vec<ClassKey>> {
    if !(1..=target).contains(&order) {
        return Err(input(format!(
            "order {order} outside 1..={target} (the loop at target {target})"
        )));
    }
    if order < target {
        formation_keys(order, target)
    } else {
        Ok((1..=order)
            .flat_map(|k| (0..k).map(move |r| (r, k)))
            .collect())
    }
}

/// What the loop asks of the forest at one order, fitted: one
/// [`fit_keys`] per ghost number over [`order_keys`] (ghost number 1: with the
/// diagonal keys `(k, k)`, `k <= L`, which `X_L` reads) on `data` (the class data
/// of order `ctx.order`, made with the insertion model of that order), on the
/// classes `classes[g]` ([`ClassSelection`]: every class of the model's
/// enumeration, or a named subset whose fits carry its mark and never close
/// an order).
///
/// # Errors
///
/// The refusals of [`fit_keys`], named by ghost number.
pub fn fit_order(
    ctx: &OrderContext,
    data: &dyn ClassData,
    classes: [&ClassSelection; 2],
    target: u32,
    opts: &FitOptions,
) -> Result<[BTreeMap<ClassKey, LocalMatch>; 2]> {
    let keys = order_keys(ctx.order, target)?;
    let g0 = fit_keys(ctx, data, 0, &keys, classes[0], opts)?;
    // ghost number 1 reads the diagonal keys (k, k) at every order (X_L, the restoring solve),
    // also at L = T, where the order's keys are the poles only
    let mut keys1 = keys.clone();
    for k in 1..=ctx.order {
        if !keys1.contains(&(k, k)) {
            keys1.push((k, k));
        }
    }
    let g1 = fit_keys(ctx, data, 1, &keys1, classes[1], opts)?;
    Ok([g0, g1])
}

/// THE DIRECT FORM ([`crate::direct`]): the order's keys of direct data: the open poles `(0, k)`, `k = 1..=L`, on
/// both ghost numbers, and on ghost number 1 the projected constant `(0, 0)` (read by
/// [`crate::readout::Readout::constant`], [`crate::readout::Readout::of_key`]). Only at `L = T`: a direct step
/// below the target would form B\* entries, which the direct method never inserts (its sources `a^(j)` come from
/// the action): refused by name.
///
/// # Errors
///
/// `DirectBelowTarget`; data of the tagged form (`TaggedDataInDirectStep`); the refusals of [`fit_keys`].
pub fn fit_order_direct(
    ctx: &OrderContext,
    data: &dyn ClassData,
    classes: [&ClassSelection; 2],
    target: u32,
    opts: &FitOptions,
) -> Result<[BTreeMap<ClassKey, LocalMatch>; 2]> {
    let l = ctx.order;
    refuse_direct_below_target(l, target)?;
    let form = data
        .form()
        .map_err(|e| input(format!("order {l}, the direct step: {e}")))?;
    if !form.is_direct() {
        return Err(input(format!(
            "TaggedDataInDirectStep: order {l}: the direct step reads data of key form {}; the data are {} (refused)",
            crate::direct::DIRECT_KEY_FORM,
            form.describe()
        )));
    }
    let poles: Vec<ClassKey> = (1..=l).map(|k| (0, k)).collect();
    let g0 = fit_keys(ctx, data, 0, &poles, classes[0], opts)?;
    let mut keys1 = poles;
    keys1.push((0, 0));
    let g1 = fit_keys(ctx, data, 1, &keys1, classes[1], opts)?;
    Ok([g0, g1])
}

fn refuse_direct_below_target(l: u32, target: u32) -> Result<()> {
    if l < target {
        return Err(input(format!(
            "DirectBelowTarget: order {l} at target {target}: the direct step closes an order only at L = T (below the target the tagged step forms B* entries, which the direct method never inserts; the direct sources a^(j) come from the action) (refused)"
        )));
    }
    Ok(())
}

/// The pole keys `deltaS^(L)` at `eps^-j` reads on data of form `form`: tagged `(k - j, k)`, `k = j..=L` (the diagonal
/// sum of `pole(j)`); direct `(0, j)` alone (no tag: `pole(j) = c[0, j]`).
fn pole_keys(form: DataForm, j: u32, l: u32) -> Vec<ClassKey> {
    if form.is_direct() {
        vec![(0, j)]
    } else {
        (j..=l).map(|k| (k - j, k)).collect()
    }
}

/// [`singular_readout`] of direct data: `deltaS^(L)[j] = -pole(j) = -c0[0, j]`, `j = 1..=L`. Every pole key is
/// required.
///
/// # Errors
///
/// A missing pole key; a named constant in a pole key.
pub fn singular_readout_direct(
    ctx: &OrderContext,
    ghost0: &BTreeMap<ClassKey, LocalMatch>,
) -> Result<BTreeMap<u32, LocalFunctional>> {
    let l = ctx.order;
    let (chans, _, _) = key_channels_marked(ctx, ghost0)?;
    let c0 = rational_channel(&chans, &format!("order {l}, ghost number 0"))?;
    let mut out = BTreeMap::new();
    for j in 1..=l {
        let keys = [(0u32, j)];
        let absent: Vec<&ClassKey> = keys.iter().filter(|k| !ghost0.contains_key(k)).collect();
        if !absent.is_empty() {
            return Err(input(format!(
                "order {l}: no fit of the direct pole keys {absent:?} (deltaS^({l}) at eps^-{j} reads them; refused, never zero)"
            )));
        }
        let zero = LocalFunctional::default();
        let parts: Vec<&LocalFunctional> =
            keys.iter().map(|k| c0.get(k).unwrap_or(&zero)).collect();
        out.insert(j, negated(&summed(&parts)?)?);
    }
    Ok(out)
}

/// `deltaS^(L)` read off the ghost-number-0 fits of data of form `form` ([`singular_readout`] or
/// [`singular_readout_direct`]).
fn singular_readout_in(
    ctx: &OrderContext,
    ghost0: &BTreeMap<ClassKey, LocalMatch>,
    form: DataForm,
) -> Result<BTreeMap<u32, LocalFunctional>> {
    if form.is_direct() {
        singular_readout_direct(ctx, ghost0)
    } else {
        singular_readout(ctx, ghost0)
    }
}

/// The rational channel of fits read into channels, refusing a named constant (a non-zero channel other than the
/// rational one) in any key given. `pub(crate)` for the direct closing's readout.
pub(crate) fn rational_channel(
    chans: &crate::tree_side::FunctionalChannels,
    what: &str,
) -> Result<BTreeMap<ClassKey, LocalFunctional>> {
    rational_channel_typed(chans, what).map_err(|n| input(n.text))
}

/// The refusal of [`rational_channel_typed`], TYPED: a named constant in a class key (its only refusal). The tagged
/// loop refuses every named channel, an admitted one included (P's per-channel `admitted_channels` and restoring
/// solve are not built); its text names `ConstantChannelClosingOwed`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct NamedConstantInKey {
    /// The named constant (the channel's name).
    pub(crate) constant: String,
    /// The text [`rational_channel`] returns.
    pub(crate) text: String,
}

/// [`rational_channel`] with its refusal TYPED ([`NamedConstantInKey`]): the same channel, the same text.
pub(crate) fn rational_channel_typed(
    chans: &crate::tree_side::FunctionalChannels,
    what: &str,
) -> std::result::Result<BTreeMap<ClassKey, LocalFunctional>, NamedConstantInKey> {
    for (name, per) in chans {
        if name != RATIONAL && per.values().any(|f| !f.is_zero()) {
            return Err(NamedConstantInKey {
                constant: name.clone(),
                text: format!(
                    "{what}: the named constant {name:?} in a class key: the loop's read-off takes the rational channel only (refused; a declared constant ADMITTED at its key is not closable either: ConstantChannelClosingOwed, the closing of constant channels is not built)"
                ),
            });
        }
    }
    Ok(chans.get(RATIONAL).cloned().unwrap_or_default())
}

/// `deltaS^(L)[j] = -pole(j) = -sum_(k - r = j) c0[r, k]`, `j = 1..=L`, without
/// the loop factor, from the ghost-number-0 fits of order `ctx.order`. Every
/// pole key is required.
///
/// # Errors
///
/// A missing pole key; a named constant in a pole key.
pub fn singular_readout(
    ctx: &OrderContext,
    ghost0: &BTreeMap<ClassKey, LocalMatch>,
) -> Result<BTreeMap<u32, LocalFunctional>> {
    let l = ctx.order;
    // a readout: fits on a named subset are read here (their mark stays on the matches; the closing
    // refuses them, [`crate::tree_side::form_order`])
    let (chans, _, _) = key_channels_marked(ctx, ghost0)?;
    let c0 = rational_channel(&chans, &format!("order {l}, ghost number 0"))?;
    let mut out = BTreeMap::new();
    for j in 1..=l {
        let keys: Vec<ClassKey> = (j..=l).map(|k| (k - j, k)).collect();
        let absent: Vec<&ClassKey> = keys.iter().filter(|k| !ghost0.contains_key(k)).collect();
        if !absent.is_empty() {
            return Err(input(format!(
                "order {l}: no fit of the pole keys {absent:?} (deltaS^({l}) at eps^-{j} reads them; refused, never zero)"
            )));
        }
        let zero = LocalFunctional::default();
        let parts: Vec<&LocalFunctional> =
            keys.iter().map(|k| c0.get(k).unwrap_or(&zero)).collect();
        out.insert(j, negated(&summed(&parts)?)?);
    }
    Ok(out)
}

/// The counterterm entries of order `order`: `deltaS<L>` (keys `(0, -j)`)
/// and `DeltaS<L>` (key `(0, 0)`), loop factor written, both of every
/// bookkeeping (not B\* entries).
///
/// # Errors
///
/// The store's refusals.
pub fn counterterm_entries(
    model: &Model,
    order: u32,
    singular: &BTreeMap<u32, LocalFunctional>,
    restoring: &LocalFunctional,
) -> Result<Vec<StoreEntry>> {
    let mut sing = Vec::new();
    for (j, f) in singular {
        sing.push(((0u32, -(*j as i32)), with_loop_factor(model, f, order)?));
    }
    let a = StoreEntry::new(
        &format!("deltaS{order}"),
        order,
        Role::CtSingular,
        sing,
        "the singular counterterm read off by the order loop (-pole(j) of the ghost-number-0 class sums)",
    )
    .map_err(|e| input(e.to_string()))?;
    let b = StoreEntry::new(
        &format!("DeltaS{order}"),
        order,
        Role::CtFinite,
        [((0u32, 0i32), with_loop_factor(model, restoring, order)?)],
        "the restoring counterterm (the restoring solve of the order loop, or given to it)",
    )
    .map_err(|e| input(e.to_string()))?;
    Ok(vec![a, b])
}

/// The result of one order of the loop on the functional layer.
#[derive(Clone, Debug)]
pub struct FunctionalOrder {
    /// The order `L`.
    pub order: u32,
    /// The store of the orders `<= L` (target `T`).
    pub store: OrderStore,
    /// `deltaS^(L)` per pole order, without the loop factor.
    pub singular: BTreeMap<u32, LocalFunctional>,
    /// The B\* formation of the order (`L < T`).
    pub formed: Option<FormedOrder>,
    /// The tree side of the order (to `eps^(T - L)`).
    pub tree: TreeSeries,
    /// The unprojected breaking sum `sum_(r = k) c1[r, k] + [tree]_(eps^0)`
    /// (in loop-factor units), the input of the projected solve.
    pub breaking: LocalFunctional,
    /// The checks that closed the order, by name (the PASSED checks: their count is the report's).
    pub checks: Vec<String>,
    /// The checks that do not apply to the order's data form, BY NAME with the reason (direct data: C3 and every
    /// tagged-only check, C4, C6, C10, C11): never credited as passed and never absent; empty for tagged data.
    pub not_applicable: Vec<(String, String)>,
    /// The zero decisions the closing consumed, typed with their fields (the Wess-Zumino check per class),
    /// published by the step ([`published_zero_decisions`]).
    pub zero_decisions: Vec<(Vec<String>, ClosingZero)>,
    /// The classes the publication expects a record of: those of the Wess-Zumino image, computed apart from the
    /// decisions ([`wess_zumino_classes`]).
    pub wz_classes: Vec<Vec<String>>,
}

/// The tagged-only checks a DIRECT report always lists as not applicable (beside C3), in this order.
pub const TAGGED_ONLY_CHECKS: [&str; 4] = ["C4 (key windows)", "C6", "C10 (b)", "C11"];

/// The reason every tagged-only check of a DIRECT report carries.
pub const TAGGED_ONLY_REASON: &str = "a check of the tagged (B*) bookkeeping: the direct order writes no remainder entry and has no tag; a direct report credits no tagged check";

/// The reason a DIRECT report carries for C3.
pub const C3_DIRECT_REASON: &str = "no evanescent tag, so there is no c1[0, k]; under options A and C nothing relies on Lemma E";

/// One order `L = ctx.order` of the loop at target `target` on the
/// functional layer (module documentation, PLAN steps 0 and 3 to 6): admits
/// `lower` ([`admit_lower_store`]); reads `deltaS^(L)` off the ghost-0 fits
/// ([`singular_readout`]); for `L < T` forms the B\* entries
/// ([`form_order`]: tree side, pole identity, `P D_0 = 0`, `T_L`); at
/// `L = T` checks the pole identity on the tree side alone; writes
/// `deltaS<L>`, `DeltaS<L>` and the entries into a copy of `lower`; closes
/// the order by C6, C10 (b) (with the tree sides `trees_below` of the lower
/// orders and this one), C4 (the key windows of the skeleton) and, if
/// `previous` (the loop's store of target `T - 1`) is given, C11.
///
/// # Errors
///
/// A missing `restoring` (`DeltaS^(L)`, the solve's output: refused by name);
/// the refusals of the steps and of the checks.
#[allow(clippy::too_many_arguments)]
pub(crate) fn loop_order_step(
    ctx: &OrderContext,
    lower: &OrderStore,
    ghost0: &BTreeMap<ClassKey, LocalMatch>,
    ghost1: &BTreeMap<ClassKey, LocalMatch>,
    restoring: Option<&LocalFunctional>,
    trees_below: &BTreeMap<u32, TreeSeries>,
    previous: Option<&OrderStore>,
    target: u32,
    form: DataForm,
) -> Result<FunctionalOrder> {
    let l = ctx.order;
    let model = ctx.model;
    admit_lower_store(model, lower, l, target)?;
    if form.is_direct() {
        refuse_direct_below_target(l, target)?;
    }
    let restoring = restoring.ok_or_else(|| {
        input(format!(
            "order {l}: no restoring counterterm DeltaS^({l}) (an input of the loop: the projected solve's output; refused, never zero)"
        ))
    })?;
    let singular = singular_readout_in(ctx, ghost0, form)?;
    let (c1chans, _) = key_channels_in(ctx, ghost1, form)?;
    let c1 = rational_channel(&c1chans, &format!("order {l}, ghost number 1"))?;
    let mut store = lower.clone();
    for e in counterterm_entries(model, l, &singular, restoring)? {
        store.add(e).map_err(|e| input(e.to_string()))?;
    }
    let mut checks = Vec::new();
    let mut not_applicable: Vec<(String, String)> = Vec::new();
    let (formed, tree) = if l < target {
        let mut formed = form_order(
            ctx,
            ghost0,
            ghost1,
            lower,
            Some(&singular),
            Some(restoring),
            target,
        )?;
        let dropped = without_antighost_classes(model, &mut formed.entries)?;
        if !dropped.is_empty() {
            checks.push(format!(
                "order {l}: C10 (c): not stored (antighost or auxiliary leg, fixed by the antighost equation): {dropped:?}"
            ));
        }
        formed.record(&mut store, model)?;
        record_order_fits(&mut store, l, ghost0, ghost1)?;
        checks.push(format!(
            "order {l}: pole identity eps^-1..eps^-{l} and P D_0 = 0 (form_order)"
        ));
        // C3 at every order (the bookkeeping)
        checks.push(c3_every_class(ctx, &c1, ghost1, l, "L < T")?);
        let tree = formed.tree.clone();
        (Some(formed), tree)
    } else {
        let tree = tree_series(
            model,
            &ctx.brst,
            l,
            lower,
            Some(&singular),
            Some(restoring),
            0,
        )?;
        for j in 1..=l {
            let keys: Vec<ClassKey> = pole_keys(form, j, l);
            let absent: Vec<&ClassKey> = keys.iter().filter(|k| !ghost1.contains_key(k)).collect();
            if !absent.is_empty() {
                return Err(input(format!(
                    "order {l}, ghost number 1: no fit of the pole keys {absent:?} (refused, never zero)"
                )));
            }
            let t = tree.get(-(j as i32)).ok_or_else(|| {
                input(format!(
                    "order {l}: the tree side at eps^-{j} was not computed (refused)"
                ))
            })?;
            let zero = LocalFunctional::default();
            let mut parts: Vec<&LocalFunctional> =
                keys.iter().map(|k| c1.get(k).unwrap_or(&zero)).collect();
            parts.push(&t);
            let d = summed(&parts)?;
            if !decided_zero(model, &d, &format!("order {l}, pole identity at eps^-{j}"))?.zero() {
                return Err(BstarError::Identity(format!(
                    "order {l}: the pole identity fails at eps^-{j} (sum_(k-r={j}) c1[r, k] + [tree]_(eps^-{j}) != 0)"
                )));
            }
        }
        if form.is_direct() {
            // C2 in direct form (pole(j) = c1[0, j]) with the tree side the driver writes (B*'s at order 2): kept as
            // a check, fail closed; C3 has no direct meaning: not applicable, by name with its reason, never credited
            checks.push(format!(
                "order {l}: pole identity eps^-1..eps^-{l} (L = T; direct form: c1[0, j] + [tree]_(eps^-j) = 0, the tree side of the tagged step)"
            ));
            not_applicable.push((format!("order {l}: C3"), C3_DIRECT_REASON.to_owned()));
        } else {
            checks.push(format!("order {l}: pole identity eps^-1..eps^-{l} (L = T)"));
            checks.push(c3_every_class(ctx, &c1, ghost1, l, "L = T")?);
        }
        (None, tree)
    };
    let zero = LocalFunctional::default();
    let t0 = tree
        .get(0)
        .ok_or_else(|| input(format!("order {l}: no tree side at eps^0 (refused)")))?;
    // the breaking's loop part: tagged sum_k c1[k, k] (the diagonal); direct c1[0, 0] (the projected constants)
    let diag_keys: Vec<ClassKey> = if form.is_direct() {
        vec![(0, 0)]
    } else {
        (1..=l).map(|k| (k, k)).collect()
    };
    let mut diag: Vec<&LocalFunctional> =
        diag_keys.iter().map(|k| c1.get(k).unwrap_or(&zero)).collect();
    diag.push(&t0);
    let breaking = summed(&diag)?;
    // close the order
    check_stored_identities_fn(model, &store)?;
    // the tagged-only checks (C4, C6, C10, C11): passed checks of tagged data; on DIRECT data they still run as
    // fail-closed guards of the entries a tagged lower store passes on, but they are never credited: every one of
    // them is NOT APPLICABLE by name with the reason, whether or not its guard ran
    let direct = form.is_direct();
    let credit = |c: &str, checks: &mut Vec<String>| {
        if !direct {
            checks.push(c.to_owned());
        }
    };
    credit("C6", &mut checks);
    let mut trees = trees_below.clone();
    trees.insert(l, tree.clone());
    if store
        .entries()
        .iter()
        .any(|e| e.name.starts_with("hatDelta"))
    {
        check_tree_parts(model, &store, &trees)?;
        credit("C10 (b)", &mut checks);
    }
    check_bstar_keys(&key_skeleton(&store), false)?;
    credit("C4 (key windows)", &mut checks);
    if let Some(p) = previous {
        crate::tree_side::check_prefix(model, p, &store)?;
        credit("C11", &mut checks);
    }
    if direct {
        for c in TAGGED_ONLY_CHECKS {
            not_applicable.push((format!("order {l}: {c}"), TAGGED_ONLY_REASON.to_owned()));
        }
        // N1 on the sources is decided where a source is made (direct_sources::sources_run), not by this step
        not_applicable.push((
            format!("order {l}: N1 (P a^(j) = 0 at eps^0)"),
            "decided where the source is made (feynkit_renorm::direct_sources::sources_run), not an input of this step".to_owned(),
        ));
    }
    Ok(FunctionalOrder {
        order: l,
        store,
        singular,
        formed,
        tree,
        breaking,
        checks,
        not_applicable,
        zero_decisions: Vec::new(),
        wz_classes: Vec::new(),
    })
}

fn check_stored_identities_fn(model: &Model, store: &OrderStore) -> Result<()> {
    crate::tree_side::check_stored_identities(model, store)
}

// ============================================================================ the restoring solve

/// `X_L` before the restoring vertex of order `L` is chosen (unprojected, loop-factor units): `sum_(k = 1..=L)
/// c1[k, k] + [tree]_(eps^0)` with the tree side of order `L` WITHOUT `b_d DeltaS^(L)` (`T^(L) = b_d deltaS^(L) +
/// [S_q(C)]^(L)` at `eps^0`). `c1`: the rational channel of the ghost-number-1 fits of order `ctx.order`; every
/// diagonal key `(k, k)` must have been fitted.
///
/// # Errors
///
/// A diagonal key without a fit (refused by name, never zero); the tree
/// side's refusals.
///
/// It confers NO admission of a run: a closing on a run's records is reached only through
/// `mu_ladder::order_l::order_step` (the hash chain, the same call's model admission).
pub fn restoring_input(
    ctx: &OrderContext,
    lower: &OrderStore,
    c1: &BTreeMap<ClassKey, LocalFunctional>,
    singular: &BTreeMap<u32, LocalFunctional>,
) -> Result<LocalFunctional> {
    let l = ctx.order;
    let absent: Vec<ClassKey> = (1..=l)
        .map(|k| (k, k))
        .filter(|k| !c1.contains_key(k))
        .collect();
    if !absent.is_empty() {
        return Err(input(format!(
            "order {l}, the restoring solve: no ghost-number-1 fit of the diagonal keys {absent:?} (X_{l} reads them; refused, never zero)"
        )));
    }
    let tree = tree_series(ctx.model, &ctx.brst, l, lower, Some(singular), None, 0)?;
    let t0 = tree.get(0).ok_or_else(|| {
        input(format!(
            "order {l}, the restoring solve: no tree side at eps^0 (refused)"
        ))
    })?;
    let mut parts: Vec<&LocalFunctional> = (1..=l).map(|k| &c1[&(k, k)]).collect();
    parts.push(&t0);
    summed(&parts)
}

/// [`restoring_input`] of DIRECT data: `X_L = calX_L + [tree]_(eps^0)` with `calX_L = c1[0, 0]`, the class sums
/// of the ghost-one roots' projected constants, and the tree side of order `L` WITHOUT `b_d DeltaS^(L)` exactly
/// as the tagged step writes it ([`tree_series`]: at order 2 the same `T^(2)` as B\*). The restoring solve
/// projects `X_L` (`D = 4`) as on tagged data: `P[T^(L)]_0` is taken there. The key `(0, 0)` must have been
/// fitted.
///
/// # Errors
///
/// `(0, 0)` without a fit (refused by name, never zero); the tree side's refusals.
pub fn restoring_input_direct(
    ctx: &OrderContext,
    lower: &OrderStore,
    c1: &BTreeMap<ClassKey, LocalFunctional>,
    singular: &BTreeMap<u32, LocalFunctional>,
) -> Result<LocalFunctional> {
    let l = ctx.order;
    let constant = c1.get(&(0, 0)).ok_or_else(|| {
        input(format!(
            "order {l}, the restoring solve (direct form): no ghost-number-1 fit of the constant key (0, 0) (calX_{l} reads it; refused, never zero)"
        ))
    })?;
    let tree = tree_series(ctx.model, &ctx.brst, l, lower, Some(singular), None, 0)?;
    let t0 = tree.get(0).ok_or_else(|| {
        input(format!(
            "order {l}, the restoring solve (direct form): no tree side at eps^0 (refused)"
        ))
    })?;
    summed(&[constant, &t0])
}

/// The normalisation rule the loop applies at order `l >= 2` when the caller
/// gives none: (N1)-(N4) of the report, the one-loop rule
/// ([`standard_normalisation`], mode full, fallback reported and refused by the
/// loop) applied unchanged at every order ((N4') is not an alternative path).
/// Accepted stores hold this text word for word ([`default_rule_text`]): another text needs a new format.
pub fn d24_default_rule(l: u32) -> String {
    format!(
        "(N1)-(N4) of the report, unchanged at order {l} (decided by the lead, 2026-12-07, solve2 D-3; AMENDMENT D24 closed): the package's one-loop normalisation rule (st_solve::standard_normalisation, mode full)"
    )
}

/// The text of the normalisation rule [`restoring_solve`] applies by default at order `l` (and records with the
/// store's `DeltaS<l>`): [`d24_default_rule`] at `l >= 2`, the package's one-loop rule at `l = 1`. One place, read by
/// the direct closing's admission (check 8: the rule text EXACTLY this).
#[must_use]
pub fn default_rule_text(l: u32) -> String {
    if l >= 2 {
        d24_default_rule(l)
    } else {
        "the package's one-loop normalisation rule (N1)-(N4) (st_solve::standard_normalisation, mode full)".to_owned()
    }
}

/// The restoring counterterm of one order as the loop solved it.
#[derive(Clone, Debug)]
pub struct Restoring {
    /// The normalisation rule the solve applied, by name ([`d24_default_rule`]
    /// at `L >= 2` without a given one; the store records it).
    pub normalisation_rule: String,
    /// `X_L` (unprojected, [`restoring_input`]).
    pub breaking: LocalFunctional,
    /// `DeltaS^(L)` without the loop factor (`sum r_alpha Q_alpha`).
    pub functional: LocalFunctional,
    /// The solve's report (coefficients, conditions, ranks, existence).
    pub result: RestoringResult,
    /// A model with a symbolic multiplicity: the number of leg classes on which the residual
    /// `b DeltaS^(L) + P X_L` was decided zero by the zero route ([`restoring_residual_check`]); `None` on the
    /// numeric route.
    pub residual_classes: Option<usize>,
}

/// `b DeltaS^(L) = -P X_L` in `D = 4` by the port's restoring solve ([`solve_restoring`]: rows on every
/// ghost-number-1 class, the normalisation conditions (default [`crate::st_solve::standard_normalisation`], at `L
/// >= 2` the rule (N1)-(N4) [`d24_default_rule`], named in [`Restoring::normalisation_rule`]), verification on
/// independent samples), with `x` served as the breaking data of order `ctx.order` ([`FunctionalData`]). The loop
/// takes only a strict answer: a relaxed normalisation (NO solution under the stated conditions, decided by the
/// necessary-and-sufficient test `-X in b(U)`, refused with the measured component:
/// [`crate::st_solve::ExistenceOutcome::OnlyRelaxed`]) and a non-unique solution are refused by name, as are the
/// solve's own refusals (a breaking outside `b(span Q)`: no solution under any normalisation, the anomaly with
/// its components; no solution under the conditions in full; a failed verification).
///
/// # Errors
///
/// The refusals above, each naming the order.
///
/// It confers NO admission of a run: its `DeltaS^(L)` is a solution of the given breaking, not a run's
/// counterterm; a closing on a run's records is reached only through `mu_ladder::order_l::order_step`.
pub fn restoring_solve(
    ctx: &OrderContext,
    x: &LocalFunctional,
    normalisation: Option<&Normalisation>,
    primes: usize,
) -> Result<Restoring> {
    let l = ctx.order;
    let (normalisation_rule, solved) = restoring_solve_typed(ctx, x, normalisation, primes)?;
    let rs = solved.map_err(|e| match e {
        StError::Anomaly(_) | StError::UnrestrictedAnomaly(_) => BstarError::Identity(format!(
            "order {l}, the restoring solve: X_{l} is not b-exact: {e} (refused)"
        )),
        e => input(format!("order {l}, the restoring solve: {e} (refused)")),
    })?;
    if let Some(flag) = rs.flag() {
        // NO solution under the stated normalisation, one under relaxed conditions: the flag states the test, the
        // measured component and the relaxed solution's coefficients; it is reported, never applied silently
        return Err(input(format!(
            "order {l}, the restoring solve: {flag}: the loop takes the strict normalisation only (refused: no solution under the stated normalisation; a relaxed normalisation is another scheme and is never applied silently)"
        )));
    }
    if !rs.unique() {
        return Err(input(format!(
            "order {l}, the restoring solve: not unique ({} allowed directions, rank {} on them; refused)",
            rs.allowed, rs.rank_allowed
        )));
    }
    let functional = rs
        .functional(ctx)
        .map_err(|e| input(format!("order {l}, the restoring solve: {e}")))?;
    let residual_classes = if ctx.model.is_symbolic() {
        Some(restoring_residual_check(ctx, x, &functional, primes)?.len())
    } else {
        None
    };
    Ok(Restoring {
        normalisation_rule,
        breaking: x.clone(),
        functional,
        result: rs,
        residual_classes,
    })
}

/// The TYPED core of [`restoring_solve`] (the direct closing's step 11): the normalisation rule's text and the solve's
/// own result UNMAPPED (`RestoringResult` with its existence outcome, or the `StError` variant), so that a caller
/// matches the outcome before any string conversion. [`restoring_solve`] maps it to its unchanged texts.
///
/// # Errors
///
/// The normalisation's and the breaking data's refusals (the texts of [`restoring_solve`]).
pub fn restoring_solve_typed(
    ctx: &OrderContext,
    x: &LocalFunctional,
    normalisation: Option<&Normalisation>,
    primes: usize,
) -> Result<(String, std::result::Result<RestoringResult, StError>)> {
    let l = ctx.order;
    let owned;
    let (normalisation, normalisation_rule) = match normalisation {
        Some(n) => (
            n,
            format!(
                "given by the caller ({} conditions: {}) at order {l}",
                n.conditions.len(),
                n.conditions
                    .iter()
                    .map(|c| c.name().to_owned())
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
        ),
        None => {
            owned = standard_normalisation(ctx.model, Mode::Full, true)
                .map_err(|e| input(format!("order {l}, the restoring solve: {e}")))?;
            let rule = default_rule_text(l);
            (&owned, rule)
        }
    };
    let data = FunctionalData::new(
        &ctx.brst,
        l,
        BTreeMap::new(),
        Some(x.clone()),
        BTreeMap::new(),
        BTreeMap::new(),
    )
    .map_err(|e| input(format!("order {l}, the restoring solve: {e}")))?;
    Ok((
        normalisation_rule,
        solve_restoring(ctx, &data, Some(normalisation), None, primes),
    ))
}

/// A model with a SYMBOLIC multiplicity: the residual `b DeltaS^(L) + P X_L` of a solved restoring counterterm (`P
/// X_L` the four-dimensional limit of `x`, as in [`wess_zumino_check`]) split by leg class, EVERY piece decided zero
/// by the crate's zero route ([`crate::orders::recorded_zero_decision`]: the dimension rule at the sampling size and
/// the exact reduction per flavour piece, both agreeing) on the fields after the solve's `primes`
/// ([`OrderContext::zero_fields`]). Returns the classes decided (none when the residual cancels as written).
///
/// # Errors
///
/// "RestoringResidual" with the class when a piece is not zero; a decision the dimensions took alone; the
/// operator's and the zero route's refusals.
pub fn restoring_residual_check(
    ctx: &OrderContext,
    x: &LocalFunctional,
    delta_s: &LocalFunctional,
    primes: usize,
) -> Result<Vec<Vec<String>>> {
    use crate::dirac_basis::ZeroDecision;
    let l = ctx.order;
    let fields = ctx.model.fields();
    let what = |e: String| input(format!("order {l}, RestoringResidual: {e}"));
    let px = x
        .density()
        .four_dimensional_limit(fields)
        .map_err(|e| what(e.to_string()))?;
    let b = ctx.brst.b().map_err(|e| what(e.to_string()))?;
    let bds = b
        .apply(fields, delta_s.density())
        .map_err(|e| what(e.to_string()))?;
    let residual = LocalFunctional::integrate(&bds + &px).map_err(|e| what(e.to_string()))?;
    // the step's fields: after the step's window, which every reconstruction of the step (the solve's
    // `primes` included) stays inside: OrderContext::reconstruct_with refuses beyond it
    let zf = ctx.zero_fields();
    // the fields first, also for a residual that cancels as written (no class left to decide)
    crate::ng_cert::admit_fields(ctx.model, &zf).map_err(|e| what(e.to_string()))?;
    // the solved counterterm's ACTUAL producer, the solve's `primes` from the context's offset: one reaching an
    // independent field is refused `FieldsOverlap` before any decision
    crate::ng_cert::admit_producer(
        crate::ng_cert::Boundary::RestoringVerification,
        &crate::ng_cert::producer_in(ctx, primes).map_err(|e| what(e.to_string()))?,
    )
    .map_err(|e| what(e.to_string()))?;
    let four: Vec<u64> = crate::exact::decision_fields().iter().map(|f| f.field.p()).collect();
    let mut decided = Vec::new();
    for (class, piece) in residual.by_class().map_err(|e| what(e.to_string()))? {
        // the boundary record carries this decision's identity
        let identity = format!("order {l}, RestoringResidual on {}", class_text(&class));
        let d = crate::ng_cert::with_identity(&identity, || {
            crate::orders::recorded_zero_decision(ctx.model, &piece, &[], &ctx.decision_rule, Some(l), &zf)
        })
        .map_err(|e| what(format!("on {}: {e}", class_text(&class))))?;
        // a refusal names the four fields of the one function (exact::decision_fields) and those the decision was
        // evaluated in, its own (a non-zero is final in the first field)
        let taken = d.fields().primes().to_vec();
        let zero = match d {
            ZeroDecision::Dimensions { zero, .. }
            | ZeroDecision::Exact { zero, .. }
            | ZeroDecision::Numbers { zero, .. } => zero,
            d @ ZeroDecision::DimensionsAfterRefusal { .. } => {
                return Err(what(format!(
                    "on {}: the decision was taken by the dimensions alone ({}; refused)",
                    class_text(&class),
                    d.record()
                )));
            }
        };
        if !zero {
            return Err(BstarError::Identity(format!(
                "order {l}, RestoringResidual: b DeltaS^({l}) + P X_{l} != 0 on {} (the zero route on the fields {four:?} of the one function, decided in {taken:?}; refused)",
                class_text(&class)
            )));
        }
        decided.push(class);
    }
    Ok(decided)
}

/// The Wess-Zumino condition `b P X_L = 0`. `P X_L` is the four-dimensional
/// part of `x` ([`restoring_input`]'s `X_L`), `b` the four-dimensional BRST
/// operator ([`crate::brst::Brst::b`]); the image is split by leg class (ghost
/// number 2) and EVERY class is decided zero by the zero rule of the loop.
/// Returns, per class the image touched, its typed decision with the fields it
/// was taken in ([`ClosingZero`]; none when the image cancels identically).
///
/// # Errors
///
/// A class whose image is not decided zero, by name ("order L: D-4 fails on
/// <class>: b P X_L != 0"); the limit's, the operator's and the zero
/// decision's refusals.
pub fn wess_zumino_check(
    ctx: &OrderContext,
    x: &LocalFunctional,
) -> Result<Vec<(Vec<String>, ClosingZero)>> {
    let l = ctx.order;
    let what = |e: String| input(format!("order {l}, D-4 (b P X_{l} = 0): {e}"));
    let image = wess_zumino_image(ctx, x)?;
    let mut decided = Vec::new();
    for (class, piece) in image.by_class().map_err(|e| what(e.to_string()))? {
        let name = format!("D-4: b P X_{l} on {}", class_text(&class));
        let mut z = decided_zero(ctx.model, &piece, &name)?;
        z.class.clone_from(&class);
        if !z.zero() {
            return Err(BstarError::Identity(format!(
                "order {l}: D-4 fails on {}: b P X_{l} != 0 (the Wess-Zumino condition, D = 4, computed on the data; refused)",
                class_text(&class)
            )));
        }
        decided.push((class, z));
    }
    Ok(decided)
}

/// The image `b P X_L` of D-4 as [`wess_zumino_check`] forms it: `P X_L` the four-dimensional part of `x`, `b` the
/// four-dimensional BRST operator. The direct closing decides it per class itself.
///
/// # Errors
///
/// The limit's and the operator's refusals ("order L, D-4 (b P X_L = 0): ...").
pub(crate) fn wess_zumino_image(ctx: &OrderContext, x: &LocalFunctional) -> Result<LocalFunctional> {
    let l = ctx.order;
    let fields = ctx.model.fields();
    let what = |e: String| input(format!("order {l}, D-4 (b P X_{l} = 0): {e}"));
    let px = x
        .density()
        .four_dimensional_limit(fields)
        .map_err(|e| what(e.to_string()))?;
    let b = ctx.brst.b().map_err(|e| what(e.to_string()))?;
    LocalFunctional::integrate(b.apply(fields, &px).map_err(|e| what(e.to_string()))?)
        .map_err(|e| what(e.to_string()))
}

/// The classes of the Wess-Zumino image `b P X_L`, computed apart from the decisions of [`wess_zumino_check`]: the
/// classes the publication of a closing expects a record of ([`published_zero_decisions`]).
///
/// # Errors
///
/// As [`wess_zumino_check`]'s image.
pub fn wess_zumino_classes(ctx: &OrderContext, x: &LocalFunctional) -> Result<Vec<Vec<String>>> {
    let l = ctx.order;
    Ok(wess_zumino_image(ctx, x)?
        .by_class()
        .map_err(|e| input(format!("order {l}, D-4 (b P X_{l} = 0): {e}")))?
        .into_keys()
        .collect())
}

/// One order of the loop that solves its own restoring counterterm:
/// admission of `lower`, `deltaS^(L)` read off the ghost-number-0 fits,
/// `X_L` ([`restoring_input`]), D-4 ([`wess_zumino_check`]: `b P X_L = 0`
/// computed, before the solve), `DeltaS^(L)` ([`restoring_solve`]), then
/// [`loop_order_step`] with it (formation, `P D_0 = 0` for `L < T`, C6,
/// C10 (b), C4, C11). The arguments are those of [`loop_order_step`] without
/// `restoring`, plus the normalisation and the number of primes of the solve.
///
/// # Errors
///
/// The refusals of the steps, the solve's and the checks', by name.
#[allow(clippy::too_many_arguments)]
pub(crate) fn loop_order_step_solving(
    ctx: &OrderContext,
    lower: &OrderStore,
    ghost0: &BTreeMap<ClassKey, LocalMatch>,
    ghost1: &BTreeMap<ClassKey, LocalMatch>,
    trees_below: &BTreeMap<u32, TreeSeries>,
    previous: Option<&OrderStore>,
    target: u32,
    normalisation: Option<&Normalisation>,
    primes: usize,
    form: DataForm,
) -> Result<(FunctionalOrder, Restoring)> {
    let l = ctx.order;
    admit_lower_store(ctx.model, lower, l, target)?;
    if form.is_direct() {
        refuse_direct_below_target(l, target)?;
    }
    let singular = singular_readout_in(ctx, ghost0, form)?;
    let (c1chans, _) = key_channels_in(ctx, ghost1, form)?;
    let c1 = rational_channel(&c1chans, &format!("order {l}, ghost number 1"))?;
    let x = if form.is_direct() {
        restoring_input_direct(ctx, lower, &c1, &singular)?
    } else {
        restoring_input(ctx, lower, &c1, &singular)?
    };
    // D-4 before the solve: a breaking that is not b-closed is refused by THIS name, not as an anomaly of the solve
    let wz = wess_zumino_check(ctx, &x)?;
    let rs = restoring_solve(ctx, &x, normalisation, primes)?;
    let mut out = loop_order_step(
        ctx,
        lower,
        ghost0,
        ghost1,
        Some(&rs.functional),
        trees_below,
        previous,
        target,
        form,
    )?;
    // the store records the normalisation of the solve (a relaxed one was refused above)
    out.store
        .set_restoring_normalisation(&format!("DeltaS{l}"), crate::store::Normalisation::Strict)
        .map_err(|e| input(e.to_string()))?;
    out.store
        .set_restoring_rule(&format!("DeltaS{l}"), &rs.normalisation_rule)
        .map_err(|e| input(e.to_string()))?;
    // the fields named here are the records' own, never recomputed
    let record_fields: BTreeSet<Vec<u64>> = wz.iter().map(|(_, z)| z.primes()).collect();
    out.checks.push(format!(
        "order {l}: D-4, b P X_{l} = 0 (the Wess-Zumino condition, D = 4) computed on the data: the image on {} ghost-number-2 classes, each decided zero{}",
        wz.len(),
        if wz.is_empty() {
            " (the image cancels identically)".to_owned()
        } else {
            format!(
                " on the fields p = {:?} (per class: closing_zero_decisions)",
                record_fields.into_iter().collect::<Vec<_>>()
            )
        }
    ));
    // the decisions the check consumed, per class, with their fields
    out.zero_decisions.extend(wz);
    // their publication is checked here, against the classes of the image computed apart: a record
    // missing, extra or twice refuses the step
    out.wz_classes = wess_zumino_classes(ctx, &x)?;
    published_zero_decisions(ctx.model, &out.wz_classes, &out.zero_decisions)?;
    out.checks.push(format!(
        "order {l}: DeltaS^({l}) solved by the loop (b DeltaS = -X in D = 4, strict normalisation: {}, unique, verified on independent samples)",
        rs.normalisation_rule
    ));
    Ok((out, rs))
}

/// O4 (i) on the store of the orders `< next`: the vertex entries the
/// insertion model of order `next` must carry, with the leg classes of their
/// non-zero coefficients: `DeltaS<L>`, `E<L>`, `hatDelta<L>` for `L < next`
/// (never `deltaS<L>`, `deltaS<L>_eta`, `Lambda<L>`). Classes are sorted
/// field names.
///
/// # Errors
///
/// A missing entry ([`lower_entries`]); the store's refusals.
pub fn insertion_requirement(
    model: &Model,
    store: &OrderStore,
    next: u32,
) -> Result<BTreeMap<String, BTreeSet<Vec<String>>>> {
    let missing: Vec<String> = lower_entries(next)
        .into_iter()
        .filter(|n| store.entry(n).is_none())
        .collect();
    if !missing.is_empty() {
        return Err(input(format!(
            "missing lower-order record: {missing:?} (the insertion model of order {next} is made from them; refused)"
        )));
    }
    let mut out = BTreeMap::new();
    for l in 1..next {
        for name in [
            format!("DeltaS{l}"),
            format!("E{l}"),
            format!("hatDelta{l}"),
        ] {
            let e = store.entry(&name).expect("present");
            let mut set = BTreeSet::new();
            for f in e.laurent.values() {
                let f = crate::brst::without_loop_factor(model.fields(), f, l)
                    .map_err(|x| input(format!("{name}: {x}")))?;
                for (c, v) in f.by_class().map_err(|x| input(format!("{name}: {x}")))? {
                    if !decided_zero(model, &v, &format!("{name}, class {c:?}"))?.zero() {
                        let mut c = c;
                        c.sort();
                        set.insert(c);
                    }
                }
            }
            out.insert(name, set);
        }
    }
    Ok(out)
}

/// O4 against an insertion model file (format 2, the writer's
/// `vertex_rules` with `operator` and `particles`, its reverse map of
/// particles to fields): every required `(entry, class)` of `required`
/// (restricted to the classes in `classes` when given) must have a vertex of
/// that operator on that class; no vertex of an operator that O4 (i) forbids
/// in a loop graph (`deltaS<L>`, `deltaS<L>_eta`, `Lambda<L>`, `bd_*`, `Sq<L>`)
/// may be in the file. Returns the problems found (empty: the model carries
/// what the store requires).
///
/// # Errors
///
/// A model file without vertex rules or reverse map, a particle the reverse
/// map does not know.
pub fn check_insertion_model(
    required: &BTreeMap<String, BTreeSet<Vec<String>>>,
    model_json: &str,
    classes: Option<&BTreeSet<Vec<String>>>,
) -> Result<Vec<String>> {
    let doc: serde_json::Value =
        serde_json::from_str(model_json).map_err(|e| input(format!("model file: {e}")))?;
    let parts = doc["extensions"]["hepkit_renorm"]["reverse_map"]["particles"]
        .as_object()
        .ok_or_else(|| input("model file: no reverse map of particles"))?;
    let rules = doc["vertex_rules"]
        .as_array()
        .ok_or_else(|| input("model file: no vertex rules"))?;
    let mut have: BTreeMap<String, BTreeSet<Vec<String>>> = BTreeMap::new();
    let mut forbidden: BTreeMap<String, usize> = BTreeMap::new();
    for r in rules {
        let op = r["operator"]
            .as_str()
            .ok_or_else(|| input(format!("vertex rule {}: no operator", r["name"])))?;
        let mut class = Vec::new();
        for p in r["particles"].as_array().into_iter().flatten() {
            let p = p.as_str().unwrap_or_default();
            let f = parts
                .get(p)
                .and_then(|x| x["field"].as_str())
                .ok_or_else(|| input(format!("vertex rule {}: unknown particle {p}", r["name"])))?;
            class.push(f.to_owned());
        }
        class.sort();
        let bad = op.starts_with("bd_")
            || op.starts_with("Sq")
            || op.starts_with("Lambda")
            || (op.starts_with("deltaS") && order_of_entry(op).is_some())
            || op.ends_with("_eta");
        if bad {
            *forbidden.entry(op.to_owned()).or_default() += 1;
        }
        have.entry(op.to_owned()).or_default().insert(class);
    }
    let mut problems = Vec::new();
    for (name, cs) in required {
        for c in cs {
            if classes.is_some_and(|w| !w.contains(c)) {
                continue;
            }
            if !have.get(name).is_some_and(|h| h.contains(c)) {
                problems.push(format!(
                    "O4: the store requires a vertex of {name} on the class {c:?}; the model file has none"
                ));
            }
        }
    }
    for (op, n) in forbidden {
        problems.push(format!(
            "O4 (i): {n} vertices of {op}, which is never a vertex in a loop graph of bookkeeping B*"
        ));
    }
    Ok(problems)
}

// ============================================================================ the insertion model of the next order

/// The vertex entries of a store with their leg classes (sorted field names).
pub type VertexList = BTreeMap<String, BTreeSet<Vec<String>>>;

/// The store the insertion model of order `next` is written from: the
/// order-0 entries `S0`, `Delta1` (the store's, else the model's tree action
/// and tree breaking) and exactly the vertex entries of the loop's list
/// ([`insertion_requirement`]: `DeltaS<L>`, `E<L>`, `hatDelta<L>` for
/// `L < next`) with their basis
/// records, remainder classes, restoring normalisations and fit records;
/// never `deltaS<L>`, `deltaS<L>_eta`, `Lambda<L>` (O4 (i): a B\* graph
/// subtracts its subdivergences in the forest, it does not insert them).
///
/// # Errors
///
/// [`insertion_requirement`]'s refusals; the store's.
pub fn insertion_store(
    model: &Model,
    store: &OrderStore,
    next: u32,
) -> Result<(OrderStore, VertexList)> {
    let required = insertion_requirement(model, store, next)?;
    let st =
        |e: crate::store::StoreError| input(format!("the insertion store of order {next}: {e}"));
    let mut out = OrderStore::new(store.model(), store.target())
        .map_err(st)?
        .with_generations(store.generations().map(str::to_owned));
    for b in store.basis() {
        out.add_basis(b.clone(), model.fields()).map_err(st)?;
    }
    // the order-0 entries: the tree action (the propagators) and the tree
    // breaking, the store's own when it holds them, else the model's
    let brst = crate::brst::Brst::new(model);
    for (name, role) in [("S0", Role::Tree), ("Delta1", Role::Breaking)] {
        let e = match store.entry(name) {
            Some(e) => e.clone(),
            None => {
                let f = if role == Role::Tree {
                    brst.action()
                } else {
                    brst.breaking()
                }
                .map_err(|e| input(format!("the insertion store of order {next}: {name}: {e}")))?;
                StoreEntry::new(
                    name,
                    0,
                    role,
                    [((0u32, 0i32), f.clone())],
                    "the model's tree entry (the order loop's insertion store)",
                )
                .map_err(st)?
            }
        };
        out.add(e).map_err(st)?;
    }
    for name in required.keys() {
        let e = store
            .entry(name)
            .ok_or_else(|| input(format!("missing lower-order record: {name} (refused)")))?;
        out.add(e.clone()).map_err(st)?;
        if let Some(cs) = store.remainder_classes().get(name) {
            out.record_classes(name, cs, model.fields()).map_err(st)?;
        }
        if let Some(n) = store.restoring_normalisation(name) {
            out.set_restoring_normalisation(name, n.clone())
                .map_err(st)?;
        }
    }
    if let Some(r) = store.driver_record() {
        let mut r = r.clone();
        if let Some(fits) = r.get_mut("fits").and_then(|f| f.as_object_mut()) {
            fits.retain(|k, _| required.contains_key(k));
        }
        out.set_driver_record(r).map_err(st)?;
    }
    Ok((out, required))
}

/// The insertion model of order `next` as the driver records it.
#[derive(Clone, Debug)]
pub struct OrderModel {
    /// `<dir>/models/order<next>.json`.
    pub path: std::path::PathBuf,
    /// The sha256 of the file (the writer's [`crate::writer::WrittenModel::sha256`], checked
    /// against the bytes on disk).
    pub sha256: String,
    /// The loop's list of vertex entries and classes the file carries.
    pub required: BTreeMap<String, BTreeSet<Vec<String>>>,
    /// The vertex rules per operator in the file.
    pub rules: BTreeMap<String, usize>,
    /// The writer's invocation record: its decisions verified by its gate, bound to the composition and to the
    /// written text.
    pub writer: crate::certificate::Invocation,
}

/// Writes the insertion model of order `next` from the loop's store: the
/// port's writer ([`crate::writer::insertion_model`], `options`) on
/// [`insertion_store`], checked by [`check_insertion_model`] against the
/// loop's own list (every required vertex class present, no vertex O4 (i)
/// forbids), written to `<dir>/models/order<next>.json`; the sha256 of the
/// bytes on disk must equal the writer's.
///
/// # Errors
///
/// The refusals of [`insertion_store`] and of the writer; a problem of the
/// model check (all named); a file whose bytes on disk differ from the text.
pub fn write_order_model(
    model: &Model,
    store: &OrderStore,
    next: u32,
    options: &WriterOptions,
    dir: &std::path::Path,
) -> Result<OrderModel> {
    check_lower_insertable(model, store, next)?;
    let (sub, required) = insertion_store(model, store, next)?;
    let written = insertion_model(model, &sub, options)
        .map_err(|e| input(format!("the insertion model of order {next}: {e}")))?;
    let text = written.json_text();
    let problems = check_insertion_model(&required, &text, None)?;
    if !problems.is_empty() {
        return Err(input(format!(
            "the insertion model of order {next} fails its check (refused): {problems:?}"
        )));
    }
    let doc: serde_json::Value =
        serde_json::from_str(&text).map_err(|e| input(format!("model file: {e}")))?;
    let mut rules: BTreeMap<String, usize> = BTreeMap::new();
    for r in doc["vertex_rules"].as_array().into_iter().flatten() {
        if let Some(op) = r["operator"].as_str() {
            *rules.entry(op.to_owned()).or_default() += 1;
        }
    }
    let path = dir.join("models").join(format!("order{next}.json"));
    let io = |e: std::io::Error| input(format!("{}: {e}", path.display()));
    std::fs::create_dir_all(path.parent().expect("a parent")).map_err(io)?;
    std::fs::write(&path, text.as_bytes()).map_err(io)?;
    let back = std::fs::read(&path).map_err(io)?;
    let sha256 = written.sha256();
    let on_disk = Sha256::digest(&back)
        .iter()
        .fold(String::new(), |mut s, b| {
            let _ = write!(s, "{b:02x}");
            s
        });
    if on_disk != sha256 {
        return Err(input(format!(
            "{}: the bytes on disk (sha256 {on_disk}) differ from the written text ({sha256})",
            path.display()
        )));
    }
    Ok(OrderModel {
        path,
        sha256,
        required,
        rules,
        writer: written.certificate.invocation.clone(),
    })
}

// ============================================================================ a partial order

/// One input a closing check of an order needs and the classes at hand do
/// not give.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct MissingInput {
    /// The check (or object of the order) that needs it.
    pub check: String,
    /// The class (sorted field names, space-separated), or `(every class)`.
    pub class: String,
    /// The order of the input.
    pub order: u32,
    /// What is missing.
    pub object: String,
}

/// The closing of the last order `L = T` on the classes at hand
/// ([`partial_closing`]).
#[derive(Clone, Debug, Default)]
pub struct PartialClosing {
    /// The order.
    pub order: u32,
    /// `deltaS^(L)` per pole order on the fitted ghost-number-0 classes,
    /// without the loop factor.
    pub singular: BTreeMap<u32, LocalFunctional>,
    /// The checks that closed, by name.
    pub closed: Vec<String>,
    /// The defaults that were applied (not checks): at `L >= 2` the normalisation of
    /// `DeltaS^(L)` by (N1)-(N4).
    pub defaults: Vec<String>,
    /// The inputs the other checks need, by name (sorted, without repeats).
    pub missing: Vec<MissingInput>,
    /// Per fitted ghost-number-1 class: `X_L` restricted to it (unprojected,
    /// tree side without `b_d DeltaS^(L)`): a datum of the restoring solve,
    /// not a check.
    pub breaking: BTreeMap<Vec<String>, LocalFunctional>,
    /// Per fitted ghost-number-1 class and power `e` of `eps` (`-L..=0`):
    /// whether `[S_q(C)]^(L)` (the quadratic Slavnov-Taylor piece of the
    /// lower counterterms) is non-zero there.
    pub quadratic: BTreeMap<(Vec<String>, i32), bool>,
    /// The marks of the fits made from a named subset of the classes
    /// ([`crate::orders::ClassSelection::Subset`]; `ghost number g, key (r,
    /// k): subset of ...`): a partial closing says on which subset it ran.
    pub subsets: Vec<String>,
}

fn sorted_names(c: &[String]) -> Vec<String> {
    let mut c = c.to_vec();
    c.sort();
    c
}

fn restrict_class(f: &LocalFunctional, class: &[String]) -> Result<LocalFunctional> {
    let d = f
        .density()
        .restricted(class)
        .map_err(|e| input(e.to_string()))?;
    LocalFunctional::integrate(d).map_err(|e| input(e.to_string()))
}

fn class_text(c: &[String]) -> String {
    c.join(" ")
}

/// C3 at EVERY order (a required check of the closing, also on the branch `L < T`): `P c1[0, k] = 0` on every
/// ghost-number-1 fit class and every `k = 1..=l`, separately (the pole identity's sum cannot see it); the pole keys
/// `(0, k)` are required (no absent fit read as zero). Returns the check's text (`branch`: `L = T` or `L < T`).
///
/// # Errors
///
/// A pole key without its fit; a class where `P c1[0, k]` is not decided zero, refused by name with the class and `k`.
fn c3_every_class(
    ctx: &OrderContext,
    c1: &BTreeMap<ClassKey, LocalFunctional>,
    ghost1: &BTreeMap<ClassKey, LocalMatch>,
    l: u32,
    branch: &str,
) -> Result<String> {
    let absent: Vec<ClassKey> = (1..=l)
        .map(|k| (0, k))
        .filter(|k| !ghost1.contains_key(k))
        .collect();
    if !absent.is_empty() {
        return Err(input(format!(
            "order {l}, C3: no fit of the pole keys {absent:?} (refused, never zero)"
        )));
    }
    let classes1 = crate::orders::fit_classes(ctx, 1).map_err(|e| input(e.to_string()))?;
    for class in &classes1 {
        for k in 1..=l {
            if !c3_on_class(ctx.model, c1, class, k)?.1 {
                return Err(BstarError::Identity(format!(
                    "order {l}: C3 fails on {}: P c1[0, {k}] != 0 (an untagged ghost-number-1 pole with a physical part; refused)",
                    class_text(class)
                )));
            }
        }
    }
    Ok(format!(
        "order {l}: C3, P c1[0, k] = 0 on each of {} ghost-number-1 classes, k = 1..{l} ({branch})",
        classes1.len()
    ))
}

/// C3 on one ghost-number-1 class: `P c1[0, k]` (the four-dimensional part) restricted to `class`, and
/// whether it is decided zero.
///
/// # Errors
///
/// The restriction's, the limit's and the zero decision's refusals.
fn c3_on_class(
    model: &Model,
    c1: &BTreeMap<ClassKey, LocalFunctional>,
    class: &[String],
    k: u32,
) -> Result<(LocalFunctional, bool)> {
    let f = restrict_class(
        c1.get(&(0, k)).unwrap_or(&LocalFunctional::default()),
        class,
    )?;
    let four = LocalFunctional::integrate(
        f.density()
            .four_dimensional_limit(model.fields())
            .map_err(|e| input(e.to_string()))?,
    )
    .map_err(|e| input(e.to_string()))?;
    let zero = decided_zero(
        model,
        &four,
        &format!("C3: P c1[0, {k}] on {}", class_text(class)),
    )?
    .zero();
    Ok((four, zero))
}

/// The classes `b_d` couples: ghost-number-1 class (sorted fields) -> the
/// ghost-number-0 classes (sorted fields) of the elements of the all-order
/// ghost-number-0 basis (the basis of the fits, so of `deltaS^(L)`) whose
/// `b_d` image has a term on it. The support is structural (a term that a
/// value test would find zero still counts): it can name a class too many,
/// never one too few.
///
/// # Errors
///
/// The basis's and `b_d`'s refusals.
pub fn bd_couplings(ctx: &OrderContext) -> Result<BTreeMap<Vec<String>, BTreeSet<Vec<String>>>> {
    let basis =
        crate::orders::all_order(ctx, 0).map_err(|e| input(format!("ghost number 0: {e}")))?;
    let mut out: BTreeMap<Vec<String>, BTreeSet<Vec<String>>> = BTreeMap::new();
    for e in &basis.elements {
        let img = ctx
            .brst
            .bd_image(&e.functional)
            .map_err(|x| input(format!("b_d of {}: {x}", e.name)))?;
        let k0 = sorted_names(&e.leg_class);
        for (k1, part) in img.by_class().map_err(|x| input(x.to_string()))? {
            if !part.is_zero() {
                out.entry(sorted_names(&k1)).or_default().insert(k0.clone());
            }
        }
    }
    Ok(out)
}

/// The poles of the tree side `tree` of order `l` (`eps^-1 .. eps^-l`) on
/// classes that are not ghost-number-1 fit classes (`fit1`, sorted field
/// names): an antighost or auxiliary leg. Their loop data are neither
/// enumerated nor fitted and the loop does not apply the antighost equation:
/// the pole identity there is a missing input, never passed. A part decided
/// zero is no pole.
///
/// # Errors
///
/// The zero test's refusals.
pub fn tree_poles_off_the_fit_classes(
    model: &Model,
    tree: &TreeSeries,
    fit1: &BTreeSet<Vec<String>>,
    l: u32,
) -> Result<Vec<MissingInput>> {
    let mut missing = Vec::new();
    for j in 1..=l {
        let e = -(j as i32);
        let t = tree.get(e).unwrap_or_default();
        for (c, part) in t.by_class().map_err(|x| input(x.to_string()))? {
            let c = sorted_names(&c);
            let name = class_text(&c);
            // (a written zero is decided by decided_zero, behind the field check)
            if fit1.contains(&c)
                || decided_zero(model, &part, &format!("the tree side at eps^{e} on {name}"))?
                    .zero()
            {
                continue;
            }
            missing.push(MissingInput {
                check: format!("order {l}: pole identity at eps^-{j} on {name}"),
                class: name,
                order: l,
                object: "the tree side has a pole on this class, which is not a fit class (an antighost or auxiliary leg): its loop data, or the antighost equation (src~ substitution) applied to it".into(),
            });
        }
    }
    Ok(missing)
}

/// The proofs of vanishing of ghost-number-0 classes at order `L >= 2`
/// re-run on the loop's own insertion model of the order (`own_model_json`,
/// its `vertex_rules` and the field of every particle from its reverse map):
/// a class is proven zero when one of its leg fields occurs only in vertex
/// rules of fewer than three legs (an external leg of that field ends on a
/// two-leg vertex, whose other line then disconnects the graph: no 1PI loop
/// graph at any loop count). The claims (`claims`: class -> the caller's
/// text) are only names: the proof returned is the one derived here, with the
/// model's sha256.
///
/// # Errors
///
/// A claim that does not re-run (every leg field occurs in a vertex rule of
/// three or more legs), named with the legs found; a model without its
/// reverse map of particles, or a rule of an unknown particle.
pub fn recheck_proven_zeros(
    own_model_json: &str,
    claims: &BTreeMap<Vec<String>, String>,
) -> Result<BTreeMap<Vec<String>, String>> {
    use sha2::{Digest, Sha256};
    let sha: String = Sha256::digest(own_model_json.as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    let doc: serde_json::Value = serde_json::from_str(own_model_json)
        .map_err(|e| input(format!("proven zeros: the own model: {e}")))?;
    let rmap = doc["extensions"]["hepkit_renorm"]["reverse_map"]["particles"]
        .as_object()
        .ok_or_else(|| input("proven zeros: the own model has no reverse map of particles"))?;
    let mut legs: BTreeMap<String, BTreeSet<usize>> = BTreeMap::new();
    for r in doc["vertex_rules"].as_array().into_iter().flatten() {
        let ps = r["particles"].as_array().cloned().unwrap_or_default();
        for p in &ps {
            let p = p.as_str().unwrap_or_default();
            let f = rmap
                .get(p)
                .and_then(|x| x["field"].as_str())
                .ok_or_else(|| {
                    input(format!(
                        "proven zeros: rule {} of the own model: particle {p} without a field",
                        r["name"]
                    ))
                })?;
            legs.entry(f.to_owned()).or_default().insert(ps.len());
        }
    }
    let mut out = BTreeMap::new();
    let mut refused = Vec::new();
    for c in claims.keys() {
        let by_field: Vec<String> = c
            .iter()
            .map(|f| format!("{f}: {:?}", legs.get(f).cloned().unwrap_or_default()))
            .collect();
        match c
            .iter()
            .find(|f| legs.get(*f).is_some_and(|n| n.iter().all(|k| *k < 3)))
        {
            Some(f) => {
                out.insert(
                    sorted_names(c),
                    format!(
                        "re-run on the loop's own insertion model (sha256 {}): the leg field {f} occurs only in vertex rules of {:?} legs: no 1PI loop graph",
                        &sha[..16],
                        legs[f]
                    ),
                );
            }
            None => refused.push(format!(
                "{} (claimed: {}): no leg field occurs only in vertex rules of fewer than three legs (legs per field: {})",
                class_text(c),
                claims[c],
                by_field.join(", ")
            )),
        }
    }
    if !refused.is_empty() {
        return Err(input(format!(
            "proven zeros that do not re-run on the loop's own insertion model (sha256 {}): refused -- {}",
            &sha[..16],
            refused.join("; ")
        )));
    }
    Ok(out)
}

/// The last order `L = T` (`ctx.order`) of the loop on the classes at hand:
/// ghost-number-0 fits on `fitted0`, ghost-number-1 fits on `fitted1`, the
/// store `lower` of the orders below, and `zero0`: ghost-number-0 classes
/// claimed proven zero at this order (class -> the caller's proof text),
/// which count as fitted with `deltaS^(L) = 0` there only after each is
/// re-run here on the loop's own insertion model of the order
/// (`own_model_json`, [`recheck_proven_zeros`]; a claim that does not re-run,
/// or claims without the model, are refused). Runs every closing check these classes
/// allow and names, for every other one, the inputs it misses
/// ([`MissingInput`]), never assuming a class zero:
///
/// * `deltaS^(L)` read off the fitted ghost-0 classes ([`singular_readout`]);
///   on every other ghost-0 class it is missing (its pole keys of order `L`).
/// * The pole identity at `eps^-j`, `j = 1..=L`, on a fitted ghost-1 class
///   `K`: `sum_(k - r = j) c1[r, k] + [b_d deltaS^(L) + [S_q(C)]^(L)]_(eps^-j)`
///   restricted to `K` (`b_d DeltaS^(L)` has no pole): run when every ghost-0
///   class that `b_d` couples to `K` ([`bd_couplings`]) is fitted (a failure
///   is refused as a failed identity); else each uncoupled class is a missing
///   input. Whether `[S_q(C)]^(L)` is non-zero on `K` is recorded. On a
///   ghost-1 class that is not fitted: missing (its keys, and the ghost-0
///   classes `b_d` couples to it).
/// * `X_L` and `DeltaS^(L)`: the restoring solve takes rows on every
///   ghost-1 class: with a class not fitted it is not run; the classes are
///   missing by name. `X_L` restricted to each fitted class is given as a
///   datum.
/// * C6, C10 (b), C4 and C11 read the store of order `L`, which needs
///   `DeltaS^(L)` and `deltaS^(L)` on every class: missing unless every class
///   is fitted (then use `loop_order_step_solving` (crate-private: through `mu_ladder::order_l::order_step`)).
///
/// # Errors
///
/// `L != T`; the admission of `lower`; a fitted class without its pole keys
/// (or its diagonal keys); a pole identity that fails; the tree side's
/// refusals.
#[allow(clippy::too_many_arguments)]
pub fn partial_closing(
    ctx: &OrderContext,
    lower: &OrderStore,
    ghost0: &BTreeMap<ClassKey, LocalMatch>,
    ghost1: &BTreeMap<ClassKey, LocalMatch>,
    fitted0: &[Vec<String>],
    fitted1: &[Vec<String>],
    zero0: &BTreeMap<Vec<String>, String>,
    own_model_json: Option<&str>,
    couplings: &BTreeMap<Vec<String>, BTreeSet<Vec<String>>>,
    target: u32,
) -> Result<PartialClosing> {
    let l = ctx.order;
    let model = ctx.model;
    if l != target {
        return Err(input(format!(
            "partial closing at order {l} of target {target}: only the last order L = T (refused)"
        )));
    }
    // the proven zeros are claims: each is re-run here on the loop's own insertion model
    let zero0 = if zero0.is_empty() {
        BTreeMap::new()
    } else {
        let own = own_model_json.ok_or_else(|| {
            input(format!(
                "partial closing at order {l}: {} class(es) claimed proven zero ({}) and no own insertion model to re-run the proofs on (refused)",
                zero0.len(),
                zero0.keys().map(|c| class_text(c)).collect::<Vec<_>>().join(", ")
            ))
        })?;
        recheck_proven_zeros(own, zero0)?
    };
    let zero0 = &zero0;
    admit_lower_store(ctx.model, lower, l, target)?;
    let singular = singular_readout(ctx, ghost0)?;
    let (_, _, marks0) = key_channels_marked(ctx, ghost0)?;
    let (c1chans, _, marks1) = key_channels_marked(ctx, ghost1)?;
    let c1 = rational_channel(&c1chans, &format!("order {l}, ghost number 1"))?;
    // the tree side without b_d DeltaS^(L) (no pole), and its quadratic piece alone
    let tree = tree_series(model, &ctx.brst, l, lower, Some(&singular), None, 0)?;
    let sq = tree_series(model, &ctx.brst, l, lower, Some(&BTreeMap::new()), None, 0)?;
    let proven: BTreeMap<Vec<String>, String> = zero0
        .iter()
        .map(|(c, p)| (sorted_names(c), p.clone()))
        .collect();
    let fitted0: BTreeSet<Vec<String>> = fitted0.iter().map(|c| sorted_names(c)).collect();
    let f0: BTreeSet<Vec<String>> = fitted0.iter().chain(proven.keys()).cloned().collect();
    let f1: BTreeSet<Vec<String>> = fitted1.iter().map(|c| sorted_names(c)).collect();
    let all0: BTreeSet<Vec<String>> = crate::orders::fit_classes(ctx, 0)
        .map_err(|e| input(e.to_string()))?
        .iter()
        .map(|c| sorted_names(c))
        .collect();
    let all1: BTreeSet<Vec<String>> = crate::orders::fit_classes(ctx, 1)
        .map_err(|e| input(e.to_string()))?
        .iter()
        .map(|c| sorted_names(c))
        .collect();
    if let Some(c) = f0.difference(&all0).chain(f1.difference(&all1)).next() {
        return Err(input(format!(
            "class {} is not a fit class of the order (refused)",
            class_text(c)
        )));
    }
    let mut out = PartialClosing {
        order: l,
        singular: singular.clone(),
        subsets: marks0
            .iter()
            .map(|m| format!("ghost number 0, {m}"))
            .chain(marks1.iter().map(|m| format!("ghost number 1, {m}")))
            .collect(),
        ..Default::default()
    };
    let mut missing: BTreeSet<MissingInput> = BTreeSet::new();
    missing.extend(tree_poles_off_the_fit_classes(model, &tree, &all1, l)?);
    if l >= 2 {
        // the restoring solve's normalisation is not an input: (N1)-(N4) are a rule that
        // was applied, not a check that closed (listed apart)
        out.defaults.push(format!(
            "order {l}: the normalisation of DeltaS^({l}): {}",
            d24_default_rule(l)
        ));
    }
    let pole_keys = |j: u32| -> Vec<ClassKey> { (j..=l).map(|k| (k - j, k)).collect() };
    let zero = LocalFunctional::default();
    for k1 in &f1 {
        let name = class_text(k1);
        let none = BTreeSet::new();
        let coupled = couplings.get(k1).unwrap_or(&none);
        let absent0: Vec<&Vec<String>> = coupled.iter().filter(|c| !f0.contains(*c)).collect();
        for j in 1..=l {
            let keys = pole_keys(j);
            let absent: Vec<&ClassKey> = keys.iter().filter(|k| !ghost1.contains_key(k)).collect();
            if !absent.is_empty() {
                return Err(input(format!(
                    "order {l}, ghost number 1: no fit of the pole keys {absent:?} on {name} (refused, never zero)"
                )));
            }
            let e = -(j as i32);
            let q = restrict_class(&sq.get(e).unwrap_or_default(), k1)?;
            out.quadratic.insert(
                (k1.clone(), e),
                !decided_zero(model, &q, &format!("[S_q(C)]^({l}) at eps^{e} on {name}"))?.zero(),
            );
            let check = format!("order {l}: pole identity at eps^-{j} on {name}");
            if !absent0.is_empty() {
                for c in &absent0 {
                    missing.insert(MissingInput {
                        check: check.clone(),
                        class: class_text(c),
                        order: l,
                        object: format!("ghost-number-0 pole keys {:?} (deltaS^({l}) on it, mapped into {name} by b_d)", keys),
                    });
                }
                continue;
            }
            let t = restrict_class(&tree.get(e).unwrap_or_default(), k1)?;
            let mut parts: Vec<LocalFunctional> = Vec::new();
            for k in &keys {
                parts.push(restrict_class(c1.get(k).unwrap_or(&zero), k1)?);
            }
            parts.push(t);
            let refs: Vec<&LocalFunctional> = parts.iter().collect();
            let d = summed(&refs)?;
            if !decided_zero(model, &d, &check)?.zero() {
                return Err(BstarError::Identity(format!(
                    "order {l}: the pole identity fails at eps^-{j} on {name} (sum_(k-r={j}) c1[r, k] + [tree]_(eps^-{j}) != 0)"
                )));
            }
            let used: Vec<String> = coupled
                .iter()
                .map(|c| match proven.get(c) {
                    Some(p) => format!("{} = 0: {p}", class_text(c)),
                    None => class_text(c),
                })
                .collect();
            let sq_text = if out.quadratic[&(k1.clone(), e)] {
                "non-zero"
            } else {
                "zero"
            };
            out.closed.push(format!(
                "{check} (c1 of {name}; b_d deltaS^({l}) of {used:?}; [S_q(C)]^({l}) {sq_text} there)"
            ));
        }
        // X_L on the class (a datum of the restoring solve)
        let diag: Vec<ClassKey> = (1..=l).map(|k| (k, k)).collect();
        let absent: Vec<&ClassKey> = diag.iter().filter(|k| !ghost1.contains_key(k)).collect();
        if !absent.is_empty() {
            return Err(input(format!(
                "order {l}: no ghost-number-1 fit of the diagonal keys {absent:?} on {name} (refused, never zero)"
            )));
        }
        let mut parts: Vec<LocalFunctional> = Vec::new();
        for k in &diag {
            parts.push(restrict_class(c1.get(k).unwrap_or(&zero), k1)?);
        }
        parts.push(restrict_class(&tree.get(0).unwrap_or_default(), k1)?);
        let q0 = restrict_class(&sq.get(0).unwrap_or_default(), k1)?;
        out.quadratic.insert(
            (k1.clone(), 0),
            !decided_zero(model, &q0, &format!("[S_q(C)]^({l}) at eps^0 on {name}"))?.zero(),
        );
        let refs: Vec<&LocalFunctional> = parts.iter().collect();
        out.breaking.insert(k1.clone(), summed(&refs)?);
    }
    // the ghost-number-1 classes not at hand: their pole identities and the restoring solve
    for k1 in all1.difference(&f1) {
        let name = class_text(k1);
        for j in 1..=l {
            let check = format!("order {l}: pole identity at eps^-{j} on {name}");
            missing.insert(MissingInput {
                check: check.clone(),
                class: name.clone(),
                order: l,
                object: format!("ghost-number-1 pole keys {:?}", pole_keys(j)),
            });
            if let Some(coupled) = couplings.get(k1) {
                for c in coupled.iter().filter(|c| !f0.contains(*c)) {
                    missing.insert(MissingInput {
                        check: check.clone(),
                        class: class_text(c),
                        order: l,
                        object: format!("ghost-number-0 pole keys {:?} (deltaS^({l}) on it, mapped into {name} by b_d)", pole_keys(j)),
                    });
                }
            }
        }
        missing.insert(MissingInput {
            check: format!("order {l}: X_{l} and the restoring solve b DeltaS^({l}) = -X_{l} (rows on every ghost-number-1 class)"),
            class: name.clone(),
            order: l,
            object: format!("ghost-number-1 diagonal keys {:?} and the tree side at eps^0 on it", (1..=l).map(|k| (k, k)).collect::<Vec<_>>()),
        });
    }
    // deltaS^(L) on every ghost-0 class: the counterterm of the order and the store's checks
    for k0 in all0.difference(&f0) {
        missing.insert(MissingInput {
            check: format!(
                "order {l}: deltaS^({l}) (the store of order {l}; C6, C10 (b), C4 on it)"
            ),
            class: class_text(k0),
            order: l,
            object: format!(
                "ghost-number-0 pole keys {:?}",
                (1..=l)
                    .flat_map(|k| (0..k).map(move |r| (r, k)))
                    .collect::<Vec<_>>()
            ),
        });
    }
    if !(all1.is_subset(&f1) && all0.is_subset(&f0)) {
        missing.insert(MissingInput {
            check: format!("order {l}: C6, C10 (b), C4 and C11 on the store of order {l}"),
            class: "(every class)".into(),
            order: l,
            object: format!(
                "the store of order {l}: DeltaS^({l}) from the restoring solve and deltaS^({l}) on every ghost-number-0 class (the inputs above); C11 also the loop's store of target {}",
                target - 1
            ),
        });
    }
    out.missing = missing.into_iter().collect();
    Ok(out)
}

/// What a partial set of classes gives beyond [`partial_closing`] (on the fitted classes).
#[derive(Clone, Debug, Default)]
pub struct PartialExtras {
    /// C3: per fitted ghost-1 class and pole order `k`, whether `P c1[0, k]` (the four-dimensional
    /// part) is decided zero.
    pub step2: BTreeMap<(Vec<String>, u32), bool>,
    /// `E*^(L)[n]` per fitted ghost-0 class, `0 <= n <= T - L`, and whether it is decided zero.
    pub e_star: BTreeMap<(Vec<String>, u32), (LocalFunctional, bool)>,
    /// The ghost-0 keys `(r, k)` with `r >= 1` per fitted class (C12 (i) asks
    /// for none in an admitted model), with whether each is decided zero.
    pub tagged0: BTreeMap<(Vec<String>, ClassKey), bool>,
    /// Per fitted ghost-1 class: the loop part `sum_(r = k) c1[r, k]` of
    /// `hatDelta*^(L)[0]` and the tree part `[V_(T^(L))]_(eps^0)` without
    /// `b_d DeltaS^(L)`.
    pub hat_parts: BTreeMap<Vec<String>, (LocalFunctional, LocalFunctional)>,
    /// What cannot close on the partial set, by name.
    pub not_closable: Vec<String>,
}

/// [`PartialExtras`] of the fits of a partial set (inputs as
/// [`partial_closing`], whose admission of the lower store it repeats).
///
/// # Errors
///
/// The admission of `lower`; a fitted class without its keys; the tree side's
/// and the zero decision's refusals.
pub fn partial_extras(
    ctx: &OrderContext,
    lower: &OrderStore,
    ghost0: &BTreeMap<ClassKey, LocalMatch>,
    ghost1: &BTreeMap<ClassKey, LocalMatch>,
    fitted0: &[Vec<String>],
    fitted1: &[Vec<String>],
    target: u32,
) -> Result<PartialExtras> {
    let l = ctx.order;
    let model = ctx.model;
    admit_lower_store(model, lower, l, target)?;
    let singular = singular_readout(ctx, ghost0)?;
    let (c0chans, _, _) = key_channels_marked(ctx, ghost0)?;
    let (c1chans, _, _) = key_channels_marked(ctx, ghost1)?;
    let c0 = rational_channel(&c0chans, &format!("order {l}, ghost number 0"))?;
    let c1 = rational_channel(&c1chans, &format!("order {l}, ghost number 1"))?;
    let tree = tree_series(model, &ctx.brst, l, lower, Some(&singular), None, 0)?;
    let zero = LocalFunctional::default();
    let mut out = PartialExtras::default();
    for k1 in fitted1 {
        let name = class_text(k1);
        for k in 1..=l {
            let (_, zero) = c3_on_class(model, &c1, k1, k)?;
            out.step2.insert((k1.clone(), k), zero);
        }
        let mut parts: Vec<LocalFunctional> = Vec::new();
        for k in 1..=l {
            parts.push(restrict_class(c1.get(&(k, k)).unwrap_or(&zero), k1)?);
        }
        let refs: Vec<&LocalFunctional> = parts.iter().collect();
        let lp = summed(&refs)?;
        let tp = restrict_class(&tree.get(0).unwrap_or_default(), k1)?;
        out.hat_parts.insert(k1.clone(), (lp, tp));
        out.not_closable.push(format!(
            "order {l}: hatDelta*^({l})[0] on {name} needs [V_(b_d DeltaS^({l}))]_(eps^0), i.e. DeltaS^({l}) from the restoring solve, which takes rows on every ghost-number-1 class (not on the set): its loop part and the tree part without b_d DeltaS^({l}) are given"
        ));
    }
    for k0 in fitted0 {
        let name = class_text(k0);
        for (key, f) in &c0 {
            if key.0 >= 1 {
                let g = restrict_class(f, k0)?;
                let z = decided_zero(
                    model,
                    &g,
                    &format!("C12 (i): c0[{}, {}] on {name}", key.0, key.1),
                )?
                .zero();
                out.tagged0.insert((k0.clone(), *key), z);
            }
        }
        {
            // E*^(L)[n] on the window n <= T - L, n = 0 always (the value an order L + 1 would insert)
            for n in 0..=target.saturating_sub(l) {
                let mut parts: Vec<LocalFunctional> = Vec::new();
                for (key, f) in &c0 {
                    if key.1 >= 1 && key.0 >= key.1 && key.0 - key.1 == n {
                        parts.push(restrict_class(f, k0)?);
                    }
                }
                let refs: Vec<&LocalFunctional> = parts.iter().collect();
                let e = summed(&refs)?;
                let z = decided_zero(model, &e, &format!("E*^({l})[{n}] on {name}"))?.zero();
                out.e_star.insert((k0.clone(), n), (e, z));
            }
        }
    }
    Ok(out)
}

// ============================================================================ the model of the records

/// Per operator of a model file: the number of vertex rules and their leg
/// classes (sorted field names).
pub type ModelRules = BTreeMap<String, (usize, BTreeSet<Vec<String>>)>;

/// Per operator of a model file (format 2): the number of vertex rules and
/// their leg classes (sorted field names, through the file's reverse map).
///
/// # Errors
///
/// A file that does not parse, without vertex rules or reverse map.
pub fn model_rules(model_json: &str) -> Result<ModelRules> {
    let doc: serde_json::Value =
        serde_json::from_str(model_json).map_err(|e| input(format!("model file: {e}")))?;
    let parts = doc["extensions"]["hepkit_renorm"]["reverse_map"]["particles"]
        .as_object()
        .ok_or_else(|| input("model file: no reverse map of particles"))?;
    let rules = doc["vertex_rules"]
        .as_array()
        .ok_or_else(|| input("model file: no vertex rules"))?;
    let mut out: ModelRules = BTreeMap::new();
    for r in rules {
        let op = r["operator"].as_str().unwrap_or("(no operator)").to_owned();
        let mut class: Vec<String> = r["particles"]
            .as_array()
            .into_iter()
            .flatten()
            .map(|p| {
                let p = p.as_str().unwrap_or_default();
                parts
                    .get(p)
                    .and_then(|x| x["field"].as_str())
                    .unwrap_or(p)
                    .to_owned()
            })
            .collect();
        class.sort();
        let e = out.entry(op).or_default();
        e.0 += 1;
        e.1.insert(class);
    }
    Ok(out)
}

/// Record sets are read only when they were made with the loop's own
/// insertion model of their order (`own_model_json`: the text of the loop's
/// `models/order<L>.json`, [`write_order_model`]) or with a model file that
/// is the same model BY VALUE, rule by rule
/// ([`crate::model_equivalence::compare_models`]: particle and parameter
/// tables; per operator and particles in leg order the loop order, role,
/// Grassmann order and the vertex value after the canonical form of its
/// Lorentz and colour structures, couplings as values with their Laurent
/// blocks and coupling orders). The admission is returned as its record
/// (both sha256, the rules and groups compared); every rule that differs or
/// that one file lacks is named in the refusal. This is the strict rule; a
/// record set made with a SUPERSET model is admitted only by
/// [`crate::model_equivalence::admit_records_model`] (through
/// [`crate::engine_sets::EngineSets::admission`]), under the superset rule's
/// three conditions, checked record by record.
///
/// # Errors
///
/// [`BstarError::Input`]: records of a model that differs by value (the verdict
/// [`crate::model_equivalence::ModelVerdict::Differ`] is refused here, with the same text as before);
/// [`BstarError::Refused`]: the comparison's typed refusal ([`crate::closed_list::ReaderRefusal`]).
pub fn records_of_own_model(
    own_model_json: &str,
    records_model_json: &str,
) -> Result<crate::model_equivalence::ModelEquivalence> {
    match crate::model_equivalence::compare_models(own_model_json, records_model_json)? {
        crate::model_equivalence::ModelVerdict::Equal(e) => Ok(e),
        crate::model_equivalence::ModelVerdict::Differ(d) => Err(BstarError::Input(d.text)),
    }
}
