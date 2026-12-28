//! The scheme's algebra of a BMHV forest node on the prefactors with their
//! slots open, and the contraction with the reduced tables as index
//! bookkeeping ([`super::prefactor`] calls it).
//!
//! 1. Every tensor monomial `A` of a restored prefactor goes through the
//!    scheme's algebra ONCE, with its slots `mink(d, s_i)` open
//!    ([`LorentzCtx::open_slot_algebra`]: the split guard and Idenso's BMHV
//!    algebra, the same call as on a contracted structure, without the
//!    substitutions of `d` and `dh`). The result `R` is memoised
//!    process-wide by the monomial written with its bound labels renamed in
//!    a deterministic order ([`normal_form`]); open labels are kept as they
//!    are. A renaming of bound labels changes no value, so equal keys have
//!    equal values; a result that still holds a label bound in the input is
//!    used but not stored. Each term of `R` is parsed once into typed
//!    factors that carry Minkowski labels ([`Factor`]).
//! 2. A table term `c * slots(a_1..a_n) * prod g(a, b) * m` meets an `R`
//!    term by renaming `s_i -> a_i`, adding the table's full metrics, and
//!    resolving every label that the renaming or a rule made meet, by exact
//!    local rules ([`contract_term`]): a metric is the identity of its
//!    space (it renames); a metric closing on itself is its trace (`4`,
//!    `dh`, `d` by its representation: the hatted one stays the symbol `dh`,
//!    tagged later exactly as today); two embeddings on one full label give
//!    `0` (barred with hatted) or the metric / embedding of their space; an
//!    embedding on a full vector gives the vector of its space; two vectors
//!    give their scalar product; the Levi-Civita tensor with a label twice
//!    is `0`. Any other meeting (a label met inside a Dirac word twice or
//!    shared with a vector, two Levi-Civita tensors, a label met three
//!    times, an unknown head, a table term with another object) is NOT
//!    resolved: that contracted term is written out and goes to the
//!    present algebra (the fallback, counted).
//! 3. The caller adds, per loop-scalar monomial, the bookkept terms
//!    (grouped by structure, then `d -> 4 - 2 eps`, `dh -> -2 eta`,
//!    [`LorentzCtx::regulate_reduced`]) and the present algebra of the
//!    fallback terms.
//!
//! The decisive check (`GAMMALOOP_BMHV_CHECK_ALGEBRA=1`) runs both paths
//! on every node and compares every coefficient by the scheme's algebra of
//! the difference (see [`super::prefactor::aliased_expression`]).

use std::{
    collections::HashMap,
    sync::{
        Arc, LazyLock, Mutex,
        atomic::{AtomicUsize, Ordering},
    },
};

use color_eyre::Result;
use idenso::{dirac::BMHV, epsilon::EPSILON_SYMBOL};
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::{
        abstract_index::AIND_SYMBOLS,
        representation::{BaseRepName, Minkowski},
    },
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
    function,
    id::Replacement,
};

use crate::{
    utils::GS,
    uv::{
        index_guards::{self, Site, Store, admit, label_into_epsilon, next_name, restored_labels},
        lorentz::{LorentzCtx, holds_tensor, tensor_monomials},
    },
};

// The most slots a prefactor may have for the open-slot path is the
// setting `crate::uv::BmhvSchemeSettings::open_slot_threshold` (default
// five; `0`: every prefactor is contracted first); one with more goes
// through the present path (contract first). See `contracted_coefficients`.

/// The chart of the bound labels of a prefactor monomial in its memo key
/// ([`normal_form`]); released like the pipeline's other charts.
pub(crate) const NORMAL_CHART: i64 = 65_533;

/// Process-wide counters of the open-slot pipeline: memo hits, misses, the
/// misses not stored, Idenso nanoseconds, monomials, bookkept terms,
/// fallback terms, zero terms, fallback nanoseconds (set by the caller).
pub(crate) static OPEN_SLOT_STATS: [AtomicUsize; 10] = [
    AtomicUsize::new(0),
    AtomicUsize::new(0),
    AtomicUsize::new(0),
    AtomicUsize::new(0),
    AtomicUsize::new(0),
    AtomicUsize::new(0),
    AtomicUsize::new(0),
    AtomicUsize::new(0),
    AtomicUsize::new(0),
    AtomicUsize::new(0),
];
pub(crate) const STAT_HITS: usize = 0;
pub(crate) const STAT_MISSES: usize = 1;
pub(crate) const STAT_NOT_STORED: usize = 2;
pub(crate) const STAT_IDENSO_NS: usize = 3;
pub(crate) const STAT_MONOMIALS: usize = 4;
pub(crate) const STAT_DONE: usize = 5;
pub(crate) const STAT_FALLBACK: usize = 6;
pub(crate) const STAT_ZERO: usize = 7;
pub(crate) const STAT_FALLBACK_NS: usize = 8;
/// Hits of the second memo level (all labels renamed).
pub(crate) const STAT_HITS2: usize = 9;

pub(crate) fn stat(index: usize, value: usize) {
    OPEN_SLOT_STATS[index].fetch_add(value, Ordering::Relaxed);
}

pub(crate) fn stats() -> [usize; 10] {
    std::array::from_fn(|i| OPEN_SLOT_STATS[i].load(Ordering::Relaxed))
}

/// The byte budget of each process-wide memo of the pipeline (the open-slot
/// memos, the parsed tables, the reduced tables and the algebra memo by
/// canonical form): `GAMMALOOP_BMHV_MEMO_CAP_BYTES` (default 128 MiB per memo,
/// seven memos; the estimate undercounts). When an insert would take a memo
/// over its budget the memo is cleared first. Exact: every memo stores a value
/// of its key, so a cleared entry is recomputed equal.
pub(crate) fn memo_cap_bytes() -> usize {
    static CAP: LazyLock<usize> = LazyLock::new(|| {
        resolve_memo_cap_bytes(std::env::var_os("GAMMALOOP_BMHV_MEMO_CAP_BYTES").as_deref())
            .unwrap_or_else(|msg| panic!("{msg}"))
    });
    *CAP
}

/// THE resolver of `GAMMALOOP_BMHV_MEMO_CAP_BYTES` (default 128 MiB) from the
/// value an environment holds (`None`: unset), or the message
/// [`memo_cap_bytes`] panics with: the engine's read and the run identity's
/// record (`crate::engine_switches`) share it.
pub(crate) fn resolve_memo_cap_bytes(raw: Option<&std::ffi::OsStr>) -> Result<usize, String> {
    let Some(raw) = raw else {
        return Ok(128 << 20);
    };
    let Some(raw) = raw.to_str() else {
        return Err("invalid non-UTF-8 value for GAMMALOOP_BMHV_MEMO_CAP_BYTES".to_owned());
    };
    raw.trim().parse::<usize>().map_err(|_| {
        format!("invalid GAMMALOOP_BMHV_MEMO_CAP_BYTES={raw:?}: expected a non-negative integer")
    })
}

/// The bytes a memo holds by its own estimate, and how often it was cleared.
pub(crate) struct MemoBudget {
    pub bytes: AtomicUsize,
    pub clears: AtomicUsize,
}

impl MemoBudget {
    pub(crate) const fn new() -> Self {
        Self {
            bytes: AtomicUsize::new(0),
            clears: AtomicUsize::new(0),
        }
    }
}

/// Insert into a memo under its budget: skip entries larger than the budget,
/// avoid double-counting duplicate keys under concurrent misses, and clear
/// first when `bytes` more would exceed [`memo_cap_bytes`] (the caller holds
/// the memo's lock).
pub(crate) fn insert_within_budget<K: std::hash::Hash + Eq, V>(
    memo: &mut HashMap<K, V>,
    budget: &MemoBudget,
    key: K,
    value: V,
    bytes: usize,
) {
    let cap = memo_cap_bytes();
    if bytes > cap {
        return;
    }
    if memo.contains_key(&key) {
        return;
    }
    if budget.bytes.load(Ordering::Relaxed).saturating_add(bytes) > cap {
        memo.clear();
        budget.bytes.store(0, Ordering::Relaxed);
        budget.clears.fetch_add(1, Ordering::Relaxed);
    }
    budget.bytes.fetch_add(bytes, Ordering::Relaxed);
    memo.insert(key, value);
}

/// Estimated bytes of an atom.
fn atom_bytes(atom: &Atom) -> usize {
    atom.as_view().get_byte_size() + 32
}

fn r_terms_bytes(terms: &[RTerm]) -> usize {
    terms
        .iter()
        .map(|t| {
            2 * (atom_bytes(&t.written)
                + atom_bytes(&t.coefficient)
                + atom_bytes(&t.written_coefficient))
        })
        .sum::<usize>()
        + 64
}

pub(crate) static R_BUDGET: MemoBudget = MemoBudget::new();
pub(crate) static MEMO2_BUDGET: MemoBudget = MemoBudget::new();
pub(crate) static FALLBACK_BUDGET: MemoBudget = MemoBudget::new();
pub(crate) static OUTCOME_BUDGET: MemoBudget = MemoBudget::new();

/// The memo of `R` per `(hat, max_split_gammas, normal_form key)`.
static R_MEMO: LazyLock<Mutex<HashMap<(Symbol, usize, Atom), Arc<Vec<RTerm>>>>> =
    LazyLock::new(|| Mutex::new(HashMap::new()));

/// The second memo level: the algebra's result per `(hat, max_split_gammas,
/// monomial with every label renamed)`.
static ALGEBRA_MEMO2: LazyLock<Mutex<HashMap<(Symbol, usize, Atom), Atom>>> =
    LazyLock::new(|| Mutex::new(HashMap::new()));

/// The chart of the open labels (slots included) in the second memo level;
/// they never leave [`prefactor_results`] (renamed back), and a prefactor
/// holding one is refused like the other charts.
pub(crate) const OPEN_CHART: i64 = 65_532;

/// Whether `label` is or contains a concrete component marker (`cind`/`find`),
/// which denotes a fixed coordinate rather than a summed abstract index.
pub(crate) fn is_concrete_slot_label(label: AtomView<'_>) -> bool {
    let mut found = false;
    label.visitor(&mut |part| {
        if let AtomView::Fun(f) = part
            && (f.get_symbol() == AIND_SYMBOLS.cind || f.get_symbol() == AIND_SYMBOLS.find)
        {
            found = true;
            return false;
        }
        true
    });
    found
}

/// Whether `view` contains any concrete component marker (`cind`/`find`).
pub(crate) fn has_concrete_slot(view: AtomView<'_>) -> bool {
    is_concrete_slot_label(view)
}

/// Typed representation slot key `(representation, dimension, label)`.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct TypedSlotKey {
    pub rep: Symbol,
    pub dim: Atom,
    pub label: Atom,
}

/// Role of a typed representation slot across an expression.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum SlotRole {
    /// Occurs once per summand with consistent variance: external / free port.
    Open { dual: bool },
    /// Occurs twice in the same `(rep, dim)` with complementary variance
    /// (self-dual+self-dual, or base+dual for dualizable representations).
    Bound,
}

/// Result of shared typed slot classification.
pub(crate) struct TypedSlotSummary {
    /// Classified slots strictly outside any `Pow`.
    pub roles: HashMap<TypedSlotKey, SlotRole>,
    /// Labels occurring inside a `Pow` (never renamed; disjoint from `roles`).
    #[allow(dead_code)]
    pub in_pow_keys: std::collections::HashSet<TypedSlotKey>,
    /// Whether any slot label (inside or outside `Pow`) belongs to `OPEN_CHART`.
    pub has_open_chart: bool,
}

fn contains_slot_or_marker(view: AtomView<'_>) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        if let AtomView::Fun(f) = part {
            let sym = f.get_symbol();
            if sym == AIND_SYMBOLS.cind
                || sym == AIND_SYMBOLS.find
                || sym == AIND_SYMBOLS.dind
                || sym == AIND_SYMBOLS.uind
                || sym == AIND_SYMBOLS.selfdualind
                || (f.get_nargs() == 2 && sym.has_tag(&SPENSO_TAG.representation))
            {
                found = true;
                return false;
            }
        }
        true
    });
    found
}

/// Shared typed per-summand slot classifier.
///
/// Enforces:
/// - concrete indices (`cind`/`find`) are declined (`None`);
/// - dual/variance wrappers (`dind`/`uind`/`selfdualind`) are checked against
///   representation tags (`self_dual` vs `dualizable`) and tracked by variance;
/// - multiplicity > 2 in the same `(rep, dim, label)` or non-complementary
///   variance (e.g. two base `cof(3, x)` without `dind`) is declined (`None`);
/// - `Add` alternatives infer free ports per summand and decline mismatches;
///   when `allow_add_bound` is `false` (required for flat monomial renamers),
///   summand-local bound dummies inside `Add` are also declined; when
///   `allow_add_bound` is `true` (for interface-only validators such as
///   `embed_loop_momenta` and `open_slot_interface` that do not rename bound
///   dummies), valid summand-local bound dummies are accepted provided their
///   `(rep, label)` does not collide with any outer slot, `Pow` slot, or
///   sibling `Mul`/`Fun` factor's `Add`-local bound slot;
/// - same `(rep, label)` reused across two distinct dimensions is declined;
/// - `Pow` containing slots is declined unless `allow_pow_unrenamed` is true
///   (and even then any label in `Pow` cannot also appear outside `Pow`, nor
///   may `Pow` hold concrete indices or invalid wrappers).
fn classify_typed_slots_inner(
    view: AtomView<'_>,
    allow_pow_unrenamed: bool,
    allow_add_bound: bool,
) -> Option<TypedSlotSummary> {
    fn parse_slot_atom(view: AtomView<'_>) -> Option<Option<(TypedSlotKey, bool)>> {
        let AtomView::Fun(f) = view else {
            return Some(None);
        };
        let sym = f.get_symbol();
        if sym == AIND_SYMBOLS.cind || sym == AIND_SYMBOLS.find {
            return None;
        }
        if sym == AIND_SYMBOLS.dind
            || sym == AIND_SYMBOLS.uind
            || sym == AIND_SYMBOLS.selfdualind
        {
            if f.get_nargs() != 1 {
                return None;
            }
            let AtomView::Fun(inner) = f.get(0) else {
                return None;
            };
            let rep = inner.get_symbol();
            if inner.get_nargs() != 2 || !rep.has_tag(&SPENSO_TAG.representation) {
                return None;
            }
            let dual = if sym == AIND_SYMBOLS.dind {
                if !rep.has_tag(&SPENSO_TAG.dualizable) {
                    return None;
                }
                true
            } else if sym == AIND_SYMBOLS.uind {
                if !rep.has_tag(&SPENSO_TAG.dualizable) {
                    return None;
                }
                false
            } else {
                if !rep.has_tag(&SPENSO_TAG.self_dual) {
                    return None;
                }
                false
            };
            let dim = inner.get(0);
            let lbl = inner.get(1);
            if contains_slot_or_marker(dim) || contains_slot_or_marker(lbl) {
                return None;
            }
            return Some(Some((
                TypedSlotKey {
                    rep,
                    dim: dim.to_owned(),
                    label: lbl.to_owned(),
                },
                dual,
            )));
        }
        if f.get_nargs() == 2 && sym.has_tag(&SPENSO_TAG.representation) {
            if !sym.has_tag(&SPENSO_TAG.self_dual) && !sym.has_tag(&SPENSO_TAG.dualizable) {
                return None;
            }
            let dim = f.get(0);
            let lbl = f.get(1);
            if contains_slot_or_marker(dim) || contains_slot_or_marker(lbl) {
                return None;
            }
            return Some(Some((
                TypedSlotKey {
                    rep: sym,
                    dim: dim.to_owned(),
                    label: lbl.to_owned(),
                },
                false,
            )));
        }
        Some(None)
    }

    fn collect_in_pow(
        v: AtomView<'_>,
        in_pow_keys: &mut std::collections::HashSet<TypedSlotKey>,
        has_open_chart: &mut bool,
    ) -> Option<()> {
        match v {
            AtomView::Fun(f) => {
                if in_chart(v, OPEN_CHART) {
                    *has_open_chart = true;
                }
                if let Some((key, _)) = parse_slot_atom(v)? {
                    if in_chart(key.label.as_view(), OPEN_CHART) {
                        *has_open_chart = true;
                    }
                    in_pow_keys.insert(key);
                    return Some(());
                }
                for a in f.iter() {
                    collect_in_pow(a, in_pow_keys, has_open_chart)?;
                }
                Some(())
            }
            AtomView::Add(a) => {
                for t in a.iter() {
                    collect_in_pow(t, in_pow_keys, has_open_chart)?;
                }
                Some(())
            }
            AtomView::Mul(m) => {
                for t in m.iter() {
                    collect_in_pow(t, in_pow_keys, has_open_chart)?;
                }
                Some(())
            }
            AtomView::Pow(p) => {
                let (b, e) = p.get_base_exp();
                collect_in_pow(b, in_pow_keys, has_open_chart)?;
                collect_in_pow(e, in_pow_keys, has_open_chart)?;
                Some(())
            }
            _ => Some(()),
        }
    }

    fn add_occ(counts: &mut HashMap<TypedSlotKey, (usize, usize)>, key: TypedSlotKey, dual: bool) -> Option<()> {
        let entry = counts.entry(key).or_insert((0, 0));
        if dual {
            entry.1 += 1;
        } else {
            entry.0 += 1;
        }
        if entry.0 + entry.1 > 2 {
            return None;
        }
        Some(())
    }

    fn finalize_counts(counts: HashMap<TypedSlotKey, (usize, usize)>) -> Option<HashMap<TypedSlotKey, SlotRole>> {
        let mut roles = HashMap::with_capacity(counts.len());
        for (key, (base_c, dual_c)) in counts {
            let role = match (base_c, dual_c) {
                (1, 0) => SlotRole::Open { dual: false },
                (0, 1) => SlotRole::Open { dual: true },
                (2, 0) if key.rep.has_tag(&SPENSO_TAG.self_dual) => SlotRole::Bound,
                (1, 1) if key.rep.has_tag(&SPENSO_TAG.dualizable) => SlotRole::Bound,
                _ => return None,
            };
            roles.insert(key, role);
        }
        Some(roles)
    }

    fn check_rep_label_dims<'a>(
        keys: impl Iterator<Item = &'a TypedSlotKey>,
    ) -> Option<()> {
        let mut rep_label_dim: HashMap<(Symbol, &Atom), &Atom> = HashMap::new();
        for k in keys {
            if let Some(&prev_dim) = rep_label_dim.get(&(k.rep, &k.label)) {
                if *prev_dim != k.dim {
                    return None;
                }
            } else {
                rep_label_dim.insert((k.rep, &k.label), &k.dim);
            }
        }
        Some(())
    }

    fn walk_expr(
        v: AtomView<'_>,
        allow_pow_unrenamed: bool,
        allow_add_bound: bool,
        counts: &mut HashMap<TypedSlotKey, (usize, usize)>,
        add_bound: &mut std::collections::HashSet<(Symbol, Atom)>,
        in_pow_keys: &mut std::collections::HashSet<TypedSlotKey>,
        has_open_chart: &mut bool,
    ) -> Option<()> {
        match v {
            AtomView::Fun(f) => {
                if in_chart(v, OPEN_CHART) {
                    *has_open_chart = true;
                }
                if let Some((key, dual)) = parse_slot_atom(v)? {
                    if in_chart(key.label.as_view(), OPEN_CHART) {
                        *has_open_chart = true;
                    }
                    return add_occ(counts, key, dual);
                }
                for a in f.iter() {
                    let mut child_add_bound = std::collections::HashSet::new();
                    walk_expr(
                        a,
                        allow_pow_unrenamed,
                        allow_add_bound,
                        counts,
                        &mut child_add_bound,
                        in_pow_keys,
                        has_open_chart,
                    )?;
                    for k in child_add_bound {
                        if !add_bound.insert(k) {
                            return None;
                        }
                    }
                }
                Some(())
            }
            AtomView::Mul(m) => {
                for a in m.iter() {
                    let mut factor_add_bound = std::collections::HashSet::new();
                    walk_expr(
                        a,
                        allow_pow_unrenamed,
                        allow_add_bound,
                        counts,
                        &mut factor_add_bound,
                        in_pow_keys,
                        has_open_chart,
                    )?;
                    for k in factor_add_bound {
                        if !add_bound.insert(k) {
                            return None;
                        }
                    }
                }
                Some(())
            }
            AtomView::Pow(p) => {
                let (b, e) = p.get_base_exp();
                let mut sub_pow = std::collections::HashSet::new();
                collect_in_pow(b, &mut sub_pow, has_open_chart)?;
                collect_in_pow(e, &mut sub_pow, has_open_chart)?;
                if !sub_pow.is_empty() {
                    if !allow_pow_unrenamed {
                        return None;
                    }
                    in_pow_keys.extend(sub_pow);
                }
                Some(())
            }
            AtomView::Add(a) => {
                let mut expected_open: Option<HashMap<TypedSlotKey, bool>> = None;
                let mut union_add_bound: std::collections::HashSet<(Symbol, Atom)> =
                    std::collections::HashSet::new();
                for t in a.iter() {
                    let mut sub_counts = HashMap::new();
                    let mut sub_add_bound = std::collections::HashSet::new();
                    walk_expr(
                        t,
                        allow_pow_unrenamed,
                        allow_add_bound,
                        &mut sub_counts,
                        &mut sub_add_bound,
                        in_pow_keys,
                        has_open_chart,
                    )?;
                    let sub_roles = finalize_counts(sub_counts)?;
                    check_rep_label_dims(sub_roles.keys())?;
                    for k in sub_roles.keys() {
                        if sub_add_bound.contains(&(k.rep, k.label.clone())) {
                            return None;
                        }
                    }
                    let mut sub_open = HashMap::new();
                    for (k, role) in sub_roles {
                        match role {
                            SlotRole::Open { dual } => {
                                sub_open.insert(k, dual);
                            }
                            SlotRole::Bound => {
                                if !allow_add_bound {
                                    // Summand-local bound dummies inside an `Add` cannot be
                                    // renamed safely by a flat monomial renamer: decline.
                                    return None;
                                }
                                sub_add_bound.insert((k.rep, k.label));
                            }
                        }
                    }
                    if let Some(ref exp) = expected_open {
                        if *exp != sub_open {
                            return None;
                        }
                    } else {
                        expected_open = Some(sub_open);
                    }
                    union_add_bound.extend(sub_add_bound);
                }
                if let Some(open) = expected_open {
                    for (k, dual) in open {
                        if union_add_bound.contains(&(k.rep, k.label.clone())) {
                            return None;
                        }
                        add_occ(counts, k, dual)?;
                    }
                }
                for k in union_add_bound {
                    if !add_bound.insert(k) {
                        return None;
                    }
                }
                Some(())
            }
            _ => Some(()),
        }
    }

    let mut counts: HashMap<TypedSlotKey, (usize, usize)> = HashMap::new();
    let mut add_bound: std::collections::HashSet<(Symbol, Atom)> = std::collections::HashSet::new();
    let mut in_pow_keys: std::collections::HashSet<TypedSlotKey> = std::collections::HashSet::new();
    let mut has_open_chart = false;
    walk_expr(
        view,
        allow_pow_unrenamed,
        allow_add_bound,
        &mut counts,
        &mut add_bound,
        &mut in_pow_keys,
        &mut has_open_chart,
    )?;
    let roles = finalize_counts(counts)?;

    // Decline if any slot inside a `Pow` also occurs outside a `Pow`, if any
    // summand-local bound dummy inside an `Add` collides with an outer or
    // `Pow` slot, or if the same `(rep, label)` appears with two distinct dimensions.
    check_rep_label_dims(roles.keys().chain(in_pow_keys.iter()))?;
    for k in roles.keys().chain(in_pow_keys.iter()) {
        if add_bound.contains(&(k.rep, k.label.clone())) {
            return None;
        }
    }
    for pk in &in_pow_keys {
        if roles.contains_key(pk) {
            return None;
        }
    }

    Some(TypedSlotSummary {
        roles,
        in_pow_keys,
        has_open_chart,
    })
}

pub(crate) fn classify_typed_slots(
    view: AtomView<'_>,
    allow_pow_unrenamed: bool,
) -> Option<TypedSlotSummary> {
    classify_typed_slots_inner(view, allow_pow_unrenamed, false)
}

/// Validate typed slot interfaces while permitting summand-local bound dummies
/// inside `Add` branches (strictly disjoint from outer slots, `Pow` slots, and
/// sibling `Mul`/`Fun` `Add`-local bound dummies). Safe for transformations
/// that introduce fresh dummies locally without renaming existing bound dummies
/// (e.g. `embed_loop_momenta` and `open_slot_interface`).
pub(crate) fn classify_typed_slots_with_add_bound(
    view: AtomView<'_>,
    allow_pow_unrenamed: bool,
) -> Option<TypedSlotSummary> {
    classify_typed_slots_inner(view, allow_pow_unrenamed, true)
}

/// Return the exact typed open slot interface `(rep, dim, label, dual)` of
/// `view` (preserving `dim`), or `None` if `view` has invalid/ambiguous slots.
pub(crate) fn open_slot_interface(
    view: AtomView<'_>,
) -> Option<std::collections::HashSet<(Symbol, Atom, Atom, bool)>> {
    let summary = classify_typed_slots_with_add_bound(view, false)?;
    Some(
        summary
            .roles
            .into_iter()
            .filter_map(|(k, role)| match role {
                SlotRole::Open { dual } => Some((k.rep, k.dim, k.label, dual)),
                SlotRole::Bound => None,
            })
            .collect(),
    )
}

/// An open port of the full space that comes back in another one, counted: the value of a closed trace, the result of
/// the algebra on a prefactor. Its partner outside is still written in the full space, so the name would stand in two.
pub(crate) const PORT_IN_ANOTHER_SPACE: [&str; 2] = [
    "trace value with a port in another space",
    "prefactor result with a slot in another space",
];

/// Check that every summand of an evaluated trace `output_view` exposes exactly
/// the input's free ports `(rep, label, dual)` with compatible dimensions:
/// - non-Minkowski representations must match `dim` identically;
/// - Minkowski slots must either match `dim` identically, OR split an input
///   full-space slot (any dimension in `full_dims`, e.g. `gammalooprs::dim`
///   or `bmhv.model_full`) into `4` (barred) or `hat_dim` (hatted).
/// Any `4 <-> hat_dim` flip, non-Minkowski dim change, or missing/extra port
/// is refused.
pub(crate) fn trace_output_interface_compatible(
    input_open: &std::collections::HashSet<(Symbol, Atom, Atom, bool)>,
    output_view: AtomView<'_>,
    full_dims: &[AtomView<'_>],
    hat_dim: AtomView<'_>,
) -> bool {
    let mink = minkowski();
    let four = Atom::num(4);
    let mut input_map: HashMap<(Symbol, &Atom, bool), &Atom> =
        HashMap::with_capacity(input_open.len());
    for (rep, dim, label, dual) in input_open {
        if input_map.insert((*rep, label, *dual), dim).is_some() {
            return false;
        }
    }
    let check_summand = |summand: AtomView<'_>| -> bool {
        if summand.is_zero() {
            return true;
        }
        let Some(out_open) = open_slot_interface(summand) else {
            return false;
        };
        if out_open.len() != input_open.len() {
            return false;
        }
        for (rep, out_dim, label, dual) in &out_open {
            let Some(in_dim) = input_map.get(&(*rep, label, *dual)) else {
                return false;
            };
            if *out_dim == **in_dim {
                continue;
            }
            if *rep == mink
                && full_dims.contains(&in_dim.as_view())
                && (out_dim.as_view() == four.as_view() || out_dim.as_view() == hat_dim)
            {
                idenso::watch::counter(PORT_IN_ANOTHER_SPACE[0])
                    .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                continue;
            }
            return false;
        }
        true
    };
    let expanded = output_view.expand();
    match expanded.as_view() {
        AtomView::Add(a) => a.iter().all(check_summand),
        other => check_summand(other),
    }
}

/// Whether `view` is a label `uv(chart, n)`.
fn in_chart(view: AtomView<'_>, chart: i64) -> bool {
    matches!(view, AtomView::Fun(f) if f.get_symbol() == GS.uvaind
        && f.get_nargs() == 2
        && f.get(0) == Atom::num(chart).as_view())
}

/// Whether a renaming kept the shape of the labels: the sorted list of
/// (representation, occurrence count) per label is the same before and
/// after (a renaming that joined two labels changes it).
/// Verify that slot renaming is a bijection on typed `(rep, dim, label)`
/// occurrences (preserving the multiset of `(rep, dim, multiplicity)` triples
/// so no two distinct slots ever collided or disappeared).
fn same_label_counts(before: &Atom, after: &Atom) -> bool {
    let profile = |a: &Atom| -> Vec<(String, String, usize)> {
        let mut counts: HashMap<(Symbol, Atom, Atom), usize> = HashMap::new();
        a.as_view().visitor(&mut |view| {
            if let AtomView::Fun(fun) = view
                && fun.get_nargs() == 2
                && fun.get_symbol().has_tag(&SPENSO_TAG.representation)
            {
                let key = (fun.get_symbol(), fun.get(0).to_owned(), fun.get(1).to_owned());
                *counts.entry(key).or_insert(0) += 1;
                return false;
            }
            true
        });
        let mut out: Vec<(String, String, usize)> = counts
            .into_iter()
            .map(|((r, d, _), c)| (r.get_name().to_owned(), d.to_canonical_string(), c))
            .collect();
        out.sort();
        out
    };
    profile(before) == profile(after)
}

/// The subspace of a Minkowski representation's dimension.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Space {
    Bar,
    Hat,
    Full,
}

/// A Minkowski port `mink(dim, label)` of a factor.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Port {
    pub dim: Atom,
    pub label: Atom,
}

/// The kinds of factors that the bookkeeping understands.
#[derive(Clone, Debug)]
pub(crate) enum Kind {
    /// `head(mink(D, a), mink(D, b))`, a metric of one space.
    Metric(Symbol),
    /// `PiBar/PiHat(mink(d, a), mink(D, y))`: ports `[full a, y]`, `y` of the
    /// embedding's own space or full (a projector of the full space).
    Embed(Symbol, Space),
    /// `head(prefix.., mink(D, a))`, a rank-one vector.
    Vector(Symbol, Vec<Atom>),
    /// `PiBar/PiHat(mink(d, a), q(prefix.., mink(D)))`: the barred or hatted
    /// part of the vector `q` with the full index `a` (port `[a]`).
    EmbedVector(Symbol, Space, Symbol, Vec<Atom>),
    /// The Levi-Civita tensor (zero with a label twice).
    Epsilon,
    /// Anything else (Dirac words, colour, ...): its atom, never inspected.
    Opaque,
}

/// One factor of a term with its Minkowski ports.
#[derive(Clone, Debug)]
pub(crate) struct Factor {
    pub kind: Kind,
    pub ports: Vec<Port>,
    /// The atom of an `Epsilon` or `Opaque` factor (kept up to date by renames).
    pub atom: Option<Atom>,
}

/// One term of an open-slot result: `coefficient * prod factors`, and the
/// term as written (for the fallback).
#[derive(Clone, Debug)]
pub(crate) struct RTerm {
    pub coefficient: Atom,
    pub factors: Vec<Factor>,
    /// The term as written: `written_coefficient * written` (`written`
    /// holds every tensor object, also those without a Minkowski port).
    pub written_coefficient: Atom,
    pub written: Atom,
    /// Every slot label `s_i` occurs exactly once (else always the fallback).
    pub slots_ok: bool,
}

fn minkowski() -> Symbol {
    Minkowski::selfless_symbol()
}

fn mink(dim: &Atom, label: &Atom) -> Atom {
    function!(minkowski(), dim, label)
}

/// The space of a representation dimension (`4`, `dh`, `d`), `None` for any
/// other.
fn space(dim: AtomView<'_>, hat: Symbol) -> Option<Space> {
    if dim == Atom::num(4).as_view() {
        Some(Space::Bar)
    } else if dim == Atom::var(hat).as_view() {
        Some(Space::Hat)
    } else if dim == Atom::var(GS.dim).as_view() {
        Some(Space::Full)
    } else {
        None
    }
}

/// The port of an abstract Minkowski slot `mink(D, label)`, `None` for any
/// other view or any concrete component marker (`cind`/`find`).
fn port_of(view: AtomView<'_>) -> Option<Port> {
    if let AtomView::Fun(f) = view
        && f.get_symbol() == minkowski()
        && f.get_nargs() == 2
        && !is_concrete_slot_label(f.get(1))
    {
        return Some(Port {
            dim: f.get(0).to_owned(),
            label: f.get(1).to_owned(),
        });
    }
    None
}

/// Every Minkowski port inside `view` (with repetitions).
fn ports_in(view: AtomView<'_>) -> Vec<Port> {
    let mut out = Vec::new();
    view.visitor(&mut |part| {
        if let Some(port) = port_of(part) {
            out.push(port);
            return false;
        }
        true
    });
    out
}

/// One factor (it holds at least one Minkowski port) typed. Concrete component
/// markers (`cind`/`find`) always remain opaque so they are never contracted as
/// summed abstract indices.
pub(crate) fn parse_factor(view: AtomView<'_>, hat: Symbol) -> Factor {
    if has_concrete_slot(view) {
        return Factor {
            kind: Kind::Opaque,
            ports: Vec::new(),
            atom: Some(view.to_owned()),
        };
    }
    let ports = ports_in(view);
    let opaque = |ports: Vec<Port>| Factor {
        kind: Kind::Opaque,
        ports,
        atom: Some(view.to_owned()),
    };
    let AtomView::Fun(f) = view else {
        return opaque(ports);
    };
    let symbol = f.get_symbol();
    let args: Vec<AtomView<'_>> = f.iter().collect();
    if symbol == ETS.metric && args.len() == 2 {
        if let (Some(a), Some(b)) = (port_of(args[0]), port_of(args[1]))
            && a.dim == b.dim
            && space(a.dim.as_view(), hat).is_some()
        {
            return Factor {
                kind: Kind::Metric(symbol),
                ports: vec![a, b],
                atom: None,
            };
        }
        return opaque(ports);
    }
    if (symbol == BMHV.bar || symbol == BMHV.hat) && args.len() == 2 {
        let own = if symbol == BMHV.bar {
            Space::Bar
        } else {
            Space::Hat
        };
        if let (Some(a), Some(y)) = (port_of(args[0]), port_of(args[1]))
            && space(a.dim.as_view(), hat) == Some(Space::Full)
            && matches!(space(y.dim.as_view(), hat), Some(s) if s == own || s == Space::Full)
        {
            return Factor {
                kind: Kind::Embed(symbol, own),
                ports: vec![a, y],
                atom: None,
            };
        }
        // the part of a compact vector in the embedding's space
        if let Some(a) = port_of(args[0])
            && space(a.dim.as_view(), hat) == Some(Space::Full)
            && ports.len() == 1
            && let AtomView::Fun(v) = args[1]
            && v.get_symbol().has_tag(&SPENSO_TAG.rank1)
            && let Some(AtomView::Fun(rep)) = v.iter().last()
            && rep.get_symbol() == minkowski()
            && rep.get_nargs() == 1
            && space(rep.get(0), hat) == Some(own)
        {
            let n = v.get_nargs();
            return Factor {
                kind: Kind::EmbedVector(
                    symbol,
                    own,
                    v.get_symbol(),
                    v.iter().take(n - 1).map(|x| x.to_owned()).collect(),
                ),
                ports: vec![a],
                atom: None,
            };
        }
        return opaque(ports);
    }
    if symbol == *EPSILON_SYMBOL {
        return Factor {
            kind: Kind::Epsilon,
            ports,
            atom: Some(view.to_owned()),
        };
    }
    if symbol.has_tag(&SPENSO_TAG.rank1)
        && ports.len() == 1
        && let Some(last) = args.last()
        && let Some(port) = port_of(*last)
        && space(port.dim.as_view(), hat).is_some()
    {
        return Factor {
            kind: Kind::Vector(
                symbol,
                args[..args.len() - 1]
                    .iter()
                    .map(|a| a.to_owned())
                    .collect(),
            ),
            ports: vec![port],
            atom: None,
        };
    }
    opaque(ports)
}

/// `q(prefix.., mink(d, x))^2` (a full rank-one vector with a label,
/// squared) as the full scalar product `dot(q(prefix.., mink(d)),
/// q(prefix.., mink(d)))`; `None` for any other view.
pub(crate) fn labelled_square(view: AtomView<'_>) -> Option<Atom> {
    let AtomView::Pow(p) = view else {
        return None;
    };
    let (base, exponent) = p.get_base_exp();
    if exponent != Atom::num(2).as_view() {
        return None;
    }
    let AtomView::Fun(v) = base else {
        return None;
    };
    if !v.get_symbol().has_tag(&SPENSO_TAG.rank1) {
        return None;
    }
    let args: Vec<AtomView<'_>> = v.iter().collect();
    let port = port_of(*args.last()?)?;
    if port.dim != Atom::var(GS.dim)
        || args[..args.len() - 1]
            .iter()
            .any(|a| !ports_in(*a).is_empty())
    {
        return None;
    }
    let prefix: Vec<Atom> = args[..args.len() - 1]
        .iter()
        .map(|a| a.to_owned())
        .collect();
    let full = compact(v.get_symbol(), &prefix, &port.dim);
    Some(function!(SPENSO_TAG.dot, &full, &full))
}

/// The factors of a product (powers of a factor with ports and any factor
/// carrying a concrete component marker `cind`/`find` are kept as opaque
/// factors) and the product of the factors without a port.
fn split_factors(monomial: AtomView<'_>, hat: Symbol) -> (Atom, Vec<Factor>) {
    let parts: Vec<AtomView<'_>> = match monomial {
        AtomView::Mul(m) => m.iter().collect(),
        other => vec![other],
    };
    let mut scalar = Vec::new();
    let mut factors = Vec::new();
    for part in parts {
        if ports_in(part).is_empty() && !has_concrete_slot(part) {
            scalar.push(part.to_owned());
        } else {
            factors.push(parse_factor(part, hat));
        }
    }
    (Atom::mul_many(scalar), factors)
}

fn slot_label(i: usize) -> Atom {
    function!(GS.uvaind, super::prefactor::SLOT_CHART, i as i64)
}

/// Whether a tensor monomial vanishes by the antisymmetry of a Levi-Civita
/// tensor: two of its direct abstract Minkowski slots joined by a metric of the
/// SAME dimension (`epsilon(.., a, .., b, ..) g(a, b)`), or carried by two
/// equal vectors of the SAME dimension (`q(.., a) q(.., b)`), with both `a` and
/// `b` genuinely bound (multiplicity 2 in `(mink, dim)` across the whole
/// monomial), or one direct abstract slot repeated twice inside the same
/// `epsilon`. Declines any concrete index, `Add`/`Pow` with slots, or invalid
/// multiplicity. Also catches repeated compact vector arguments inside
/// `epsilon` (e.g. `epsilon(Q(0, mink(4)), Q(0, mink(4)), ...)`) and a compact
/// vector argument inside `epsilon` paired with an identical contracted vector
/// `Q(0, mink(4, a))` whose bound label `a` is a slot of the same `epsilon`.
pub(crate) fn vanishes_by_antisymmetry(monomial: AtomView<'_>) -> bool {
    let parts: Vec<AtomView<'_>> = match monomial {
        AtomView::Mul(m) => m.iter().collect(),
        other => vec![other],
    };
    let mink_sym = minkowski();
    let compact_vec_of = |arg: AtomView<'_>| -> Option<(Atom, Atom)> {
        let AtomView::Fun(f) = arg else {
            return None;
        };
        if !f.get_symbol().has_tag(&SPENSO_TAG.rank1) || f.get_nargs() == 0 {
            return None;
        }
        let AtomView::Fun(last) = f.iter().last()? else {
            return None;
        };
        if last.get_symbol() == mink_sym && last.get_nargs() == 1 {
            let head = FunctionBuilder::new(f.get_symbol())
                .add_args(f.iter().take(f.get_nargs() - 1).collect::<Vec<_>>())
                .finish();
            return Some((head, last.get(0).to_owned()));
        }
        None
    };
    let mut epsilons: Vec<(Vec<(Atom, Atom)>, Vec<(Atom, Atom)>)> = Vec::new();
    for p in &parts {
        if let AtomView::Fun(f) = p
            && f.get_symbol() == *EPSILON_SYMBOL
        {
            let direct_ports: Vec<(Atom, Atom)> = f
                .iter()
                .filter_map(|arg| port_of(arg).map(|q| (q.dim, q.label)))
                .collect();
            let direct_vecs: Vec<(Atom, Atom)> =
                f.iter().filter_map(compact_vec_of).collect();
            if !direct_ports.is_empty() || direct_vecs.len() >= 2 {
                epsilons.push((direct_ports, direct_vecs));
            }
        }
    }
    if epsilons.is_empty() {
        return false;
    }
    // Two identical compact vector arguments inside one epsilon vanish immediately.
    if epsilons.iter().any(|(_, vecs)| {
        (0..vecs.len()).any(|i| (i + 1..vecs.len()).any(|j| vecs[i] == vecs[j]))
    }) {
        return true;
    }
    let Some(summary) = classify_typed_slots(monomial, false) else {
        return false;
    };
    let is_bound_mink = |dim: &Atom, label: &Atom| {
        matches!(
            summary.roles.get(&TypedSlotKey {
                rep: mink_sym,
                dim: dim.clone(),
                label: label.clone(),
            }),
            Some(SlotRole::Bound)
        )
    };
    // Symmetric pairs tagged by their exact Minkowski dimension `(dim, a, b)`.
    let mut pairs: Vec<(Atom, Atom, Atom)> = Vec::new();
    let mut vectors: Vec<(Atom, Atom, Atom)> = Vec::new();
    for p in &parts {
        let AtomView::Fun(f) = p else { continue };
        if f.get_symbol() == ETS.metric && f.get_nargs() == 2 {
            if let (Some(a), Some(b)) = (port_of(f.get(0)), port_of(f.get(1)))
                && a.dim == b.dim
            {
                pairs.push((a.dim, a.label, b.label));
            }
        } else if f.get_symbol().has_tag(&SPENSO_TAG.rank1)
            && let Some(last) = f.iter().last()
            && let Some(port) = port_of(last)
            && ports_in(*p).len() == 1
        {
            let head = FunctionBuilder::new(f.get_symbol())
                .add_args(f.iter().take(f.get_nargs() - 1).collect::<Vec<_>>())
                .finish();
            vectors.push((head, port.dim, port.label));
        }
    }
    for i in 0..vectors.len() {
        for j in i + 1..vectors.len() {
            if vectors[i].0 == vectors[j].0 && vectors[i].1 == vectors[j].1 {
                pairs.push((
                    vectors[i].1.clone(),
                    vectors[i].2.clone(),
                    vectors[j].2.clone(),
                ));
            }
        }
    }
    epsilons.iter().any(|(slots, vecs)| {
        (0..slots.len()).any(|i| (i + 1..slots.len()).any(|j| slots[i] == slots[j]))
            || pairs.iter().any(|(dim, a, b)| {
                a != b
                    && slots.iter().any(|(d, l)| d == dim && l == a)
                    && slots.iter().any(|(d, l)| d == dim && l == b)
                    && is_bound_mink(dim, a)
                    && is_bound_mink(dim, b)
            })
            || vecs.iter().any(|(vhead, vdim)| {
                vectors.iter().any(|(head, dim, lbl)| {
                    head == vhead
                        && dim == vdim
                        && slots.iter().any(|(d, l)| d == dim && l == lbl)
                        && is_bound_mink(dim, lbl)
                })
            })
    })
}

/// Safely contract self-contained closed metric-squared scalars
/// `(g(mink(dim, a), mink(dim, b)))^2 -> dim(space)` (for `dim` in
/// `{4, hat, GS.dim}`) ONLY when `a != b` are abstract non-concrete labels
/// occurring nowhere outside that single `Pow(g(..), 2)` factor.
///
/// Returns `(scalar_multiplier, residual_monomial)` such that
/// `monomial == scalar_multiplier * residual_monomial`. Eliminates uncontracted
/// `(g(mink(4, d_a), mink(4, d_b)))^2 = 4` factors that otherwise carry raw
/// process-counter dummy names inside `Pow` and split identical Option C root
/// projections across dummy-name buckets.
pub(crate) fn contract_isolated_metric_squares(monomial: &Atom, hat: Symbol) -> (Atom, Atom) {
    if !monomial.contains_symbol(ETS.metric) {
        return (Atom::num(1), monomial.clone());
    }
    let factors: Vec<AtomView<'_>> = match monomial.as_view() {
        AtomView::Mul(m) => m.iter().collect(),
        other => vec![other],
    };
    let mut candidates: Vec<(usize, Atom, Atom, Space)> = Vec::new();
    for (idx, &f) in factors.iter().enumerate() {
        if let AtomView::Pow(p) = f {
            let (base, exp) = p.get_base_exp();
            if exp == Atom::num(2).as_view()
                && let AtomView::Fun(g) = base
                && g.get_symbol() == ETS.metric
                && g.get_nargs() == 2
                && let (Some(a), Some(b)) = (port_of(g.get(0)), port_of(g.get(1)))
                && a.dim == b.dim
                && a.label != b.label
                && !is_concrete_slot_label(a.label.as_view())
                && !is_concrete_slot_label(b.label.as_view())
                && let Some(sp) = space(a.dim.as_view(), hat)
            {
                candidates.push((idx, a.label, b.label, sp));
            }
        }
    }
    if candidates.is_empty() {
        return (Atom::num(1), monomial.clone());
    }
    // Count how many distinct multiplicative factors contain each candidate label.
    let mut label_factor_hits: HashMap<Atom, usize> = HashMap::new();
    for (_, a, b, _) in &candidates {
        label_factor_hits.entry(a.clone()).or_insert(0);
        label_factor_hits.entry(b.clone()).or_insert(0);
    }
    for &f in &factors {
        let mut seen_in_factor: std::collections::HashSet<Atom> = std::collections::HashSet::new();
        f.visitor(&mut |node| {
            if let Some(cnt) = label_factor_hits.get_mut(&node.to_owned())
                && seen_in_factor.insert(node.to_owned())
            {
                *cnt += 1;
            }
            true
        });
    }
    let mut remove_idx: std::collections::HashSet<usize> = std::collections::HashSet::new();
    let mut scalar_factors: Vec<Atom> = Vec::new();
    for (idx, a, b, sp) in candidates {
        if label_factor_hits.get(&a) == Some(&1) && label_factor_hits.get(&b) == Some(&1) {
            remove_idx.insert(idx);
            scalar_factors.push(space_dim(sp, hat));
        }
    }
    if remove_idx.is_empty() {
        return (Atom::num(1), monomial.clone());
    }
    let remaining: Vec<Atom> = factors
        .iter()
        .enumerate()
        .filter_map(|(i, f)| (!remove_idx.contains(&i)).then(|| f.to_owned()))
        .collect();
    let residual = if remaining.is_empty() {
        Atom::num(1)
    } else if remaining.len() == 1 {
        remaining.into_iter().next().unwrap()
    } else {
        Atom::mul_many(remaining)
    };
    let scalar = if scalar_factors.len() == 1 {
        scalar_factors.into_iter().next().unwrap()
    } else {
        Atom::mul_many(scalar_factors)
    };
    (scalar, residual)
}

/// Collect all representation slot labels (`rep(dim, label)`) appearing anywhere in `view`.
pub(crate) fn collect_slot_labels(view: AtomView<'_>) -> std::collections::HashSet<Atom> {
    let mut labels = std::collections::HashSet::new();
    view.visitor(&mut |part| {
        if let AtomView::Fun(fun) = part
            && fun.get_nargs() == 2
            && fun.get_symbol().has_tag(&SPENSO_TAG.representation)
        {
            labels.insert(fun.get(1).to_owned());
            return false;
        }
        true
    });
    labels
}

/// Freshen any internal (non-`OPEN_CHART`, non-concrete) representation slot
/// label in `atom` that also appears in `forbidden`, replacing it with a fresh
/// GammaLoop dummy strictly inside matching `(rep, dim, label)` representation
/// slots so memoized algebra outputs can never collide with restored open
/// labels or inert spectator factors.
///
/// Only the `only_bound = false` caller (`lorentz.rs`, restoring open
/// labels) uses this function. Its `only_bound = true` mode renames EVERY
/// colliding label when the typed classification fails and leaves a colliding
/// `Pow` slot unchanged; the prefactor's spectator products use
/// [`freshen_colliding_bound_labels`] instead, which declines both.
pub(crate) fn freshen_colliding_internal_labels(
    atom: &Atom,
    forbidden: &std::collections::HashSet<AtomView<'_>>,
    only_bound: bool,
) -> Result<Atom> {
    if forbidden.is_empty() || *atom == Atom::num(1) || atom.is_zero() {
        return Ok(atom.clone());
    }
    let bound_set: Option<std::collections::HashSet<(Symbol, Atom, Atom)>> = if only_bound {
        classify_typed_slots(atom.as_view(), true).map(|s| {
            s.roles
                .into_iter()
                .filter_map(|(k, role)| {
                    matches!(role, SlotRole::Bound).then_some((k.rep, k.dim, k.label))
                })
                .collect()
        })
    } else {
        None
    };
    // the names are drawn as they are met
    let mut rename: HashMap<(Symbol, Atom, Atom), Atom> = HashMap::new();
    atom.as_view().visitor(&mut |part| {
        if let AtomView::Fun(fun) = part
            && fun.get_nargs() == 2
            && fun.get_symbol().has_tag(&SPENSO_TAG.representation)
        {
            let rep = fun.get_symbol();
            let dim = fun.get(0);
            let lbl = fun.get(1);
            if !in_chart(lbl, OPEN_CHART)
                && !is_concrete_slot_label(lbl)
                && forbidden.contains(&lbl)
            {
                let key = (rep, dim.to_owned(), lbl.to_owned());
                let allowed = match &bound_set {
                    Some(bs) => bs.contains(&key),
                    None => true,
                };
                if allowed {
                    rename.entry(key).or_insert_with(next_name);
                }
            }
            return false;
        }
        true
    });
    if rename.is_empty() {
        return Ok(atom.clone());
    }
    let fresh: Vec<Atom> = rename.values().cloned().collect();
    admit(
        Site::RestoredLabel,
        &fresh,
        std::iter::once(atom.as_view()).chain(forbidden.iter().copied()),
    )?;
    let rename_views: HashMap<(Symbol, AtomView<'_>, AtomView<'_>), AtomView<'_>> = rename
        .iter()
        .map(|((rep, dim, lbl), v)| ((*rep, dim.as_view(), lbl.as_view()), v.as_view()))
        .collect();
    Ok(atom.replace_map(|view, _, out| {
        if let AtomView::Fun(fun) = view
            && fun.get_nargs() == 2
            && fun.get_symbol().has_tag(&SPENSO_TAG.representation)
            && let Some(&fresh) = rename_views.get(&(fun.get_symbol(), fun.get(0), fun.get(1)))
        {
            **out = FunctionBuilder::new(fun.get_symbol())
                .add_arg(fun.get(0))
                .add_arg(fresh)
                .finish();
        }
    }))
}

/// The FALLIBLE bound-only freshening of a reduced structure `atom` before it
/// is multiplied by an inert spectator whose slot labels are `forbidden`.
///
/// - A label in `OPEN_CHART` or a concrete label (`cind`/`find`) is never
///   renamed and is no collision. With no other label of `atom` in
///   `forbidden`, `atom` is returned unchanged (disjoint passage), whether or
///   not its slots classify.
/// - With a real collision, the typed classification of `atom`
///   ([`classify_typed_slots`], `Pow` slots kept unrenamed) must succeed. Each
///   colliding slot must then be a BOUND slot of it, renamed (both
///   occurrences) to one fresh dummy, or an OPEN slot, preserved (the
///   interface the spectator contracts with).
/// - `None` (decline) on a classification failure with a collision, on a
///   colliding slot inside a `Pow` (not proved safe: returning it unchanged
///   can capture a dummy), and on a colliding slot the classification does
///   not list. The caller then discards the contribution's staged results and
///   runs its whole-contribution fallback once. `None` too when a fresh name
///   clashes: the refusal waits for the end of the node
///   ([`crate::uv::index_guards::pending`]).
pub(crate) fn freshen_colliding_bound_labels(
    atom: &Atom,
    forbidden: &std::collections::HashSet<AtomView<'_>>,
) -> Option<Atom> {
    if forbidden.is_empty() || *atom == Atom::num(1) || atom.is_zero() {
        return Some(atom.clone());
    }
    let mut colliding: std::collections::HashSet<TypedSlotKey> = std::collections::HashSet::new();
    atom.as_view().visitor(&mut |part| {
        if let AtomView::Fun(fun) = part
            && fun.get_nargs() == 2
            && fun.get_symbol().has_tag(&SPENSO_TAG.representation)
        {
            let lbl = fun.get(1);
            if !in_chart(lbl, OPEN_CHART)
                && !is_concrete_slot_label(lbl)
                && forbidden.contains(&lbl)
            {
                colliding.insert(TypedSlotKey {
                    rep: fun.get_symbol(),
                    dim: fun.get(0).to_owned(),
                    label: lbl.to_owned(),
                });
            }
            return false;
        }
        true
    });
    if colliding.is_empty() {
        return Some(atom.clone());
    }
    let summary = classify_typed_slots(atom.as_view(), true)?;
    let mut rename: HashMap<(Symbol, Atom, Atom), Atom> = HashMap::new();
    for key in colliding {
        match summary.roles.get(&key) {
            Some(SlotRole::Bound) => {
                rename
                    .entry((key.rep, key.dim, key.label))
                    .or_insert_with(next_name);
            }
            Some(SlotRole::Open { .. }) => {}
            // a colliding `Pow` slot (`summary.in_pow_keys`) or a slot the classification does not list
            None => return None,
        }
    }
    if rename.is_empty() {
        return Some(atom.clone());
    }
    let fresh: Vec<Atom> = rename.values().cloned().collect();
    admit(
        Site::Spectator,
        &fresh,
        std::iter::once(atom.as_view()).chain(forbidden.iter().copied()),
    )
    .ok()?;
    let rename_views: HashMap<(Symbol, AtomView<'_>, AtomView<'_>), AtomView<'_>> = rename
        .iter()
        .map(|((rep, dim, lbl), v)| ((*rep, dim.as_view(), lbl.as_view()), v.as_view()))
        .collect();
    Some(atom.replace_map(|view, _, out| {
        if let AtomView::Fun(fun) = view
            && fun.get_nargs() == 2
            && fun.get_symbol().has_tag(&SPENSO_TAG.representation)
            && let Some(&fresh) = rename_views.get(&(fun.get_symbol(), fun.get(0), fun.get(1)))
        {
            **out = FunctionBuilder::new(fun.get_symbol())
                .add_arg(fun.get(0))
                .add_arg(fresh)
                .finish();
        }
    }))
}

/// The terms of `R` (an algebra result) parsed for `slots` slots.
fn parse_result(result: &Atom, slots: usize, hat: Symbol) -> Vec<RTerm> {
    let mut monomials = Vec::new();
    tensor_monomials(result.expand().as_view(), &mut monomials);
    let slot_labels: Vec<Atom> = (0..slots).map(slot_label).collect();
    monomials
        .into_iter()
        .filter(|(c, m)| !c.is_zero() && !vanishes_by_antisymmetry(m.as_view()))
        .filter_map(|(coefficient, monomial)| {
            let (metric_scale, monomial) = contract_isolated_metric_squares(&monomial, hat);
            if metric_scale.is_zero() || vanishes_by_antisymmetry(monomial.as_view()) {
                return None;
            }
            let coefficient = if metric_scale == Atom::num(1) {
                coefficient
            } else {
                coefficient * metric_scale
            };
            let (scalar, factors) = split_factors(monomial.as_view(), hat);
            let slots_ok = slot_labels.iter().all(|s| {
                factors
                    .iter()
                    .flat_map(|f| f.ports.iter())
                    .filter(|p| p.label == *s)
                    .count()
                    == 1
            });
            let moved = factors
                .iter()
                .flat_map(|f| f.ports.iter())
                .filter(|p| slot_labels.contains(&p.label) && p.dim != Atom::var(GS.dim))
                .count();
            idenso::watch::counter(PORT_IN_ANOTHER_SPACE[1])
                .fetch_add(moved as u64, std::sync::atomic::Ordering::Relaxed);
            Some(RTerm {
                coefficient: coefficient.clone() * scalar,
                factors,
                written_coefficient: coefficient,
                written: monomial,
                slots_ok,
            })
        })
        .collect()
}

fn normal_label(n: usize) -> Atom {
    function!(GS.uvaind, NORMAL_CHART, n as i64)
}

/// The memo key of a prefactor monomial and the monomial with its bound
/// labels renamed `uv(NORMAL_CHART, n)`. A label is bound when it occurs
/// exactly twice, both times in the same representation (GammaLoop writes
/// the spinor and the colour index of one quark end with ONE label atom,
/// `bis(4, x)` and `cof(3, x)`: such a label is open in each and is kept).
/// Factors ordered by
/// their text with every bound label masked, bound labels numbered in that
/// order. `None` when a label occurs more than twice. Open labels are kept.
/// `GAMMALOOP_BMHV_MUTANT_MEMO_KEY=1` (a test hook for the check mode)
/// writes every bound label with ONE number in the key, so that monomials
/// of different values share a key.
pub(crate) fn normal_form(monomial: &Atom) -> Option<(Atom, Atom)> {
    let (normalized, _) = wl_normalize_labels(monomial, false)?;
    if !same_label_counts(monomial, &normalized) {
        return None;
    }
    let key = if mutant_memo_key() {
        let n_bound = classify_typed_slots(monomial.as_view(), true)
            .map(|s| {
                s.roles
                    .values()
                    .filter(|r| matches!(r, SlotRole::Bound))
                    .count()
            })
            .unwrap_or(0);
        let one: Vec<Replacement> = (0..n_bound)
            .map(|n| Replacement::new(normal_label(n).to_pattern(), normal_label(0).to_pattern()))
            .collect();
        normalized.replace_multiple(&one)
    } else {
        normalized.clone()
    };
    Some((key, normalized))
}

#[inline]
fn wl_mix(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[inline]
fn wl_combine(a: u64, b: u64) -> u64 {
    wl_mix(a ^ b.wrapping_mul(0x9e37_79b9_7f4a_7c15).rotate_left(27))
}

#[inline]
fn is_unordered_tensor_head(sym: Symbol) -> bool {
    sym == ETS.metric
        || sym == *EPSILON_SYMBOL
        || sym == SPENSO_TAG.dot
        || sym.is_symmetric()
        || sym.is_antisymmetric()
}

/// Zero-allocation structural hash of `view` with every bound (and optionally
/// open) representation label masked to fixed sentinels, treating
/// symmetric/antisymmetric heads (including `ETS.metric`, `EPSILON_SYMBOL`,
/// `dot`, `Add`, `Mul`) as argument-order-independent.
fn hash_masked_view(
    view: AtomView<'_>,
    bound_views: &std::collections::HashSet<(Symbol, AtomView<'_>, AtomView<'_>)>,
    open_views: &std::collections::HashSet<(Symbol, AtomView<'_>, AtomView<'_>)>,
) -> u64 {
    use std::hash::{Hash, Hasher};
    match view {
        AtomView::Fun(f) => {
            let sym = f.get_symbol();
            let mut h = std::collections::hash_map::DefaultHasher::new();
            // Hash deterministic symbol name bytes rather than Symbolica's
            // runtime interned Symbol ID so WL colors are invariant across
            // symbol registration order.
            sym.get_name().as_bytes().hash(&mut h);
            let sym_h = wl_mix(h.finish());
            if f.get_nargs() == 2 && sym.has_tag(&SPENSO_TAG.representation) {
                let d_h = hash_masked_view(f.get(0), bound_views, open_views);
                let triple = (sym, f.get(0), f.get(1));
                let l_h = if bound_views.contains(&triple) {
                    0x5a5a_a5a5_1234_5678u64
                } else if open_views.contains(&triple) {
                    0xa5a5_5a5a_8765_4321u64
                } else {
                    hash_masked_view(f.get(1), bound_views, open_views)
                };
                return wl_combine(wl_combine(0x1111_2222_3333_4444u64, sym_h), wl_combine(d_h, l_h));
            }
            let mut arg_hashes: Vec<u64> = f
                .iter()
                .map(|a| hash_masked_view(a, bound_views, open_views))
                .collect();
            if is_unordered_tensor_head(sym) {
                arg_hashes.sort_unstable();
            }
            let mut acc = wl_combine(0x2222_3333_4444_5555u64, sym_h);
            acc = wl_combine(acc, arg_hashes.len() as u64);
            for ah in arg_hashes {
                acc = wl_combine(acc, ah);
            }
            acc
        }
        AtomView::Add(a) => {
            let mut hs: Vec<u64> = a
                .iter()
                .map(|t| hash_masked_view(t, bound_views, open_views))
                .collect();
            hs.sort_unstable();
            let mut acc = 0x3333_4444_5555_6666u64;
            for x in hs {
                acc = wl_combine(acc, x);
            }
            acc
        }
        AtomView::Mul(m) => {
            let mut hs: Vec<u64> = m
                .iter()
                .map(|t| hash_masked_view(t, bound_views, open_views))
                .collect();
            hs.sort_unstable();
            let mut acc = 0x4444_5555_6666_7777u64;
            for x in hs {
                acc = wl_combine(acc, x);
            }
            acc
        }
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            wl_combine(
                0x5555_6666_7777_8888u64,
                wl_combine(
                    hash_masked_view(b, bound_views, open_views),
                    hash_masked_view(e, bound_views, open_views),
                ),
            )
        }
        AtomView::Var(v) => {
            let mut h = std::collections::hash_map::DefaultHasher::new();
            v.get_symbol().get_name().as_bytes().hash(&mut h);
            wl_mix(h.finish())
        }
        other => {
            let mut h = std::collections::hash_map::DefaultHasher::new();
            other.hash(&mut h);
            wl_mix(h.finish())
        }
    }
}

/// Core 3-round Weisfeiler-Lehman + deterministic canonical graph walk
/// alpha-renaming over typed representation slots `(rep, dim, label)` classified
/// by [`classify_typed_slots`]. Declines concrete indices, invalid variance /
/// multiplicity, mismatched `Add` interfaces, and cross-dimension reuse.
fn wl_normalize_labels(monomial: &Atom, rename_open: bool) -> Option<(Atom, Vec<Atom>)> {
    let summary = classify_typed_slots(monomial.as_view(), true)?;
    if rename_open && summary.has_open_chart {
        return None;
    }
    if summary
        .in_pow_keys
        .iter()
        .any(|k| in_chart(k.label.as_view(), NORMAL_CHART))
    {
        return None;
    }
    if summary.roles.is_empty() {
        return Some((monomial.clone(), Vec::new()));
    }
    let mut slot_keys: Vec<TypedSlotKey> = Vec::new();
    let mut is_bound: Vec<bool> = Vec::new();
    for (key, role) in &summary.roles {
        match role {
            SlotRole::Bound => {
                slot_keys.push(key.clone());
                is_bound.push(true);
            }
            SlotRole::Open { .. } => {
                if in_chart(key.label.as_view(), NORMAL_CHART) {
                    return None;
                }
                if rename_open {
                    slot_keys.push(key.clone());
                    is_bound.push(false);
                }
            }
        }
    }
    if slot_keys.is_empty() {
        return Some((monomial.clone(), Vec::new()));
    }
    let n_labels = slot_keys.len();
    let label_id: HashMap<(Symbol, AtomView<'_>, AtomView<'_>), usize> = slot_keys
        .iter()
        .enumerate()
        .map(|(i, k)| ((k.rep, k.dim.as_view(), k.label.as_view()), i))
        .collect();
    let mut bound_views: std::collections::HashSet<(Symbol, AtomView<'_>, AtomView<'_>)> =
        std::collections::HashSet::new();
    let mut open_views: std::collections::HashSet<(Symbol, AtomView<'_>, AtomView<'_>)> =
        std::collections::HashSet::new();
    for (i, k) in slot_keys.iter().enumerate() {
        let triple = (k.rep, k.dim.as_view(), k.label.as_view());
        if is_bound[i] {
            bound_views.insert(triple);
        } else {
            open_views.insert(triple);
        }
    }

    let factors: Vec<AtomView<'_>> = match monomial.as_view() {
        AtomView::Mul(m) => m.iter().collect(),
        other => vec![other],
    };
    let n_factors = factors.len();
    let mut unordered = vec![false; n_factors];
    let mut color = vec![0u64; n_factors];
    let mut factor_labels: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n_factors];
    let mut label_inc: Vec<Vec<(usize, usize)>> = vec![Vec::with_capacity(2); n_labels];

    for (fi, &f) in factors.iter().enumerate() {
        unordered[fi] = matches!(f, AtomView::Fun(fun) if is_unordered_tensor_head(fun.get_symbol()));
        color[fi] = hash_masked_view(f, &bound_views, &open_views);
        let mut slot_pos = 0usize;
        f.visitor(&mut |part| {
            if let AtomView::Fun(fun) = part
                && fun.get_nargs() == 2
                && fun.get_symbol().has_tag(&SPENSO_TAG.representation)
            {
                let pos = if unordered[fi] { 0 } else { slot_pos };
                slot_pos += 1;
                if let Some(&lid) = label_id.get(&(fun.get_symbol(), fun.get(0), fun.get(1))) {
                    factor_labels[fi].push((pos, lid));
                    label_inc[lid].push((fi, pos));
                }
                return false;
            }
            true
        });
    }

    // 3 rounds of Weisfeiler-Lehman neighborhood color refinement.
    let mut label_color = vec![0u64; n_labels];
    let mut next_color = vec![0u64; n_factors];
    let mut sig: Vec<(usize, u64)> = Vec::new();
    let mut inc_sig: Vec<(u64, usize)> = Vec::new();
    for _ in 0..3 {
        for lid in 0..n_labels {
            inc_sig.clear();
            for &(fi, pos) in &label_inc[lid] {
                inc_sig.push((color[fi], pos));
            }
            inc_sig.sort_unstable();
            let mut acc = if is_bound[lid] {
                0x6666_7777_8888_9999u64
            } else {
                0x9999_8888_7777_6666u64
            };
            acc = wl_combine(acc, inc_sig.len() as u64);
            for &(fc, pos) in &inc_sig {
                acc = wl_combine(acc, wl_combine(fc, pos as u64));
            }
            label_color[lid] = acc;
        }
        for fi in 0..n_factors {
            if factor_labels[fi].is_empty() {
                next_color[fi] = color[fi];
                continue;
            }
            sig.clear();
            for &(pos, lid) in &factor_labels[fi] {
                sig.push((pos, label_color[lid]));
            }
            if unordered[fi] {
                sig.sort_unstable();
            }
            let mut acc = color[fi];
            for &(pos, lc) in &sig {
                acc = wl_combine(acc, wl_combine(pos as u64, lc));
            }
            next_color[fi] = acc;
        }
        std::mem::swap(&mut color, &mut next_color);
    }

    // Deterministic canonical graph walk assigning NORMAL_CHART IDs to bound
    // labels and OPEN_CHART IDs to open labels.
    let mut walk_rank: Vec<Option<usize>> = vec![None; n_labels];
    let mut target_atoms: Vec<Option<Atom>> = vec![None; n_labels];
    let mut visited = vec![false; n_factors];
    let mut next_walk = 0usize;
    let mut next_bound = 0usize;
    let mut open_back: Vec<Atom> = Vec::new();
    let slot_sort_key = |lid: usize, fi: usize| -> (u8, u64, usize) {
        if is_bound[lid] {
            let inc = &label_inc[lid];
            if inc.len() == 2 {
                let (ofi, opos) = if inc[0].0 == fi { inc[1] } else { inc[0] };
                return (0, color[ofi], opos);
            }
            (0, label_color[lid], 0)
        } else {
            (1, label_color[lid], label_inc[lid].len())
        }
    };
    while next_walk < n_labels {
        let mut best_attached: Option<((usize, usize, u64), usize)> = None;
        let mut best_seed: Option<(u64, usize)> = None;
        for fi in 0..n_factors {
            if visited[fi] || factor_labels[fi].is_empty() {
                continue;
            }
            let mut has_unassigned = false;
            let mut min_assigned: Option<(usize, usize)> = None;
            for &(pos, lid) in &factor_labels[fi] {
                match walk_rank[lid] {
                    Some(id) => {
                        let cand = (id, pos);
                        if min_assigned.is_none_or(|cur| cand < cur) {
                            min_assigned = Some(cand);
                        }
                    }
                    None => has_unassigned = true,
                }
            }
            if !has_unassigned {
                continue;
            }
            if let Some((min_id, min_pos)) = min_assigned {
                let key = (min_id, min_pos, color[fi]);
                if best_attached.is_none_or(|(cur, _)| key < cur) {
                    best_attached = Some((key, fi));
                }
            } else {
                let key = color[fi];
                if best_seed.is_none_or(|(cur, _)| key < cur) {
                    best_seed = Some((key, fi));
                }
            }
        }
        let Some(chosen) = best_attached
            .map(|(_, f)| f)
            .or_else(|| best_seed.map(|(_, f)| f))
        else {
            break;
        };
        visited[chosen] = true;
        let mut todo: Vec<(usize, usize)> = factor_labels[chosen]
            .iter()
            .copied()
            .filter(|&(_, lid)| walk_rank[lid].is_none())
            .collect();
        if unordered[chosen] {
            todo.sort_unstable_by_key(|&(_, lid)| slot_sort_key(lid, chosen));
        }
        for (_, lid) in todo {
            if walk_rank[lid].is_none() {
                walk_rank[lid] = Some(next_walk);
                next_walk += 1;
                if is_bound[lid] {
                    target_atoms[lid] = Some(normal_label(next_bound));
                    next_bound += 1;
                } else {
                    let oid = open_back.len();
                    open_back.push(slot_keys[lid].label.clone());
                    target_atoms[lid] = Some(function!(GS.uvaind, OPEN_CHART, oid as i64));
                }
            }
        }
    }

    let map: HashMap<(Symbol, AtomView<'_>, AtomView<'_>), Atom> = slot_keys
        .iter()
        .enumerate()
        .filter_map(|(lid, k)| {
            target_atoms[lid]
                .as_ref()
                .map(|t| ((k.rep, k.dim.as_view(), k.label.as_view()), t.clone()))
        })
        .collect();
    let normalized = monomial.replace_map(|view, _, out| {
        if let AtomView::Fun(fun) = view
            && fun.get_nargs() == 2
            && fun.get_symbol().has_tag(&SPENSO_TAG.representation)
            && let Some(target) = map.get(&(fun.get_symbol(), fun.get(0), fun.get(1)))
        {
            **out = FunctionBuilder::new(fun.get_symbol())
                .add_arg(fun.get(0))
                .add_arg(target.as_view())
                .finish();
        }
    });
    Some((normalized, open_back))
}

/// Strictly sound bound-dummy alpha-renaming for canonical-key deduplication:
/// a label is considered bound iff it occurs strictly outside any `Pow`,
/// occurs exactly twice across all representation slots `rep(dim, label)`,
/// and both occurrences share the exact same `(rep, dim)`. Uses 3 rounds of
/// Weisfeiler-Lehman neighborhood color refinement followed by a deterministic
/// graph-traversal numbering so isomorphic Dirac/Lorentz monomials collapse to
/// the same normal form before hitting Spenso's `canonical_key_memo`.
/// Open labels in [`NORMAL_CHART`] disable renaming so distinct labels can
/// never collide.
pub(crate) fn bound_normal_form(monomial: &Atom) -> Option<Atom> {
    wl_normalize_labels(monomial, false).map(|(norm, _)| norm)
}

/// Split any leading numeric factor (such as `-1` from antisymmetric
/// Levi-Civita argument permutations) as `(factor, unsigned)`.
pub(crate) fn split_leading_num(atom: &Atom) -> (Atom, Atom) {
    if atom.is_zero() {
        return (Atom::Zero, Atom::Zero);
    }
    if let AtomView::Mul(m) = atom.as_view() {
        let mut coeff: Option<Atom> = None;
        let mut rest = Vec::with_capacity(m.get_nargs());
        for f in m.iter() {
            if coeff.is_none() && matches!(f, AtomView::Num(_)) {
                coeff = Some(f.to_owned());
            } else {
                rest.push(f);
            }
        }
        if let Some(c) = coeff {
            let unsigned = if rest.len() == 1 {
                rest[0].to_owned()
            } else {
                Atom::mul_many(rest)
            };
            return (c, unsigned);
        }
    }
    (Atom::num(1), atom.clone())
}

/// [`bound_normal_form`] with any leading numeric factor (such as `-1` from an
/// antisymmetric Levi-Civita argument permutation after dummy renaming) split
/// out as `(factor, unsigned_norm)` so `monomial == factor * unsigned_norm`.
/// Returns `(0, 0)` when the renamed monomial vanishes identically.
pub(crate) fn bound_normal_form_signed(monomial: &Atom) -> (Atom, Atom) {
    let norm = bound_normal_form(monomial).unwrap_or_else(|| monomial.clone());
    split_leading_num(&norm)
}

/// Alpha-rename BOTH bound (`NORMAL_CHART`) and open (`OPEN_CHART`)
/// representation labels via 3-round WL + canonical walk, splitting any
/// leading numeric factor. Falls back to [`bound_normal_form_signed`] with an
/// empty `open_back` if `monomial` already carries `OPEN_CHART` or open
/// `NORMAL_CHART` labels.
pub(crate) fn all_labels_normal_form_signed(monomial: &Atom) -> (Atom, Atom, Vec<Atom>) {
    if let Some((norm, open_back)) = wl_normalize_labels(monomial, true) {
        let (factor, unsigned) = split_leading_num(&norm);
        (factor, unsigned, open_back)
    } else {
        let (factor, unsigned) = bound_normal_form_signed(monomial);
        (factor, unsigned, Vec::new())
    }
}

/// Invert the `OPEN_CHART(k) -> open_back[k]` bijection inside an expression
/// returned from memoised tensor algebra, splitting any leading numeric sign
/// introduced by antisymmetric Levi-Civita re-sorting.
pub(crate) fn restore_open_labels_signed(atom: &Atom, open_back: &[Atom]) -> Result<(Atom, Atom)> {
    if open_back.is_empty() || *atom == Atom::num(1) || atom.is_zero() {
        return Ok(split_leading_num(atom));
    }
    let open_chart_atom = Atom::num(OPEN_CHART);
    let original = |label: AtomView<'_>| {
        if let AtomView::Fun(fun) = label
            && fun.get_symbol() == GS.uvaind
            && fun.get_nargs() == 2
            && fun.get(0) == open_chart_atom.as_view()
            && let Ok(k) = usize::try_from(i64::try_from(fun.get(1)).ok()?)
        {
            open_back.get(k)
        } else {
            None
        }
    };
    restored_labels(Store::Monomial, atom.as_view(), |label| {
        original(label).map(Atom::as_view)
    })?;
    let restored = atom.replace_map(|view, _, out| {
        if let Some(orig) = original(view) {
            **out = orig.clone();
        }
    });
    Ok(split_leading_num(&restored))
}

/// Fast 3-round Weisfeiler-Lehman renaming of ALL typed representation slots
/// (bound -> `NORMAL_CHART`, open -> `OPEN_CHART`) using
/// [`classify_typed_slots`] and `replace_map` (zero `Pattern` allocation).
/// Declines concrete indices, `Pow` slots, mismatched `Add` interfaces,
/// multiplicity >= 3, and cross-dimension same-representation reuse.
pub(crate) fn all_labels_renamed_fast(monomial: &Atom) -> Option<(Atom, Vec<(Atom, Atom)>)> {
    let (renamed, open_back) = wl_normalize_labels(monomial, true)?;
    let back = open_back
        .into_iter()
        .enumerate()
        .map(|(i, orig)| (function!(GS.uvaind, OPEN_CHART, i as i64), orig))
        .collect();
    Some((renamed, back))
}

fn mutant_memo_key() -> bool {
    mutant_level() == 1
}

/// The test hook `GAMMALOOP_BMHV_MUTANT_MEMO_KEY`: `1` corrupts the first
/// memo level's key (one number for every bound label), `2` the second
/// level's (one number for every open label); anything else: none.
fn mutant_level() -> u8 {
    static MUTANT: LazyLock<u8> =
        LazyLock::new(
            || match std::env::var("GAMMALOOP_BMHV_MUTANT_MEMO_KEY").as_deref() {
                Ok("1") => 1,
                Ok("2") => 2,
                _ => 0,
            },
        );
    *MUTANT
}

/// The key of the second memo level: the renamed monomial itself (with the
/// test hook `2`: every open label written with one number).
fn second_level_key(renamed: &Atom) -> Atom {
    if mutant_level() != 2 {
        return renamed.clone();
    }
    renamed.replace_map(|view, _, out| {
        if let AtomView::Fun(f) = view
            && f.get_symbol() == GS.uvaind
            && f.get_nargs() == 2
            && f.get(0) == Atom::num(OPEN_CHART).as_view()
        {
            **out = function!(GS.uvaind, OPEN_CHART, 0);
        }
    })
}

/// Whether `view` holds a label of the normal-form chart.
fn holds_normal_label(view: AtomView<'_>) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        if let AtomView::Fun(f) = part
            && f.get_symbol() == GS.uvaind
            && f.get_nargs() == 2
            && f.get(0) == Atom::num(NORMAL_CHART).as_view()
        {
            found = true;
        }
        !found
    });
    found
}

/// The open-slot results of a restored prefactor: `(coefficient, R, R is
/// held by the memo)` per tensor monomial of `prefactor` (a monomial without
/// a tensor object gives `R = 1`).
pub(crate) fn prefactor_results(
    lorentz: &LorentzCtx,
    prefactor: &Atom,
    slots: usize,
) -> Result<PrefactorResults> {
    let hat = lorentz
        .hatted_dimension()
        .ok_or_else(|| eyre::eyre!("the open-slot pipeline is the BMHV scheme's"))?;
    let max_split = lorentz.max_split_gammas();
    let mut monomials = Vec::new();
    tensor_monomials(prefactor.as_view(), &mut monomials);
    stat(STAT_MONOMIALS, monomials.len());
    // equal monomials as written, coefficients summed (cheap, exact)
    let mut index: HashMap<Atom, usize> = HashMap::new();
    let mut grouped: Vec<(Atom, Vec<Atom>)> = Vec::new();
    for (coefficient, monomial) in monomials {
        match index.get(&monomial) {
            Some(&i) => grouped[i].1.push(coefficient),
            None => {
                index.insert(monomial.clone(), grouped.len());
                grouped.push((monomial, vec![coefficient]));
            }
        }
    }
    let mut out = Vec::with_capacity(grouped.len());
    for (monomial, coefficients) in grouped {
        let mut coefficient = Atom::add_many(coefficients);
        if !holds_tensor(monomial.as_view()) {
            out.push((coefficient * monomial, unit_result(slots), true));
            continue;
        }
        // Strip inert colour-only factors before `R_MEMO` / `ALGEBRA_MEMO2` /
        // `open_slot_algebra`: the Lorentz/Dirac algebra commutes
        // with colour, and `parse_result` already moves port-free colour factors
        // into `RTerm.coefficient`. Stripping colour here shares memo hits
        // across every colour dressing of the same Lorentz/Dirac word.
        let lorentz_mono = match colour_split(&monomial) {
            Some((colour, lorentz_part)) => {
                coefficient = coefficient * colour;
                lorentz_part
            }
            None => monomial,
        };
        let normal = normal_form(&lorentz_mono);
        if let Some((key, _)) = &normal
            && let Some(found) = R_MEMO.lock().unwrap().get(&(hat, max_split, key.clone()))
        {
            stat(STAT_HITS, 1);
            out.push((coefficient, found.clone(), true));
            continue;
        }
        stat(STAT_MISSES, 1);
        let input = normal.as_ref().map(|(_, a)| a).unwrap_or(&lorentz_mono);
        // the second level: every label renamed (open ones too, the slots
        // included); the algebra of that monomial, its open labels renamed
        // back (the algebra commutes with a renaming of labels)
        let result = match all_labels_renamed_fast(input) {
            Some((renamed, back)) => {
                let key = second_level_key(&renamed);
                let memo2_key = (hat, max_split, key.clone());
                let found = ALGEBRA_MEMO2.lock().unwrap().get(&memo2_key).cloned();
                let value = match found {
                    Some(value) => {
                        stat(STAT_HITS2, 1);
                        value
                    }
                    None => {
                        let clock = std::time::Instant::now();
                        let value = lorentz.open_slot_algebra(&renamed)?;
                        stat(STAT_IDENSO_NS, clock.elapsed().as_nanos() as usize);
                        let bytes = atom_bytes(&key) + atom_bytes(&value);
                        insert_within_budget(
                            &mut ALGEBRA_MEMO2.lock().unwrap(),
                            &MEMO2_BUDGET,
                            memo2_key,
                            value.clone(),
                            bytes,
                        );
                        value
                    }
                };
                if back.is_empty() || !value.contains_symbol(GS.uvaind) {
                    value
                } else {
                    let back_map: HashMap<AtomView<'_>, AtomView<'_>> = back
                        .iter()
                        .map(|(k, v)| (k.as_view(), v.as_view()))
                        .collect();
                    restored_labels(Store::Prefactor, value.as_view(), |label| {
                        back_map.get(&label).copied()
                    })?;
                    value.replace_map(|view, _, out_atom| {
                        if let AtomView::Fun(fun) = view
                            && fun.get_nargs() == 2
                            && fun.get_symbol().has_tag(&SPENSO_TAG.representation)
                            && let Some(&orig) = back_map.get(&fun.get(1))
                        {
                            **out_atom = FunctionBuilder::new(fun.get_symbol())
                                .add_arg(fun.get(0))
                                .add_arg(orig)
                                .finish();
                        }
                    })
                }
            }
            None => {
                index_guards::count_two_spaces("monomial without a normal form", input.as_view());
                let clock = std::time::Instant::now();
                let value = lorentz.open_slot_algebra(input)?;
                stat(STAT_IDENSO_NS, clock.elapsed().as_nanos() as usize);
                value
            }
        };
        index_guards::multiplied_out("reduced structure", result.as_view())?;
        let terms = Arc::new(parse_result(&result, slots, hat));
        // The result is the algebra of the NORMALISED monomial: its bound
        // labels are those of the key's chart, which the key fixes, so it is
        // the result of every monomial with this key, also when it keeps
        // some of them (counted).
        if holds_normal_label(result.as_view()) {
            stat(STAT_NOT_STORED, 1);
        }
        let stored = match normal {
            Some((key, _)) => {
                let bytes = atom_bytes(&key) + r_terms_bytes(&terms);
                insert_within_budget(
                    &mut R_MEMO.lock().unwrap(),
                    &R_BUDGET,
                    (hat, max_split, key),
                    terms.clone(),
                    bytes,
                );
                true
            }
            None => false,
        };
        out.push((coefficient, terms, stored));
    }
    Ok(out)
}

/// The result `R = 1` of a monomial without a tensor object, one per slot
/// count, process-wide (so that it is held like a memo entry).
fn unit_result(slots: usize) -> Arc<Vec<RTerm>> {
    static UNIT: LazyLock<Mutex<HashMap<usize, Arc<Vec<RTerm>>>>> =
        LazyLock::new(|| Mutex::new(HashMap::new()));
    UNIT.lock()
        .unwrap()
        .entry(slots)
        .or_insert_with(|| {
            Arc::new(vec![RTerm {
                coefficient: Atom::num(1),
                factors: Vec::new(),
                written_coefficient: Atom::num(1),
                written: Atom::num(1),
                slots_ok: slots == 0,
            }])
        })
        .clone()
}

/// A parsed table: its terms and the distinct pairings they use.
pub(crate) struct ParsedTable {
    pub terms: Vec<TableTerm>,
    /// One term per distinct pairing (labels, metrics and vectors,
    /// cleanliness): `terms[pairings[p]]`.
    pub pairings: Vec<usize>,
}

/// The outcome of one `R` term against one pairing, without the
/// prefactor's and the table term's scalar coefficients.
#[derive(Clone, Debug)]
pub(crate) enum PairOutcome {
    Zero,
    /// (the `R` term's coefficient times the traces and scalar products,
    /// the structure)
    Done(Atom, Atom),
    /// Not bookkept: the scheme's algebra (without the substitutions of `d`
    /// and `dh`) of the contracted object `written[s_i -> a_i] * objects`,
    /// as `(coefficient, structure)` pairs, to be multiplied by the `R`
    /// term's written coefficient (and the prefactor's and the table term's
    /// coefficients).
    Reduced(Arc<Vec<(Atom, Atom)>>),
    Fallback,
}

/// The memo of the reduced fallback: keyed by `(hat, max_split_gammas,
/// renamed contracted object)`.
static FALLBACK_MEMO: LazyLock<Mutex<HashMap<(Symbol, usize, Atom), Atom>>> =
    LazyLock::new(|| Mutex::new(HashMap::new()));

/// Fallback memo counts (hits, misses).
pub(crate) static FALLBACK_COUNTS: [AtomicUsize; 2] = [AtomicUsize::new(0), AtomicUsize::new(0)];

/// The scheme's algebra of one `R` term contracted with one table term's
/// pairing (the present path's algebra on that contracted object), split
/// into `(coefficient, structure)` pairs.
pub(crate) fn reduced_fallback(
    lorentz: &LorentzCtx,
    r: &Arc<Vec<RTerm>>,
    index: usize,
    table: &TableTerm,
) -> Result<Arc<Vec<(Atom, Atom)>>> {
    let clock = std::time::Instant::now();
    let hat = lorentz
        .hatted_dimension()
        .ok_or_else(|| eyre::eyre!("the open-slot pipeline is the BMHV scheme's"))?;
    let max_split = lorentz.max_split_gammas();
    let term = &r[index];
    let renaming: Vec<Replacement> = table
        .args
        .iter()
        .enumerate()
        .map(|(i, a)| Replacement::new(slot_label(i).to_pattern(), a.to_pattern()))
        .collect();
    let written = if renaming.is_empty() {
        term.written.clone()
    } else {
        term.written.replace_multiple(&renaming)
    };
    let contracted =
        index_guards::expand("prefactor and table", (written * &table.objects).as_view())?;
    let reduced = match all_labels_renamed_fast(&contracted) {
        Some((renamed, back)) => {
            let fb_key = (hat, max_split, renamed.clone());
            let found = FALLBACK_MEMO.lock().unwrap().get(&fb_key).cloned();
            let value = match found {
                Some(value) => {
                    FALLBACK_COUNTS[0].fetch_add(1, Ordering::Relaxed);
                    value
                }
                None => {
                    FALLBACK_COUNTS[1].fetch_add(1, Ordering::Relaxed);
                    let value = lorentz.open_slot_algebra(&renamed)?;
                    let bytes = atom_bytes(&renamed) + atom_bytes(&value);
                    insert_within_budget(
                        &mut FALLBACK_MEMO.lock().unwrap(),
                        &FALLBACK_BUDGET,
                        fb_key,
                        value.clone(),
                        bytes,
                    );
                    value
                }
            };
            if back.is_empty() {
                value
            } else {
                restored_labels(Store::Fallback, value.as_view(), |label| {
                    let known = back.iter().find(|(chart, _)| chart.as_view() == label);
                    known.map(|(_, original)| original.as_view())
                })?;
                let back: Vec<Replacement> = back
                    .iter()
                    .map(|(chart, original)| {
                        Replacement::new(chart.to_pattern(), original.to_pattern())
                    })
                    .collect();
                value.replace_multiple(&back)
            }
        }
        None => {
            FALLBACK_COUNTS[1].fetch_add(1, Ordering::Relaxed);
            index_guards::count_two_spaces("monomial without a normal form", contracted.as_view());
            lorentz.open_slot_algebra(&contracted)?
        }
    };
    let mut pairs = Vec::new();
    let expanded = index_guards::expand("reduced structure", reduced.as_view())?;
    tensor_monomials(expanded.as_view(), &mut pairs);
    let pairs: Arc<Vec<(Atom, Atom)>> = Arc::new(
        pairs
            .into_iter()
            .filter(|(c, m)| !c.is_zero() && !vanishes_by_antisymmetry(m.as_view()))
            .collect(),
    );
    stat(STAT_FALLBACK_NS, clock.elapsed().as_nanos() as usize);
    Ok(pairs)
}

/// For the planted cases of the labels put back: every stored value of the algebra, of a prefactor and of the fallback,
/// becomes `change` of it, and the parsed results are forgotten.
#[cfg(test)]
pub(crate) fn change_stored(change: &dyn Fn(&Atom) -> Atom) -> [usize; 2] {
    R_MEMO.lock().unwrap().clear();
    [&ALGEBRA_MEMO2, &FALLBACK_MEMO].map(|memo| {
        let mut memo = memo.lock().unwrap();
        memo.values_mut().for_each(|value| *value = change(value));
        memo.len()
    })
}

/// The process-wide memo of the outcomes of an `R` (memo-held) against a
/// table (memo-held), per `(r_ptr, table_ptr, hat, max_split_gammas)`.
type OutcomeEntry = (
    Arc<Vec<RTerm>>,
    Arc<ParsedTable>,
    Arc<Vec<Vec<PairOutcome>>>,
);

/// Per prefactor monomial: its key, its `R` terms, and whether it was computed here.
pub(crate) type PrefactorResults = Vec<(Atom, Arc<Vec<RTerm>>, bool)>;
static OUTCOMES: LazyLock<Mutex<HashMap<(usize, usize, Symbol, usize), OutcomeEntry>>> =
    LazyLock::new(|| Mutex::new(HashMap::new()));

/// Outcome memo counts (hits, misses).
pub(crate) static OUTCOME_COUNTS: [AtomicUsize; 2] = [AtomicUsize::new(0), AtomicUsize::new(0)];

/// The outcomes of every term of `r` against every pairing of `table`
/// (memoised when both are held by their memos).
pub(crate) fn pair_outcomes(
    lorentz: &LorentzCtx,
    r: &Arc<Vec<RTerm>>,
    table: &Arc<ParsedTable>,
    memo: bool,
    hat: Symbol,
) -> Result<Arc<Vec<Vec<PairOutcome>>>> {
    let key = (
        Arc::as_ptr(r) as *const () as usize,
        Arc::as_ptr(table) as *const () as usize,
        hat,
        lorentz.max_split_gammas(),
    );
    if memo && let Some(found) = OUTCOMES.lock().unwrap().get(&key) {
        OUTCOME_COUNTS[0].fetch_add(1, Ordering::Relaxed);
        return Ok(found.2.clone());
    }
    OUTCOME_COUNTS[1].fetch_add(1, Ordering::Relaxed);
    let mut outcomes: Vec<Vec<PairOutcome>> = Vec::with_capacity(r.len());
    for (index, term) in r.iter().enumerate() {
        let mut row = Vec::with_capacity(table.pairings.len());
        for &t in &table.pairings {
            let p = &table.terms[t];
            row.push(
                match contract_pairing(term, &p.args, &p.metrics, p.clean, hat) {
                    PairOutcome::Fallback => {
                        PairOutcome::Reduced(reduced_fallback(lorentz, r, index, p)?)
                    }
                    other => other,
                },
            );
        }
        outcomes.push(row);
    }
    let outcomes = Arc::new(outcomes);
    if memo {
        let bytes: usize = outcomes
            .iter()
            .flatten()
            .map(|o| match o {
                PairOutcome::Done(a, b) => atom_bytes(a) + atom_bytes(b),
                PairOutcome::Reduced(pairs) => pairs
                    .iter()
                    .map(|(a, b)| atom_bytes(a) + atom_bytes(b))
                    .sum(),
                _ => 16,
            })
            .sum::<usize>()
            + 128;
        insert_within_budget(
            &mut OUTCOMES.lock().unwrap(),
            &OUTCOME_BUDGET,
            key,
            (r.clone(), table.clone(), outcomes.clone()),
            bytes,
        );
    }
    Ok(outcomes)
}

/// One term of a reduced table, restored and parsed.
#[derive(Clone, Debug)]
pub(crate) struct TableTerm {
    /// The loop-scalar exponents of its monomial `m`.
    pub exponents: Vec<((i64, i64), i64)>,
    /// The labels the slots are contracted with, `a_i`.
    pub args: Vec<Atom>,
    /// Its full metrics and full vectors (parsed) and its scalar coefficient.
    pub metrics: Vec<Factor>,
    pub coefficient: Atom,
    /// Only metrics and scalars (else every pair with it is a fallback).
    pub clean: bool,
    /// The restored loop-free part as written (for the fallback).
    pub rest: Atom,
    /// Its pairing in [`ParsedTable::pairings`].
    pub pairing: usize,
    /// The product of its parts with a Minkowski slot (metrics, vectors,
    /// anything else), restored: `rest = coefficient * objects`.
    pub objects: Atom,
}

#[cfg(test)]
/// The outcome of one `R` term against one table term.
pub(crate) enum Outcome {
    Zero,
    /// `coefficient * structure` (structure: the product of the factors).
    Done(Atom, Atom),
    /// The contracted term as written, for the present algebra.
    Fallback(Atom),
}

/// The contracted term as written: `R` term with `s_i -> a_i`, times the
/// table's restored rest (exactly the present path's contraction).
pub(crate) fn written_contraction(term: &RTerm, coefficient: &Atom, table: &TableTerm) -> Atom {
    let renaming: Vec<Replacement> = table
        .args
        .iter()
        .enumerate()
        .map(|(i, a)| Replacement::new(slot_label(i).to_pattern(), a.to_pattern()))
        .collect();
    let written = if renaming.is_empty() {
        term.written.clone()
    } else {
        term.written.replace_multiple(&renaming)
    };
    coefficient.clone() * &term.written_coefficient * written * &table.rest
}

/// Rename `from -> to` in port `port` of `factor` (and in its atom).
fn rename_port(factor: &mut Factor, port: usize, to: &Atom) {
    let from = factor.ports[port].label.clone();
    let dim = factor.ports[port].dim.clone();
    factor.ports[port].label = to.clone();
    if let Some(atom) = factor.atom.as_mut() {
        let old = mink(&dim, &from);
        let new = mink(&dim, to);
        *atom = atom.replace_map(|view, _, out| {
            if view == old.as_view() {
                **out = new.clone();
            }
        });
        // every port of the atom with this label is renamed: keep the list in step
        for p in factor.ports.iter_mut() {
            if p.label == from && p.dim == dim {
                p.label = to.clone();
            }
        }
    }
}

/// The atom of a bookkept factor, using the caller's hatted dimension `hat` (never a process-wide
/// global).
fn factor_atom(factor: &Factor, hat: Symbol) -> Atom {
    match &factor.kind {
        Kind::Metric(head) | Kind::Embed(head, _) => function!(
            *head,
            mink(&factor.ports[0].dim, &factor.ports[0].label),
            mink(&factor.ports[1].dim, &factor.ports[1].label)
        ),
        Kind::Vector(head, prefix) => {
            let mut builder = FunctionBuilder::new(*head);
            for a in prefix {
                builder = builder.add_arg(a);
            }
            builder
                .add_arg(mink(&factor.ports[0].dim, &factor.ports[0].label))
                .finish()
        }
        Kind::EmbedVector(head, own, vector, prefix) => function!(
            *head,
            mink(&factor.ports[0].dim, &factor.ports[0].label),
            compact(*vector, prefix, &space_dim(*own, hat))
        ),
        Kind::Epsilon | Kind::Opaque => factor.atom.clone().unwrap_or(Atom::num(1)),
    }
}

/// Process-wide counts of the fallback by reason (cumulative), for the trace.
pub(crate) static FALLBACK_REASONS: LazyLock<Mutex<std::collections::BTreeMap<String, usize>>> =
    LazyLock::new(|| Mutex::new(std::collections::BTreeMap::new()));

fn kind_name(kind: &Kind) -> &'static str {
    match kind {
        Kind::Metric(_) => "metric",
        Kind::Embed(..) => "embed",
        Kind::Vector(..) => "vector",
        Kind::EmbedVector(..) => "embed_vector",
        Kind::Epsilon => "epsilon",
        Kind::Opaque => "opaque",
    }
}

fn count_fallback(reason: String) {
    *FALLBACK_REASONS.lock().unwrap().entry(reason).or_default() += 1;
}

fn space_dim(space: Space, hat: Symbol) -> Atom {
    match space {
        Space::Bar => Atom::num(4),
        Space::Hat => Atom::var(hat),
        Space::Full => Atom::var(GS.dim),
    }
}

fn compact(head: Symbol, prefix: &[Atom], dim: &Atom) -> Atom {
    let mut builder = FunctionBuilder::new(head);
    for a in prefix {
        builder = builder.add_arg(a);
    }
    builder.add_arg(function!(minkowski(), dim)).finish()
}

/// The embedded-vector kind of a pair (one of the two is one).
fn kind_of_embed_vector(a: &Kind, b: &Kind) -> Kind {
    if matches!(a, Kind::EmbedVector(..)) {
        a.clone()
    } else {
        b.clone()
    }
}

#[cfg(test)]
/// One `R` term against one table term (step 2 of the module), with the
/// prefactor monomial's coefficient `coefficient`.
pub(crate) fn contract_term(
    term: &RTerm,
    coefficient: &Atom,
    table: &TableTerm,
    hat: Symbol,
) -> Outcome {
    match contract_pairing(term, &table.args, &table.metrics, table.clean, hat) {
        PairOutcome::Zero => Outcome::Zero,
        PairOutcome::Done(scalar, structure) => {
            Outcome::Done(coefficient.clone() * scalar * &table.coefficient, structure)
        }
        PairOutcome::Fallback | PairOutcome::Reduced(_) => {
            Outcome::Fallback(written_contraction(term, coefficient, table))
        }
    }
}

/// One `R` term against one pairing (the labels `args` of the slots, the
/// table's full metrics and vectors `metrics`): the bookkeeping proper.
pub(crate) fn contract_pairing(
    term: &RTerm,
    args: &[Atom],
    metrics: &[Factor],
    clean: bool,
    hat: Symbol,
) -> PairOutcome {
    if !term.slots_ok || !clean {
        count_fallback(
            if term.slots_ok {
                "table not clean"
            } else {
                "slots not once"
            }
            .to_owned(),
        );
        return PairOutcome::Fallback;
    }
    if term
        .factors
        .iter()
        .any(|f| f.atom.as_ref().is_some_and(|a| has_concrete_slot(a.as_view())))
        || args.iter().any(|a| has_concrete_slot(a.as_view()))
        || metrics
            .iter()
            .any(|m| m.atom.as_ref().is_some_and(|a| has_concrete_slot(a.as_view())))
    {
        count_fallback("concrete slot".to_owned());
        return PairOutcome::Fallback;
    }
    let mut factors: Vec<Factor> = term.factors.clone();
    let mut active: Vec<Atom> = args.to_vec();
    // s_i -> a_i, all at once (a table may permute the slots)
    let slot_labels: Vec<Atom> = (0..args.len()).map(slot_label).collect();
    if slot_labels != args {
        for f in factors.iter_mut() {
            let mut renaming = Vec::new();
            for p in f.ports.iter_mut() {
                if let Some(i) = slot_labels.iter().position(|s| *s == p.label) {
                    renaming.push(Replacement::new(
                        mink(&p.dim, &p.label).to_pattern(),
                        mink(&p.dim, &args[i]).to_pattern(),
                    ));
                    p.label = args[i].clone();
                }
            }
            if !renaming.is_empty()
                && let Some(atom) = f.atom.as_mut()
            {
                *atom = atom.replace_multiple(&renaming);
            }
        }
    }
    for m in metrics {
        for p in &m.ports {
            active.push(p.label.clone());
        }
        factors.push(m.clone());
    }
    let mut scalars: Vec<Atom> = Vec::new();
    let fallback = |reason: &str| {
        count_fallback(reason.to_owned());
        PairOutcome::Fallback
    };
    let mut guard = 0usize;
    while let Some(label) = active.pop() {
        guard += 1;
        if guard > 10_000 {
            return fallback("loop");
        }
        let occurrences: Vec<(usize, usize)> = factors
            .iter()
            .enumerate()
            .flat_map(|(i, f)| {
                f.ports
                    .iter()
                    .enumerate()
                    .filter(|(_, p)| p.label == label)
                    .map(move |(j, _)| (i, j))
            })
            .collect();
        match occurrences.len() {
            0 | 1 => continue,
            2 => {}
            _ => return fallback("three"),
        }
        let (i, pi) = occurrences[0];
        let (j, pj) = occurrences[1];
        if factors[i].ports[pi].dim != factors[j].ports[pj].dim {
            return fallback("dimensions");
        }
        let dim = factors[i].ports[pi].dim.clone();
        let Some(sp) = space(dim.as_view(), hat) else {
            return fallback("space");
        };
        if i == j {
            // a label twice in one factor
            match &factors[i].kind {
                Kind::Metric(_) => {
                    scalars.push(space_dim(sp, hat));
                    factors.remove(i);
                }
                Kind::Embed(_, own) => {
                    // a projector of the full space closing on itself
                    scalars.push(space_dim(*own, hat));
                    factors.remove(i);
                }
                Kind::Epsilon => return PairOutcome::Zero,
                _ => return fallback("self"),
            }
            continue;
        }
        // a metric renames: the other factor's port gets the metric's other end
        let metric_side = if matches!(factors[i].kind, Kind::Metric(_)) {
            Some((i, pi, j, pj))
        } else if matches!(factors[j].kind, Kind::Metric(_)) {
            Some((j, pj, i, pi))
        } else {
            None
        };
        if let Some((m, pm, o, po)) = metric_side {
            let other_end = factors[m].ports[1 - pm].clone();
            if other_end.dim != dim {
                return fallback("metric dimensions");
            }
            rename_port(&mut factors[o], po, &other_end.label);
            factors.remove(m);
            active.push(other_end.label);
            continue;
        }
        let (ki, kj) = (factors[i].kind.clone(), factors[j].kind.clone());
        match (&ki, &kj) {
            // two embeddings on one full label
            (Kind::Embed(hi, si), Kind::Embed(_, sj)) if pi == 0 && pj == 0 => {
                if si != sj {
                    return PairOutcome::Zero;
                }
                let yi = factors[i].ports[1].clone();
                let yj = factors[j].ports[1].clone();
                let full_i = space(yi.dim.as_view(), hat) == Some(Space::Full);
                let full_j = space(yj.dim.as_view(), hat) == Some(Space::Full);
                let new = match (full_i, full_j) {
                    (false, false) => Factor {
                        kind: Kind::Metric(ETS.metric),
                        ports: vec![yi.clone(), yj.clone()],
                        atom: None,
                    },
                    (true, false) => Factor {
                        kind: Kind::Embed(*hi, *si),
                        ports: vec![yi.clone(), yj.clone()],
                        atom: None,
                    },
                    (false, true) => Factor {
                        kind: Kind::Embed(*hi, *si),
                        ports: vec![yj.clone(), yi.clone()],
                        atom: None,
                    },
                    (true, true) => Factor {
                        kind: Kind::Embed(*hi, *si),
                        ports: vec![yi.clone(), yj.clone()],
                        atom: None,
                    },
                };
                let (a, b) = if i > j { (i, j) } else { (j, i) };
                factors.remove(a);
                factors.remove(b);
                factors.push(new);
                active.push(yi.label);
                active.push(yj.label);
            }
            // an embedding on a full vector: the vector of its space (or, for
            // a projector, left as written: not resolved)
            (Kind::Embed(_, _), Kind::Vector(head, prefix)) if pi == 0 => {
                let y = factors[i].ports[1].clone();
                if space(y.dim.as_view(), hat) == Some(Space::Full) {
                    return fallback("projector on vector");
                }
                factors[j] = Factor {
                    kind: Kind::Vector(*head, prefix.clone()),
                    ports: vec![y.clone()],
                    atom: None,
                };
                factors.remove(i);
                active.push(y.label);
            }
            (Kind::Vector(head, prefix), Kind::Embed(_, _)) if pj == 0 => {
                let y = factors[j].ports[1].clone();
                if space(y.dim.as_view(), hat) == Some(Space::Full) {
                    return fallback("projector on vector");
                }
                factors[i] = Factor {
                    kind: Kind::Vector(*head, prefix.clone()),
                    ports: vec![y.clone()],
                    atom: None,
                };
                factors.remove(j);
                active.push(y.label);
            }
            // two vectors: their scalar product in the space of the label
            (Kind::Vector(hi, prei), Kind::Vector(hj, prej)) => {
                scalars.push(function!(
                    SPENSO_TAG.dot,
                    compact(*hi, prei, &dim),
                    compact(*hj, prej, &dim)
                ));
                let (a, b) = if i > j { (i, j) } else { (j, i) };
                factors.remove(a);
                factors.remove(b);
            }
            // Idenso's own way of carrying a full index into a subspace: an
            // embedding's subspace port on a word, a vector, an embedding or
            // the Levi-Civita tensor is a final form
            (
                Kind::Embed(_, _),
                Kind::Opaque | Kind::Vector(..) | Kind::Embed(..) | Kind::Epsilon,
            ) if pi == 1 && sp != Space::Full => {}
            (Kind::Opaque | Kind::Vector(..) | Kind::Epsilon, Kind::Embed(_, _))
                if pj == 1 && sp != Space::Full => {}
            // a vector of a subspace on the Levi-Civita tensor: Idenso's own
            // form of that contraction (`q(.., mink(4, x)) epsilon(.., x, ..)`)
            (Kind::Epsilon, Kind::Vector(..)) | (Kind::Vector(..), Kind::Epsilon)
                if sp != Space::Full => {}
            // the part of a vector in a subspace on a full label
            (Kind::EmbedVector(_, xi, vi, prei), other)
            | (other, Kind::EmbedVector(_, xi, vi, prei))
                if !matches!(other, Kind::Opaque | Kind::Epsilon) =>
            {
                let (e, o, po) = if matches!(ki, Kind::EmbedVector(..)) {
                    (i, j, pj)
                } else {
                    (j, i, pi)
                };
                let sub = space_dim(*xi, hat);
                match other {
                    Kind::EmbedVector(_, xo, vo, preo) => {
                        if xi != xo {
                            return PairOutcome::Zero;
                        }
                        scalars.push(function!(
                            SPENSO_TAG.dot,
                            compact(*vi, prei, &sub),
                            compact(*vo, preo, &sub)
                        ));
                        let (a, b) = if e > o { (e, o) } else { (o, e) };
                        factors.remove(a);
                        factors.remove(b);
                    }
                    Kind::Vector(vo, preo) => {
                        scalars.push(function!(
                            SPENSO_TAG.dot,
                            compact(*vi, prei, &sub),
                            compact(*vo, preo, &sub)
                        ));
                        let (a, b) = if e > o { (e, o) } else { (o, e) };
                        factors.remove(a);
                        factors.remove(b);
                    }
                    Kind::Embed(_, xo) if po == 0 => {
                        if xi != xo {
                            return PairOutcome::Zero;
                        }
                        let y = factors[o].ports[1].clone();
                        factors[o] = if space(y.dim.as_view(), hat) == Some(Space::Full) {
                            Factor {
                                kind: kind_of_embed_vector(&ki, &kj),
                                ports: vec![y.clone()],
                                atom: None,
                            }
                        } else {
                            Factor {
                                kind: Kind::Vector(*vi, prei.clone()),
                                ports: vec![y.clone()],
                                atom: None,
                            }
                        };
                        factors.remove(e);
                        active.push(y.label);
                    }
                    _ => return fallback(&format!("pair embed_vector {}", kind_name(other))),
                }
            }
            _ => {
                return fallback(&format!(
                    "pair {}:{} {}:{}",
                    kind_name(&ki),
                    pi,
                    kind_name(&kj),
                    pj
                ));
            }
        }
    }
    let structure = Atom::mul_many(
        factors
            .iter()
            .map(|f| factor_atom(f, hat))
            .collect::<Vec<_>>(),
    );
    let scalar = Atom::mul_many(scalars);
    PairOutcome::Done(term.coefficient.clone() * scalar, structure)
}

/// Split `M = C * L` with `C` inert colour-only tensor factors, when `C != 1`, `L` holds a tensor,
/// no colour label occurs in `L`, and `C` contains no metric/delta/epsilon that the Lorentz algebra
/// might contract.
pub(crate) fn colour_split(monomial: &Atom) -> Option<(Atom, Atom)> {
    use idenso::representations::{
        ColorAdjoint, ColorAntiFundamental, ColorAntiSextet, ColorFundamental, ColorSextet,
    };
    use spenso::structure::representation::RepName;
    static COLOUR_REPS: LazyLock<[Symbol; 5]> = LazyLock::new(|| {
        [
            ColorFundamental {}
                .to_symbolic([Atom::Zero])
                .get_symbol()
                .unwrap(),
            ColorAntiFundamental {}
                .to_symbolic([Atom::Zero])
                .get_symbol()
                .unwrap(),
            ColorSextet {}
                .to_symbolic([Atom::Zero])
                .get_symbol()
                .unwrap(),
            ColorAntiSextet {}
                .to_symbolic([Atom::Zero])
                .get_symbol()
                .unwrap(),
            ColorAdjoint {}
                .to_symbolic([Atom::Zero])
                .get_symbol()
                .unwrap(),
        ]
    });
    let colour_reps = &*COLOUR_REPS;
    let factors: Vec<AtomView<'_>> = match monomial.as_view() {
        AtomView::Mul(m) => m.iter().collect(),
        other => vec![other],
    };
    if factors.len() < 2 {
        return None;
    }
    let mut colour = Vec::new();
    let mut rest = Vec::new();
    for f in factors {
        let mut has_colour = false;
        let mut has_other = false;
        f.visitor(&mut |n| {
            if let AtomView::Fun(g) = n {
                let s = g.get_symbol();
                if colour_reps.contains(&s) {
                    has_colour = true;
                } else if s.has_tag(&SPENSO_TAG.representation) {
                    has_other = true;
                }
            }
            true
        });
        if has_colour && !has_other && holds_tensor(f) {
            if let AtomView::Fun(g) = f
                && [ETS.metric, ETS.flat, ETS.delta, *EPSILON_SYMBOL].contains(&g.get_symbol())
            {
                return None;
            }
            if matches!(f, AtomView::Pow(_)) {
                return None;
            }
            colour.push(f);
        } else {
            rest.push(f);
        }
    }
    if colour.is_empty() || rest.is_empty() {
        return None;
    }
    let lorentz = Atom::mul_many(rest.iter().map(|f| f.to_owned()).collect::<Vec<_>>());
    if !holds_tensor(lorentz.as_view()) {
        return None;
    }
    let mut colour_labels: std::collections::HashSet<AtomView<'_>> =
        std::collections::HashSet::new();
    let mut has_normal_chart = false;
    for f in &colour {
        f.visitor(&mut |n| {
            if let AtomView::Fun(g) = n
                && colour_reps.contains(&g.get_symbol())
                && g.get_nargs() == 2
            {
                let lbl = g.get(1);
                if in_chart(lbl, NORMAL_CHART) {
                    has_normal_chart = true;
                    return false;
                }
                colour_labels.insert(lbl);
                return false;
            }
            true
        });
    }
    if has_normal_chart {
        return None;
    }
    let mut shared = false;
    lorentz.as_view().visitor(&mut |node| {
        if colour_labels.contains(&node) {
            shared = true;
        }
        !shared
    });
    if shared {
        return None;
    }
    let colour = Atom::mul_many(colour.iter().map(|f| f.to_owned()).collect::<Vec<_>>());
    Some((colour, lorentz))
}

/// A pre-parsed tensor monomial (built once per distinct structure before
/// iterating over vacuum tensor pairings). Keeps pure scalars (`!holds_tensor`),
/// inert port-free tensors (colour factors, `dot(...)` products — never mixed
/// into scalar coefficients!), and Minkowski-ported factors cleanly separated.
pub(crate) struct ParsedMonomial {
    pub pure_scalar: Atom,
    pub inert_tensors: Atom,
    pub factors: Vec<Factor>,
    pub has_pow: bool,
}

pub(crate) fn parse_monomial(monomial: &Atom, hat: Symbol) -> ParsedMonomial {
    use idenso::representations::{
        ColorAdjoint, ColorAntiFundamental, ColorAntiSextet, ColorFundamental, ColorSextet,
    };
    use spenso::structure::representation::RepName;
    static COLOUR_REPS: LazyLock<[Symbol; 5]> = LazyLock::new(|| {
        [
            ColorFundamental {}
                .to_symbolic([Atom::Zero])
                .get_symbol()
                .unwrap(),
            ColorAntiFundamental {}
                .to_symbolic([Atom::Zero])
                .get_symbol()
                .unwrap(),
            ColorSextet {}
                .to_symbolic([Atom::Zero])
                .get_symbol()
                .unwrap(),
            ColorAntiSextet {}
                .to_symbolic([Atom::Zero])
                .get_symbol()
                .unwrap(),
            ColorAdjoint {}
                .to_symbolic([Atom::Zero])
                .get_symbol()
                .unwrap(),
        ]
    });
    let parts: Vec<AtomView<'_>> = match monomial.as_view() {
        AtomView::Mul(m) => m.iter().collect(),
        other => vec![other],
    };
    let colour_reps = &*COLOUR_REPS;
    let mut pure_scalars = Vec::new();
    let mut inert_dots = Vec::new();
    let mut cand_colour: Vec<AtomView<'_>> = Vec::new();
    let mut factor_views: Vec<AtomView<'_>> = Vec::new();
    let mut extra_factors: Vec<Factor> = Vec::new();
    let mut has_unsupported = has_concrete_slot(monomial.as_view());
    for part in parts {
        if !holds_tensor(part) {
            pure_scalars.push(part.to_owned());
            continue;
        }
        if ports_in(part).is_empty() {
            // Only `dot(...)` (and powers of `dot(...)`) or pure colour-only
            // non-metric/non-delta/non-epsilon/non-power tensors without
            // `NORMAL_CHART` labels are inert under BMHV Lorentz/Dirac algebra.
            // Bispinor factors like `projm`, `projp`, `gamma5`, `delta(bis)` have
            // NO Minkowski ports (`ports_in` is empty) and MUST stay in `factors`!
            if let AtomView::Fun(f) = part
                && f.get_symbol() == SPENSO_TAG.dot
            {
                inert_dots.push(part.to_owned());
                continue;
            }
            if let AtomView::Pow(p) = part
                && let AtomView::Fun(f) = p.get_base_exp().0
                && f.get_symbol() == SPENSO_TAG.dot
            {
                inert_dots.push(part.to_owned());
                continue;
            }
            let mut has_colour = false;
            let mut has_other = false;
            let mut has_normal = false;
            part.visitor(&mut |n| {
                if let AtomView::Fun(g) = n {
                    let s = g.get_symbol();
                    if colour_reps.contains(&s) {
                        has_colour = true;
                        if g.get_nargs() == 2 && in_chart(g.get(1), NORMAL_CHART) {
                            has_normal = true;
                        }
                    } else if s.has_tag(&SPENSO_TAG.representation) {
                        has_other = true;
                    }
                }
                true
            });
            let bad_head = matches!(part, AtomView::Fun(g) if [ETS.metric, ETS.flat, ETS.delta, *EPSILON_SYMBOL].contains(&g.get_symbol()));
            if has_colour && !has_other && !has_normal && !bad_head && !matches!(part, AtomView::Pow(_) | AtomView::Add(_)) {
                cand_colour.push(part);
                continue;
            }
        } else if let AtomView::Pow(p) = part {
            let (base, exp) = p.get_base_exp();
            if exp == Atom::num(2).as_view() {
                let parsed_base = parse_factor(base, hat);
                if matches!(
                    parsed_base.kind,
                    Kind::Metric(_)
                        | Kind::Embed(..)
                        | Kind::Vector(..)
                        | Kind::EmbedVector(..)
                ) {
                    extra_factors.push(parsed_base.clone());
                    extra_factors.push(parsed_base);
                    continue;
                }
            }
            has_unsupported = true;
            factor_views.push(part);
            continue;
        }
        if matches!(part, AtomView::Pow(_) | AtomView::Add(_)) {
            has_unsupported = true;
        }
        factor_views.push(part);
    }
    // Keep candidate colour factors in `inert` only if none of their labels
    // appear in any non-colour factor (preventing label collision/separation).
    let mut inert = inert_dots;
    if !cand_colour.is_empty() {
        let mut colour_labels: std::collections::HashSet<AtomView<'_>> =
            std::collections::HashSet::new();
        for f in &cand_colour {
            f.visitor(&mut |n| {
                if let AtomView::Fun(g) = n
                    && colour_reps.contains(&g.get_symbol())
                    && g.get_nargs() == 2
                {
                    colour_labels.insert(g.get(1));
                    return false;
                }
                true
            });
        }
        let mut shared = false;
        for fv in &factor_views {
            fv.visitor(&mut |node| {
                if colour_labels.contains(&node) {
                    shared = true;
                }
                !shared
            });
            if shared {
                break;
            }
        }
        if shared {
            factor_views.extend(cand_colour);
        } else {
            inert.extend(cand_colour.into_iter().map(|v| v.to_owned()));
        }
    }
    let mut factors: Vec<Factor> = factor_views
        .into_iter()
        .map(|part| parse_factor(part, hat))
        .collect();
    factors.extend(extra_factors);
    ParsedMonomial {
        pure_scalar: Atom::mul_many(pure_scalars),
        inert_tensors: Atom::mul_many(inert),
        factors,
        has_pow: has_unsupported,
    }
}

/// Outcome of locally contracting a pre-parsed monomial with a pure-slot
/// metric pairing before invoking `canonical_key` / Idenso.
pub(crate) enum PartialContraction {
    Zero,
    /// Fully resolved without Idenso: `(pure_scalar, full_structure_with_inert_and_dots)`.
    Done(Atom, Atom),
    /// All local metrics/embeddings/vectors contracted; pass `lorentz_struct`
    /// alone to `reduce_monomial_unregulated`, multiply `inert` back onto each
    /// reduced structure, and scale by `pure_scalar`.
    Residual {
        scalar: Atom,
        inert: Atom,
        lorentz_struct: Atom,
    },
    /// Cannot contract locally (e.g. a `Pow` factor with ports).
    Fallback,
}

/// Contract a pre-parsed monomial with a pure-slot metric pairing `[(u, v), ...]`
/// using exact local Metric/Embed/Vector/EmbedVector/Epsilon rules. Unlike
/// `contract_pairing`, continues past unresolved Dirac/epsilon meetings so
/// every pairing metric `g(s_u, s_v)` and every cascading `PiBar`/`PiHat`
/// contraction or zero is resolved before `bound_normal_form` / `canonical_key`.
pub(crate) fn contract_slots_partially(
    parsed: &ParsedMonomial,
    pairing_metrics: &[(u32, u32)],
    hat: Symbol,
) -> PartialContraction {
    if parsed.has_pow {
        return PartialContraction::Fallback;
    }
    let mut factors = parsed.factors.clone();
    let mut scalars: Vec<Atom> = Vec::new();
    let mut active: Vec<Atom> = Vec::with_capacity(pairing_metrics.len() * 2 + factors.len());
    let full = Atom::var(GS.dim);
    for &(u, v) in pairing_metrics {
        if u == v {
            scalars.push(full.clone());
        } else {
            let lu = slot_label(u as usize);
            let lv = slot_label(v as usize);
            factors.push(Factor {
                kind: Kind::Metric(ETS.metric),
                ports: vec![
                    Port {
                        dim: full.clone(),
                        label: lu.clone(),
                    },
                    Port {
                        dim: full.clone(),
                        label: lv.clone(),
                    },
                ],
                atom: None,
            });
            active.push(lu);
            active.push(lv);
        }
    }
    contract_factors_partially(
        parsed.pure_scalar.clone(),
        parsed.inert_tensors.clone(),
        factors,
        scalars,
        active,
        hat,
    )
}

/// Contract a pre-parsed monomial with a pre-parsed general pairing monomial
/// (supporting external-momentum vectors, open indices, and scalar dots in
/// addition to slot metrics).
pub(crate) fn contract_parsed_partially(
    parsed: &ParsedMonomial,
    pairing: &ParsedMonomial,
    hat: Symbol,
) -> PartialContraction {
    if parsed.has_pow || pairing.has_pow {
        return PartialContraction::Fallback;
    }
    let mut factors = Vec::with_capacity(parsed.factors.len() + pairing.factors.len());
    factors.extend_from_slice(&parsed.factors);
    factors.extend_from_slice(&pairing.factors);
    let pure_scalar = if pairing.pure_scalar == Atom::num(1) {
        parsed.pure_scalar.clone()
    } else if parsed.pure_scalar == Atom::num(1) {
        pairing.pure_scalar.clone()
    } else {
        &parsed.pure_scalar * &pairing.pure_scalar
    };
    let inert_tensors = if pairing.inert_tensors == Atom::num(1) {
        parsed.inert_tensors.clone()
    } else if parsed.inert_tensors == Atom::num(1) {
        pairing.inert_tensors.clone()
    } else {
        &parsed.inert_tensors * &pairing.inert_tensors
    };
    contract_factors_partially(
        pure_scalar,
        inert_tensors,
        factors,
        Vec::new(),
        Vec::new(),
        hat,
    )
}

fn contract_factors_partially(
    pure_scalar: Atom,
    inert_tensors: Atom,
    mut factors: Vec<Factor>,
    mut scalars: Vec<Atom>,
    mut active: Vec<Atom>,
    hat: Symbol,
) -> PartialContraction {
    let mut dots: Vec<Atom> = Vec::new();
    // Seed any internal label appearing >= 2 times across `factors` in
    // deterministic first-seen order (not `HashMap` randomized iteration order)
    // so metric/vector contractions always produce identical surviving dummies.
    let mut label_counts: HashMap<Atom, usize> = HashMap::new();
    let mut seen_order: Vec<Atom> = Vec::new();
    for f in &factors {
        for p in &f.ports {
            let entry = label_counts.entry(p.label.clone()).or_insert_with(|| {
                seen_order.push(p.label.clone());
                0
            });
            *entry += 1;
        }
    }
    for l in seen_order {
        if label_counts.get(&l).copied().unwrap_or(0) >= 2 {
            active.push(l);
        }
    }
    let mut skipped = false;
    let mut guard = 0usize;
    while let Some(label) = active.pop() {
        guard += 1;
        if guard > 10_000 {
            return PartialContraction::Fallback;
        }
        let occurrences: Vec<(usize, usize)> = factors
            .iter()
            .enumerate()
            .flat_map(|(i, f)| {
                f.ports
                    .iter()
                    .enumerate()
                    .filter(|(_, p)| p.label == label)
                    .map(move |(j, _)| (i, j))
            })
            .collect();
        match occurrences.len() {
            0 | 1 => continue,
            2 => {}
            _ => {
                skipped = true;
                continue;
            }
        }
        let (i, pi) = occurrences[0];
        let (j, pj) = occurrences[1];
        if factors[i].ports[pi].dim != factors[j].ports[pj].dim {
            skipped = true;
            continue;
        }
        let dim = factors[i].ports[pi].dim.clone();
        let Some(sp) = space(dim.as_view(), hat) else {
            skipped = true;
            continue;
        };
        if i == j {
            match &factors[i].kind {
                Kind::Metric(_) => {
                    scalars.push(space_dim(sp, hat));
                    factors.remove(i);
                }
                Kind::Embed(_, own) => {
                    scalars.push(space_dim(*own, hat));
                    factors.remove(i);
                }
                Kind::Epsilon => return PartialContraction::Zero,
                _ => {
                    skipped = true;
                }
            }
            continue;
        }
        let metric_side = if matches!(factors[i].kind, Kind::Metric(_)) {
            Some((i, pi, j, pj))
        } else if matches!(factors[j].kind, Kind::Metric(_)) {
            Some((j, pj, i, pi))
        } else {
            None
        };
        if let Some((m, pm, o, po)) = metric_side {
            let other_end = factors[m].ports[1 - pm].clone();
            if other_end.dim != dim {
                skipped = true;
                continue;
            }
            if let (Kind::Epsilon, Some(tensor)) = (&factors[o].kind, &factors[o].atom) {
                // every factor with a Minkowski label is one of `factors`, read or opaque
                let ports = factors.iter().flat_map(|f| &f.ports);
                let uses = ports
                    .filter(|p| p.label == other_end.label && p.dim == dim)
                    .count() as u64;
                if label_into_epsilon(&other_end.label, uses, tensor.as_view()).is_err() {
                    return PartialContraction::Fallback;
                }
            }
            rename_port(&mut factors[o], po, &other_end.label);
            factors.remove(m);
            active.push(other_end.label);
            continue;
        }
        let (ki, kj) = (factors[i].kind.clone(), factors[j].kind.clone());
        match (&ki, &kj) {
            (Kind::Embed(hi, si), Kind::Embed(_, sj)) if pi == 0 && pj == 0 => {
                if si != sj {
                    return PartialContraction::Zero;
                }
                let yi = factors[i].ports[1].clone();
                let yj = factors[j].ports[1].clone();
                let full_i = space(yi.dim.as_view(), hat) == Some(Space::Full);
                let full_j = space(yj.dim.as_view(), hat) == Some(Space::Full);
                let new = match (full_i, full_j) {
                    (false, false) => Factor {
                        kind: Kind::Metric(ETS.metric),
                        ports: vec![yi.clone(), yj.clone()],
                        atom: None,
                    },
                    (true, false) => Factor {
                        kind: Kind::Embed(*hi, *si),
                        ports: vec![yi.clone(), yj.clone()],
                        atom: None,
                    },
                    (false, true) => Factor {
                        kind: Kind::Embed(*hi, *si),
                        ports: vec![yj.clone(), yi.clone()],
                        atom: None,
                    },
                    (true, true) => Factor {
                        kind: Kind::Embed(*hi, *si),
                        ports: vec![yi.clone(), yj.clone()],
                        atom: None,
                    },
                };
                let (a, b) = if i > j { (i, j) } else { (j, i) };
                factors.remove(a);
                factors.remove(b);
                factors.push(new);
                active.push(yi.label);
                active.push(yj.label);
            }
            (Kind::Embed(_, _), Kind::Vector(head, prefix)) if pi == 0 => {
                let y = factors[i].ports[1].clone();
                if space(y.dim.as_view(), hat) == Some(Space::Full) {
                    skipped = true;
                    continue;
                }
                factors[j] = Factor {
                    kind: Kind::Vector(*head, prefix.clone()),
                    ports: vec![y.clone()],
                    atom: None,
                };
                factors.remove(i);
                active.push(y.label);
            }
            (Kind::Vector(head, prefix), Kind::Embed(_, _)) if pj == 0 => {
                let y = factors[j].ports[1].clone();
                if space(y.dim.as_view(), hat) == Some(Space::Full) {
                    skipped = true;
                    continue;
                }
                factors[i] = Factor {
                    kind: Kind::Vector(*head, prefix.clone()),
                    ports: vec![y.clone()],
                    atom: None,
                };
                factors.remove(j);
                active.push(y.label);
            }
            (Kind::Vector(hi, prei), Kind::Vector(hj, prej)) => {
                dots.push(function!(
                    SPENSO_TAG.dot,
                    compact(*hi, prei, &dim),
                    compact(*hj, prej, &dim)
                ));
                let (a, b) = if i > j { (i, j) } else { (j, i) };
                factors.remove(a);
                factors.remove(b);
            }
            (
                Kind::Embed(_, _),
                Kind::Opaque | Kind::Vector(..) | Kind::Embed(..) | Kind::Epsilon,
            ) if pi == 1 && sp != Space::Full => {}
            (Kind::Opaque | Kind::Vector(..) | Kind::Epsilon, Kind::Embed(_, _))
                if pj == 1 && sp != Space::Full => {}
            (Kind::Epsilon, Kind::Vector(..)) | (Kind::Vector(..), Kind::Epsilon)
                if sp != Space::Full => {}
            (Kind::EmbedVector(_, xi, vi, prei), other)
            | (other, Kind::EmbedVector(_, xi, vi, prei))
                if !matches!(other, Kind::Opaque | Kind::Epsilon) =>
            {
                let (e, o, po) = if matches!(ki, Kind::EmbedVector(..)) {
                    (i, j, pj)
                } else {
                    (j, i, pi)
                };
                let sub = space_dim(*xi, hat);
                match other {
                    Kind::EmbedVector(_, xo, vo, preo) => {
                        if xi != xo {
                            return PartialContraction::Zero;
                        }
                        dots.push(function!(
                            SPENSO_TAG.dot,
                            compact(*vi, prei, &sub),
                            compact(*vo, preo, &sub)
                        ));
                        let (a, b) = if e > o { (e, o) } else { (o, e) };
                        factors.remove(a);
                        factors.remove(b);
                    }
                    Kind::Vector(vo, preo) => {
                        dots.push(function!(
                            SPENSO_TAG.dot,
                            compact(*vi, prei, &sub),
                            compact(*vo, preo, &sub)
                        ));
                        let (a, b) = if e > o { (e, o) } else { (o, e) };
                        factors.remove(a);
                        factors.remove(b);
                    }
                    Kind::Embed(_, xo) if po == 0 => {
                        if xi != xo {
                            return PartialContraction::Zero;
                        }
                        let y = factors[o].ports[1].clone();
                        factors[o] = if space(y.dim.as_view(), hat) == Some(Space::Full) {
                            Factor {
                                kind: kind_of_embed_vector(&ki, &kj),
                                ports: vec![y.clone()],
                                atom: None,
                            }
                        } else {
                            Factor {
                                kind: Kind::Vector(*vi, prei.clone()),
                                ports: vec![y.clone()],
                                atom: None,
                            }
                        };
                        factors.remove(e);
                        active.push(y.label);
                    }
                    _ => {
                        skipped = true;
                    }
                }
            }
            _ => {
                skipped = true;
            }
        }
    }
    // Peel disconnected irreducible open factors (`Metric`, `Vector`, `Embed`,
    // `EmbedVector` whose ports all occur once across `factors` and cannot
    // collide with Spenso/Idenso internal dummy symbols) directly into `inert`
    // so `reduce_lorentz_monomial_cached` only sees the irreducible active core.
    let mut port_counts: HashMap<AtomView<'_>, usize> = HashMap::new();
    for f in &factors {
        for p in &f.ports {
            *port_counts.entry(p.label.as_view()).or_insert(0) += 1;
        }
    }
    let mut active_factors: Vec<&Factor> = Vec::with_capacity(factors.len());
    let mut peeled_atoms: Vec<Atom> = Vec::new();
    for f in &factors {
        let is_simple = matches!(
            f.kind,
            Kind::Metric(_) | Kind::Vector(..) | Kind::Embed(..) | Kind::EmbedVector(..)
        );
        let all_open_safe = is_simple
            && !f.ports.is_empty()
            && f.ports.iter().all(|p| {
                port_counts.get(&p.label.as_view()).copied().unwrap_or(0) == 1
                    && !matches!(
                        p.label.as_view(),
                        AtomView::Var(s) if s.get_symbol().get_name().starts_with("dumm")
                    )
                    && !in_chart(p.label.as_view(), NORMAL_CHART)
                    && !in_chart(p.label.as_view(), OPEN_CHART)
            });
        if all_open_safe {
            peeled_atoms.push(factor_atom(f, hat));
        } else {
            active_factors.push(f);
        }
    }
    let scalar = if scalars.is_empty() {
        pure_scalar
    } else {
        pure_scalar * Atom::mul_many(scalars)
    };
    let mut inert = if dots.is_empty() {
        inert_tensors
    } else {
        inert_tensors * Atom::mul_many(dots)
    };
    if !peeled_atoms.is_empty() {
        let peeled = Atom::mul_many(peeled_atoms);
        inert = if inert == Atom::num(1) {
            peeled
        } else {
            inert * peeled
        };
    }
    if active_factors.is_empty() {
        return PartialContraction::Done(scalar, inert);
    }
    let lorentz_struct = Atom::mul_many(
        active_factors
            .iter()
            .map(|f| factor_atom(f, hat))
            .collect::<Vec<_>>(),
    );
    if vanishes_by_antisymmetry(lorentz_struct.as_view()) {
        return PartialContraction::Zero;
    }
    let has_opaque = active_factors
        .iter()
        .any(|f| matches!(f.kind, Kind::Opaque));
    let mut eps_count = 0usize;
    let mut eps_non_barred = false;
    let mink_sym = Minkowski::selfless_symbol();
    let full_dim = Atom::var(GS.dim);
    let hat_dim = Atom::var(hat);
    for f in &active_factors {
        if matches!(f.kind, Kind::Epsilon) {
            eps_count += 1;
            if f.ports
                .iter()
                .any(|p| space(p.dim.as_view(), hat) != Some(Space::Bar))
            {
                eps_non_barred = true;
            }
            // Also check any compact vector argument inside the epsilon atom:
            // only pure 4D (Bar) vectors are final under Idenso's rewrite_single_factor.
            if let Some(atom) = &f.atom {
                atom.as_view().visitor(&mut |n| {
                    if let AtomView::Fun(g) = n
                        && g.get_symbol() == mink_sym
                        && g.get_nargs() >= 1
                    {
                        let d = g.get(0);
                        if d == full_dim.as_view() || d == hat_dim.as_view() {
                            eps_non_barred = true;
                        }
                        return false;
                    }
                    true
                });
            }
        }
    }
    if !skipped && !has_opaque && eps_count <= 1 && !eps_non_barred {
        let full_struct = if inert == Atom::num(1) {
            lorentz_struct
        } else if lorentz_struct == Atom::num(1) {
            inert
        } else {
            lorentz_struct * inert
        };
        PartialContraction::Done(scalar, full_struct)
    } else {
        PartialContraction::Residual {
            scalar,
            inert,
            lorentz_struct,
        }
    }
}
