//! The numerator pipeline of a BMHV forest node: the prefactors collected
//! before the tensor reduction, the Dirac algebra before the integration.
//!
//! After the topology canonicalisation every monomial of a Vakint term's
//! numerator is `A * T`: `T` the factors that hold a loop momentum
//! (`k(i, mink(d, x))`, a power of one, a Vakint scalar product with a loop
//! momentum), `A` the rest (Dirac matrices, projectors, the embeddings
//! `PiBar`/`PiHat`, external momenta, spectator aliases, scalars). The labels
//! that `T` shares with `A` are its slots. With the slots renamed to fixed
//! labels `s_1 .. s_n` (in the order of the loop momentum that carries them),
//! `T` is a key and the numerator is `sum_r A_r T_r`.
//!
//! 1. Each distinct `(integral, T_r)` is reduced by Vakint ONCE, as
//!    `slots(mink(d, s_1), .., mink(d, s_n)) * T_r` with `slots` an opaque
//!    tensor of our namespace (process-wide memo). The labels of the table
//!    other than the slots are moved into a reserved range, so they never
//!    meet a label of a prefactor.
//! 2. Every term of the table `slots(a_1..a_n) * rest * m` (with `m` its loop
//!    scalar monomial) gives `A_r[s_i -> a_i] * rest`, free of loop
//!    momenta. The prefactors of one `(integral, m)` are summed and go
//!    through the scheme's algebra after integration (spectators restored,
//!    Vakint's names restored, `collect_structures`, the split guard,
//!    Idenso's BMHV algebra once per distinct structure, `d -> 4 - 2 eps`,
//!    `dh -> -2 eta`): the coefficient `c_m`.
//! 3. The integration receives `sum_m m eps^-P alias_m` (see
//!    [`CoefficientAliases::alias_scalar`]), and the aliases are put back
//!    after it.
//!
//! Exact: the value is linear in the prefactors; the tensor reduction of
//! `T_r` does not depend on what its slots are contracted with; the algebra
//! is linear over scalar coefficients and does not act on loop momenta; the
//! substitutions of `d` and `dh` commute with the product by an integral (a
//! Laurent series in `eps` alone).

use std::{
    collections::{BTreeMap, HashMap},
    sync::{
        Arc, LazyLock, Mutex,
        atomic::{AtomicUsize, Ordering},
    },
};

use color_eyre::Result;
use eyre::eyre;
use spenso::structure::{
    abstract_index::AIND_SYMBOLS,
    representation::{BaseRepName, Minkowski},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
    function,
    id::Replacement,
};
use vakint::{Vakint, VakintExpression, VakintSettings, VakintTerm};

use super::coefficient_alias::{CoefficientAliases, integral_loops, loop_scalar_exponents};
use super::open_slots::{self, ParsedTable, TableTerm};
use crate::{
    utils::GS,
    uv::{
        index_guards,
        lorentz::{LorentzCtx, LorentzError},
    },
};

/// The labels of the pipeline are `uv(SLOT_CHART, i)` (the slots `s_i` and the
/// labels bound inside a loop tensor) and `uv(TABLE_CHART, j)` (the labels
/// bound inside a reduced table): an index chart no topology uses (topology
/// orders are small) and that Vakint never numbers, so neither Vakint's nor
/// GammaLoop's fresh labels can meet them.
pub(crate) const SLOT_CHART: i64 = 65_535;
pub(super) const TABLE_CHART: i64 = 65_534;
const SLOT_BASE: i64 = 0;
const TABLE_BASE: i64 = 0;

/// Counters of the process-wide memos (hits, misses).
pub(crate) struct MemoCounters {
    pub hits: AtomicUsize,
    pub misses: AtomicUsize,
}

pub(crate) static TENSOR_MEMO_COUNTS: MemoCounters = MemoCounters {
    hits: AtomicUsize::new(0),
    misses: AtomicUsize::new(0),
};
/// Process-wide counts and nanoseconds of the scheme's algebra on structures
/// (`lorentz::collect_structures_keyed` and the algebra after it), for the
/// trace: monomials split off, distinct as written, distinct up to summed
/// labels; nanoseconds splitting, keying, in Idenso's algebra.
pub(crate) static STRUCTURE_STATS: [AtomicUsize; 10] = [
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

pub(crate) fn structure_stat(index: usize, value: usize) {
    STRUCTURE_STATS[index].fetch_add(value, Ordering::Relaxed);
}

fn structure_stats() -> [usize; 10] {
    std::array::from_fn(|i| STRUCTURE_STATS[i].load(Ordering::Relaxed))
}

pub(crate) static ALGEBRA_MEMO_COUNTS: MemoCounters = MemoCounters {
    hits: AtomicUsize::new(0),
    misses: AtomicUsize::new(0),
};

static TENSOR_MEMO: LazyLock<Mutex<HashMap<String, Atom>>> =
    LazyLock::new(|| Mutex::new(HashMap::new()));
static ALGEBRA_MEMO: LazyLock<Mutex<HashMap<String, Atom>>> =
    LazyLock::new(|| Mutex::new(HashMap::new()));
static ALGEBRA_SPLIT_MEMO: LazyLock<
    Mutex<HashMap<(Symbol, usize, Atom), Arc<Vec<(Atom, Atom)>>>>,
> = LazyLock::new(|| Mutex::new(HashMap::new()));
static ALGEBRA_SPLIT_BUDGET: open_slots::MemoBudget = open_slots::MemoBudget::new();

/// Exact integer value of a small natural rational atom without string
/// formatting.
#[inline]
fn small_int(view: AtomView<'_>) -> Option<i64> {
    let AtomView::Num(n) = view else {
        return None;
    };
    match n.get_coeff_view() {
        symbolica::coefficient::CoefficientView::Natural(num, 1, 0, _) => Some(num),
        _ => None,
    }
}

/// The algebra's result for `structure` from the process-wide memo, pre-split
/// into `(scalar_coeff, bound_normalized_structure)` pairs (already expanded
/// and antisymmetry-filtered). Keyed by `(hat, max_split_gammas, structure)`
/// with zero string formatting and zero `check_split_cost` walk on hits.
pub(crate) fn memoized_algebra_split(
    structure: &Atom,
    hat: Symbol,
    max_split_gammas: usize,
    compute: impl FnOnce(&Atom) -> Result<Atom>,
) -> Result<Arc<Vec<(Atom, Atom)>>> {
    let key = (hat, max_split_gammas, structure.clone());
    if let Some(found) = ALGEBRA_SPLIT_MEMO.lock().unwrap().get(&key) {
        ALGEBRA_MEMO_COUNTS.hits.fetch_add(1, Ordering::Relaxed);
        return Ok(found.clone());
    }
    ALGEBRA_MEMO_COUNTS.misses.fetch_add(1, Ordering::Relaxed);
    let value = compute(structure)?;
    let mut raw = Vec::new();
    let expanded = index_guards::expand("reduced structure", value.as_view())?;
    crate::uv::lorentz::tensor_monomials(expanded.as_view(), &mut raw);
    let mut grouped: HashMap<Atom, Vec<Atom>> = HashMap::new();
    for (c, m) in raw {
        if c.is_zero() || open_slots::vanishes_by_antisymmetry(m.as_view()) {
            continue;
        }
        let (metric_scale, m) = open_slots::contract_isolated_metric_squares(&m, hat);
        if metric_scale.is_zero() || open_slots::vanishes_by_antisymmetry(m.as_view()) {
            continue;
        }
        let (sign, norm) = open_slots::bound_normal_form_signed(&m);
        if sign.is_zero() {
            continue;
        }
        let mut sc = if metric_scale == Atom::num(1) {
            c
        } else {
            c * metric_scale
        };
        if sign != Atom::num(1) {
            sc = sc * sign;
        }
        grouped.entry(norm).or_default().push(sc);
    }
    let mut pairs = Vec::with_capacity(grouped.len());
    for (m, cs) in grouped {
        let sum = Atom::add_many(cs);
        if !sum.is_zero() {
            pairs.push((sum, m));
        }
    }
    let bytes = structure.as_view().get_byte_size()
        + pairs
            .iter()
            .map(|(c, m)| c.as_view().get_byte_size() + m.as_view().get_byte_size() + 32)
            .sum::<usize>()
        + 64;
    let pairs = Arc::new(pairs);
    open_slots::insert_within_budget(
        &mut ALGEBRA_SPLIT_MEMO.lock().unwrap(),
        &ALGEBRA_SPLIT_BUDGET,
        key,
        pairs.clone(),
        bytes,
    );
    Ok(pairs)
}

/// The algebra's result for `structure` from the process-wide memo, keyed by
/// the exact text of the structure and of the algebra's settings (equal
/// input, equal output: the labels of the result are those the algebra gives
/// for this text).
pub(crate) fn memoized_algebra(
    structure: &Atom,
    settings_key: &str,
    compute: impl FnOnce(&Atom) -> Result<Atom>,
) -> Result<Atom> {
    let key = format!("{settings_key}|{}", structure.to_canonical_string());
    if let Some(found) = ALGEBRA_MEMO.lock().unwrap().get(&key) {
        ALGEBRA_MEMO_COUNTS.hits.fetch_add(1, Ordering::Relaxed);
        return Ok(found.clone());
    }
    ALGEBRA_MEMO_COUNTS.misses.fetch_add(1, Ordering::Relaxed);
    let value = compute(structure)?;
    let bytes = key.len() + value.as_view().get_byte_size() + 64;
    open_slots::insert_within_budget(
        &mut ALGEBRA_MEMO.lock().unwrap(),
        &ALGEBRA_BUDGET,
        key,
        value.clone(),
        bytes,
    );
    Ok(value)
}

fn slots_symbol() -> Symbol {
    spenso::tensor_symbol!("gammalooprs::prefactor_slots")
}

fn dummy(n: i64) -> Atom {
    function!(GS.uvaind, SLOT_CHART, n)
}

fn table_label(n: i64) -> Atom {
    function!(GS.uvaind, TABLE_CHART, n)
}

/// Whether `view` is a label of the pipeline's charts.
fn is_reserved(view: AtomView<'_>) -> bool {
    if let AtomView::Fun(f) = view
        && f.get_symbol() == GS.uvaind
        && f.get_nargs() == 2
        && let Some(chart) = small_int(f.get(0))
    {
        return chart == SLOT_CHART
            || chart == TABLE_CHART
            || chart == super::open_slots::NORMAL_CHART
            || chart == super::open_slots::OPEN_CHART;
    }
    false
}

/// Whether `view` contains Vakint's loop momentum.
fn holds_loop_momentum(view: AtomView<'_>) -> bool {
    view.contains_symbol(vakint::symbols::S.k)
}

/// The Minkowski slots `mink(D, label)` of `view`: (label, dimension, loop
/// momentum number when the slot is the last argument of `k(i, slot)`).
fn slot_labels(view: AtomView<'_>, out: &mut Vec<(Atom, Atom, Option<i64>)>) {
    let minkowski = Minkowski::selfless_symbol();
    let k = vakint::symbols::S.k;
    view.visitor(&mut |part| {
        if let AtomView::Fun(f) = part {
            if f.get_symbol() == minkowski && f.get_nargs() == 2 {
                out.push((f.get(1).to_owned(), f.get(0).to_owned(), None));
                return false;
            }
            if f.get_symbol() == k
                && f.get_nargs() == 2
                && let AtomView::Fun(slot) = f.get(1)
                && slot.get_symbol() == minkowski
                && slot.get_nargs() == 2
            {
                let i = small_int(f.get(0));
                out.push((slot.get(1).to_owned(), slot.get(0).to_owned(), i));
                return false;
            }
        }
        true
    });
}

/// Whether `view` holds a label of the pipeline's charts (refused in a
/// prefactor).
fn holds_reserved_label(view: AtomView<'_>) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        if is_reserved(part) {
            found = true;
        }
        !found
    });
    found
}

/// Whether `view` is a name that Spenso's parser gave to a sum (`undo_trace`, `undo_chain`, components): it counts from
/// 1 000 000 in every expression, so the values of two nodes can hold the same one.
fn is_parser_name(view: AtomView<'_>) -> bool {
    matches!(view, AtomView::Fun(f) if f.get_symbol() == GS.dummyaind
        && f.get_nargs() == 1
        && i64::try_from(f.get(0)).is_ok_and(|n| n >= 1_000_000))
}

/// `value` with every label of the pipeline's charts, every name of Spenso's
/// parser and every Spenso dummy
/// label (bound labels of the canonical forms the algebra ran on) renamed to a
/// fresh GammaLoop dummy (process-wide counter), so that a node's value can enter an
/// enclosing node's prefactor without meeting the slots of that node. A fresh name that is none is refused
/// ([`index_guards::fresh_names`]).
pub(crate) fn release_reserved_labels(value: &Atom) -> Result<Atom> {
    let mut reserved: Vec<Atom> = Vec::new();
    value.as_view().visitor(&mut |part| {
        if is_reserved(part)
            || is_parser_name(part)
            || matches!(part, AtomView::Var(v) if v.get_symbol().has_tag(spenso::structure::abstract_index::DUMMY_INDEX_TAG))
        {
            let label = part.to_owned();
            if !reserved.contains(&label) {
                reserved.push(label);
            }
            return false;
        }
        true
    });
    if reserved.is_empty() {
        return Ok(value.clone());
    }
    let fresh = index_guards::fresh_names(
        index_guards::Site::Release,
        reserved.len(),
        [value.as_view()],
    )?;
    let replacements: Vec<Replacement> = reserved
        .iter()
        .zip(&fresh)
        .map(|(label, fresh)| Replacement::new(label.to_pattern(), fresh.to_pattern()))
        .collect();
    Ok(value.replace_multiple(&replacements))
}

/// The last step of a node's value: on the direct method the refusal of a name `dummy(N)` that did not stand in the
/// node's integrand before the parser (`written`, [`index_guards::leftover_names`]); then
/// [`release_reserved_labels`]; then on the direct method the refusal of a label
/// `uvind(..)` that is still there ([`LorentzError::UnreleasedLabel`]). Such a label comes from
/// [`super::integrated::Integrated::restore_numerator`] as `uvind(topology order, j)`: [`external_dots_in_components`]
/// writes every pair of external momenta in components, `j` from 60 000 (tables) and 62 000 (prefactors), with the same
/// numbers in disjoint components of one union. The algebra after the integration contracts each pair to a scalar
/// product; a pair that survived it would be summed with the one of a sibling once the two values are multiplied.
pub(crate) fn finish_labels(
    value: &Atom,
    lorentz: &LorentzCtx,
    written: &index_guards::Names,
) -> Result<Atom> {
    index_guards::pending()?;
    if lorentz.is_direct() {
        index_guards::copies("node_value", value.as_view(), &|_| false)?;
        index_guards::leftover_names(value.as_view(), written)?;
    }
    let value = release_reserved_labels(value)?;
    if lorentz.is_direct() && value.contains_symbol(GS.uvaind) {
        let term = match value.as_view() {
            AtomView::Add(sum) => sum.iter().find(|term| term.contains_symbol(GS.uvaind)),
            _ => None,
        }
        .unwrap_or(value.as_view());
        let mut label = None;
        term.visitor(&mut |part| {
            if label.is_none() && matches!(part, AtomView::Fun(f) if f.get_symbol() == GS.uvaind) {
                label = Some(part.to_canonical_string());
            }
            label.is_none()
        });
        return Err(LorentzError::UnreleasedLabel {
            label: label.unwrap_or_default(),
            term: term.to_canonical_string().chars().take(400).collect(),
        }
        .into());
    }
    Ok(value)
}

/// One Vakint term split into its loop tensors and prefactors.
pub(crate) struct CollectedTerm {
    pub integral: Atom,
    pub vectors: Vec<(String, i64)>,
    /// `T_r` (slots `dummy(SLOT_BASE + i)`), its slot count, `A_r`.
    pub groups: Vec<(Atom, usize, Atom)>,
    pub monomials: usize,
}

/// The loop-momentum factors the pipeline understands: `k(i, slot)`, a
/// Vakint scalar product `dot(u, v)` of momenta `k(i)`/`p(j)`, a positive
/// integer power of one of these (a loop momentum anywhere else, e.g.
/// inside an unknown function, is refused by [`split_monomial`]).
pub(crate) fn is_loop_form(view: AtomView<'_>) -> bool {
    let s = &vakint::symbols::S;
    let momentum = |v: AtomView<'_>| -> bool {
        matches!(v, AtomView::Fun(f) if (f.get_symbol() == s.k || f.get_symbol() == s.p)
            && f.get_nargs() == 1
            && !f.get(0).contains_symbol(s.k))
    };
    let base = |v: AtomView<'_>| -> bool {
        match v {
            AtomView::Fun(f) if f.get_symbol() == s.k && f.get_nargs() == 2 => {
                !f.get(0).contains_symbol(s.k) && !f.get(1).contains_symbol(s.k)
            }
            AtomView::Fun(f) if f.get_symbol() == s.dot && f.get_nargs() == 2 => {
                momentum(f.get(0)) && momentum(f.get(1))
            }
            _ => false,
        }
    };
    match view {
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            base(b) && matches!(small_int(e), Some(n) if n > 0)
        }
        other => base(other),
    }
}

/// Whether `view` is or contains a Spenso dual/wrapper index head (`dind`,
/// `uind`, `selfdualind`, `openind`) that cannot be renamed as a plain
/// abstract Minkowski label.
fn has_slot_wrapper(view: AtomView<'_>) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        if let AtomView::Fun(f) = part {
            let s = f.get_symbol();
            if s == AIND_SYMBOLS.dind
                || s == AIND_SYMBOLS.uind
                || s == AIND_SYMBOLS.selfdualind
                || s == AIND_SYMBOLS.openind
            {
                found = true;
                return false;
            }
        }
        true
    });
    found
}

/// Summary of a Minkowski slot label's occurrences inside a prefactor.
#[derive(Clone, Debug)]
struct PrefactorMinkSlot {
    dim: Atom,
    count: usize,
    dim_mismatch: bool,
    in_pow: bool,
    ambiguous_in_add: bool,
    has_concrete_or_wrapped: bool,
}

impl PrefactorMinkSlot {
    fn merge_mul(&mut self, other: PrefactorMinkSlot) {
        if self.dim != other.dim {
            self.dim_mismatch = true;
        }
        self.count = self.count.saturating_add(other.count);
        self.dim_mismatch |= other.dim_mismatch;
        self.in_pow |= other.in_pow;
        self.ambiguous_in_add |= other.ambiguous_in_add;
        self.has_concrete_or_wrapped |= other.has_concrete_or_wrapped;
    }
}

/// Compactly classify every Minkowski slot `mink(dim, label)` in a prefactor
/// expression without ever expanding powers (`Pow`) or losing per-summand
/// additive structure (`Add`).
fn collect_prefactor_mink_slots(
    view: AtomView<'_>,
    mult: usize,
    in_pow: bool,
    wrapped: bool,
    out: &mut HashMap<Atom, PrefactorMinkSlot>,
) {
    let minkowski = Minkowski::selfless_symbol();
    if !view.contains_symbol(minkowski) {
        return;
    }
    match view {
        AtomView::Mul(m) => {
            for factor in m.iter() {
                collect_prefactor_mink_slots(factor, mult, in_pow, wrapped, out);
            }
        }
        AtomView::Pow(p) => {
            let (base, exp) = p.get_base_exp();
            if base.contains_symbol(minkowski) {
                let eff_mult = small_int(exp)
                    .and_then(|n| if n > 0 { usize::try_from(n).ok() } else { None })
                    .and_then(|n| mult.checked_mul(n))
                    .unwrap_or(usize::MAX);
                collect_prefactor_mink_slots(base, eff_mult, true, wrapped, out);
            }
            if exp.contains_symbol(minkowski) {
                collect_prefactor_mink_slots(exp, usize::MAX, true, wrapped, out);
            }
        }
        AtomView::Add(sum) => {
            let mut branches: Vec<HashMap<Atom, PrefactorMinkSlot>> = Vec::new();
            let mut all_labels: Vec<Atom> = Vec::new();
            let mut seen = std::collections::HashSet::new();
            for term in sum.iter() {
                let mut branch = HashMap::new();
                collect_prefactor_mink_slots(term, mult, in_pow, wrapped, &mut branch);
                for lbl in branch.keys() {
                    if seen.insert(lbl.clone()) {
                        all_labels.push(lbl.clone());
                    }
                }
                branches.push(branch);
            }
            for lbl in all_labels {
                let mut first: Option<PrefactorMinkSlot> = None;
                let mut consistent = true;
                for branch in &branches {
                    match branch.get(&lbl) {
                        None => {
                            consistent = false;
                        }
                        Some(info) => match &mut first {
                            None => first = Some(info.clone()),
                            Some(f) => {
                                if f.dim != info.dim || f.count != info.count {
                                    consistent = false;
                                }
                                if f.dim != info.dim {
                                    f.dim_mismatch = true;
                                }
                                f.in_pow |= info.in_pow;
                                f.ambiguous_in_add |= info.ambiguous_in_add;
                                f.has_concrete_or_wrapped |= info.has_concrete_or_wrapped;
                                f.dim_mismatch |= info.dim_mismatch;
                            }
                        },
                    }
                }
                let mut merged = first.expect("label came from at least one branch");
                if !consistent {
                    merged.ambiguous_in_add = true;
                }
                match out.get_mut(&lbl) {
                    Some(existing) => existing.merge_mul(merged),
                    None => {
                        out.insert(lbl, merged);
                    }
                }
            }
        }
        AtomView::Fun(fun) => {
            let sym = fun.get_symbol();
            if sym == minkowski && fun.get_nargs() == 2 {
                let dim = fun.get(0).to_owned();
                let lbl = fun.get(1);
                let bad = wrapped
                    || open_slots::is_concrete_slot_label(lbl)
                    || has_slot_wrapper(lbl);
                let entry = PrefactorMinkSlot {
                    dim,
                    count: mult,
                    dim_mismatch: false,
                    in_pow,
                    ambiguous_in_add: false,
                    has_concrete_or_wrapped: bad,
                };
                let lbl_owned = lbl.to_owned();
                match out.get_mut(&lbl_owned) {
                    Some(existing) => existing.merge_mul(entry),
                    None => {
                        out.insert(lbl_owned, entry);
                    }
                }
            } else {
                let next_wrapped = wrapped
                    || sym == AIND_SYMBOLS.dind
                    || sym == AIND_SYMBOLS.uind
                    || sym == AIND_SYMBOLS.selfdualind
                    || sym == AIND_SYMBOLS.openind;
                for arg in fun.iter() {
                    collect_prefactor_mink_slots(arg, mult, in_pow, next_wrapped, out);
                }
            }
        }
        _ => {}
    }
}

/// Slot-scoped replacement of Minkowski labels: replaces `mink(dim, old)` with
/// `mink(dim, new)` strictly inside 2-argument `mink(...)` slots matching BOTH
/// `dim` and `old`, leaving non-Minkowski slots (`coad`, `bis`, etc.) and bare
/// scalar occurrences untouched.
fn replace_mink_labels_scoped(
    atom: &Atom,
    map: &HashMap<(Atom, Atom), Atom>,
) -> Atom {
    if map.is_empty() {
        return atom.clone();
    }
    let minkowski = Minkowski::selfless_symbol();
    if !atom.contains_symbol(minkowski) {
        return atom.clone();
    }
    let views: HashMap<(AtomView<'_>, AtomView<'_>), AtomView<'_>> = map
        .iter()
        .map(|((d, l), v)| ((d.as_view(), l.as_view()), v.as_view()))
        .collect();
    atom.replace_map(|view, _, out| {
        if let AtomView::Fun(fun) = view
            && fun.get_symbol() == minkowski
            && fun.get_nargs() == 2
            && let Some(&replacement) = views.get(&(fun.get(0), fun.get(1)))
        {
            **out = FunctionBuilder::new(minkowski)
                .add_arg(fun.get(0))
                .add_arg(replacement)
                .finish();
        }
    })
}

/// The split of one monomial into `(T, slots, A)` with the slots renamed.
/// Guards concrete indices, wrapper indices, typed multiplicities, cross-space
/// collisions and huge power exponents BEFORE splitting, and renames strictly
/// inside typed Minkowski slots.
fn split_monomial(monomial: AtomView<'_>) -> Result<(Atom, usize, Atom)> {
    let s = &vakint::symbols::S;
    let minkowski = Minkowski::selfless_symbol();
    let factors: Vec<AtomView<'_>> = match monomial {
        AtomView::Mul(m) => m.iter().collect(),
        other => vec![other],
    };
    let mut loop_part = Atom::num(1);
    let mut prefactor = Atom::num(1);
    // label -> (dim, count, first_owner_loop)
    let mut loop_slots: HashMap<Atom, (Atom, usize, Option<i64>)> = HashMap::new();
    let mut prefactor_slots: HashMap<Atom, PrefactorMinkSlot> = HashMap::new();
    for f in factors {
        if holds_loop_momentum(f) {
            if !is_loop_form(f) {
                return Err(eyre!(
                    "a loop momentum inside a factor that is not k(i, slot), a scalar product of momenta or a power of these: {}",
                    f.to_canonical_string()
                ));
            }
            let (base, times) = if let AtomView::Pow(p) = f {
                let (b, e) = p.get_base_exp();
                if e.contains_symbol(s.k) || !matches!(e, AtomView::Num(_)) {
                    return Err(eyre!(
                        "a loop momentum in an exponent: {}",
                        f.to_canonical_string()
                    ));
                }
                let Some(n) = small_int(e).and_then(|v| (v > 0).then(|| usize::try_from(v).ok()).flatten()) else {
                    return Err(eyre!(
                        "loop momentum exponent out of supported positive integer range: {}",
                        f.to_canonical_string()
                    ));
                };
                (b, n)
            } else {
                (f, 1usize)
            };
            if let AtomView::Fun(fun) = base
                && fun.get_symbol() == s.k
                && fun.get_nargs() == 2
            {
                let owner = small_int(fun.get(0));
                let arg = fun.get(1);
                if let AtomView::Fun(slot) = arg
                    && slot.get_symbol() == minkowski
                    && slot.get_nargs() == 2
                {
                    let dim = slot.get(0).to_owned();
                    let label_view = slot.get(1);
                    if open_slots::is_concrete_slot_label(label_view)
                        || has_slot_wrapper(label_view)
                    {
                        return Err(eyre!(
                            "concrete or wrapped Minkowski slot label in loop momentum: {}",
                            f.to_canonical_string()
                        ));
                    }
                    if is_reserved(label_view) {
                        return Err(eyre!(
                            "loop momentum holds a label of the pipeline's charts: {}",
                            f.to_canonical_string()
                        ));
                    }
                    let label = label_view.to_owned();
                    match loop_slots.get_mut(&label) {
                        Some((prev_dim, count, _)) => {
                            if *prev_dim != dim {
                                return Err(eyre!(
                                    "loop Minkowski slot label {} appears with mismatched dimensions ({} vs {}): {}",
                                    label.to_canonical_string(),
                                    prev_dim.to_canonical_string(),
                                    dim.to_canonical_string(),
                                    monomial.to_canonical_string()
                                ));
                            }
                            let Some(next) = count.checked_add(times) else {
                                return Err(eyre!(
                                    "loop Minkowski slot multiplicity overflow for {}: {}",
                                    label.to_canonical_string(),
                                    monomial.to_canonical_string()
                                ));
                            };
                            *count = next;
                        }
                        None => {
                            loop_slots.insert(label.clone(), (dim, times, owner));
                        }
                    }
                    if loop_slots[&label].1 > 2 {
                        return Err(eyre!(
                            "a loop Minkowski slot label occurs {} times (> 2) in the loop part: {}",
                            loop_slots[&label].1,
                            monomial.to_canonical_string()
                        ));
                    }
                } else if matches!(arg, AtomView::Fun(g) if g.get_symbol() == s.dot_dummy_ind)
                    && !open_slots::has_concrete_slot(arg)
                {
                    // Vakint scalar dot dummy on k(i, dot_dummy_ind(n)): no Minkowski slot.
                } else {
                    return Err(eyre!(
                        "unsupported slot argument on loop momentum: {}",
                        f.to_canonical_string()
                    ));
                }
            } else if open_slots::has_concrete_slot(base) {
                return Err(eyre!(
                    "concrete slot inside loop scalar product: {}",
                    f.to_canonical_string()
                ));
            }
            loop_part *= f.to_owned();
        } else {
            collect_prefactor_mink_slots(f, 1, false, false, &mut prefactor_slots);
            prefactor *= f.to_owned();
        }
    }
    if holds_reserved_label(prefactor.as_view()) {
        return Err(eyre!(
            "a prefactor holds a label of the pipeline's charts: {}",
            monomial.to_canonical_string()
        ));
    }
    // Classify every loop Minkowski label by typed `(m_loop, m_pref)` and dimension:
    // only `(1, 1)` (shared slot, matching dim, non-pow, unambiguous), `(2, 0)`
    // (internal loop contraction) and `(1, 0)` (open external loop index) are valid.
    let mut shared: Vec<(Option<i64>, String, String, Atom, Atom)> = Vec::new();
    let mut internal: Vec<(String, Atom, Atom)> = Vec::new();
    for (label, (loop_dim, loop_count, owner)) in loop_slots {
        if let Some(pref_info) = prefactor_slots.get(&label) {
            if pref_info.has_concrete_or_wrapped
                || pref_info.in_pow
                || pref_info.ambiguous_in_add
                || pref_info.dim_mismatch
            {
                return Err(eyre!(
                    "shared Minkowski slot label {} is concrete, wrapped, under a power, or inconsistent across summands in prefactor: {}",
                    label.to_canonical_string(),
                    monomial.to_canonical_string()
                ));
            }
            if pref_info.dim != loop_dim {
                return Err(eyre!(
                    "Minkowski slot label {} has mismatched dimensions between loop part ({}) and prefactor ({}): {}",
                    label.to_canonical_string(),
                    loop_dim.to_canonical_string(),
                    pref_info.dim.to_canonical_string(),
                    monomial.to_canonical_string()
                ));
            }
            if loop_count != 1 || pref_info.count != 1 {
                return Err(eyre!(
                    "shared Minkowski slot label {} has invalid multiplicities (loop={loop_count}, prefactor={}): {}",
                    label.to_canonical_string(),
                    pref_info.count,
                    monomial.to_canonical_string()
                ));
            }
            let dim_str = loop_dim.to_canonical_string();
            let lbl_str = label.to_canonical_string();
            shared.push((owner, dim_str, lbl_str, label, loop_dim));
        } else if loop_count == 2 {
            let lbl_str = label.to_canonical_string();
            internal.push((lbl_str, label, loop_dim));
        } else if loop_count != 1 {
            return Err(eyre!(
                "invalid loop slot multiplicity {loop_count} for {}: {}",
                label.to_canonical_string(),
                monomial.to_canonical_string()
            ));
        }
    }
    shared.sort_by(|a, b| (a.0, &a.1, &a.2).cmp(&(b.0, &b.1, &b.2)));
    internal.sort_by(|a, b| a.0.cmp(&b.0));

    let mut loop_map: HashMap<(Atom, Atom), Atom> = HashMap::new();
    let mut pref_map: HashMap<(Atom, Atom), Atom> = HashMap::new();
    for (i, (_, _, _, label, dim)) in shared.iter().enumerate() {
        let target = dummy(SLOT_BASE + i as i64);
        loop_map.insert((dim.clone(), label.clone()), target.clone());
        pref_map.insert((dim.clone(), label.clone()), target);
    }
    let n = shared.len() as i64;
    for (j, (_, label, dim)) in internal.iter().enumerate() {
        loop_map.insert((dim.clone(), label.clone()), dummy(SLOT_BASE + n + j as i64));
    }
    let loop_part = replace_mink_labels_scoped(&loop_part, &loop_map);
    let prefactor = replace_mink_labels_scoped(&prefactor, &pref_map);
    Ok((loop_part, shared.len(), prefactor))
}

/// Every term of `expression` split into loop tensors and prefactors
/// (step 1 of the module). A loop momentum in an exponent, or a slot label
/// of a prefactor already reserved, is refused.
pub(crate) fn collect(expression: &VakintExpression) -> Result<Vec<CollectedTerm>> {
    let mut out = Vec::new();
    for term in &expression.0 {
        let expanded = index_guards::expand("numerator", term.numerator.as_view())?;
        let monomials: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(a) => a.iter().collect(),
            other => vec![other],
        };
        let mut index: HashMap<Atom, usize> = HashMap::new();
        let mut groups: Vec<(Atom, usize, Vec<Atom>)> = Vec::new();
        let count = monomials.len();
        for monomial in monomials {
            if monomial.is_zero() {
                continue;
            }
            let (loop_part, slots, prefactor) = split_monomial(monomial)?;
            let prefactor = external_dots_in_components(&prefactor, 62_000);
            match index.get(&loop_part) {
                Some(&r) => groups[r].2.push(prefactor),
                None => {
                    index.insert(loop_part.clone(), groups.len());
                    groups.push((loop_part, slots, vec![prefactor]));
                }
            }
        }
        out.push(CollectedTerm {
            integral: term.integral.clone(),
            vectors: term.vectors.clone(),
            groups: groups
                .into_iter()
                .map(|(t, n, a)| (t, n, Atom::add_many(a)))
                .collect(),
            monomials: count,
        });
    }
    Ok(out)
}

/// The Vakint tensor reduction of `slots(s_1..s_n) * loop_part` for the
/// term's integral, from the process-wide memo; every label of the table
/// that is not a slot is moved to the reserved range of tables. An index in a
/// denominator is refused by name before it.
pub(crate) fn reduced_table(
    vakint: &Vakint,
    settings: &VakintSettings,
    integral: &Atom,
    vectors: &[(String, i64)],
    loop_part: &Atom,
    slots: usize,
) -> Result<(Option<String>, Atom)> {
    let key = format!(
        "{}|{:?}|{}|{}",
        integral.to_canonical_string(),
        vectors,
        slots,
        loop_part.to_canonical_string()
    );
    if let Some(found) = TENSOR_MEMO.lock().unwrap().get(&key) {
        TENSOR_MEMO_COUNTS.hits.fetch_add(1, Ordering::Relaxed);
        return Ok((Some(key), found.clone()));
    }
    index_guards::no_index_below("index in a denominator, reduced_table", loop_part.as_view())?;
    TENSOR_MEMO_COUNTS.misses.fetch_add(1, Ordering::Relaxed);
    let full = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
    let minkowski = Minkowski::selfless_symbol();
    let head = (0..slots).fold(
        symbolica::atom::FunctionBuilder::new(slots_symbol()),
        |builder, i| builder.add_arg(function!(minkowski, &full, dummy(SLOT_BASE + i as i64))),
    );
    let head = if slots == 0 {
        Atom::num(1)
    } else {
        head.finish()
    };
    let mut expression = VakintExpression(vec![VakintTerm {
        integral: integral.clone(),
        numerator: head * loop_part,
        vectors: vectors.to_vec(),
    }]);
    idenso::strict::owned_by_vakint(|| expression.tensor_reduce(vakint, settings))?;
    let table = Atom::add_many(
        expression
            .0
            .into_iter()
            .map(|t| t.numerator)
            .collect::<Vec<_>>(),
    )
    .expand();
    let table = external_dots_in_components(&table, 60_000);
    // Bound labels of the table (in Minkowski slots, not a slot of `T`).
    let mut labels = Vec::new();
    slot_labels(table.as_view(), &mut labels);
    let slot_atoms: Vec<Atom> = (0..slots).map(|i| dummy(SLOT_BASE + i as i64)).collect();
    // (an open label of the loop tensor, e.g. an external index on a loop
    // momentum, is kept: only the reduction's own labels are bound)
    let mut input_labels = Vec::new();
    slot_labels(loop_part.as_view(), &mut input_labels);
    let mut bound: Vec<Atom> = labels
        .into_iter()
        .map(|(l, _, _)| l)
        .filter(|l| !slot_atoms.contains(l))
        .filter(|l| !input_labels.iter().any(|(m, _, _)| m == l))
        .collect();
    bound.sort_by_cached_key(|l| l.to_canonical_string());
    bound.dedup();
    let replacements: Vec<Replacement> = bound
        .iter()
        .enumerate()
        .map(|(j, l)| {
            Replacement::new(
                l.to_pattern(),
                table_label(TABLE_BASE + j as i64).to_pattern(),
            )
        })
        .collect();
    let table = table.replace_multiple(&replacements);
    let bytes = key.len() + table.as_view().get_byte_size() + 64;
    open_slots::insert_within_budget(
        &mut TENSOR_MEMO.lock().unwrap(),
        &TENSOR_BUDGET,
        key.clone(),
        table.clone(),
        bytes,
    );
    Ok((Some(key), table))
}

/// Vakint's scalar products of external momenta `dot(p(i), p(j))` (and their
/// powers) in components, `p(i, dot_dummy_ind(n)) p(j, dot_dummy_ind(n))`
/// with labels of their own, so that the restoration of GammaLoop's names
/// writes them as contracted momenta for the scheme's algebra. A power that is no
/// natural number has no such form: the evaluation refuses it.
pub(crate) fn external_dots_in_components(table: &Atom, base: i64) -> Atom {
    // labels of their own per summand (bound there): numbered from `base`
    // again in every summand, so the numbers stay small
    if let AtomView::Add(sum) = table.as_view() {
        return Atom::add_many(
            sum.iter()
                .map(|summand| external_dots_in_summand(&summand.to_owned(), base))
                .collect::<Vec<_>>(),
        );
    }
    external_dots_in_summand(table, base)
}

fn external_dots_in_summand(table: &Atom, base: i64) -> Atom {
    let s = &vakint::symbols::S;
    let mut next = base;
    let mut components = |a: AtomView<'_>, b: AtomView<'_>| -> Option<Atom> {
        let momentum = |v: AtomView<'_>| -> Option<Atom> {
            if let AtomView::Fun(f) = v
                && f.get_symbol() == s.p
                && f.get_nargs() == 1
            {
                Some(f.get(0).to_owned())
            } else {
                None
            }
        };
        let (i, j) = (momentum(a)?, momentum(b)?);
        next += 1;
        Some(
            function!(s.p, &i, function!(s.dot_dummy_ind, next))
                * function!(s.p, &j, function!(s.dot_dummy_ind, next)),
        )
    };
    table.replace_map(|view, _, out| {
        let (dot, power) = match view {
            AtomView::Pow(p) => {
                let (b, e) = p.get_base_exp();
                match small_int(e) {
                    Some(n) if n > 0 => (b, n),
                    _ => (b, 0),
                }
            }
            other => (other, 1),
        };
        if let AtomView::Fun(f) = dot
            && f.get_symbol() == s.dot
            && f.get_nargs() == 2
        {
            if power == 0 {
                if components(f.get(0), f.get(1)).is_some() {
                    index_guards::refuse_later("power of a scalar product", dot, view);
                    **out = view.to_owned();
                }
                return;
            }
            let mut product = Atom::num(1);
            for _ in 0..power {
                match components(f.get(0), f.get(1)) {
                    Some(c) => product *= c,
                    None => return,
                }
            }
            **out = product;
        }
    })
}

/// The terms of a reduced table contracted into the prefactor: for each
/// summand `c * slots(a_1..a_n) * m` of `table` (with `m` its factors that
/// hold a loop momentum), `(m, c * A[s_i -> a_i])`.
pub(crate) fn contract(
    table: &Atom,
    slots: usize,
    prefactor: &Atom,
    restore: &dyn Fn(Atom) -> Atom,
) -> Result<Vec<(Atom, Atom)>> {
    let head = slots_symbol();
    let minkowski = Minkowski::selfless_symbol();
    let summands: Vec<AtomView<'_>> = match table.as_view() {
        AtomView::Add(a) => a.iter().collect(),
        other => vec![other],
    };
    let mut out = Vec::with_capacity(summands.len());
    for summand in summands {
        if summand.is_zero() {
            continue;
        }
        let factors: Vec<AtomView<'_>> = match summand {
            AtomView::Mul(m) => m.iter().collect(),
            other => vec![other],
        };
        // as in `parse_table`: before the loop momenta are gone
        index_guards::whole_row("names of a table row", &[], summand)?;
        let mut monomial = Atom::num(1);
        let mut rest = Atom::num(1);
        let mut args: Option<Vec<Atom>> = None;
        for f in factors {
            if let AtomView::Fun(fun) = f
                && fun.get_symbol() == head
            {
                if args.is_some() || fun.get_nargs() != slots {
                    return Err(eyre!(
                        "the tensor reduction changed the slot tensor: {}",
                        summand.to_canonical_string()
                    ));
                }
                let mut labels = Vec::with_capacity(slots);
                for a in fun.iter() {
                    let AtomView::Fun(slot) = a else {
                        return Err(eyre!(
                            "a slot without a representation: {}",
                            a.to_canonical_string()
                        ));
                    };
                    if slot.get_symbol() != minkowski || slot.get_nargs() != 2 {
                        return Err(eyre!(
                            "a slot that is not Minkowski: {}",
                            a.to_canonical_string()
                        ));
                    }
                    labels.push(slot.get(1).to_owned());
                }
                args = Some(labels);
            } else if holds_loop_momentum(f) {
                monomial *= f.to_owned();
            } else {
                rest *= f.to_owned();
            }
        }
        let labels = match args {
            Some(labels) => labels,
            None if slots == 0 => Vec::new(),
            None => {
                return Err(eyre!(
                    "a term of the tensor reduction without the slot tensor: {}",
                    summand.to_canonical_string()
                ));
            }
        };
        let replacements: Vec<Replacement> = labels
            .iter()
            .enumerate()
            .map(|(i, l)| {
                Replacement::new(dummy(SLOT_BASE + i as i64).to_pattern(), l.to_pattern())
            })
            .collect();
        let contracted = if replacements.is_empty() {
            prefactor.clone()
        } else {
            prefactor.replace_multiple(&replacements)
        };
        // GammaLoop's names restored on the loop-free part of the table term
        // (the prefactor was restored once, before the contraction)
        out.push((
            loop_labels_as_dot_dummies(&monomial),
            restore(rest) * contracted,
        ));
    }
    Ok(out)
}

/// The loop momenta of a monomial written `k(i, dot_dummy_ind(n))`: a label
/// in a Minkowski slot or bare (`k(i, mink(D, x))`, `k(i, x)`) becomes a dot
/// dummy of its own (the monomial holds loop momenta only, so a label there
/// is a contraction between them).
pub(crate) fn loop_labels_as_dot_dummies(monomial: &Atom) -> Atom {
    let s = &vakint::symbols::S;
    let minkowski = Minkowski::selfless_symbol();
    monomial.replace_map(|view, _, out| {
        let AtomView::Fun(f) = view else {
            return;
        };
        if f.get_symbol() != s.k || f.get_nargs() != 2 {
            return;
        }
        let arg = f.get(1);
        if let AtomView::Fun(g) = arg
            && g.get_symbol() == s.dot_dummy_ind
        {
            return;
        }
        let label = match arg {
            AtomView::Fun(g) if g.get_symbol() == minkowski && g.get_nargs() == 2 => {
                g.get(1).to_owned()
            }
            other => other.to_owned(),
        };
        let n = 50_000 + label_number(&label);
        assert!(
            n < 1_000_000,
            "dot_dummy_ind label counter {n} reached alias dummy range (1_000_000)"
        );
        **out = function!(s.k, f.get(0), function!(s.dot_dummy_ind, n));
    })
}

/// A stable small number for a label (its insertion order in a process-wide map).
fn label_number(label: &Atom) -> i64 {
    static LABELS: LazyLock<Mutex<HashMap<Atom, i64>>> = LazyLock::new(|| Mutex::new(HashMap::new()));
    let mut known = LABELS.lock().unwrap();
    if let Some(&i) = known.get(label) {
        return i;
    }
    let next = known.len() as i64;
    known.insert(label.clone(), next);
    next
}

/// The coefficient of one loop-scalar monomial of one integral: the
/// bookkept terms by structure (already through the algebra, before the
/// substitutions of `d` and `dh`), the contracted terms for the present
/// algebra (fallback), and in the check mode the present path's contracted
/// terms.
#[derive(Default)]
pub(crate) struct Coefficient {
    pub done: HashMap<Atom, Vec<Atom>>,
    pub fallback: Vec<Atom>,
    pub old: Vec<Atom>,
}

/// The exponents of a loop-scalar monomial (`((i, j), power)` per scalar product).
pub(crate) type LoopExponents = Vec<((i64, i64), i64)>;
/// The coefficients of one integral: loop-scalar exponents -> coefficient.
pub(crate) type Coefficients = BTreeMap<LoopExponents, Coefficient>;
/// Per term of a node: its integral, its vectors and its coefficients by loop monomial.
pub(crate) type ContractedTerms = Vec<(Atom, Vec<(String, i64)>, Coefficients)>;
/// The parsed tables, restored, per (table key, topology order).
type ParsedTables = HashMap<(String, usize), Arc<ParsedTable>>;

pub(crate) fn present_path_raw() -> bool {
    static PRESENT: LazyLock<bool> =
        LazyLock::new(|| super::parse_bool_env("GAMMALOOP_BMHV_PRESENT_PATH", false));
    *PRESENT
}

/// With the check mode (or standalone to force the legacy path): whether the
/// present path's coefficients go on to the integration
/// (`GAMMALOOP_BMHV_PRESENT_PATH=1`).
pub(crate) fn present_path() -> bool {
    super::log_fast_path_switches_once();
    present_path_raw()
}

pub(crate) fn check_algebra_raw() -> bool {
    static CHECK: LazyLock<bool> =
        LazyLock::new(|| super::parse_bool_env("GAMMALOOP_BMHV_CHECK_ALGEBRA", false));
    *CHECK
}

/// Whether the decisive check runs (`GAMMALOOP_BMHV_CHECK_ALGEBRA=1`): both
/// paths on every node, every coefficient compared against an independent
/// non-memoised reference, returning an error on any difference.
pub(crate) fn check_algebra() -> bool {
    super::log_fast_path_switches_once();
    check_algebra_raw()
}

/// Sizes of one node's pipeline (for the trace).
#[derive(Debug, Default, Clone)]
pub(crate) struct PipelineSizes {
    pub monomials: usize,
    pub collected_bytes: usize,
    pub prefactors: usize,
    pub loop_tensors: usize,
    pub contracted_terms: usize,
    pub contracted_bytes: usize,
    pub coefficients: usize,
    pub coefficient_bytes: usize,
    pub aliases: usize,
    pub pole_shifted: usize,
    pub collect_seconds: f64,
    pub reduce_seconds: f64,
    pub contract_seconds: f64,
    pub algebra_seconds: f64,
    pub tensor_hits: usize,
    pub tensor_misses: usize,
    pub algebra_hits: usize,
    pub algebra_misses: usize,
    /// [`STRUCTURE_STATS`] differences over the node's algebra.
    pub structure_stats: [usize; 10],
    /// [`open_slots::OPEN_SLOT_STATS`] differences over the node.
    pub open_slot_stats: [usize; 10],
    /// Seconds of the open-slot algebra on the prefactors (inside
    /// `contracted_coefficients`), of the table parse, of the regulation.
    pub open_algebra_seconds: f64,
    pub table_parse_seconds: f64,
    pub regulate_seconds: f64,
    /// The check mode: coefficients equal, different, and the first
    /// difference (cut).
    pub check_equal: usize,
    pub check_differ: usize,
    pub check_first_difference: Option<String>,
    /// [`crate::uv::BmhvSchemeSettings::open_slot_threshold`] of the node (`0`: no open-slot path).
    pub open_slot_threshold: usize,
    /// Prefactors with more than [`Self::open_slot_threshold`] slots (all when it is `0`) sent
    /// through the present path.
    pub routed_present: usize,
    /// The scalar integrals of the node that the process-wide memo of scalar
    /// vacuum integrals already knew (`None`: the node did not use the memo).
    pub integral_memo_hits: Option<usize>,
    /// The scalar integrals that the node requested from Vakint and what became
    /// of them (`None`: the node did not use the memo).
    pub requested_integrals: Option<(u64, super::coefficient_alias::RequestedIntegrals)>,
}

/// Whether `view` holds a spectator alias (a symbol of the namespace of
/// `lorentz::alias_spectators`).
fn holds_spectator(view: AtomView<'_>) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        if let AtomView::Var(v) = part
            && v.get_symbol()
                .get_name()
                .starts_with("gammalooprs_uv_bmhv_spectator::")
        {
            found = true;
        }
        !found
    });
    found
}

static ALGEBRA_BUDGET: open_slots::MemoBudget = open_slots::MemoBudget::new();
static TENSOR_BUDGET: open_slots::MemoBudget = open_slots::MemoBudget::new();
static TABLE_BUDGET: open_slots::MemoBudget = open_slots::MemoBudget::new();

/// The clears of every budgeted memo (for the trace).
fn memo_clears() -> serde_json::Value {
    let c = |b: &open_slots::MemoBudget| b.clears.load(Ordering::Relaxed);
    serde_json::json!({
        "r": c(&open_slots::R_BUDGET), "algebra2": c(&open_slots::MEMO2_BUDGET),
        "fallback": c(&open_slots::FALLBACK_BUDGET), "outcomes": c(&open_slots::OUTCOME_BUDGET),
        "tables": c(&TABLE_BUDGET), "tensor": c(&TENSOR_BUDGET), "algebra": c(&ALGEBRA_BUDGET),
        "cap_bytes": open_slots::memo_cap_bytes(),
    })
}

/// The parsed tables, restored, per (table key, topology order).
static TABLE_TERMS: LazyLock<Mutex<ParsedTables>> = LazyLock::new(|| Mutex::new(HashMap::new()));

/// The terms of a reduced table: per summand `c * slots(a_1..a_n) * rest * m`
/// the exponents of `m`, the labels `a_i`, the restored rest's full metrics
/// and scalar coefficient (exactly the parts the present `contract` writes).
fn parse_table(
    table: &Atom,
    slots: usize,
    loops: i64,
    restore: &dyn Fn(Atom) -> Atom,
    hat: Symbol,
) -> Result<ParsedTable> {
    let head = slots_symbol();
    let minkowski = Minkowski::selfless_symbol();
    let summands: Vec<AtomView<'_>> = match table.as_view() {
        AtomView::Add(a) => a.iter().collect(),
        other => vec![other],
    };
    let mut raw: Vec<(LoopExponents, Vec<Atom>, Atom)> = Vec::with_capacity(summands.len());
    for summand in summands {
        if summand.is_zero() {
            continue;
        }
        let factors: Vec<AtomView<'_>> = match summand {
            AtomView::Mul(m) => m.iter().collect(),
            other => vec![other],
        };
        // before the loop momenta and the names of the reduction are gone
        index_guards::whole_row("names of a table row", &[], summand)?;
        let mut monomial = Atom::num(1);
        let mut rest = Atom::num(1);
        let mut args: Option<Vec<Atom>> = None;
        for f in factors {
            if let AtomView::Fun(fun) = f
                && fun.get_symbol() == head
            {
                if args.is_some() || fun.get_nargs() != slots {
                    return Err(eyre!(
                        "the tensor reduction changed the slot tensor: {}",
                        summand.to_canonical_string()
                    ));
                }
                let mut labels = Vec::with_capacity(slots);
                for a in fun.iter() {
                    let AtomView::Fun(slot) = a else {
                        return Err(eyre!(
                            "a slot without a representation: {}",
                            a.to_canonical_string()
                        ));
                    };
                    if slot.get_symbol() != minkowski || slot.get_nargs() != 2 {
                        return Err(eyre!(
                            "a slot that is not Minkowski: {}",
                            a.to_canonical_string()
                        ));
                    }
                    labels.push(slot.get(1).to_owned());
                }
                args = Some(labels);
            } else if holds_loop_momentum(f) {
                monomial *= f.to_owned();
            } else {
                rest *= f.to_owned();
            }
        }
        let args = match args {
            Some(labels) => labels,
            None if slots == 0 => Vec::new(),
            None => {
                return Err(eyre!(
                    "a term of the tensor reduction without the slot tensor: {}",
                    summand.to_canonical_string()
                ));
            }
        };
        // the loop momenta become scalar products by themselves, with names of their own
        index_guards::closed_apart(
            "loop momenta of a table",
            monomial.as_view(),
            [rest.as_view()],
            &args,
            summand,
        )?;
        let monomial = loop_labels_as_dot_dummies(&monomial);
        let exponents = if monomial == Atom::num(1) {
            Vec::new()
        } else {
            loop_scalar_exponents(monomial.as_view(), loops).ok_or_else(|| {
                eyre!(
                    "the tensor reduction left a loop momentum outside a loop scalar product: {}",
                    monomial.to_canonical_string()
                )
            })?
        };
        raw.push((exponents, args, rest));
    }
    // GammaLoop's names restored on all rests of the table in ONE call, each
    // behind a scalar marker (the restore is a substitution of names: linear
    // in the markers), then split by the markers
    let markers: Vec<Atom> = (0..raw.len())
        .map(|j| Atom::var(symbolica::symbol!(format!("gammalooprs::table_marker{j}"))))
        .collect();
    let marker_index: HashMap<AtomView<'_>, usize> = markers
        .iter()
        .enumerate()
        .map(|(j, m)| (m.as_view(), j))
        .collect();
    let batch = Atom::add_many(
        raw.iter()
            .zip(&markers)
            .map(|((_, _, rest), m)| rest * m)
            .collect::<Vec<_>>(),
    );
    let mut parts_of: Vec<Vec<Atom>> = vec![Vec::new(); raw.len()];
    if !raw.is_empty() {
        let restored_batch = restore(batch);
        let terms: Vec<AtomView<'_>> = match restored_batch.as_view() {
            AtomView::Add(a) => a.iter().collect(),
            other => vec![other],
        };
        // each term holds exactly one marker as a factor (to the first power)
        for term in terms {
            let factors: Vec<AtomView<'_>> = match term {
                AtomView::Mul(m) => m.iter().collect(),
                other => vec![other],
            };
            let mut found = None;
            let mut others = Vec::with_capacity(factors.len());
            for f in factors {
                match marker_index.get(&f).copied() {
                    Some(j) if found.is_none() => found = Some(j),
                    Some(_) => {
                        return Err(eyre!(
                            "the restore of a table joined two of its terms: {term}"
                        ));
                    }
                    None => others.push(f.to_owned()),
                }
            }
            let Some(j) = found else {
                return Err(eyre!(
                    "the restore of a table did not keep its terms apart: {term}"
                ));
            };
            parts_of[j].push(Atom::mul_many(others));
        }
    }
    let restored: Vec<Atom> = parts_of.into_iter().map(Atom::add_many).collect();
    let rows: Vec<(LoopExponents, Vec<Atom>, Atom)> = raw
        .into_iter()
        .zip(restored)
        .map(|((exponents, args, _), rest)| (exponents, args, rest))
        .collect();
    assemble_table(rows, hat)
}

/// Assemble a [`ParsedTable`] from already-restored `(exponents, args, rest)`
/// rows (shared by [`parse_table`] and the pure-slot fast vacuum tensor path).
fn assemble_table(rows: Vec<(LoopExponents, Vec<Atom>, Atom)>, hat: Symbol) -> Result<ParsedTable> {
    let mut out = Vec::with_capacity(rows.len());
    let mut pairings: Vec<usize> = Vec::new();
    let mut pairing_index: HashMap<(Vec<Atom>, Vec<Atom>, bool), usize> = HashMap::new();
    for (exponents, args, rest) in rows {
        if rest.is_zero() {
            continue;
        }
        idenso::index_watch::check("table_row", rest.as_view(), &|_| false);
        let parts: Vec<AtomView<'_>> = match rest.as_view() {
            AtomView::Mul(m) => m.iter().collect(),
            other => vec![other],
        };
        let mut metrics = Vec::new();
        let mut metric_atoms: Vec<Atom> = Vec::new();
        let mut scalars = Vec::new();
        let mut clean = true;
        for (at, part) in parts.iter().copied().enumerate() {
            // a full vector squared with its label, `q(.., mink(d, x))^2`:
            // the full scalar product `dot(q(.., mink(d)), q(.., mink(d)))`,
            // if the label stands nowhere else in the row
            if let Some(square) = open_slots::labelled_square(part) {
                let others = parts.iter().enumerate();
                let others = others.filter_map(|(i, other)| (i != at).then_some(*other));
                let place = "squares of a table";
                index_guards::closed_apart(place, part, others, &args, rest.as_view())?;
                scalars.push(square);
                continue;
            }
            let factor = open_slots::parse_factor(part, hat);
            if factor.ports.is_empty() {
                scalars.push(part.to_owned());
            } else if matches!(
                factor.kind,
                open_slots::Kind::Metric(_) | open_slots::Kind::Vector(..)
            ) && factor.ports.iter().all(|p| p.dim == Atom::var(GS.dim))
            {
                metrics.push(factor);
                metric_atoms.push(part.to_owned());
            } else {
                clean = false;
                metric_atoms.push(part.to_owned());
            }
        }
        index_guards::whole_row("names of a restored row", &args, rest.as_view())?;
        // the pairing: the slots' labels, the metrics and vectors (and, for a
        // term that is not clean, its other objects)
        let pairing_key_objects = metric_atoms.clone();
        let pairing_key = (args.clone(), metric_atoms, clean);
        let pairing = match pairing_index.get(&pairing_key) {
            Some(&p) => p,
            None => {
                pairing_index.insert(pairing_key, pairings.len());
                pairings.push(out.len());
                pairings.len() - 1
            }
        };
        out.push(TableTerm {
            exponents,
            args,
            metrics,
            coefficient: Atom::mul_many(scalars),
            clean,
            rest,
            pairing,
            objects: Atom::mul_many(pairing_key_objects),
        });
    }
    Ok(ParsedTable {
        terms: out,
        pairings,
    })
}

/// What ONE reduced pair of a `PartialContraction::Residual` contribution
/// gives: nothing (a zero), a result `(structure, coefficient)`, or a DECLINE
/// of the bound-only freshening
/// ([`open_slots::freshen_colliding_bound_labels`]).
pub(crate) enum PairOutcome {
    Skip,
    Keep(Atom, Atom),
    Decline,
}

/// The results of ONE contribution's pairs, STAGED: `Some` with every kept
/// result when no pair declines, `None` at the first decline (the results
/// staged before it are dropped and no later pair is read). Nothing is
/// appended to the pairing's sums here: [`commit_contribution`] does it.
pub(crate) fn stage_pairs<T>(
    items: impl IntoIterator<Item = T>,
    mut each: impl FnMut(T) -> PairOutcome,
) -> Option<Vec<(Atom, Atom)>> {
    let mut staged = Vec::new();
    for item in items {
        match each(item) {
            PairOutcome::Skip => {}
            PairOutcome::Keep(structure, coefficient) => staged.push((structure, coefficient)),
            PairOutcome::Decline => return None,
        }
    }
    Some(staged)
}

/// Commit ONE contribution to the pairing's sums `pairing_done`: its staged
/// results when every pair succeeded, else (`None`: a decline, or
/// `PartialContraction::Fallback`) the results of `fallback`, the existing
/// whole-contribution fallback, run exactly once. A declined contribution's
/// staged results never reach `pairing_done`, so nothing is duplicated or lost.
pub(crate) fn commit_contribution<E>(
    pairing_done: &mut HashMap<Atom, Vec<Atom>>,
    staged: Option<Vec<(Atom, Atom)>>,
    fallback: impl FnOnce() -> std::result::Result<Vec<(Atom, Atom)>, E>,
) -> std::result::Result<(), E> {
    let results = match staged {
        Some(results) => results,
        None => fallback()?,
    };
    for (structure, coefficient) in results {
        pairing_done.entry(structure).or_default().push(coefficient);
    }
    Ok(())
}

/// ONE reduced pair `(red_coeff, red_struct)` of a `Residual` contribution
/// with the scale `scale` and the inert spectator `inert` (`has_inert` when it
/// is not 1; `inert_norm` its bound normal form; `inert_views` its slot
/// labels): the body the two partial-contraction loops of
/// [`contracted_coefficients`] shared, with the bound-only freshening now
/// FALLIBLE ([`open_slots::freshen_colliding_bound_labels`]): a decline is
/// returned, never a colliding structure.
#[allow(clippy::too_many_arguments)]
fn residual_pair(
    red_coeff: &Atom,
    red_struct: &Atom,
    scale: &Atom,
    has_inert: bool,
    inert: &Atom,
    inert_norm: Option<&Atom>,
    inert_views: &std::collections::HashSet<AtomView<'_>>,
    hat: Symbol,
) -> PairOutcome {
    let (metric_scale, sign, full_struct) = if !has_inert {
        if *red_struct == Atom::num(1) {
            (Atom::num(1), Atom::num(1), red_struct.clone())
        } else {
            let (ms, cleaned) = open_slots::contract_isolated_metric_squares(red_struct, hat);
            if ms.is_zero() || open_slots::vanishes_by_antisymmetry(cleaned.as_view()) {
                return PairOutcome::Skip;
            }
            let (sg, nm) = open_slots::bound_normal_form_signed(&cleaned);
            (ms, sg, nm)
        }
    } else if *red_struct == Atom::num(1) {
        let norm = inert_norm.unwrap();
        let (ms, cleaned) = open_slots::contract_isolated_metric_squares(norm, hat);
        if ms.is_zero() || open_slots::vanishes_by_antisymmetry(cleaned.as_view()) {
            return PairOutcome::Skip;
        }
        let (sg, nm) = open_slots::bound_normal_form_signed(&cleaned);
        (ms, sg, nm)
    } else {
        let Some(safe_red) = open_slots::freshen_colliding_bound_labels(red_struct, inert_views)
        else {
            return PairOutcome::Decline;
        };
        let combined = safe_red * inert;
        let (ms, cleaned) = open_slots::contract_isolated_metric_squares(&combined, hat);
        if ms.is_zero() || open_slots::vanishes_by_antisymmetry(cleaned.as_view()) {
            return PairOutcome::Skip;
        }
        let (sg, nm) = open_slots::bound_normal_form_signed(&cleaned);
        (ms, sg, nm)
    };
    if sign.is_zero() {
        return PairOutcome::Skip;
    }
    let mut c = scale * red_coeff;
    if metric_scale != Atom::num(1) {
        c = c * metric_scale;
    }
    if sign != Atom::num(1) {
        c = c * sign;
    }
    PairOutcome::Keep(full_struct, c)
}

/// Steps 1 and 2 for every term: the coefficient of each loop-scalar
/// monomial, per integral, by the open-slot algebra of the prefactors and
/// the index bookkeeping of [`open_slots`] (fallback terms for the present
/// algebra); in the check mode also the present path's contracted terms.
#[allow(clippy::too_many_arguments)]
pub(crate) fn contracted_coefficients(
    vakint: &Vakint,
    settings: &VakintSettings,
    expression: &VakintExpression,
    restore: &dyn Fn(Atom) -> Atom,
    lorentz: &LorentzCtx,
    topology_order: usize,
    sizes: &mut PipelineSizes,
) -> Result<ContractedTerms> {
    let hat = lorentz
        .hatted_dimension()
        .ok_or_else(|| eyre!("the prefactor pipeline is the BMHV scheme's"))?;
    let check = check_algebra();
    sizes.open_slot_threshold = lorentz.open_slot_threshold();
    let open_before = open_slots::stats();
    let started = std::time::Instant::now();
    let collected = collect(expression)?;
    sizes.collect_seconds += started.elapsed().as_secs_f64();
    if dumping() {
        let mut objects = Vec::new();
        for (t, term) in collected.iter().enumerate() {
            for (r, (loop_part, _, prefactor)) in term.groups.iter().enumerate() {
                objects.push((format!("term {t} loop tensor T_{r}"), loop_part.clone()));
                objects.push((format!("term {t} prefactor A_{r}"), prefactor.clone()));
            }
        }
        let refs: Vec<(String, &Atom)> = objects.iter().map(|(l, a)| (l.clone(), a)).collect();
        dump_objects("collect", "out", None, &refs);
    }
    let mut dumped_tables: Vec<(String, Atom)> = Vec::new();
    let hits = TENSOR_MEMO_COUNTS.hits.load(Ordering::Relaxed);
    let misses = TENSOR_MEMO_COUNTS.misses.load(Ordering::Relaxed);
    let alg_hits_before = ALGEBRA_MEMO_COUNTS.hits.load(Ordering::Relaxed);
    let alg_misses_before = ALGEBRA_MEMO_COUNTS.misses.load(Ordering::Relaxed);
    let struct_stats_before = structure_stats();
    let full = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
    let fast_check = super::fast_vacuum_tensor::repo_adapter::check();
    // Node-local cache mapping colour-free Lorentz/Dirac residual monomials
    // directly to `(sign_factor, Arc<Vec<(red_coeff, red_struct)>>)`, avoiding
    // repeated `bound_normal_form_signed` and global mutex locks across the
    // hundreds of pairings in a node.
    let mut local_lorentz_cache: HashMap<Atom, (Atom, Arc<Vec<(Atom, Atom)>>)> = HashMap::new();
    let mut out = Vec::new();
    for term in collected {
        sizes.monomials += term.monomials;
        sizes.prefactors += term.groups.len();
        let loops = integral_loops(term.integral.as_view());
        let mut coefficients: Coefficients = BTreeMap::new();
        for (loop_part, slots, prefactor) in &term.groups {
            sizes.collected_bytes += prefactor.as_view().get_byte_size();
            let started = std::time::Instant::now();
            let reduced = holds_loop_momentum(loop_part.as_view()) || *slots > 0;
            let fast_entry = if reduced {
                sizes.loop_tensors += 1;
                super::fast_vacuum_tensor::repo_adapter::fast_terms_memo(
                    &term.integral,
                    settings,
                    loop_part,
                    *slots,
                    &full,
                )
            } else {
                None
            };
            // Materialize the legacy Vakint Atom table whenever needed:
            // non-vacuum/refused tensors, any check mode (`fast_check` or
            // `check` so `GAMMALOOP_BMHV_CHECK_ALGEBRA=1` compares against an
            // independent Vakint table), or `present_path()` (so
            // `GAMMALOOP_BMHV_PRESENT_PATH=1` alone never feeds `loop_part`
            // into `contract`).
            let force_present = present_path();
            let is_routed_present = (force_present && !check)
                || sizes.open_slot_threshold == 0
                || *slots > sizes.open_slot_threshold;
            let need_fast_table_atom = fast_entry.is_some()
                && (dumping()
                    || (!is_routed_present
                        && !super::fast_vacuum_tensor::repo_adapter::pure_slots(
                            &fast_entry.as_ref().unwrap().parsed,
                        )));
            let need_legacy_table = (reduced && fast_entry.is_none())
                || (reduced && (fast_check || check || force_present));
            let (legacy_key, legacy_table) = if need_legacy_table {
                let (k, t) = reduced_table(
                    vakint,
                    settings,
                    &term.integral,
                    &term.vectors,
                    loop_part,
                    *slots,
                )?;
                if fast_check
                    && let Some(ref fe) = fast_entry
                {
                    if let Err(msg) = super::fast_vacuum_tensor::repo_adapter::check_against(
                        &fe.terms,
                        &fe.parsed,
                        &t,
                        slots_symbol(),
                        loops,
                    ) {
                        super::fast_vacuum_tensor::repo_adapter::stat(
                            super::fast_vacuum_tensor::repo_adapter::FAST_MISMATCH,
                        );
                        return Err(eyre!("GAMMALOOP_FAST_VACUUM_TENSOR_CHECK mismatch: {msg}"));
                    }
                }
                (k, Some(t))
            } else {
                (None, None)
            };
            let fast_table_atom = if need_fast_table_atom {
                let fe = fast_entry.as_ref().unwrap();
                let head = super::fast_vacuum_tensor::repo_adapter::slot_head(
                    slots_symbol(),
                    *slots,
                    &full,
                );
                let raw = super::fast_vacuum_tensor::repo_adapter::vakint_table(
                    &fe.terms,
                    &fe.parsed,
                    &head,
                )
                .expand();
                Some(external_dots_in_components(&raw, 60_000))
            } else {
                None
            };
            sizes.reduce_seconds += started.elapsed().as_secs_f64();
            if dumping() {
                let dumped = fast_table_atom
                    .as_ref()
                    .or(legacy_table.as_ref())
                    .cloned()
                    .unwrap_or_else(|| loop_part.clone());
                dumped_tables.push((
                    format!("reduced table of {}", loop_part.to_canonical_string()),
                    dumped,
                ));
            }
            let clock = std::time::Instant::now();
            let restored = restore(prefactor.clone());
            structure_stat(6, clock.elapsed().as_nanos() as usize);
            // many slots: contract first, then the scheme's algebra. When the
            // fast vacuum tensor projection succeeded, stream per distinct
            // Lorentz pairing directly into `entry.done` (never building the
            // expanded Vakint table, never calling `parse_table`, and never
            // pushing millions of raw terms into `entry.fallback`).
            if is_routed_present {
                sizes.routed_present += 1;
                let kind = if fast_entry.is_some() && !present_path() {
                    "a loop tensor over the threshold, by the fast reduction"
                } else {
                    "a loop tensor over the threshold, LEFT for reduce_prefactor"
                };
                idenso::index_watch::word_powers::note(
                    "reduce_prefactor, its list",
                    kind.to_owned(),
                    loop_part.as_view(),
                );
                let started = std::time::Instant::now();
                if let Some(ref fe) = fast_entry
                    && !present_path()
                {
                    let restored_structures: Vec<(Atom, Atom)> =
                        crate::uv::lorentz::collect_structures_keyed(&restored)
                            .into_iter()
                            .map(|(s, c, _)| (s, c))
                            .collect();
                    let is_pure_slots =
                        super::fast_vacuum_tensor::repo_adapter::pure_slots(&fe.parsed);
                    let use_partial = lorentz.max_split_gammas() >= 64;
                    let parsed_restored: Vec<(&Atom, &Atom, Option<open_slots::ParsedMonomial>)> =
                        restored_structures
                            .iter()
                            .filter(|(_, c)| !c.is_zero())
                            .map(|(s, c)| {
                                (
                                    s,
                                    c,
                                    use_partial.then(|| open_slots::parse_monomial(s, hat)),
                                )
                            })
                            .collect();
                    for (objects, exp_coeffs) in &fe.by_pairing {
                        let mut pairing_done: HashMap<Atom, Vec<Atom>> = HashMap::new();
                        if use_partial && is_pure_slots {
                            let pairing_metrics: Vec<(u32, u32)> = objects
                                .iter()
                                .map(|o| match o {
                                    super::fast_vacuum_tensor::Obj::Metric(
                                        super::fast_vacuum_tensor::Index::Slot(u),
                                        super::fast_vacuum_tensor::Index::Slot(v),
                                    ) => (*u, *v),
                                    _ => unreachable!("pure_slots holds only slot metrics"),
                                })
                                .collect();
                            let mut lazy_pairing_atom: Option<Atom> = None;
                            for (structure, coeff, parsed_mono) in &parsed_restored {
                                // One contribution's results are staged, then committed together
                                let staged = match open_slots::contract_slots_partially(
                                    parsed_mono.as_ref().unwrap(),
                                    &pairing_metrics,
                                    hat,
                                ) {
                                    open_slots::PartialContraction::Zero => Some(Vec::new()),
                                    open_slots::PartialContraction::Done(scalar, s) => {
                                        let (metric_scale, s) =
                                            open_slots::contract_isolated_metric_squares(&s, hat);
                                        if metric_scale.is_zero()
                                            || open_slots::vanishes_by_antisymmetry(s.as_view())
                                        {
                                            continue;
                                        }
                                        let (sign, norm) =
                                            open_slots::bound_normal_form_signed(&s);
                                        if !sign.is_zero() {
                                            let mut c = *coeff * scalar;
                                            if metric_scale != Atom::num(1) {
                                                c = c * metric_scale;
                                            }
                                            if sign != Atom::num(1) {
                                                c = c * sign;
                                            }
                                            pairing_done.entry(norm).or_default().push(c);
                                        }
                                        Some(Vec::new())
                                    }
                                    open_slots::PartialContraction::Residual {
                                        scalar,
                                        inert,
                                        lorentz_struct,
                                    } => {
                                        idenso::index_watch::word_powers::words(
                                            "Residual",
                                            lorentz_struct.as_view(),
                                        );
                                        let (factor, pairs) = if let Some(hit) =
                                            local_lorentz_cache.get(&lorentz_struct)
                                        {
                                            (hit.0.clone(), hit.1.clone())
                                        } else {
                                            let computed = lorentz
                                                .reduce_lorentz_monomial_cached(&lorentz_struct)?;
                                            local_lorentz_cache
                                                .insert(lorentz_struct, computed.clone());
                                            computed
                                        };
                                        if pairs.is_empty() || factor.is_zero() {
                                            continue;
                                        }
                                        let scale = if factor == Atom::num(1) {
                                            *coeff * scalar
                                        } else {
                                            *coeff * scalar * factor
                                        };
                                        let has_inert = inert != Atom::num(1);
                                        let inert_norm = has_inert.then(|| {
                                            open_slots::bound_normal_form(&inert)
                                                .unwrap_or_else(|| inert.clone())
                                        });
                                        let inert_labels = has_inert
                                            .then(|| open_slots::collect_slot_labels(inert.as_view()));
                                        let inert_views: std::collections::HashSet<AtomView<'_>> =
                                            inert_labels
                                                .as_ref()
                                                .map(|s| s.iter().map(Atom::as_view).collect())
                                                .unwrap_or_default();
                                        stage_pairs(pairs.iter(), |(red_coeff, red_struct)| {
                                            residual_pair(
                                                red_coeff,
                                                red_struct,
                                                &scale,
                                                has_inert,
                                                &inert,
                                                inert_norm.as_ref(),
                                                &inert_views,
                                                hat,
                                            )
                                        })
                                    }
                                    open_slots::PartialContraction::Fallback => None,
                                };
                                // The staged results, or the WHOLE contribution's existing fallback, exactly once
                                commit_contribution(
                                    &mut pairing_done,
                                    staged,
                                    || -> Result<Vec<(Atom, Atom)>> {
                                        let pa = lazy_pairing_atom.get_or_insert_with(|| {
                                            super::fast_vacuum_tensor::repo_adapter::pairing_objects_atom(
                                                objects,
                                                &fe.parsed,
                                                restore,
                                            )
                                        });
                                        let contracted = *structure * &*pa;
                                        let pairs =
                                            lorentz.reduce_prefactor_unregulated(&contracted)?;
                                        Ok(pairs
                                            .into_iter()
                                            .map(|(red_struct, red_coeff)| {
                                                (red_struct, *coeff * red_coeff)
                                            })
                                            .collect())
                                    },
                                )?;
                            }
                        } else if use_partial {
                            let pairing_atom =
                                super::fast_vacuum_tensor::repo_adapter::pairing_objects_atom(
                                    objects,
                                    &fe.parsed,
                                    restore,
                                );
                            let parsed_pairing = open_slots::parse_monomial(&pairing_atom, hat);
                            if !parsed_pairing.has_pow {
                                for (structure, coeff, parsed_mono) in &parsed_restored {
                                    // One contribution's results are staged, then committed together
                                    let staged = match open_slots::contract_parsed_partially(
                                        parsed_mono.as_ref().unwrap(),
                                        &parsed_pairing,
                                        hat,
                                    ) {
                                        open_slots::PartialContraction::Zero => Some(Vec::new()),
                                        open_slots::PartialContraction::Done(scalar, s) => {
                                            let (metric_scale, s) =
                                                open_slots::contract_isolated_metric_squares(
                                                    &s, hat,
                                                );
                                            if metric_scale.is_zero()
                                                || open_slots::vanishes_by_antisymmetry(s.as_view())
                                            {
                                                continue;
                                            }
                                            let (sign, norm) =
                                                open_slots::bound_normal_form_signed(&s);
                                            if !sign.is_zero() {
                                                let mut c = *coeff * scalar;
                                                if metric_scale != Atom::num(1) {
                                                    c = c * metric_scale;
                                                }
                                                if sign != Atom::num(1) {
                                                    c = c * sign;
                                                }
                                                pairing_done.entry(norm).or_default().push(c);
                                            }
                                            Some(Vec::new())
                                        }
                                        open_slots::PartialContraction::Residual {
                                            scalar,
                                            inert,
                                            lorentz_struct,
                                        } => {
                                            idenso::index_watch::word_powers::words(
                                                "Residual",
                                                lorentz_struct.as_view(),
                                            );
                                            let (factor, pairs) = if let Some(hit) =
                                                local_lorentz_cache.get(&lorentz_struct)
                                            {
                                                (hit.0.clone(), hit.1.clone())
                                            } else {
                                                let computed = lorentz
                                                    .reduce_lorentz_monomial_cached(
                                                        &lorentz_struct,
                                                    )?;
                                                local_lorentz_cache
                                                    .insert(lorentz_struct, computed.clone());
                                                computed
                                            };
                                            if pairs.is_empty() || factor.is_zero() {
                                                continue;
                                            }
                                            let scale = if factor == Atom::num(1) {
                                                *coeff * scalar
                                            } else {
                                                *coeff * scalar * factor
                                            };
                                            let has_inert = inert != Atom::num(1);
                                            let inert_norm = has_inert.then(|| {
                                                open_slots::bound_normal_form(&inert)
                                                    .unwrap_or_else(|| inert.clone())
                                            });
                                            let inert_labels = has_inert.then(|| {
                                                open_slots::collect_slot_labels(inert.as_view())
                                            });
                                            let inert_views: std::collections::HashSet<
                                                AtomView<'_>,
                                            > = inert_labels
                                                .as_ref()
                                                .map(|s| s.iter().map(Atom::as_view).collect())
                                                .unwrap_or_default();
                                            stage_pairs(pairs.iter(), |(red_coeff, red_struct)| {
                                                residual_pair(
                                                    red_coeff,
                                                    red_struct,
                                                    &scale,
                                                    has_inert,
                                                    &inert,
                                                    inert_norm.as_ref(),
                                                    &inert_views,
                                                    hat,
                                                )
                                            })
                                        }
                                        open_slots::PartialContraction::Fallback => None,
                                    };
                                    // The staged results, or the WHOLE contribution's existing fallback, exactly once
                                    commit_contribution(
                                        &mut pairing_done,
                                        staged,
                                        || -> Result<Vec<(Atom, Atom)>> {
                                            let contracted = *structure * &pairing_atom;
                                            let pairs = lorentz
                                                .reduce_prefactor_unregulated(&contracted)?;
                                            Ok(pairs
                                                .into_iter()
                                                .map(|(red_struct, red_coeff)| {
                                                    (red_struct, *coeff * red_coeff)
                                                })
                                                .collect())
                                        },
                                    )?;
                                }
                            } else {
                                for (structure, coeff, _) in &parsed_restored {
                                    let contracted = *structure * &pairing_atom;
                                    let pairs =
                                        lorentz.reduce_prefactor_unregulated(&contracted)?;
                                    for (red_struct, red_coeff) in pairs {
                                        pairing_done
                                            .entry(red_struct)
                                            .or_default()
                                            .push(*coeff * red_coeff);
                                    }
                                }
                            }
                        } else {
                            let pairing_atom =
                                super::fast_vacuum_tensor::repo_adapter::pairing_objects_atom(
                                    objects,
                                    &fe.parsed,
                                    restore,
                                );
                            for (structure, coeff, _) in &parsed_restored {
                                let contracted = *structure * &pairing_atom;
                                let pairs = lorentz.reduce_prefactor_unregulated(&contracted)?;
                                for (red_struct, red_coeff) in pairs {
                                    pairing_done
                                        .entry(red_struct)
                                        .or_default()
                                        .push(*coeff * red_coeff);
                                }
                            }
                        }
                        let mut pairing_reduced: Vec<(Atom, Atom)> =
                            Vec::with_capacity(pairing_done.len());
                        for (rs, cs) in pairing_done {
                            let sum = Atom::add_many(cs);
                            if !sum.is_zero() {
                                pairing_reduced.push((rs, sum));
                            }
                        }
                        if pairing_reduced.is_empty() {
                            sizes.contracted_terms += exp_coeffs.len();
                            continue;
                        }
                        for (exponents, coeff_atom) in exp_coeffs {
                            sizes.contracted_terms += 1;
                            let entry = coefficients.entry(exponents.clone()).or_default();
                            for (rs, pair_c) in &pairing_reduced {
                                entry
                                    .done
                                    .entry(rs.clone())
                                    .or_default()
                                    .push(coeff_atom * pair_c);
                            }
                        }
                    }
                    if check {
                        let table_for_check = legacy_table
                            .as_ref()
                            .ok_or_else(|| {
                                eyre!("GAMMALOOP_BMHV_CHECK_ALGEBRA requires the independent legacy Vakint table")
                            })?;
                        for (monomial, contracted) in
                            contract(table_for_check, *slots, &restored, restore)?
                        {
                            let exponents = if monomial == Atom::num(1) {
                                Vec::new()
                            } else {
                                loop_scalar_exponents(monomial.as_view(), loops).ok_or_else(
                                    || {
                                        eyre!(
                                            "the tensor reduction left a loop momentum outside a loop scalar product: {}",
                                            monomial.to_canonical_string()
                                        )
                                    },
                                )?
                            };
                            coefficients
                                .entry(exponents)
                                .or_default()
                                .old
                                .push(contracted);
                        }
                    }
                    sizes.contract_seconds += started.elapsed().as_secs_f64();
                    continue;
                }
                let table_ref = if let Some(ref t) = legacy_table {
                    t
                } else if let Some(ref t) = fast_table_atom {
                    t
                } else {
                    loop_part
                };
                for (monomial, contracted) in contract(table_ref, *slots, &restored, restore)? {
                    let exponents = if monomial == Atom::num(1) {
                        Vec::new()
                    } else {
                        loop_scalar_exponents(monomial.as_view(), loops).ok_or_else(|| {
                            eyre!(
                                "the tensor reduction left a loop momentum outside a loop scalar product: {}",
                                monomial.to_canonical_string()
                            )
                        })?
                    };
                    sizes.contracted_terms += 1;
                    let entry = coefficients.entry(exponents).or_default();
                    if check {
                        entry.old.push(contracted.clone());
                    }
                    entry.fallback.push(contracted);
                }
                sizes.contract_seconds += started.elapsed().as_secs_f64();
                continue;
            }
            // Open-slot path: the table, restored and parsed once per (table, topology order)
            // (for pure-slot fast vacuum tensors, built directly without `vakint_table` or `restore`).
            let clock = std::time::Instant::now();
            let (table_terms, table_stored) = if let Some(ref fe) = fast_entry
                && super::fast_vacuum_tensor::repo_adapter::pure_slots(&fe.parsed)
            {
                let memo_key = (
                    format!("fast|{}|{}", *slots, loop_part.to_canonical_string()),
                    0usize,
                );
                let found = TABLE_TERMS.lock().unwrap().get(&memo_key).cloned();
                match found {
                    Some(found) => (found, true),
                    None => {
                        let rows = super::fast_vacuum_tensor::repo_adapter::assemble_rows(
                            &fe.terms,
                            *slots,
                        );
                        let parsed = Arc::new(assemble_table(rows, hat)?);
                        let bytes = memo_key.0.len()
                            + parsed
                                .terms
                                .iter()
                                .map(|t| {
                                    2 * (t.rest.as_view().get_byte_size()
                                        + t.coefficient.as_view().get_byte_size())
                                        + 128
                                })
                                .sum::<usize>();
                        open_slots::insert_within_budget(
                            &mut TABLE_TERMS.lock().unwrap(),
                            &TABLE_BUDGET,
                            memo_key,
                            parsed.clone(),
                            bytes,
                        );
                        (parsed, true)
                    }
                }
            } else {
                let (key, table_ref) = if let Some(ref t) = fast_table_atom {
                    (
                        Some(format!(
                            "fast_vec|{}|{}",
                            *slots,
                            loop_part.to_canonical_string()
                        )),
                        t,
                    )
                } else if let Some(ref t) = legacy_table {
                    (legacy_key.clone(), t)
                } else {
                    (None, loop_part)
                };
                let memo_key = key.map(|k| (k, topology_order));
                let found = memo_key
                    .as_ref()
                    .and_then(|k| TABLE_TERMS.lock().unwrap().get(k).cloned());
                match found {
                    Some(found) => (found, true),
                    None => {
                        let parsed = Arc::new(parse_table(table_ref, *slots, loops, restore, hat)?);
                        let spectator = holds_spectator(table_ref.as_view());
                        let stored = if let Some(k) = memo_key
                            && !spectator
                        {
                            let bytes = k.0.len()
                                + parsed
                                    .terms
                                    .iter()
                                    .map(|t| {
                                        2 * (t.rest.as_view().get_byte_size()
                                            + t.coefficient.as_view().get_byte_size())
                                            + 128
                                    })
                                    .sum::<usize>();
                            open_slots::insert_within_budget(
                                &mut TABLE_TERMS.lock().unwrap(),
                                &TABLE_BUDGET,
                                k,
                                parsed.clone(),
                                bytes,
                            );
                            true
                        } else {
                            false
                        };
                        (parsed, stored)
                    }
                }
            };
            sizes.table_parse_seconds += clock.elapsed().as_secs_f64();
            // step 1: the prefactor's open-slot algebra
            let clock = std::time::Instant::now();
            let open_stage =
                vakint::stage_timing::StageSpan::new("gamma.integrated.open_slot_algebra");
            let results = open_slots::prefactor_results(lorentz, &restored, *slots)?;
            drop(open_stage);
            sizes.open_algebra_seconds += clock.elapsed().as_secs_f64();
            // step 2: the bookkeeping
            let started = std::time::Instant::now();
            for (coefficient, r_terms, r_stored) in &results {
                // the outcomes per R term and pairing (memo across nodes and
                // graphs when R and the table are memo entries)
                let outcomes = open_slots::pair_outcomes(
                    lorentz,
                    r_terms,
                    &table_terms,
                    *r_stored && table_stored,
                    hat,
                )?;
                for table_term in table_terms.terms.iter() {
                    let entry = coefficients
                        .entry(table_term.exponents.clone())
                        .or_default();
                    for (r_index, r_term) in r_terms.iter().enumerate() {
                        sizes.contracted_terms += 1;
                        match &outcomes[r_index][table_term.pairing] {
                            open_slots::PairOutcome::Zero => {
                                open_slots::stat(open_slots::STAT_ZERO, 1)
                            }
                            open_slots::PairOutcome::Done(scalar, structure) => {
                                open_slots::stat(open_slots::STAT_DONE, 1);
                                entry
                                    .done
                                    .entry(structure.clone())
                                    .or_default()
                                    .push(coefficient.clone() * scalar * &table_term.coefficient);
                            }
                            open_slots::PairOutcome::Reduced(pairs) => {
                                // a Dirac word or another meeting the rules
                                // leave: the present algebra of the contracted
                                // object, once per distinct word (memo)
                                open_slots::stat(open_slots::STAT_FALLBACK, 1);
                                let factor = coefficient.clone()
                                    * &r_term.written_coefficient
                                    * &table_term.coefficient;
                                for (c, structure) in pairs.iter() {
                                    entry
                                        .done
                                        .entry(structure.clone())
                                        .or_default()
                                        .push(factor.clone() * c);
                                }
                            }
                            open_slots::PairOutcome::Fallback => {
                                idenso::index_watch::word_powers::note(
                                    "reduce_prefactor, its list",
                                    "a pairing LEFT for reduce_prefactor".to_owned(),
                                    r_term.written.as_view(),
                                );
                                open_slots::stat(open_slots::STAT_FALLBACK, 1);
                                let written = open_slots::written_contraction(
                                    r_term,
                                    coefficient,
                                    table_term,
                                );
                                sizes.contracted_bytes += written.as_view().get_byte_size();
                                entry.fallback.push(written);
                            }
                        }
                    }
                }
            }
            if check {
                let table_for_check = legacy_table
                    .as_ref()
                    .unwrap_or(loop_part);
                for (monomial, contracted) in
                    contract(table_for_check, *slots, &restored, restore)?
                {
                    let exponents = if monomial == Atom::num(1) {
                        Vec::new()
                    } else {
                        loop_scalar_exponents(monomial.as_view(), loops).ok_or_else(|| {
                            eyre!(
                                "the tensor reduction left a loop momentum outside a loop scalar product: {}",
                                monomial.to_canonical_string()
                            )
                        })?
                    };
                    coefficients
                        .entry(exponents)
                        .or_default()
                        .old
                        .push(contracted);
                }
            }
            sizes.contract_seconds += started.elapsed().as_secs_f64();
        }
        out.push((term.integral, term.vectors, coefficients));
    }
    sizes.algebra_hits += ALGEBRA_MEMO_COUNTS.hits.load(Ordering::Relaxed) - alg_hits_before;
    sizes.algebra_misses += ALGEBRA_MEMO_COUNTS.misses.load(Ordering::Relaxed) - alg_misses_before;
    let struct_stats_after = structure_stats();
    for i in 0..10 {
        sizes.structure_stats[i] += struct_stats_after[i] - struct_stats_before[i];
    }
    if dumping() {
        let refs: Vec<(String, &Atom)> =
            dumped_tables.iter().map(|(l, a)| (l.clone(), a)).collect();
        dump_objects("tensor_reduce", "out", None, &refs);
        let mut contracted = Vec::new();
        for (t, (_, _, coefficients)) in out.iter().enumerate() {
            for (exponents, c) in coefficients {
                let done = Atom::add_many(
                    c.done
                        .iter()
                        .map(|(s, cs)| Atom::add_many(cs.clone()) * s)
                        .collect::<Vec<_>>(),
                );
                contracted.push((
                    format!("term {t} loop monomial {exponents:?}: bookkept"),
                    done,
                ));
                contracted.push((
                    format!("term {t} loop monomial {exponents:?}: fallback"),
                    Atom::add_many(c.fallback.clone()),
                ));
            }
        }
        let refs: Vec<(String, &Atom)> = contracted.iter().map(|(l, a)| (l.clone(), a)).collect();
        dump_objects("contract", "out", None, &refs);
    }
    sizes.tensor_hits += TENSOR_MEMO_COUNTS.hits.load(Ordering::Relaxed) - hits;
    sizes.tensor_misses += TENSOR_MEMO_COUNTS.misses.load(Ordering::Relaxed) - misses;
    let open_after = open_slots::stats();
    for i in 0..open_after.len() {
        sizes.open_slot_stats[i] += open_after[i] - open_before[i];
    }
    Ok(out)
}

/// Whether `difference` (two coefficients of a node, `d` and `dh` already
/// substituted: eps and eta independent) is zero: the scheme's algebra of
/// it, collected by structure, every scalar coefficient normalised as a
/// rational function. `None` when zero, else the first nonzero structure and
/// its coefficient (cut).
pub(crate) fn difference_is_zero(
    lorentz: &LorentzCtx,
    difference: &Atom,
) -> Result<Option<String>> {
    let expanded = difference.expand();
    if expanded.is_zero() {
        return Ok(None);
    }
    // the full external objects by their barred and hatted parts (the key
    // writer's split, exact: `p = pbar + phat`, no dimension enters), so
    // that two writings of one value meet in the algebra's canonical form
    let hat = lorentz
        .hatted_dimension()
        .ok_or_else(|| eyre!("the prefactor pipeline is the BMHV scheme's"))?;
    let split = crate::uv::blocks::split_full(&expanded, GS.dim, hat);
    let reduced = lorentz.reduce_prefactor(&split.expand())?;
    let nonzero = |value: &Atom| -> Vec<(Atom, Atom)> {
        crate::uv::lorentz::collect_structures(&value.expand())
            .into_iter()
            .filter_map(|(structure, coefficient)| {
                let normal = coefficient.together();
                if normal.is_zero()
                    || normal.expand().is_zero()
                    || open_slots::vanishes_by_antisymmetry(structure.as_view())
                {
                    None
                } else {
                    Some((structure, normal))
                }
            })
            .collect()
    };
    let left = nonzero(&reduced);
    if left.is_empty() {
        return Ok(None);
    }
    // what the scheme's algebra leaves, decided by the exact reduction onto
    // `gammabar^S gammahat^[T]` (`uv::exact_zero`: open spinor lines equal
    // only through the four-dimensional identities, e.g. Levi-Civita times
    // three gammas against five); a refusal or a nonzero result goes on
    let exactly_zero = |value: &Atom| {
        crate::uv::exact_zero::is_exactly_zero(&crate::uv::exact_zero::Vocabulary::new(hat), value)
            .unwrap_or(false)
    };
    let rest = Atom::add_many(left.iter().map(|(s, c)| s * c).collect::<Vec<_>>());
    if exactly_zero(&rest) {
        CHECK_ZERO_BY_EXACT_REDUCTION.fetch_add(1, Ordering::Relaxed);
        return Ok(None);
    }
    // second stage: what the scheme's algebra leaves, with the colour algebra
    let coloured = lorentz.colour_reduced(&rest)?;
    let split = crate::uv::blocks::split_full(&coloured.expand(), GS.dim, hat);
    let left = nonzero(&lorentz.reduce_prefactor(&split.expand())?);
    match left.first() {
        None => {
            CHECK_ZERO_BY_COLOUR.fetch_add(1, Ordering::Relaxed);
            Ok(None)
        }
        Some(_)
            if exactly_zero(&Atom::add_many(
                left.iter().map(|(s, c)| s * c).collect::<Vec<_>>(),
            )) =>
        {
            CHECK_ZERO_BY_EXACT_REDUCTION.fetch_add(1, Ordering::Relaxed);
            Ok(None)
        }
        Some((structure, normal)) => {
            let text = format!(
                "{} :: {}",
                structure.to_canonical_string(),
                normal.to_canonical_string()
            );
            Ok(Some(text.chars().take(4000).collect()))
        }
    }
}

/// Coefficients that the check found equal only with the colour algebra's
/// second stage (counted, process-wide; in the trace).
pub(crate) static CHECK_ZERO_BY_COLOUR: AtomicUsize = AtomicUsize::new(0);

/// Coefficients that the check found equal only by the exact reduction of
/// `uv::exact_zero` (counted, process-wide; in the trace).
pub(crate) static CHECK_ZERO_BY_EXACT_REDUCTION: AtomicUsize = AtomicUsize::new(0);

/// `value` without its terms that vanish by the antisymmetry of a
/// Levi-Civita tensor ([`open_slots::vanishes_by_antisymmetry`]) and with any
/// self-contained isolated metric squares `(g(mink(dim, a), mink(dim, b)))^2`
/// contracted to their regulated dimension; `value` itself when unchanged.
fn without_antisymmetric_zeros(value: &Atom, lorentz: &LorentzCtx) -> Result<Atom> {
    let mut monomials = Vec::new();
    crate::uv::lorentz::tensor_monomials(value.as_view(), &mut monomials);
    let hat = lorentz.hatted_dimension();
    let mut changed = false;
    let mut out = Vec::with_capacity(monomials.len());
    for (c, m) in monomials {
        if open_slots::vanishes_by_antisymmetry(m.as_view()) {
            changed = true;
            continue;
        }
        let (metric_scale, cleaned) = match hat {
            Some(h) => open_slots::contract_isolated_metric_squares(&m, h),
            None => (Atom::num(1), m),
        };
        if metric_scale != Atom::num(1) {
            changed = true;
            if metric_scale.is_zero() || open_slots::vanishes_by_antisymmetry(cleaned.as_view()) {
                continue;
            }
            let reg = lorentz.regulate_reduced(&metric_scale)?;
            out.push((c * reg).expand() * cleaned);
        } else {
            out.push(c * cleaned);
        }
    }
    if !changed {
        return Ok(value.clone());
    }
    Ok(Atom::add_many(out))
}

/// The readouts of one loop-free coefficient `c` of a ghost-number-one root
/// under option C, as (part, kept window): with the node's cut `kmax` (`-1` at
/// depth margin 0) the open pole needs `[c I]` through `kmax`, the projected
/// constant `[P c I]` at `kmax + 1` alone (two parallel readouts, so that no
/// subtraction across interfaces is needed: the pole readout keeps the hatted
/// parts, the constant readout is barred). When `P c` is not certified on `c`
/// ([`LorentzCtx::root_coefficient_projection`]) the coefficient keeps the
/// complete product through `kmax + 1` and is counted as a fallback; at a cut
/// above `1/eps` (a depth margin) every coefficient keeps the complete product.
pub(crate) fn root_plan(
    lorentz: &LorentzCtx,
    coefficient: &Atom,
    kmax: i64,
    channels: &mut crate::uv::evaluation::RootChannels,
) -> Result<Vec<(Atom, (i64, i64))>> {
    if kmax < -1 {
        return Err(eyre!(
            "option C: a root pair whose cut {kmax} is below 1/eps (the readouts need 1/eps)"
        ));
    }
    if kmax > -1 {
        channels.margin += 1;
        return Ok(vec![(coefficient.clone(), (i64::MIN, kmax + 1))]);
    }
    match lorentz.root_coefficient_projection(coefficient) {
        Ok(projected) => {
            channels.certified += 1;
            channels.pole += 1;
            let mut parts = vec![(coefficient.clone(), (i64::MIN, kmax))];
            if projected.expand().is_zero() {
                channels.zero_constant += 1;
            } else {
                channels.constant += 1;
                parts.push((projected, (kmax + 1, kmax + 1)));
            }
            Ok(parts)
        }
        Err(reason) => {
            channels.fallbacks += 1;
            tracing::debug!(reason = %reason, "option C: a root coefficient keeps a complete product");
            Ok(vec![(coefficient.clone(), (i64::MIN, kmax + 1))])
        }
    }
}

/// The planned parts of one root coefficient (option C): `root_plan`'s
/// readouts, each with its regular form searched through the highest order of
/// the part that can reach its window (`through + loops`) and its valuation; a
/// part that vanishes through that order is an empty window (counted `empty`,
/// no alias). When the regular form of a part cannot be formed (a pole above
/// order 8, `eps` inside a function), the whole coefficient is planned instead
/// at the complete window (option A's product) and counted as a fallback; if
/// even that fails the coefficient is refused, as option A refuses it.
pub(crate) fn planned_parts(
    lorentz: &LorentzCtx,
    coefficient: &Atom,
    kmax: i64,
    loops: i64,
    channels: &mut crate::uv::evaluation::RootChannels,
) -> Result<Vec<(Atom, (i64, i64), i64, super::coefficient_alias::RegularForm)>> {
    use super::coefficient_alias::regular_form;
    let mut probe = *channels;
    let parts = root_plan(lorentz, coefficient, kmax, &mut probe)?;
    let mut formed = Vec::with_capacity(parts.len());
    let mut failed = None;
    for (part, keep) in &parts {
        match regular_form(part, keep.1 + loops) {
            Ok(form) => formed.push(form),
            Err(error) => {
                failed = Some(error);
                break;
            }
        }
    }
    let mut out = Vec::new();
    if let Some(error) = failed {
        // the whole coefficient at the complete window, counted
        tracing::debug!(reason = %error, "option C: a root coefficient keeps a complete product");
        channels.fallbacks += 1;
        let keep = (i64::MIN, kmax + 1);
        if let Some(form) = regular_form(coefficient, keep.1 + loops)? {
            match form.valuation() {
                Some(valuation) => out.push((coefficient.clone(), keep, valuation, form)),
                None => channels.empty += 1,
            }
        }
        return Ok(out);
    }
    *channels = probe;
    // a certified coefficient whose projection has a higher valuation than the
    // whole (hatted parts at a lower power of eps): the split asks the integral
    // less deep than one complete window would. The projection's valuation is
    // its certified LOWER bound: the first non-vanishing order found, or, when
    // its search found none through its bound, one order beyond the search (`H
    // + e^2 B` at one loop: the constant readout is searched through order 1
    // and is empty, its valuation at least 2)
    if let [Some(whole), Some(projected)] = &formed[..]
        && let Some(whole_val) = whole.valuation()
    {
        let proj_bound = projected
            .valuation()
            .unwrap_or(projected.searched.max(-1) + 1 - projected.pole_shift);
        if proj_bound > whole_val {
            channels.mixed += 1;
        } else if let Some(proj_val) = projected.valuation()
            && proj_val <= whole_val
        {
            // Non-mixed certified coefficient: both readouts ask the integral
            // to at least `(kmax + 1) - whole_val`, so splitting saves zero
            // Vakint depth while doubling aliases and restore work. Collapse
            // to a single alias for the complete window `(i64::MIN, kmax + 1)`
            // (the root terminal applies `P` identically to the `eps^0` order)
            // while keeping all `RootChannels` counts unchanged. Extend the
            // regular form by one order so `restore()` can reuse (and in
            // shadow mode verify) `cached_taylor` directly.
            let full_form = regular_form(coefficient, (kmax + 1) + loops)
                .ok()
                .flatten()
                .unwrap_or_else(|| whole.clone());
            return Ok(vec![(
                coefficient.clone(),
                (i64::MIN, kmax + 1),
                whole_val,
                full_form,
            )]);
        }
    }
    for ((part, keep), form) in parts.into_iter().zip(formed) {
        let Some(form) = form else {
            continue;
        };
        match form.valuation() {
            Some(valuation) => out.push((part, keep, valuation, form)),
            None => channels.empty += 1,
        }
    }
    Ok(out)
}

/// Step 3: the integration's input, `sum_m m eps^-P alias_m` per integral:
/// each coefficient is its bookkept terms with `d -> 4 - 2 eps`,
/// `dh -> -2 eta` ([`LorentzCtx::regulate_reduced`]) plus the present
/// algebra of its fallback terms (one call for the node, behind markers).
/// The check mode reduces the present path's terms the same way and
/// compares every coefficient ([`difference_is_zero`]).
pub(crate) fn aliased_expression(
    contracted: ContractedTerms,
    lorentz: &LorentzCtx,
    sizes: &mut PipelineSizes,
    nterms: i64,
    channels: &mut crate::uv::evaluation::RootChannels,
) -> Result<(VakintExpression, CoefficientAliases)> {
    let mut aliases = CoefficientAliases::default();
    let mut terms = Vec::new();
    let started = std::time::Instant::now();
    let hits = ALGEBRA_MEMO_COUNTS.hits.load(Ordering::Relaxed);
    let misses = ALGEBRA_MEMO_COUNTS.misses.load(Ordering::Relaxed);
    let stats_before = structure_stats();
    let eps = GS.dim_epsilon;
    let check = check_algebra();
    // The fallback terms of all coefficients of the node in one pass of the
    // algebra, each coefficient behind a scalar marker (the algebra is
    // linear over the markers), then split by the markers.
    let marker = |k: usize| {
        Atom::var(symbolica::symbol!(format!(
            "gammalooprs::prefactor_marker{k}"
        )))
    };
    let mut slots: Vec<(usize, LoopExponents)> = Vec::new();
    let mut combined = Vec::new();
    let mut combined_old = Vec::new();
    let mut done: Vec<Atom> = Vec::new();
    let mut heads = Vec::new();
    for (t, (integral, vectors, coefficients)) in contracted.into_iter().enumerate() {
        for (exponents, c) in coefficients {
            let k = slots.len();
            if !c.fallback.is_empty() {
                combined.push(marker(k) * Atom::add_many(c.fallback));
            }
            if check && !c.old.is_empty() {
                combined_old.push(marker(k) * Atom::add_many(c.old));
            }
            // the bookkept structures with their bound labels renamed in one
            // order (equal structures up to summed labels meet), antisymmetric
            // zero tensors dropped, and each coefficient regulated and expanded:
            // a zero one is dropped. Do NOT run new metric contractions here:
            // bookkept structures are already reduced by the open-slot route,
            // and any uncontracted late full/hatted structure injected into
            // `done` must reach `root_plan` intact so Option C falls back cleanly.
            let clock = std::time::Instant::now();
            let mut grouped: HashMap<Atom, Vec<Atom>> = HashMap::new();
            for (structure, cs) in c.done {
                if open_slots::vanishes_by_antisymmetry(structure.as_view()) {
                    continue;
                }
                let (sign, normal) = open_slots::bound_normal_form_signed(&structure);
                if sign.is_zero() {
                    continue;
                }
                if sign == Atom::num(1) {
                    grouped.entry(normal).or_default().extend(cs);
                } else {
                    grouped
                        .entry(normal)
                        .or_default()
                        .extend(cs.into_iter().map(|x| x * &sign));
                }
            }
            let mut parts = Vec::with_capacity(grouped.len());
            for (structure, cs) in grouped {
                let coefficient = lorentz.regulate_reduced(&Atom::add_many(cs))?.expand();
                if !coefficient.is_zero() {
                    parts.push(coefficient * structure);
                }
            }
            done.push(Atom::add_many(parts));
            sizes.regulate_seconds += clock.elapsed().as_secs_f64();
            slots.push((t, exponents));
        }
        heads.push((integral, vectors));
    }
    let markers: Vec<Atom> = (0..slots.len()).map(marker).collect();
    let marker_index: HashMap<&Atom, usize> = markers
        .iter()
        .enumerate()
        .map(|(k, m)| (m, k))
        .collect();
    let split = |reduced: &Atom| -> Result<Vec<Atom>> {
        let mut by_marker: Vec<Atom> = vec![Atom::Zero; markers.len()];
        if !markers.is_empty() && !reduced.is_zero() {
            for (monomial, coefficient) in reduced.coefficient_list::<u8>(&markers) {
                let Some(&k) = marker_index.get(&monomial) else {
                    return Err(eyre!(
                        "the scheme's algebra did not keep the coefficients apart: {monomial}"
                    ));
                };
                by_marker[k] = coefficient;
            }
        }
        Ok(by_marker)
    };
    let clock = std::time::Instant::now();
    let fallback_stage =
        vakint::stage_timing::StageSpan::new("gamma.integrated.prefactor_algebra.fallback");
    idenso::index_watch::word_powers::note(
        "reduce_prefactor, its list",
        format!("a node, texts {}", if combined.is_empty() { "none" } else { "SOME" }),
        Atom::num(combined.len() as i64).as_view(),
    );
    let reduced = if combined.is_empty() {
        Atom::Zero
    } else {
        lorentz.reduce_prefactor(&Atom::add_many(combined))?
    };
    drop(fallback_stage);
    structure_stat(7, clock.elapsed().as_nanos() as usize);
    sizes.open_slot_stats[open_slots::STAT_FALLBACK_NS] += clock.elapsed().as_nanos() as usize;
    let clock = std::time::Instant::now();
    let mut by_marker = split(&reduced)?;
    // the exact antisymmetry rule on this algebra call's output as on every
    // other one of the pipeline (a Levi-Civita tensor on a symmetric pair)
    for coefficient in by_marker.iter_mut() {
        if !coefficient.is_zero() {
            *coefficient = without_antisymmetric_zeros(coefficient, lorentz)?;
        }
    }
    structure_stat(8, clock.elapsed().as_nanos() as usize);
    let mut pure_done = vec![false; by_marker.len()];
    for (k, d) in done.into_iter().enumerate() {
        if !d.is_zero() {
            if by_marker[k].is_zero() {
                pure_done[k] = true;
                by_marker[k] = d;
            } else {
                // (already regulated)
                by_marker[k] = by_marker[k].clone() + d;
            }
        }
    }
    if check {
        let old_reduced = if combined_old.is_empty() {
            Atom::Zero
        } else {
            lorentz.reduce_prefactor_independent(&Atom::add_many(combined_old))?
        };
        let old_by_marker = split(&old_reduced)?;
        let compared = std::mem::take(&mut by_marker);
        for (k, (new, old)) in compared.iter().zip(&old_by_marker).enumerate() {
            match difference_is_zero(lorentz, &(new.clone() - old))? {
                None => sizes.check_equal += 1,
                Some(text) => {
                    sizes.check_differ += 1;
                    let (t, exponents) = &slots[k];
                    let line = format!(
                        "term {t} loop monomial {exponents:?}: {text}\n  new: {}\n  old: {}",
                        new.to_canonical_string()
                            .chars()
                            .take(3000)
                            .collect::<String>(),
                        old.to_canonical_string()
                            .chars()
                            .take(3000)
                            .collect::<String>()
                    );
                    eprintln!("GAMMALOOP_BMHV_CHECK_ALGEBRA difference: {line}");
                    // the whole objects, when a directory is named
                    if let Ok(dir) = std::env::var("GAMMALOOP_BMHV_CHECK_ALGEBRA_DIR") {
                        static N: AtomicUsize = AtomicUsize::new(0);
                        let n = N.fetch_add(1, Ordering::Relaxed);
                        let _ = std::fs::create_dir_all(&dir);
                        let _ = std::fs::write(
                            std::path::Path::new(&dir).join(format!("difference_{n:05}.txt")),
                            format!(
                                "{text}\n## new\n{}\n## old\n{}\n",
                                new.to_canonical_string(),
                                old.to_canonical_string()
                            ),
                        );
                    }
                    if sizes.check_first_difference.is_none() {
                        sizes.check_first_difference = Some(line);
                    }
                }
            }
        }
        if sizes.check_differ > 0 {
            return Err(eyre!(
                "GAMMALOOP_BMHV_CHECK_ALGEBRA detected {} mismatch(es); first: {}",
                sizes.check_differ,
                sizes
                    .check_first_difference
                    .as_deref()
                    .unwrap_or("unknown")
            ));
        }
        // `GAMMALOOP_BMHV_PRESENT_PATH=1`: the present path's coefficients go
        // on (records of the present path from the same binary)
        by_marker = if present_path() {
            old_by_marker
        } else {
            compared
        };
    }
    if dumping() {
        let refs: Vec<(String, &Atom)> = slots
            .iter()
            .zip(&by_marker)
            .map(|((t, exponents), c)| {
                (
                    format!("term {t} loop monomial {exponents:?}: scalar coefficient"),
                    c,
                )
            })
            .collect();
        dump_objects("algebra", "out", None, &refs);
    }
    let clock = std::time::Instant::now();
    let mut numerators: Vec<Vec<Atom>> = vec![Vec::new(); heads.len()];
    let mut next = 1_000_000;
    let planned = lorentz.root_coefficient_orders();
    let audit_node_seq = if planned {
        optc_audit::next_node_seq_if_active()
    } else {
        None
    };
    for (idx, ((t, exponents), coefficient)) in slots.into_iter().zip(by_marker).enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let loops = integral_loops(heads[t].0.as_view());
        sizes.coefficients += 1;
        sizes.coefficient_bytes += coefficient.as_view().get_byte_size();
        if planned {
            // option C at a ghost-number-one root: the planned orders
            let kmax = -loops + nterms - 1;
            // a coefficient that is zero only after expansion plans nothing and counts nothing;
            // pure `done` entries are already sums of expanded non-zero scalars times distinct
            // structures.
            if !pure_done[idx] && coefficient.expand().is_zero() {
                continue;
            }
            let channels_before = *channels;
            let mut audit_readouts = Vec::new();
            for (part, keep, valuation, form) in
                planned_parts(lorentz, &coefficient, kmax, loops, channels)?
            {
                let pole_shift = form.pole_shift;
                match aliases.alias_planned(
                    &heads[t].0,
                    &exponents,
                    &form,
                    loops,
                    &mut next,
                    kmax,
                    keep,
                    valuation,
                )? {
                    Some((written, requested)) => {
                        if written.contains_symbol(eps) {
                            sizes.pole_shifted += 1;
                        }
                        if audit_node_seq.is_some() {
                            audit_readouts.push(optc_audit::OptCReadoutAudit {
                                part: part.clone(),
                                keep,
                                valuation,
                                pole_shift,
                                requested_max_eps_order: Some(requested),
                            });
                        }
                        numerators[t].push(written);
                    }
                    None => {
                        channels.empty += 1;
                        if audit_node_seq.is_some() {
                            audit_readouts.push(optc_audit::OptCReadoutAudit {
                                part: part.clone(),
                                keep,
                                valuation,
                                pole_shift,
                                requested_max_eps_order: None,
                            });
                        }
                    }
                }
                drop(part);
            }
            if let Some(node_seq) = audit_node_seq {
                let delta = crate::uv::evaluation::RootChannels {
                    certified: channels.certified - channels_before.certified,
                    pole: channels.pole - channels_before.pole,
                    constant: channels.constant - channels_before.constant,
                    zero_constant: channels.zero_constant - channels_before.zero_constant,
                    mixed: channels.mixed - channels_before.mixed,
                    empty: channels.empty - channels_before.empty,
                    fallbacks: channels.fallbacks - channels_before.fallbacks,
                    margin: channels.margin - channels_before.margin,
                };
                optc_audit::record(optc_audit::OptCRootCoeffAudit {
                    node_seq,
                    integral: heads[t].0.clone(),
                    exponents: exponents.clone(),
                    loops,
                    kmax,
                    coefficient: coefficient.clone(),
                    projected: lorentz.root_coefficient_projection(&coefficient),
                    delta_channels: delta,
                    readouts: audit_readouts,
                });
            }
            continue;
        }
        let written = aliases.alias_scalar_checked(
            &heads[t].0,
            &exponents,
            &coefficient,
            loops,
            &mut next,
            pure_done[idx],
        )?;
        if written.contains_symbol(eps) {
            sizes.pole_shifted += 1;
        }
        numerators[t].push(written);
    }
    structure_stat(9, clock.elapsed().as_nanos() as usize);
    for ((integral, vectors), numerator) in heads.into_iter().zip(numerators) {
        if numerator.is_empty() {
            continue;
        }
        terms.push(VakintTerm {
            integral,
            numerator: Atom::add_many(numerator),
            vectors,
        });
    }
    sizes.aliases = aliases.len();
    sizes.algebra_seconds += started.elapsed().as_secs_f64();
    sizes.algebra_hits += ALGEBRA_MEMO_COUNTS.hits.load(Ordering::Relaxed) - hits;
    sizes.algebra_misses += ALGEBRA_MEMO_COUNTS.misses.load(Ordering::Relaxed) - misses;
    let stats_after = structure_stats();
    for i in 0..10 {
        sizes.structure_stats[i] += stats_after[i] - stats_before[i];
    }
    Ok((VakintExpression(terms), aliases))
}

/// The workflow trace of the process (`renormalize --workflow-trace FILE`):
/// the open buffered file, the current graph id and the node counter.
struct Trace {
    file: std::io::BufWriter<std::fs::File>,
    graph: String,
    node: i64,
}

static TRACE: LazyLock<Mutex<Option<Trace>>> = LazyLock::new(|| Mutex::new(None));

/// The dump of one graph's objects per stage (`renormalize --workflow-dump
/// GRAPH_ID DIR`): the graph to dump, the directory, whether the current graph
/// is it, the current node.
struct Dump {
    graph: String,
    dir: std::path::PathBuf,
    active: bool,
    node: i64,
}

static DUMP: LazyLock<Mutex<Option<Dump>>> = LazyLock::new(|| Mutex::new(None));

/// Dump every stage of every node of the graph `graph` into `dir` (created).
pub fn open_workflow_dump(graph: &str, dir: &std::path::Path) -> Result<()> {
    std::fs::create_dir_all(dir)?;
    *DUMP.lock().unwrap() = Some(Dump {
        graph: graph.to_owned(),
        dir: dir.to_owned(),
        active: false,
        node: 0,
    });
    Ok(())
}

/// Whether the current graph is the one being dumped.
pub(crate) fn dumping() -> bool {
    DUMP.lock().unwrap().as_ref().is_some_and(|d| d.active)
}

/// Write the objects of one (node, stage, in|out) as Symbolica canonical
/// text, one section per labelled object, into
/// `DIR/node<NN>_<stage>_<in|out>.txt` (`node-1` for the graph's own stage).
/// A no-op unless the current graph is dumped.
pub(crate) fn dump_objects(
    stage: &str,
    direction: &str,
    node: Option<i64>,
    objects: &[(String, &Atom)],
) {
    use std::io::Write;
    let guard = DUMP.lock().unwrap();
    let Some(dump) = guard.as_ref().filter(|d| d.active) else {
        return;
    };
    let node = node.unwrap_or(dump.node);
    let name = if node < 0 {
        format!("graph_{stage}_{direction}.txt")
    } else {
        format!("node{node:02}_{stage}_{direction}.txt")
    };
    if let Ok(mut file) = std::fs::File::create(dump.dir.join(name)) {
        for (label, atom) in objects {
            let _ = writeln!(
                file,
                "## {label} ({} bytes)",
                atom.as_view().get_byte_size()
            );
            let _ = writeln!(file, "{}\n", atom.to_canonical_string());
        }
    }
}

/// Open (append) the workflow trace of the process.
pub fn open_workflow_trace(path: &std::path::Path) -> Result<()> {
    let file = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)?;
    *TRACE.lock().unwrap() = Some(Trace {
        file: std::io::BufWriter::with_capacity(64 * 1024, file),
        graph: String::new(),
        node: 0,
    });
    Ok(())
}

/// Start the trace of a graph (its id, node counter 0), and its dump if it is
/// the graph to dump.
pub(crate) fn trace_graph(graph: &str) {
    if let Some(dump) = DUMP.lock().unwrap().as_mut() {
        dump.active = dump.graph == graph;
        dump.node = 0;
    }
    if let Some(trace) = TRACE.lock().unwrap().as_mut() {
        trace.graph = graph.to_owned();
        trace.node = 0;
    }
}

/// Write one trace line onto an already-locked `Trace`.
#[allow(clippy::too_many_arguments)]
fn write_trace_line(
    trace: &mut Trace,
    stage: &str,
    seconds: f64,
    terms: (usize, usize),
    bytes: (usize, usize),
    memo: Option<(usize, usize)>,
    extra: serde_json::Value,
    loops: i64,
    rss: Option<u64>,
) {
    use std::io::Write;
    let mut line = serde_json::json!({
        "format": "gammaloop.workflow_trace/1",
        "graph": trace.graph,
        "node": if stage == "keys" || stage == "feynman_rules" { -1 } else { trace.node },
        "loops": loops,
        "stage": stage,
        "seconds": seconds,
        "terms_in": terms.0,
        "terms_out": terms.1,
        "bytes_in": bytes.0,
        "bytes_out": bytes.1,
        "extra": extra,
    });
    if let Some((hits, misses)) = memo {
        line["memo_hits"] = hits.into();
        line["memo_misses"] = misses.into();
    }
    if let Some(rss) = rss {
        line["rss_bytes"] = rss.into();
    }
    if let Err(err) = serde_json::to_writer(&mut trace.file, &line) {
        tracing::error!(stage, error = %err, "failed to serialize workflow trace line");
        eprintln!("workflow trace write error ({stage}): {err}");
    } else if let Err(err) = trace.file.write_all(b"\n") {
        tracing::error!(stage, error = %err, "failed to write workflow trace newline");
        eprintln!("workflow trace write error ({stage}): {err}");
    }
}

/// One trace line (no-op without a trace file). `node` -1: the current node.
#[allow(clippy::too_many_arguments)]
pub(crate) fn trace_line(
    stage: &str,
    seconds: f64,
    terms: (usize, usize),
    bytes: (usize, usize),
    memo: Option<(usize, usize)>,
    extra: serde_json::Value,
    loops: i64,
) {
    use std::io::Write;
    let mut guard = TRACE.lock().unwrap();
    let Some(trace) = guard.as_mut() else {
        return;
    };
    write_trace_line(
        trace,
        stage,
        seconds,
        terms,
        bytes,
        memo,
        extra,
        loops,
        resident_bytes(),
    );
    if let Err(err) = trace.file.flush() {
        tracing::error!(stage, error = %err, "failed to flush workflow trace");
        eprintln!("workflow trace flush error ({stage}): {err}");
    }
}

/// The resident memory of the process (Linux `/proc/self/statm`), in bytes.
fn resident_bytes() -> Option<u64> {
    let statm = std::fs::read_to_string("/proc/self/statm").ok()?;
    let pages: u64 = statm.split_whitespace().nth(1)?.parse().ok()?;
    Some(pages * 4096)
}

/// The trace lines of one node's pipeline, then the node counter advances.
pub(crate) fn trace_node(
    loops: i64,
    bytes_in: usize,
    sizes: &PipelineSizes,
    stages: &[(&str, f64, usize)],
    bytes_out: usize,
) {
    use std::io::Write;
    if let Some(dump) = DUMP.lock().unwrap().as_mut() {
        dump.node += 1;
    }
    let mut guard = TRACE.lock().unwrap();
    let Some(trace) = guard.as_mut() else {
        return;
    };
    let rss = resident_bytes();
    use serde_json::json;
    write_trace_line(
        trace,
        "collect",
        sizes.collect_seconds,
        (sizes.monomials, sizes.prefactors),
        (bytes_in, sizes.collected_bytes),
        None,
        json!({"prefactors": sizes.prefactors, "loop_tensors": sizes.loop_tensors}),
        loops,
        rss,
    );
    write_trace_line(
        trace,
        "tensor_reduce",
        sizes.reduce_seconds,
        (sizes.loop_tensors, sizes.loop_tensors),
        (0, 0),
        Some((sizes.tensor_hits, sizes.tensor_misses)),
        json!({}),
        loops,
        rss,
    );
    write_trace_line(
        trace,
        "contract",
        sizes.contract_seconds,
        (sizes.prefactors, sizes.contracted_terms),
        (sizes.collected_bytes, sizes.contracted_bytes),
        None,
        json!({}),
        loops,
        rss,
    );
    // the algebra: the open-slot algebra of the prefactors (run inside
    // `contracted_coefficients`) and the fallback, the regulation, the aliases
    let mut algebra_extra = json!({
        "monomials": sizes.structure_stats[0],
        "distinct_written": sizes.structure_stats[1],
        "distinct_canonical": sizes.structure_stats[2],
        "split_seconds": sizes.structure_stats[3] as f64 * 1e-9,
        "key_seconds": sizes.structure_stats[4] as f64 * 1e-9,
        "idenso_seconds": sizes.structure_stats[5] as f64 * 1e-9,
        "restore_seconds": sizes.structure_stats[6] as f64 * 1e-9,
        "reduce_seconds": sizes.structure_stats[7] as f64 * 1e-9,
        "split_markers_seconds": sizes.structure_stats[8] as f64 * 1e-9,
        "alias_seconds": sizes.structure_stats[9] as f64 * 1e-9,
        "open_slot_seconds": sizes.open_algebra_seconds,
        "open_slot_memo_hits": sizes.open_slot_stats[open_slots::STAT_HITS],
        "open_slot_memo_misses": sizes.open_slot_stats[open_slots::STAT_MISSES],
        "open_slot_memo2_hits": sizes.open_slot_stats[open_slots::STAT_HITS2],
        "open_slot_not_stored": sizes.open_slot_stats[open_slots::STAT_NOT_STORED],
        "open_slot_idenso_seconds": sizes.open_slot_stats[open_slots::STAT_IDENSO_NS] as f64 * 1e-9,
        "open_slot_monomials": sizes.open_slot_stats[open_slots::STAT_MONOMIALS],
        "bookkept_terms": sizes.open_slot_stats[open_slots::STAT_DONE],
        "fallback_terms": sizes.open_slot_stats[open_slots::STAT_FALLBACK],
        "zero_terms": sizes.open_slot_stats[open_slots::STAT_ZERO],
        "fallback_seconds": sizes.open_slot_stats[open_slots::STAT_FALLBACK_NS] as f64 * 1e-9,
        "table_parse_seconds": sizes.table_parse_seconds,
        "regulate_seconds": sizes.regulate_seconds,
        "check": check_algebra(),
        "routed_present": sizes.routed_present,
        "open_slot_threshold": sizes.open_slot_threshold,
        "memo_clears_cumulative": memo_clears(),
        "present_path": check_algebra() && present_path(),
        "check_equal": sizes.check_equal,
        "check_differ": sizes.check_differ,
        "check_first_difference": sizes.check_first_difference,
        "check_equal_by_colour_cumulative": CHECK_ZERO_BY_COLOUR.load(Ordering::Relaxed),
        "check_equal_by_exact_reduction_cumulative": CHECK_ZERO_BY_EXACT_REDUCTION.load(Ordering::Relaxed),
        "outcome_memo_hits_cumulative": open_slots::OUTCOME_COUNTS[0].load(Ordering::Relaxed),
        "fallback_memo_hits_cumulative": open_slots::FALLBACK_COUNTS[0].load(Ordering::Relaxed),
        "fallback_memo_misses_cumulative": open_slots::FALLBACK_COUNTS[1].load(Ordering::Relaxed),
        "outcome_memo_misses_cumulative": open_slots::OUTCOME_COUNTS[1].load(Ordering::Relaxed),
        "fallback_reasons_cumulative": serde_json::to_value(&*open_slots::FALLBACK_REASONS.lock().unwrap()).unwrap_or_default(),
    });
    algebra_extra["fast_dod_checks_cumulative"] =
        json!(crate::uv::uv_graph::fast_dod_checks_count());
    algebra_extra["direct_materialize_checks_cumulative"] =
        json!(super::integrated::Integrated::direct_materialize_checks_count());
    algebra_extra["fast_vacuum_tensor_checks_cumulative"] =
        json!(super::fast_vacuum_tensor::repo_adapter::stats()[3]);
    let (shadow_pieces, shadow_restore) = super::coefficient_alias::fast_shadow_counts();
    algebra_extra["shadow_scalar_checks_cumulative"] = json!(shadow_pieces[0]);
    algebra_extra["shadow_restore_checks_cumulative"] = json!(shadow_restore[0]);
    algebra_extra["shadow_cached_taylor_checks_cumulative"] =
        json!(super::coefficient_alias::fast_cached_taylor_shadow_counts()[0]);
    write_trace_line(
        trace,
        "algebra",
        sizes.algebra_seconds + sizes.open_algebra_seconds,
        (sizes.contracted_terms, sizes.coefficients),
        (sizes.contracted_bytes, sizes.coefficient_bytes),
        Some((sizes.algebra_hits, sizes.algebra_misses)),
        algebra_extra,
        loops,
        rss,
    );
    for (stage, seconds, out) in stages {
        let mut extra = json!({"aliases": sizes.aliases, "pole_shifted": sizes.pole_shifted});
        if *stage == "integrate" {
            // scalar integrals the node asked for (one per aliased monomial);
            // the hits of a memo of scalar integrals are filled by that memo
            extra["integrals"] = sizes.aliases.into();
            extra["integrals_memo_hits"] = sizes
                .integral_memo_hits
                .map_or(serde_json::Value::Null, Into::into);
            // what became of the integrals that this node requested
            extra["integrals_requested"] =
                sizes
                    .requested_integrals
                    .map_or(serde_json::Value::Null, |(count, requested)| {
                        json!({
                            "count": count,
                            "fast": requested.fast,
                            "zero_no_scale": requested.no_scale,
                            "zero_numerator": requested.zero_numerator,
                            "zero_odd_numerator": requested.odd_numerator,
                            "zero_reduction": requested.zero_reduction,
                            "zero_above_window": requested.above_window,
                        })
                    });
            // the second reductions that confirm a zero, over the whole process
            let (count, time) = vakint::zero_confirmations();
            extra["zero_confirmations_cumulative"] =
                json!({"count": count, "seconds": time.as_secs_f64()});
        }
        write_trace_line(
            trace,
            stage,
            *seconds,
            (sizes.coefficients, 0),
            (sizes.coefficient_bytes, *out),
            None,
            extra,
            loops,
            rss,
        );
    }
    let _ = bytes_out;
    if let Err(err) = trace.file.flush() {
        tracing::error!(error = %err, "failed to flush workflow trace after node");
        eprintln!("workflow trace flush error: {err}");
    }
    trace.node += 1;
}

/// Pure-Rust diagnostic observer and independent wider-window verifier for
/// Option C root-coefficient planning (used only by explicit audit tests; zero
/// runtime overhead when inactive).
#[doc(hidden)]
pub mod optc_audit {
    use super::*;
    use std::cell::RefCell;

    #[derive(Clone, Debug)]
    pub struct OptCReadoutAudit {
        pub part: Atom,
        pub keep: (i64, i64),
        pub valuation: i64,
        pub pole_shift: i64,
        pub requested_max_eps_order: Option<i64>,
    }

    #[derive(Clone, Debug)]
    pub struct OptCRootCoeffAudit {
        pub node_seq: usize,
        pub integral: Atom,
        pub exponents: LoopExponents,
        pub loops: i64,
        pub kmax: i64,
        pub coefficient: Atom,
        pub projected: Result<Atom, String>,
        pub delta_channels: crate::uv::evaluation::RootChannels,
        pub readouts: Vec<OptCReadoutAudit>,
    }

    #[derive(Clone, Debug)]
    pub struct OptCWiderWindowVerdict {
        pub false_zero: bool,
        pub omitted_nonzero: bool,
        pub retained_const_mismatch: bool,
        pub retained_pole_mismatch: Option<i64>,
        pub wide_const_zero: bool,
        pub detail: Option<String>,
    }

    thread_local! {
        static EVENTS: RefCell<Option<(usize, Vec<OptCRootCoeffAudit>)>> =
            const { RefCell::new(None) };
    }

    pub fn start() {
        EVENTS.with(|slot| *slot.borrow_mut() = Some((0, Vec::new())));
    }

    pub fn take() -> Vec<OptCRootCoeffAudit> {
        EVENTS.with(|slot| slot.borrow_mut().take().map(|(_, ev)| ev).unwrap_or_default())
    }

    pub(super) fn next_node_seq_if_active() -> Option<usize> {
        EVENTS.with(|slot| {
            let mut borrow = slot.borrow_mut();
            let (seq, _) = borrow.as_mut()?;
            let current = *seq;
            *seq += 1;
            Some(current)
        })
    }

    pub(super) fn record(event: OptCRootCoeffAudit) {
        EVENTS.with(|slot| {
            if let Some((_, events)) = slot.borrow_mut().as_mut() {
                events.push(event);
            }
        });
    }

    /// Evaluate the scalar integral `I = (integral, exponents)` through
    /// `eps^(max_order)` via `Vakint` directly (independent of Option C's
    /// planning), returning its Laurent orders `BTreeMap<i64, Atom>`.
    fn evaluate_scalar_wide(
        vakint: &Vakint,
        base_settings: &VakintSettings,
        integral: &Atom,
        exponents: &LoopExponents,
        loops: i64,
        max_order: i64,
        cache: &mut HashMap<(Atom, LoopExponents, i64), BTreeMap<i64, Atom>>,
    ) -> Result<BTreeMap<i64, Atom>> {
        let key = (integral.clone(), exponents.clone(), max_order);
        if let Some(hit) = cache.get(&key) {
            return Ok(hit.clone());
        }
        let s = &vakint::symbols::S;
        let mut next = 500_000i64;
        let mut num = Atom::num(1);
        for &((i, j), e) in exponents {
            for _ in 0..e {
                next += 1;
                num = num
                    * function!(s.k, i, function!(s.dot_dummy_ind, next))
                    * function!(s.k, j, function!(s.dot_dummy_ind, next));
            }
        }
        let mut settings = base_settings.clone();
        settings.number_of_terms_in_epsilon_expansion = (max_order + loops + 1).max(1);
        let mut expr = VakintExpression(vec![VakintTerm {
            integral: integral.clone(),
            numerator: num,
            vectors: Vec::new(),
        }]);
        idenso::strict::owned_by_vakint(|| expr.evaluate_integral(vakint, &settings))?;
        let raw = Atom::from(expr).expand();
        let eps = GS.dim_epsilon;
        let depth = usize::try_from(max_order.max(0)).unwrap_or(0);
        let series = raw
            .series(eps, 0, depth)
            .map_err(|e| eyre!("series error on scalar integral: {e}"))?;
        let mut orders = BTreeMap::new();
        for (pow, coeff) in series.terms() {
            if !pow.is_integer() {
                return Err(eyre!("non-integer series power {pow}"));
            }
            let p = pow
                .numerator()
                .to_i64()
                .ok_or_else(|| eyre!("non-i64 series power"))?;
            if p <= max_order && !coeff.is_zero() {
                orders.insert(p, coeff.expand());
            }
        }
        cache.insert(key, orders.clone());
        Ok(orders)
    }

    /// Multiply `tensor_expr` (a sum of `scalar(eps) * tensor_structure`) by a
    /// scalar Laurent series `i_orders` and extract exact orders in `from..=through`.
    fn multiply_laurent_orders(
        tensor_expr: &Atom,
        i_orders: &BTreeMap<i64, Atom>,
        from: i64,
        through: i64,
    ) -> Result<BTreeMap<i64, Atom>> {
        let eps = GS.dim_epsilon;
        let i_atom = Atom::add_many(
            i_orders
                .iter()
                .map(|(&p, c)| c * Atom::var(eps).pow(Atom::num(p)))
                .collect::<Vec<_>>(),
        );
        if i_atom.is_zero() || tensor_expr.is_zero() {
            return Ok(BTreeMap::new());
        }
        let mut mons = Vec::new();
        crate::uv::lorentz::tensor_monomials(tensor_expr.as_view(), &mut mons);
        let mut by_order: BTreeMap<i64, Vec<Atom>> = BTreeMap::new();
        let depth = usize::try_from(through.max(0) + 1).unwrap_or(1);
        for (c_scalar, structure) in mons {
            if c_scalar.is_zero() {
                continue;
            }
            let prod = (&c_scalar * &i_atom).expand();
            if prod.is_zero() {
                continue;
            }
            let series = prod
                .series(eps, 0, depth)
                .map_err(|e| eyre!("series error on coefficient product: {e}"))?;
            for (pow, coeff) in series.terms() {
                if !pow.is_integer() {
                    return Err(eyre!("non-integer series power {pow}"));
                }
                let p = pow
                    .numerator()
                    .to_i64()
                    .ok_or_else(|| eyre!("non-i64 series power"))?;
                if p >= from && p <= through && !coeff.is_zero() {
                    by_order.entry(p).or_default().push(coeff * &structure);
                }
            }
        }
        let mut out = BTreeMap::new();
        for (p, terms) in by_order {
            let sum = Atom::add_many(terms);
            if !sum.is_zero() {
                out.insert(p, sum);
            }
        }
        Ok(out)
    }

    /// Independent unshifted wider-window control for one Option C root
    /// coefficient event: evaluates `I` through `eps^(pole_shift + 2)` directly
    /// via `Vakint`, multiplies `c * I` without `root_plan` or
    /// `root_coefficient_projection`, projects the `eps^0` order with the
    /// terminal's `projected_constant`, and compares against Option C's planned
    /// readouts (and confirms zero omitted constant whenever `zero_constant` or
    /// `empty` was claimed).
    pub fn verify_independent_wider_window(
        event: &OptCRootCoeffAudit,
        model: &crate::model::Model,
        uv_settings: &crate::uv::UVgenerationSettings,
        vakint: &Vakint,
        cache: &mut HashMap<(Atom, LoopExponents, i64), BTreeMap<i64, Atom>>,
    ) -> Result<OptCWiderWindowVerdict> {
        let lorentz = LorentzCtx::new(uv_settings, model)?.at_ghost_one_root();
        let max_pole_shift = event
            .readouts
            .iter()
            .map(|r| r.pole_shift)
            .max()
            .unwrap_or(0)
            .max(
                super::super::coefficient_alias::regular_form(&event.coefficient, 0)?
                    .map_or(0, |rf| rf.pole_shift),
            );
        let wide_max_order = (max_pole_shift + 2).max(2);
        let base_vakint_settings = uv_settings.vakint.true_settings();
        let i_wide = evaluate_scalar_wide(
            vakint,
            &base_vakint_settings,
            &event.integral,
            &event.exponents,
            event.loops,
            wide_max_order,
            cache,
        )?;
        // Unshifted wider-window product `c * I_wide` through `eps^0`.
        let wide_orders =
            multiply_laurent_orders(&event.coefficient, &i_wide, i64::MIN, event.kmax + 1)?;
        let wide_const_raw = wide_orders
            .get(&(event.kmax + 1))
            .cloned()
            .unwrap_or(Atom::Zero);
        let wide_const_proj = if wide_const_raw.is_zero() {
            Atom::Zero
        } else {
            let after = lorentz.after_integration(wide_const_raw)?;
            lorentz.projected_constant(&after)?
        };
        let wide_const_zero = difference_is_zero(&lorentz, &wide_const_proj)?.is_none();

        // Option C's exact planned contribution from its actual requested bounds.
        let mut optc_by_order: BTreeMap<i64, Vec<Atom>> = BTreeMap::new();
        for ro in &event.readouts {
            let Some(req) = ro.requested_max_eps_order else {
                continue;
            };
            let i_trunc: BTreeMap<i64, Atom> = i_wide
                .iter()
                .filter(|&(&p, _)| p >= -event.loops && p <= req)
                .map(|(&p, v)| (p, v.clone()))
                .collect();
            let contrib = multiply_laurent_orders(&ro.part, &i_trunc, ro.keep.0, ro.keep.1)?;
            for (p, v) in contrib {
                optc_by_order.entry(p).or_default().push(v);
            }
        }
        let optc_const_raw = optc_by_order
            .get(&(event.kmax + 1))
            .map(|v| Atom::add_many(v.clone()))
            .unwrap_or(Atom::Zero);
        let optc_const_proj = if optc_const_raw.is_zero() {
            Atom::Zero
        } else {
            let after = lorentz.after_integration(optc_const_raw.clone())?;
            lorentz.projected_constant(&after)?
        };

        let false_zero = event.delta_channels.zero_constant > 0 && !wide_const_zero;
        let omitted_nonzero =
            event.delta_channels.empty > 0 && optc_const_raw.is_zero() && !wide_const_zero;
        let const_diff = difference_is_zero(&lorentz, &(optc_const_proj - wide_const_proj))?;
        let retained_const_mismatch = const_diff.is_some();

        let mut retained_pole_mismatch = None;
        let mut detail = const_diff;
        let all_pole_orders: std::collections::BTreeSet<i64> = wide_orders
            .keys()
            .chain(optc_by_order.keys())
            .copied()
            .filter(|&p| p <= event.kmax)
            .collect();
        for p in all_pole_orders {
            let w_raw = wide_orders.get(&p).cloned().unwrap_or(Atom::Zero);
            let c_raw = optc_by_order
                .get(&p)
                .map(|v| Atom::add_many(v.clone()))
                .unwrap_or(Atom::Zero);
            let w_after = if w_raw.is_zero() {
                Atom::Zero
            } else {
                lorentz.after_integration(w_raw)?
            };
            let c_after = if c_raw.is_zero() {
                Atom::Zero
            } else {
                lorentz.after_integration(c_raw)?
            };
            if let Some(d) = difference_is_zero(&lorentz, &(c_after - w_after))? {
                retained_pole_mismatch = Some(p);
                detail = Some(format!("pole eps^{p}: {d}"));
                break;
            }
        }
        Ok(OptCWiderWindowVerdict {
            false_zero,
            omitted_nonzero,
            retained_const_mismatch,
            retained_pole_mismatch,
            wide_const_zero,
            detail,
        })
    }
}

#[cfg(test)]
mod tests {
    use eyre::Result;
    use spenso::structure::representation::{Minkowski, RepName};
    use symbolica::{
        atom::{Atom, AtomCore},
        function, symbol,
    };

    use super::parse_table;
    use crate::{
        initialisation::test_initialise,
        utils::GS,
        uv::{
            index_guards::{Silent, Watch, counts},
            index_guards_tests::refused,
        },
    };

    /// A row of a table with `Q1(x)^2` and `x` in two other factors is refused as the reduction wrote it. If the restored
    /// names make it such a row, it is refused before the square is written as a scalar product, and a row without a
    /// square behind that. With two labels the row passes, and all count it.
    #[test]
    fn a_label_of_a_square_in_another_factor_of_a_table_row_is_refused() -> Result<()> {
        test_initialise()?;
        let vector = |n: i64, x: i64| {
            let slot = Minkowski {}.to_symbolic([Atom::var(GS.dim), function!(GS.hedgeaind, x, 1)]);
            function!(GS.emr_mom, n, slot)
        };
        let row = |x: i64| vector(1, 1).pow(2) * vector(2, x) * vector(3, x);
        let label = |x: i64| function!(GS.hedgeaind, x, 1);
        let read = |row: &Atom, joined: bool| {
            let restore = |value: Atom| match joined {
                true => value.replace(label(2)).with(label(1)),
                false => value,
            };
            parse_table(row, 0, 1, &restore, symbol!("UFO::dh"))
        };
        let one = |refused: u64| Silent {
            asked: 1,
            with_summed: 1,
            refused,
            ..Silent::default()
        };
        let no_square = vector(1, 1) * vector(2, 1) * vector(3, 2) * vector(4, 2);
        for (row, joined, place) in [
            (row(1), false, "names of a table row"),
            (row(2), true, "squares of a table"),
            (no_square, true, "names of a restored row"),
        ] {
            let watch = Watch::start("G");
            let (guard, _, _, label, _) = refused(read(&row, joined).map(drop));
            assert_eq!(guard, place);
            assert!(label.contains("hedge(1,1)"), "{label}");
            assert_eq!(counts().silent[place], one(1));
            let seen = idenso::index_watch::seen().expect("a watch");
            let found = seen.places.get("table_row").map(|own| own.found);
            assert_eq!(found, joined.then_some(1), "{place}");
            assert_eq!(refused(watch.finish()).0, place);
        }
        let watch = Watch::start("G");
        read(&row(2), false)?;
        let seen = idenso::index_watch::seen().expect("a watch");
        let table_row = &seen.places["table_row"];
        assert_eq!(
            (
                table_row.asked,
                table_row.powers_of_tensors,
                table_row.found
            ),
            (1, 1, 0)
        );
        for place in [
            "names of a table row",
            "squares of a table",
            "names of a restored row",
        ] {
            assert_eq!(counts().silent[place], one(0), "{place}");
        }
        assert_eq!(
            counts().silent["loop momenta of a table"],
            Silent {
                asked: 1,
                ..Silent::default()
            }
        );
        watch.finish()
    }
}

#[cfg(test)]
#[path = "table_rows_tests.rs"]
mod table_rows_tests;
