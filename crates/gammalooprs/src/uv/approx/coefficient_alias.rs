//! The loop-free coefficients of a vacuum integration hidden behind aliases
//! ([`BmhvSchemeSettings::alias_loop_coefficients`](crate::uv::BmhvSchemeSettings::alias_loop_coefficients)).
//!
//! After Vakint's tensor reduction every loop momentum of a term's numerator
//! normally sits in a loop scalar product (`k(i,dot_dummy_ind(n))` twice in
//! one product). The numerator is then `sum_j m_j C_j` with `m_j` the distinct
//! monomials `(k1.k1)^a (k1.k2)^b (k2.k2)^c ...` and `C_j` free of loop momenta.
//! Each `C_j` goes to the integration as ONE opaque alias
//! `gammalooprs::coefficient_alias(n)` (a function with an integer argument:
//! a spectator in every step of the reduction), so the reduction sees a few
//! monomials instead of the written-out Dirac structures.
//!
//! The integrated value is linear in the aliases. Each alias is replaced by
//! the Taylor polynomial of its coefficient in `epsilon`, and the product with
//! the alias's Laurent polynomial keeps the orders the integration kept
//! (`-L ..= -L + nterms - 1` for an `L`-loop term): Vakint's own treatment of
//! a numerator's scalar `epsilon` when the numerator is regular at
//! `epsilon = 0`. A coefficient with a pole at `epsilon = 0` is refused. The
//! full-dimensional index labels `mink(4 - 2 epsilon, .)` are labels, not
//! scalar `epsilon`: they are kept out of the Taylor step.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::{
    LazyLock, Mutex, OnceLock,
    atomic::{AtomicU64, Ordering},
};

use color_eyre::Result;
use eyre::eyre;
use spenso::structure::representation::{BaseRepName, Minkowski};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function, symbol,
};
use vakint::rustred_evaluation::fast_laurent::UniRatEps;
use vakint::{
    IntegralOutcome, VakintError, VakintExpression, VakintSettings, VakintTerm, ZeroReason,
};

use crate::{
    utils::{GS, W_},
    uv::{index_guards, lorentz::LorentzError},
};

/// The aliases of one call: alias -> (coefficient, loop count of its term,
/// shift `P`, the orders of the product kept). With a shift the integration
/// received `m eps^-P alias` and the stored coefficient is `eps^P c`, regular
/// at `eps = 0`. The shift is a pole order (`P >= 0`) except for the planned
/// aliases of option C at a ghost-number-one root
/// ([`CoefficientAliases::alias_planned`]), whose signed shift sets the
/// window of their integral. The kept orders: `None`, every order of the
/// product through the node's cut `kmax` (the tagged method, option A and
/// every non-root node); `Some((from, through, offset))`, the planned window,
/// the stored coefficient then being the regular form `r` of `c` with
/// `eps^P c = eps^offset r` ([`RegularForm`]).
#[derive(Debug, Default)]
pub(crate) struct CoefficientAliases {
    aliases: Vec<(Atom, Atom, i64, i64, Option<(i64, i64, i64)>)>,
    /// Optional cached exact Taylor coefficients (`r_0 ..= r_searched`, labels
    /// protected) computed during `regular_form` so `restore` reuses them in O(1).
    cached_taylor: Vec<Option<Vec<Atom>>>,
    /// Per alias: the scalar vacuum integral it multiplies, as (integral, loop
    /// monomial as written, the monomial's exponents as text).
    pieces: Vec<(Atom, Atom, String)>,
    /// The terms of the expression that were aliased.
    aliased_terms: Vec<usize>,
}

/// Process-wide memo of scalar vacuum integrals: key = the Vakint settings
/// (every field, as written by `Debug`: depth in epsilon, normalisation,
/// method, master mode, symbols), the integral's canonical form (topology,
/// propagator powers, masses) and the loop monomial's exponents; value = what
/// Vakint answers for that integral with that monomial as numerator: its value,
/// or a zero with its reason.
static SCALAR_MEMO: LazyLock<Mutex<HashMap<String, IntegralOutcome>>> =
    LazyLock::new(Default::default);
static SCALAR_MEMO_HITS: AtomicU64 = AtomicU64::new(0);
static SCALAR_MEMO_MISSES: AtomicU64 = AtomicU64::new(0);
/// Option C's planned windows served by truncating a longer window requested in the SAME call (not
/// memo hits).
static SCALAR_WINDOWS_DERIVED: AtomicU64 = AtomicU64::new(0);

/// Empty the process-wide memo of scalar vacuum integrals (its counters
/// kept): the evaluations that follow request every integral afresh.
pub(crate) fn clear_scalar_memo() {
    if let Ok(mut memo) = SCALAR_MEMO.lock() {
        memo.clear();
    }
}

/// The memo's part in one call of
/// [`CoefficientAliases::evaluate_pieces_counted`], per alias of the call:
/// `hits` (served by a value in the memo when the call read it, directly or
/// truncated from a longer window there), `misses` (the distinct keys
/// requested from Vakint), `derived` (a planned window truncated from a
/// longer window requested in the same call), `duplicates` (an alias whose key
/// another alias of the same call requested). The four add up to the aliases.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct MemoCall {
    pub(crate) hits: u64,
    pub(crate) misses: u64,
    pub(crate) derived: u64,
    pub(crate) duplicates: u64,
    pub(crate) requested: RequestedIntegrals,
}

/// What became of the integrals that one call requested from Vakint
/// ([`MemoCall::misses`]): how many the fast path served, and the zeros by
/// their reason. An integral without a value and without a reason is an error,
/// never a count.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct RequestedIntegrals {
    pub(crate) fast: u64,
    pub(crate) no_scale: u64,
    pub(crate) zero_numerator: u64,
    pub(crate) odd_numerator: u64,
    pub(crate) zero_reduction: u64,
    pub(crate) above_window: u64,
}

impl RequestedIntegrals {
    fn count(&mut self, outcome: &IntegralOutcome) {
        let Some(reason) = outcome.zero_reason() else {
            return;
        };
        *match reason {
            ZeroReason::NoScale => &mut self.no_scale,
            ZeroReason::ZeroNumerator => &mut self.zero_numerator,
            ZeroReason::OddNumerator => &mut self.odd_numerator,
            ZeroReason::ZeroReduction => &mut self.zero_reduction,
            ZeroReason::AboveWindow { .. } => &mut self.above_window,
        } += 1;
    }
}

/// Vakint's answers for a list of scalar integrals, one per integral.
pub(crate) type IntegralOutcomes = Vec<std::result::Result<IntegralOutcome, VakintError>>;

/// Ask Vakint for every integral of `terms`.
pub(crate) fn vakint_outcomes(
    vakint: &vakint::Vakint,
    settings: &VakintSettings,
    terms: &[VakintTerm],
) -> Result<IntegralOutcomes> {
    Ok(idenso::strict::owned_by_vakint(|| {
        vakint.evaluate_integral_outcomes(settings, terms)
    })?)
}

/// The outcomes of `terms`. A list of another length is the scheme's refusal
/// [`LorentzError::MissingIntegral`], as is every entry that is no answer
/// ([`answered`]).
pub(crate) fn every_outcome(
    terms: &[VakintTerm],
    outcomes: IntegralOutcomes,
) -> Result<Vec<IntegralOutcome>> {
    if outcomes.len() != terms.len() {
        let asked: Vec<String> = terms
            .iter()
            .map(|term| format!("({})*{}", term.numerator, term.integral))
            .collect();
        return Err(LorentzError::MissingIntegral(format!(
            "{} answers for {} scalar integrals: {}",
            outcomes.len(),
            terms.len(),
            asked.join(", ")
        ))
        .into());
    }
    terms.iter().zip(outcomes).map(|(term, outcome)| answered(term, outcome)).collect()
}

/// The answer to `term`: a value that is not zero, or a zero with its reason.
/// Vakint's word that it has none, and a value that is zero, are the scheme's
/// refusal [`LorentzError::MissingIntegral`]; any other error of Vakint stays
/// what it is.
fn answered(
    term: &VakintTerm,
    outcome: std::result::Result<IntegralOutcome, VakintError>,
) -> Result<IntegralOutcome> {
    match outcome {
        Ok(IntegralOutcome::Value(value)) if value.expand().is_zero() => {
            Err(LorentzError::MissingIntegral(format!(
                "a value that is zero, without a reason, for ({})*{}",
                term.numerator, term.integral
            ))
            .into())
        }
        Err(error @ VakintError::MissingIntegral { .. }) => {
            Err(LorentzError::MissingIntegral(error.to_string()).into())
        }
        outcome => Ok(outcome?),
    }
}

/// Option C's planned windows of this process derived from a longer window requested in the same
/// call (counted apart from the memo's hits). Read by the tests only.
#[cfg(test)]
pub(crate) fn scalar_windows_derived() -> u64 {
    SCALAR_WINDOWS_DERIVED.load(Ordering::Relaxed)
}

/// (hits, misses, entries) of the scalar-integral memo of this process.
pub(crate) fn scalar_memo_counts() -> (u64, u64, usize) {
    (
        SCALAR_MEMO_HITS.load(Ordering::Relaxed),
        SCALAR_MEMO_MISSES.load(Ordering::Relaxed),
        SCALAR_MEMO.lock().map(|m| m.len()).unwrap_or(0),
    )
}

/// The scalar vacuum fast path of Vakint for the alias pieces
/// and the exact Taylor step of [`CoefficientAliases::restore`], each
/// switched by an environment variable read once via the unified strict
/// fail-closed parser (`GAMMALOOP_FAST_SCALAR_VACUUM` and
/// `GAMMALOOP_FAST_RESTORE`): `on` (the default), `off`, or `shadow` (computed
/// and compared with the legacy value, returning an error on any value
/// discrepancy). Any unknown value panics immediately. Not a setting: a new
/// settings field would change the run records.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FastScalarMode {
    Off,
    Shadow,
    On,
}

pub(crate) fn fast_scalar_mode_raw() -> FastScalarMode {
    static MODE: OnceLock<FastScalarMode> = OnceLock::new();
    *MODE.get_or_init(|| {
        resolve_fast_scalar_mode(std::env::var_os("GAMMALOOP_FAST_SCALAR_VACUUM").as_deref())
            .unwrap_or_else(|msg| panic!("{msg}"))
    })
}

/// THE resolver of `GAMMALOOP_FAST_SCALAR_VACUUM` (default `on`) from the value an environment
/// holds (`None`: unset): the engine's read above and the run identity's record
/// (`crate::engine_switches`) share it.
pub(crate) fn resolve_fast_scalar_mode(
    raw: Option<&std::ffi::OsStr>,
) -> Result<FastScalarMode, String> {
    super::resolve_tri_env("GAMMALOOP_FAST_SCALAR_VACUUM", raw, FastScalarMode::On)
}

pub(crate) fn fast_scalar_mode() -> FastScalarMode {
    super::log_fast_path_switches_once();
    fast_scalar_mode_raw()
}

pub(crate) fn fast_restore_mode_raw() -> FastScalarMode {
    static MODE: OnceLock<FastScalarMode> = OnceLock::new();
    *MODE.get_or_init(|| {
        resolve_fast_restore_mode(std::env::var_os("GAMMALOOP_FAST_RESTORE").as_deref())
            .unwrap_or_else(|msg| panic!("{msg}"))
    })
}

/// THE resolver of `GAMMALOOP_FAST_RESTORE` (default `on`) from the value an environment holds
/// (`None`: unset): the engine's read above and the run identity's record
/// (`crate::engine_switches`) share it.
pub(crate) fn resolve_fast_restore_mode(
    raw: Option<&std::ffi::OsStr>,
) -> Result<FastScalarMode, String> {
    super::resolve_tri_env("GAMMALOOP_FAST_RESTORE", raw, FastScalarMode::On)
}

pub(crate) fn fast_restore_mode() -> FastScalarMode {
    super::log_fast_path_switches_once();
    fast_restore_mode_raw()
}

/// Shadow comparisons: (compared, structurally different, different values).
static SHADOW_PIECES: [AtomicU64; 3] = [AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)];
static SHADOW_RESTORE: [AtomicU64; 3] = [AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)];
static SHADOW_CACHED_TAYLOR: [AtomicU64; 3] =
    [AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)];

/// `(compared, structural mismatches, value mismatches)` of the shadow
/// comparisons of this process: pieces, then restorations.
pub(crate) fn fast_shadow_counts() -> ([u64; 3], [u64; 3]) {
    let read = |c: &[AtomicU64; 3]| {
        [
            c[0].load(Ordering::Relaxed),
            c[1].load(Ordering::Relaxed),
            c[2].load(Ordering::Relaxed),
        ]
    };
    (read(&SHADOW_PIECES), read(&SHADOW_RESTORE))
}

/// `(compared, structural mismatches, value mismatches)` of the cached-Taylor shadow comparisons of
/// this process.
pub(crate) fn fast_cached_taylor_shadow_counts() -> [u64; 3] {
    [
        SHADOW_CACHED_TAYLOR[0].load(Ordering::Relaxed),
        SHADOW_CACHED_TAYLOR[1].load(Ordering::Relaxed),
        SHADOW_CACHED_TAYLOR[2].load(Ordering::Relaxed),
    ]
}

fn record_shadow(
    counters: &[AtomicU64; 3],
    what: &str,
    key: &str,
    fast: &Atom,
    legacy: &Atom,
) -> Result<()> {
    counters[0].fetch_add(1, Ordering::Relaxed);
    if fast == legacy {
        return Ok(());
    }
    counters[1].fetch_add(1, Ordering::Relaxed);
    let value_equal = (fast - legacy).expand().is_zero();
    if !value_equal {
        counters[2].fetch_add(1, Ordering::Relaxed);
        tracing::error!(
            what,
            key,
            "shadow fast path value mismatch against legacy reference"
        );
        return Err(eyre!(
            "shadow fast path value mismatch in {what} for key {key}"
        ));
    }
    tracing::warn!(
        what,
        key,
        value_equal,
        "fast path differs structurally (same value) from the legacy value (legacy kept)"
    );
    Ok(())
}

thread_local! {
    static CENSUS: std::cell::RefCell<Option<crate::uv::evaluation::IntegralRequests>> = const { std::cell::RefCell::new(None) };
    static CENSUS_ASKED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Ask for the integral-request census of every forest evaluation of this
/// thread (every BMHV scheme; option C collects it always).
pub fn set_census_requested(on: bool) {
    CENSUS_ASKED.with(|asked| asked.set(on));
}

/// Whether the census was asked for on this thread.
pub(crate) fn census_requested() -> bool {
    CENSUS_ASKED.with(|asked| asked.get())
}

/// Start a fresh census for this thread's forest evaluation.
pub(crate) fn census_start() {
    // the master orders of this evaluation: a collector of this thread,
    // inherited by Vakint's workers (never another evaluation's)
    vakint::census::start_master_collector();
    CENSUS.with(|census| {
        *census.borrow_mut() = Some(crate::uv::evaluation::IntegralRequests::default())
    });
}

/// The running census of this thread's forest evaluation:
/// [`CensusGuard::start`] refuses when a census already runs on the thread (a
/// nested evaluation would otherwise end the outer census, whose record then
/// had none); [`CensusGuard::finish`] ends it with its counts; a guard dropped
/// unfinished (an evaluation that returned early) ends it too, so that no
/// census stays attached to the thread.
pub(crate) struct CensusGuard {
    running: bool,
}

impl CensusGuard {
    /// Start the census of this thread's forest evaluation.
    pub(crate) fn start() -> Result<Self> {
        if CENSUS.with(|census| census.borrow().is_some()) {
            return Err(eyre!(
                "an integral-request census already runs on this thread (a nested forest evaluation)"
            ));
        }
        census_start();
        Ok(Self { running: true })
    }

    /// End the census with its counts.
    pub(crate) fn finish(mut self) -> Option<crate::uv::evaluation::IntegralRequests> {
        self.running = false;
        census_take()
    }
}

impl Drop for CensusGuard {
    fn drop(&mut self) {
        if self.running {
            let _ = census_take();
        }
    }
}

/// The census of this thread's forest evaluation, ended (`None`: not started).
pub(crate) fn census_take() -> Option<crate::uv::evaluation::IntegralRequests> {
    let masters = vakint::census::take_master_collector();
    CENSUS
        .with(|census| census.borrow_mut().take())
        .map(|mut census| {
            census.master_order_max = masters;
            census
        })
}

/// Add a node's requests (and, at a root pair, its channel counts) to the
/// running census, if one is running.
pub(crate) fn census_record(
    requests: &[(String, i64)],
    top: bool,
    root: Option<&crate::uv::evaluation::RootChannels>,
) {
    CENSUS.with(|census| {
        if let Some(census) = census.borrow_mut().as_mut() {
            for (problem, order) in requests {
                let entry = census.scalar.entry(problem.clone()).or_insert(*order);
                *entry = (*entry).max(*order);
                if top {
                    let entry = census.root_scalar.entry(problem.clone()).or_insert(*order);
                    *entry = (*entry).max(*order);
                }
            }
            if let Some(root) = root {
                census.root.add(root);
            }
        }
    });
}

/// Whether a census is running on this thread.
pub(crate) fn census_running() -> bool {
    CENSUS.with(|census| census.borrow().is_some())
}

struct LoopSymbols {
    k: Symbol,
    ddi: Symbol,
}

fn small_int(view: AtomView<'_>) -> Option<i64> {
    if let AtomView::Num(n) = view
        && let symbolica::coefficient::CoefficientView::Natural(num, 1, 0, _) = n.get_coeff_view()
        && (-64..=64).contains(&num)
    {
        return Some(num);
    }
    None
}

fn loop_factor(l: &LoopSymbols, view: AtomView<'_>) -> Option<(i64, String)> {
    if let AtomView::Fun(f) = view
        && f.get_symbol() == l.k
        && f.get_nargs() == 2
    {
        let args: Vec<_> = f.iter().collect();
        if let AtomView::Fun(g) = args[1]
            && g.get_symbol() == l.ddi
        {
            return Some((small_int(args[0])?, args[1].to_canonical_string()));
        }
    }
    None
}

fn contains_atom(view: AtomView<'_>, x: AtomView<'_>) -> bool {
    match x {
        AtomView::Var(v) => view.contains_symbol(v.get_symbol()),
        _ => false,
    }
}

fn product_symbol(i: i64, j: i64) -> Atom {
    let (a, b) = (i.min(j), i.max(j));
    Atom::var(symbol!(format!("gammalooprs::coefficient_alias_k{a}k{b}")))
}

/// The loop scalar products of `view` as product symbols; `None` when a loop
/// momentum is not in a pair of one product (an open loop index). A `clash` is
/// a label in more than two factors: two sums with one name.
fn scalarize(l: &LoopSymbols, view: AtomView<'_>, clash: &mut bool) -> Option<Atom> {
    match view {
        AtomView::Add(a) => {
            let mut out = Atom::Zero;
            for t in a.iter() {
                out += scalarize(l, t, clash)?;
            }
            Some(out)
        }
        AtomView::Mul(m) => {
            let mut rest = Atom::num(1);
            let mut open: BTreeMap<String, Vec<i64>> = BTreeMap::new();
            let mut squares = BTreeSet::new();
            for f in m.iter() {
                if let Some((i, n)) = loop_factor(l, f) {
                    open.entry(n).or_default().push(i);
                    continue;
                }
                if let AtomView::Pow(p) = f {
                    let (b, e) = p.get_base_exp();
                    if let Some((i, n)) = loop_factor(l, b) {
                        if small_int(e) != Some(2) || !squares.insert(n) {
                            *clash = true;
                            return None;
                        }
                        rest = rest * product_symbol(i, i);
                        continue;
                    }
                }
                rest = rest * scalarize(l, f, clash)?;
            }
            for (n, is) in open {
                if is.len() != 2 || squares.contains(&n) {
                    *clash |= is.len() > 2 || squares.contains(&n);
                    return None;
                }
                rest = rest * product_symbol(is[0], is[1]);
            }
            Some(rest)
        }
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            if let Some((i, _)) = loop_factor(l, b)
                && small_int(e) == Some(2)
            {
                return Some(product_symbol(i, i));
            }
            if loop_factor(l, b).is_some() || e.contains_symbol(l.k) {
                *clash |= loop_factor(l, b).is_some();
                return None;
            }
            Some(scalarize(l, b, clash)?.pow(e.to_owned()))
        }
        _ => {
            if view.contains_symbol(l.k) {
                None
            } else {
                Some(view.to_owned())
            }
        }
    }
}

/// Whether a pair of loop momenta with one label stands in `view`, and whether one stands in a bracket: in a sum that is
/// a factor, or below a power. `inside`: `view` is in a bracket.
fn loop_sums(l: &LoopSymbols, view: AtomView<'_>, inside: bool, found: &mut (bool, bool)) {
    let pair = |found: &mut (bool, bool)| *found = (true, found.1 || inside);
    match view {
        AtomView::Add(sum) => sum
            .iter()
            .for_each(|term| loop_sums(l, term, inside, found)),
        AtomView::Mul(product) => {
            let mut labels = BTreeSet::new();
            for factor in product.iter() {
                match loop_factor(l, factor) {
                    Some((_, label)) if labels.contains(&label) => pair(found),
                    Some((_, label)) => {
                        labels.insert(label);
                    }
                    None => {
                        let inside = inside || matches!(factor, AtomView::Add(_));
                        loop_sums(l, factor, inside, found);
                    }
                }
            }
        }
        AtomView::Pow(power) => {
            let (base, _) = power.get_base_exp();
            match loop_factor(l, base) {
                Some(_) => pair(found),
                None => loop_sums(l, base, true, found),
            }
        }
        _ => {}
    }
}

/// [`scalarize`], counted. A label that more than two factors of a product hold is the name of two sums, and nothing
/// tells which two belong together: the graph is refused.
fn scalar_form(l: &LoopSymbols, view: AtomView<'_>) -> Option<Atom> {
    let place = "loop scalar products";
    let (mut sums, mut clash) = ((false, false), false);
    loop_sums(l, view, false, &mut sums);
    index_guards::silent(place, sums);
    let scalar = scalarize(l, view, &mut clash);
    if clash {
        index_guards::silent_refused(place);
        index_guards::refuse_later(place, view, view);
    }
    scalar
}

/// The exponents of a monomial in the product symbols, keyed by `(i, j)`.
fn monomial_exponents(
    monomial: AtomView<'_>,
    symbols: &[((i64, i64), Atom)],
) -> Option<Vec<((i64, i64), i64)>> {
    let mut out = Vec::new();
    let mut one = |v: AtomView<'_>| -> Option<()> {
        let (base, exp) = match v {
            AtomView::Pow(p) => {
                let (b, e) = p.get_base_exp();
                (b, small_int(e)?)
            }
            AtomView::Num(_) => return Some(()),
            other => (other, 1),
        };
        let (key, _) = symbols.iter().find(|(_, s)| s.as_view() == base)?;
        out.push((*key, exp));
        Some(())
    };
    match monomial {
        AtomView::Mul(m) => {
            for f in m.iter() {
                one(f)?;
            }
        }
        other => one(other)?,
    }
    Some(out)
}

/// The largest `dot_dummy_ind` number of `view`.
fn max_dot_dummy(l: &LoopSymbols, view: AtomView<'_>) -> i64 {
    let mut max = 0;
    view.visitor(&mut |v| {
        if let AtomView::Fun(f) = v
            && f.get_symbol() == l.ddi
            && f.get_nargs() == 1
            && let Some(n) = small_int_any(f.iter().next().unwrap())
        {
            max = max.max(n);
        }
        true
    });
    max
}

fn small_int_any(view: AtomView<'_>) -> Option<i64> {
    if let AtomView::Num(n) = view {
        if let symbolica::coefficient::CoefficientView::Natural(num, 1, 0, _) = n.get_coeff_view() {
            return Some(num);
        }
        return view.to_canonical_string().parse().ok();
    }
    None
}

/// Whether some denominator of `coefficient` (a negative power whose base has
/// `epsilon`) vanishes at `epsilon = 0`.
fn pole_at_zero(coefficient: AtomView<'_>, eps: Symbol) -> bool {
    let mut pole = false;
    coefficient.visitor(&mut |v| {
        if let AtomView::Pow(p) = v {
            let (b, e) = p.get_base_exp();
            if b.contains_symbol(eps) && e.to_canonical_string().starts_with('-') {
                // a base with a negative power of epsilon inside, or one that
                // vanishes at epsilon = 0, is a pole (conservative)
                let mut nested = false;
                b.visitor(&mut |w| {
                    if let AtomView::Pow(q) = w {
                        let (bb, ee) = q.get_base_exp();
                        if bb.contains_symbol(eps) && ee.to_canonical_string().starts_with('-') {
                            nested = true;
                        }
                    }
                    !nested
                });
                if nested
                    || b.to_owned()
                        .replace(Atom::var(eps))
                        .with(Atom::Zero)
                        .expand()
                        .is_zero()
                {
                    pole = true;
                }
            }
        }
        !pole
    });
    pole
}

/// Replace `mink(from, ...)` with `mink(to, ...)` via `replace_map` (zero
/// pattern matching, immediate O(1) short-circuit when no Minkowski slot is
/// present).
fn remap_mink_dim_arg(value: &Atom, from: &Atom, to: &Atom) -> Atom {
    let minkowski = Minkowski::selfless_symbol();
    if !value.contains_symbol(minkowski) {
        return value.clone();
    }
    value.replace_map(|view, _, out| {
        if let AtomView::Fun(f) = view
            && f.get_symbol() == minkowski
            && f.get_nargs() >= 1
            && f.get(0) == from.as_view()
        {
            let mut b = symbolica::atom::FunctionBuilder::new(minkowski);
            b = b.add_arg(to.as_view());
            for a in f.iter().skip(1) {
                b = b.add_arg(a);
            }
            **out = b.finish();
        }
    })
}

/// `value` with every full index label `mink(4 - 2 eps, x)` behind a
/// placeholder dimension: a label is not a scalar `epsilon`.
fn protect_labels(value: &Atom) -> Atom {
    let dimension = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
    let placeholder = Atom::var(symbol!("gammalooprs::coefficient_alias_dimension"));
    remap_mink_dim_arg(value, &dimension, &placeholder)
}

/// A loop-free coefficient `c` written as `c = eps^-pole_shift r` with `r`
/// syntactically regular at `eps = 0` (no negative power of a base that holds
/// `eps` or vanishes there; the full index labels `mink(4 - 2 eps, x)` behind a
/// placeholder: a label is not `eps`), and the index of the first Taylor
/// coefficient of `r` that does not vanish among the orders searched. Every
/// coefficient option C plans is used through this form: its Taylor
/// coefficients are those of `r`, shifted, so that a removable pole of an
/// uncombined sum (`1/(4 - 2 eps) - 1/4`, whose summands each carry no pole but
/// whose quotient by `eps` would carry one syntactically) is never divided out.
#[derive(Debug, Clone)]
pub(crate) struct RegularForm {
    /// `r = eps^pole_shift c`, labels protected.
    pub(crate) r: Atom,
    /// The smallest power that makes `c` syntactically regular (at most 8).
    pub(crate) pole_shift: i64,
    /// The first index `j` with `r_j != 0` among `0..=searched`; `None` when
    /// every searched coefficient vanishes.
    pub(crate) first: Option<i64>,
    /// The last index searched.
    pub(crate) searched: i64,
    /// Cached exact Taylor coefficients `r_0 ..= r_searched` (labels protected),
    /// populated when computed via [`exact_taylor`] so `restore` avoids
    /// recomputing them.
    pub(crate) taylor: Option<Vec<Atom>>,
}

impl RegularForm {
    /// The valuation of `c` in `eps` (`first - pole_shift`): exact when every
    /// vanishing Taylor coefficient is recognised as zero by expansion, else
    /// a LOWER bound (a deeper request, never a short one). `None` when `c`
    /// vanishes through the order `searched - pole_shift`.
    pub(crate) fn valuation(&self) -> Option<i64> {
        self.first.map(|first| first - self.pole_shift)
    }
}

/// The Taylor coefficients `r_0 ..= r_to` of `r` at `eps = 0` (labels protected
/// by the caller), by successive derivatives each divided exactly by its order
/// (no factorial); a derivative that is identically zero ends the series.
/// Refused: `eps` inside a function other than an index label.
pub(crate) fn taylor_coefficients(r: &Atom, to: i64) -> Result<Vec<Atom>> {
    let eps = GS.dim_epsilon;
    let mut out = Vec::new();
    if to < 0 {
        return Ok(out);
    }
    let mut derivative = r.clone();
    for m in 0..=to {
        if m > 0 {
            if derivative.is_zero() {
                out.push(Atom::Zero);
                continue;
            }
            derivative = derivative.derivative(eps) / Atom::num(m);
            if derivative.contains_symbol(Symbol::DERIVATIVE) {
                return Err(eyre!(
                    "a coefficient has epsilon inside a function other than an index label"
                ));
            }
        }
        out.push(derivative.replace(Atom::var(eps)).with(Atom::Zero));
    }
    Ok(out)
}

/// The regular form of `coefficient` with its Taylor coefficients searched
/// through the order `bound` of `c` (the highest order of `c` that can reach
/// the kept product: `through + loops` for a product kept through `through`
/// with an integral whose leading pole is `eps^-loops`): `None` for a
/// coefficient that is zero after expansion. A coefficient that vanishes
/// through `bound` (`first == None`) contributes nothing to its window, so the
/// search never needs to go further (`eps^17 B` is an empty window, not a
/// refusal: an uncombined zero is skipped). Refused, as option A refuses it: a
/// pole above order 8, `eps` inside a function.
pub(crate) fn regular_form(coefficient: &Atom, bound: i64) -> Result<Option<RegularForm>> {
    let eps = GS.dim_epsilon;
    if coefficient.is_zero() {
        return Ok(None);
    }
    index_guards::series("coefficient", coefficient.as_view())?;
    // Fast path: when the coefficient is already syntactically regular at
    // eps = 0 and fast_restore is On, compute exact Taylor coefficients directly
    // without expanding the full `scalar(eps) * tensor_structure` product.
    let raw_protected = protect_labels(coefficient);
    if !pole_at_zero(raw_protected.as_view(), eps) && fast_restore_mode() == FastScalarMode::On {
        if bound < 0 {
            if coefficient.expand().is_zero() {
                return Ok(None);
            }
            return Ok(Some(RegularForm {
                r: raw_protected,
                pole_shift: 0,
                first: None,
                searched: bound,
                taylor: None,
            }));
        }
        if let Some(exact) = exact_taylor(&raw_protected, bound) {
            let mut first = None;
            for (m, coeff) in exact.iter().enumerate() {
                if !coeff.is_zero() && !coeff.expand().is_zero() {
                    first = Some(m as i64);
                    break;
                }
            }
            if first.is_none() && coefficient.expand().is_zero() {
                return Ok(None);
            }
            return Ok(Some(RegularForm {
                r: raw_protected,
                pole_shift: 0,
                first,
                searched: bound,
                taylor: Some(exact),
            }));
        }
    }
    let expanded = coefficient.expand();
    if expanded.is_zero() {
        return Ok(None);
    }
    let protected = protect_labels(&expanded);
    let mut pole_shift = 0i64;
    let mut r = protected.clone();
    while pole_at_zero(r.as_view(), eps) {
        pole_shift += 1;
        if pole_shift > 8 {
            return Err(eyre!(
                "a loop-free coefficient has a pole of order above 8 at epsilon = 0"
            ));
        }
        r = (&protected * Atom::var(eps).pow(Atom::num(pole_shift))).expand();
    }
    let searched = bound + pole_shift;
    let mut first = None;
    let mut cached = None;
    if searched >= 0 {
        let mode = fast_restore_mode();
        if mode == FastScalarMode::On
            && let Some(exact) = exact_taylor(&r, searched)
        {
            for (m, coeff) in exact.iter().enumerate() {
                if !coeff.is_zero() && !coeff.expand().is_zero() {
                    first = Some(m as i64);
                    break;
                }
            }
            cached = Some(exact);
        } else {
            let eps = GS.dim_epsilon;
            let mut derivative = r.clone();
            for m in 0..=searched {
                if m > 0 {
                    if derivative.is_zero() {
                        break;
                    }
                    derivative = derivative.derivative(eps) / Atom::num(m);
                    if derivative.contains_symbol(Symbol::DERIVATIVE) {
                        return Err(eyre!(
                            "a coefficient has epsilon inside a function other than an index label"
                        ));
                    }
                }
                let at_zero = derivative.replace(Atom::var(eps)).with(Atom::Zero).expand();
                if !at_zero.is_zero() {
                    first = Some(m);
                    break;
                }
            }
            // In Shadow mode, also populate `cached` from `exact_taylor` after
            // verifying its valuation against the legacy derivative loop so
            // `restore()` exercises and shadow-checks the cached-Taylor branch
            // while still using legacy values.
            if mode == FastScalarMode::Shadow
                && let Some(exact) = exact_taylor(&r, searched)
            {
                let mut exact_first = None;
                for (m, coeff) in exact.iter().enumerate() {
                    if !coeff.is_zero() && !coeff.expand().is_zero() {
                        exact_first = Some(m as i64);
                        break;
                    }
                }
                if exact_first != first {
                    SHADOW_CACHED_TAYLOR[0].fetch_add(1, Ordering::Relaxed);
                    SHADOW_CACHED_TAYLOR[2].fetch_add(1, Ordering::Relaxed);
                    return Err(eyre!(
                        "regular_form cached_taylor shadow valuation mismatch: fast={exact_first:?} vs legacy={first:?}"
                    ));
                }
                cached = Some(exact);
            }
        }
    }
    Ok(Some(RegularForm {
        r,
        pole_shift,
        first,
        searched,
        taylor: cached,
    }))
}

/// The valuation of a loop-free coefficient searched through the order
/// `bound` ([`regular_form`]): `Ok(None)` for zero or a coefficient that
/// vanishes through `bound`.
#[cfg(test)]
pub(crate) fn epsilon_valuation(coefficient: &Atom) -> Result<Option<i64>> {
    Ok(regular_form(coefficient, 16)?.and_then(|form| form.valuation()))
}

/// The Taylor coefficients `c_0 ..= c_last` of `protected` (labels protected,
/// regular at `eps = 0`) using the exact recurrence dividing each successive
/// derivative by `m` (never computing `m!` in `i64`, so degrees >= 21 cannot
/// overflow). Reference of [`exact_taylor`].
fn derivative_taylor(protected: &Atom, last: i64) -> Result<Vec<Atom>> {
    taylor_coefficients(protected, last)
}

/// Recursively decompose `view` into `(R_i(eps), X_i)` pairs where `X_i` is
/// free of `eps` and `R_i` is an exact rational function of `eps`, WITHOUT
/// expanding `eps`-free tensor structures. Only products of `eps`-bearing
/// factors that contain non-`eps` scalars (e.g. `(1 + g * eps)`) are expanded
/// locally before extracting their `UniRatEps` parts.
fn collect_eps_terms(
    view: AtomView<'_>,
    eps: Symbol,
    out: &mut Vec<(UniRatEps, Atom)>,
) -> Option<()> {
    if !view.contains_symbol(eps) {
        if !view.is_zero() {
            out.push((UniRatEps::one(), view.to_owned()));
        }
        return Some(());
    }
    match view {
        AtomView::Add(sum) => {
            for term in sum.iter() {
                collect_eps_terms(term, eps, out)?;
            }
            Some(())
        }
        AtomView::Mul(product) => {
            let mut eps_factors: Vec<AtomView<'_>> = Vec::new();
            let mut rest_factors: Vec<AtomView<'_>> = Vec::new();
            for factor in product.iter() {
                if factor.contains_symbol(eps) {
                    eps_factors.push(factor);
                } else {
                    rest_factors.push(factor);
                }
            }
            let rest = if rest_factors.is_empty() {
                Atom::num(1)
            } else if rest_factors.len() == 1 {
                rest_factors[0].to_owned()
            } else {
                Atom::mul_many(rest_factors)
            };
            // Fast path: every eps-bearing factor is directly a univariate
            // rational function of eps (zero expansion!).
            let mut r = UniRatEps::one();
            let mut all_direct = true;
            for &f in &eps_factors {
                if let Ok(rf) = UniRatEps::from_atom(f, &[eps]) {
                    r = r.mul(&rf);
                } else {
                    all_direct = false;
                    break;
                }
            }
            if all_direct {
                out.push((r.reduced(), rest));
                return Some(());
            }
            // Mixed scalar factor (e.g. `(c0 + c1 * eps)`): expand ONLY the
            // eps-bearing factors, leaving the eps-free tensor structure `rest`
            // completely untouched.
            let eps_only = if eps_factors.len() == 1 {
                eps_factors[0].to_owned()
            } else {
                Atom::mul_many(eps_factors)
            };
            let eps_expanded = eps_only.expand();
            let sub_terms: Vec<AtomView<'_>> = match eps_expanded.as_view() {
                AtomView::Add(sum) => sum.iter().collect(),
                v => vec![v],
            };
            for sub in sub_terms {
                if sub.is_zero() {
                    continue;
                }
                let sub_factors: Vec<AtomView<'_>> = match sub {
                    AtomView::Mul(p) => p.iter().collect(),
                    v => vec![v],
                };
                let mut sr = UniRatEps::one();
                let mut scalar_rest: Vec<AtomView<'_>> = Vec::with_capacity(sub_factors.len());
                let mut has_eps = false;
                for sf in sub_factors {
                    if sf.contains_symbol(eps) {
                        has_eps = true;
                        sr = sr.mul(&UniRatEps::from_atom(sf, &[eps]).ok()?);
                    } else {
                        scalar_rest.push(sf);
                    }
                }
                let combined_rest = if scalar_rest.is_empty() {
                    rest.clone()
                } else {
                    let s = if scalar_rest.len() == 1 {
                        scalar_rest[0].to_owned()
                    } else {
                        Atom::mul_many(scalar_rest)
                    };
                    if rest == Atom::num(1) { s } else { s * &rest }
                };
                out.push((if has_eps { sr.reduced() } else { sr }, combined_rest));
            }
            Some(())
        }
        other => {
            if let Ok(r) = UniRatEps::from_atom(other, &[eps]) {
                out.push((r.reduced(), Atom::num(1)));
                return Some(());
            }
            if let AtomView::Pow(p) = other {
                let (_, exp) = p.get_base_exp();
                if let Some(e) = small_int(exp)
                    && (2..=8).contains(&e)
                {
                    let expanded = other.to_owned().expand();
                    if expanded.as_view() != other {
                        return collect_eps_terms(expanded.as_view(), eps, out);
                    }
                }
            }
            None
        }
    }
}

/// The same Taylor coefficients without a derivative: the coefficient is
/// decomposed as `sum_X R_X(eps) X` (`X` free of `eps`, `R_X` an exact
/// rational function [`UniRatEps`]) without expanding `eps`-free tensor
/// structures, and `c_m = sum_X [eps^m] R_X X`, each `[eps^m] R_X` from the
/// exact Laurent recurrence. `None` (the caller keeps [`derivative_taylor`])
/// when a factor holds `eps` but is not a rational function of `eps` alone, or
/// when some `R_X` has a pole.
pub(crate) fn exact_taylor(protected: &Atom, last: i64) -> Option<Vec<Atom>> {
    let eps = GS.dim_epsilon;
    if last < 0 {
        return Some(Vec::new());
    }
    if !protected.contains_symbol(eps) {
        let mut out = vec![Atom::Zero; last as usize + 1];
        out[0] = protected.clone();
        return Some(out);
    }
    let mut raw_terms: Vec<(UniRatEps, Atom)> = Vec::new();
    collect_eps_terms(protected.as_view(), eps, &mut raw_terms)?;
    let mut by_rat: HashMap<
        (
            vakint::rustred_evaluation::fast_laurent::UniPoly,
            vakint::rustred_evaluation::fast_laurent::UniPoly,
        ),
        (UniRatEps, Vec<Atom>),
    > = HashMap::new();
    for (r, rest) in raw_terms {
        let key = (r.numerator().clone(), r.denominator().clone());
        by_rat
            .entry(key)
            .or_insert_with(|| (r, Vec::new()))
            .1
            .push(rest);
    }
    let mut taylor: Vec<Vec<Atom>> = vec![Vec::new(); last as usize + 1];
    for (_, (r, xs)) in by_rat {
        let series = r.laurent(last);
        if series.valuation().is_some_and(|v| v < 0) {
            return None;
        }
        let x_sum = Atom::add_many(xs);
        if x_sum.is_zero() {
            continue;
        }
        for (m, coefficient) in series.terms() {
            if m >= 0 && m <= last {
                taylor[m as usize].push(Atom::num(coefficient.clone()) * &x_sum);
            }
        }
    }
    Some(taylor.into_iter().map(Atom::add_many).collect())
}

/// The Laurent polynomial `value` in `epsilon` (lowest order `lowest`)
/// truncated after the order `kmax`.
fn truncate_laurent(value: &Atom, lowest: i64, kmax: i64) -> Result<Atom> {
    let eps = GS.dim_epsilon;
    let shifted = (value * Atom::var(eps).pow(Atom::num(-lowest))).expand();
    let mut kept = Atom::Zero;
    for (m, c) in shifted.coefficient_list::<u8>(&[Atom::var(eps)]) {
        let k = if m == Atom::num(1) {
            0
        } else if m == Atom::var(eps) {
            1
        } else if let AtomView::Pow(p) = m.as_view() {
            small_int(p.get_base_exp().1)
                .ok_or_else(|| eyre!("epsilon power {m} in a scalar integral"))?
        } else {
            return Err(eyre!("epsilon monomial {m} in a scalar integral"));
        };
        // a negative power of `eps` is not split off by `coefficient_list`: it stays inside `c` (as
        // `restore`)
        if k < 0 || c.contains_symbol(eps) {
            return Err(eyre!("a scalar integral below its leading pole"));
        }
        if k + lowest <= kmax {
            kept += c * Atom::var(eps).pow(Atom::num(k + lowest));
        }
    }
    Ok(kept)
}

/// The outcome of a window whose integral is `eps^extra` times the one of the
/// outcome `longer`, both asked for through `kmax`.
fn shorter_window(
    longer: &IntegralOutcome,
    extra: i64,
    lowest: i64,
    kmax: i64,
) -> Result<IntegralOutcome> {
    let value = match longer {
        IntegralOutcome::Zero(ZeroReason::AboveWindow { first_order }) => {
            return Ok(IntegralOutcome::Zero(ZeroReason::AboveWindow {
                first_order: first_order + extra,
            }));
        }
        IntegralOutcome::Zero(reason) => return Ok(IntegralOutcome::Zero(*reason)),
        IntegralOutcome::Value(value) => value * Atom::var(GS.dim_epsilon).pow(Atom::num(extra)),
    };
    // The orders above the cut are there through `kmax + extra`.
    for through in kmax..=kmax + extra {
        let kept = truncate_laurent(&value, lowest, through)?;
        if !kept.is_zero() {
            return Ok(if through == kmax {
                IntegralOutcome::Value(kept)
            } else {
                IntegralOutcome::Zero(ZeroReason::AboveWindow {
                    first_order: through,
                })
            });
        }
    }
    Err(eyre!("a longer window without a nonzero order: {value}"))
}

/// The loop count of a term's integral: the largest `k(i)` index.
fn loop_count(l: &LoopSymbols, integral: AtomView<'_>) -> i64 {
    let mut max = 0;
    integral.visitor(&mut |v| {
        if let AtomView::Fun(f) = v
            && f.get_symbol() == l.k
            && f.get_nargs() == 1
            && let Some(n) = small_int(f.iter().next().unwrap())
        {
            max = max.max(n);
        }
        true
    });
    max
}

fn alias_symbol() -> Symbol {
    symbol!("gammalooprs::coefficient_alias")
}

/// The exponents of a monomial of loop momenta in loop scalar products
/// (`k(i, dot_dummy_ind(n))` pairs and squares), keyed by `(i, j)`; `None`
/// when it is not such a monomial.
pub(crate) fn loop_scalar_exponents(
    monomial: AtomView<'_>,
    loops: i64,
) -> Option<Vec<((i64, i64), i64)>> {
    let s = &vakint::symbols::S;
    let l = LoopSymbols {
        k: s.k,
        ddi: s.dot_dummy_ind,
    };
    let scalar = scalar_form(&l, monomial)?;
    let symbols: Vec<((i64, i64), Atom)> = (1..=loops.max(1))
        .flat_map(|i| (i..=loops.max(1)).map(move |j| (i, j)))
        .map(|(i, j)| ((i, j), product_symbol(i, j)))
        .collect();
    let mut exponents = monomial_exponents(scalar.as_view(), &symbols)?;
    exponents.sort();
    Some(exponents)
}

/// The loop count of a Vakint integral (its largest `k(i)`).
pub(crate) fn integral_loops(integral: AtomView<'_>) -> i64 {
    let s = &vakint::symbols::S;
    loop_count(
        &LoopSymbols {
            k: s.k,
            ddi: s.dot_dummy_ind,
        },
        integral,
    )
}

impl CoefficientAliases {
    /// The term `m eps^-P alias` for the loop-scalar monomial of `exponents`
    /// (written with fresh `dot_dummy_ind` from `next`) whose coefficient is
    /// `coefficient` (free of loop momenta): `P` is the smallest power with
    /// `eps^P coefficient` regular at `eps = 0` (at most 8; refused beyond),
    /// stored as the alias's coefficient. A zero coefficient gives zero.
    #[cfg(test)]
    pub(crate) fn alias_scalar(
        &mut self,
        integral: &Atom,
        exponents: &[((i64, i64), i64)],
        coefficient: &Atom,
        loops: i64,
        next: &mut i64,
    ) -> Result<Atom> {
        self.alias_scalar_checked(integral, exponents, coefficient, loops, next, false)
    }

    pub(crate) fn alias_scalar_checked(
        &mut self,
        integral: &Atom,
        exponents: &[((i64, i64), i64)],
        coefficient: &Atom,
        loops: i64,
        next: &mut i64,
        known_nonzero: bool,
    ) -> Result<Atom> {
        let eps = GS.dim_epsilon;
        if coefficient.is_zero() {
            return Ok(Atom::Zero);
        }
        index_guards::series("coefficient", coefficient.as_view())?;
        let mut shift = 0;
        let shifted = if known_nonzero && !pole_at_zero(coefficient.as_view(), eps) {
            // Fast path for `pure_done` coefficients: already a non-empty sum
            // of expanded non-zero scalars times distinct structures, regular
            // at eps = 0 — skip full tensor expansion completely.
            coefficient.clone()
        } else {
            let expanded = coefficient.expand();
            if expanded.is_zero() {
                return Ok(Atom::Zero);
            }
            let mut shifted = expanded.clone();
            while pole_at_zero(shifted.as_view(), eps) {
                shift += 1;
                if shift > 8 {
                    return Err(eyre!(
                        "a loop-free coefficient has a pole of order above 8 at epsilon = 0"
                    ));
                }
                shifted = (&expanded * Atom::var(eps).pow(Atom::num(shift))).expand();
            }
            shifted
        };
        let s = &vakint::symbols::S;
        let alias = function!(alias_symbol(), self.aliases.len() as i64);
        let mut written = Atom::num(1);
        for ((i, j), e) in exponents {
            for _ in 0..*e {
                *next += 1;
                written = written
                    * function!(s.k, *i, function!(s.dot_dummy_ind, *next))
                    * function!(s.k, *j, function!(s.dot_dummy_ind, *next));
            }
        }
        let piece = written * Atom::var(eps).pow(Atom::num(-shift));
        self.aliases
            .push((alias.clone(), shifted, loops, shift, None));
        self.cached_taylor.push(None);
        // the scalar integral this alias multiplies (memo key: the exponents and
        // the shift, which sets the depth the integration computes)
        self.pieces.push((
            integral.clone(),
            piece.clone(),
            format!("{exponents:?}|P{shift}"),
        ));
        Ok(piece * alias)
    }

    /// Option C of the direct method at a ghost-number-one root: the term `m
    /// eps^-P alias` for a coefficient `c` of exact (or lower-bound) valuation
    /// `valuation` in `eps` whose product with its integral `I` is needed
    /// through the orders `keep = (from, through)`. The integral is requested
    /// through `through - valuation` (the planned request): with the node's cut
    /// `kmax` (Vakint returns `eps^-P I` through `kmax`) the signed shift is `P
    /// = through - valuation - kmax`, positive or negative, and the stored
    /// coefficient `eps^P c` has valuation `through - kmax >= 0`, so that the
    /// product through `through` needs no order of `eps^-P I` beyond `kmax`. An
    /// empty window (the request below the integral's leading pole `-loops`)
    /// contributes nothing: `None`, no alias, no request. Returns the written
    /// term and the order through which the integral is requested.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn alias_planned(
        &mut self,
        integral: &Atom,
        exponents: &[((i64, i64), i64)],
        form: &RegularForm,
        loops: i64,
        next: &mut i64,
        kmax: i64,
        keep: (i64, i64),
        valuation: i64,
    ) -> Result<Option<(Atom, i64)>> {
        let eps = GS.dim_epsilon;
        let (from, through) = keep;
        if from > through || through < kmax || through > kmax + 1 {
            return Err(eyre!(
                "a planned window {from}..={through} outside the node's cut {kmax} and the next order"
            ));
        }
        // the valuation is checked against the certified one before it is
        // used (also for an empty window): never above it, or the request
        // would be short
        match form.valuation() {
            Some(certified) if valuation <= certified => {}
            Some(certified) => {
                return Err(eyre!(
                    "a planned coefficient has a valuation below {valuation} (certified {certified}): its request would be short"
                ));
            }
            None if valuation > form.searched - form.pole_shift => {}
            None => {
                return Err(eyre!(
                    "a planned coefficient vanishes through {} but is planned at the valuation {valuation}",
                    form.searched - form.pole_shift
                ));
            }
        }
        let requested = through - valuation;
        if requested < -loops {
            return Ok(None);
        }
        let shift = requested - kmax;
        // eps^shift c = eps^offset r: the stored coefficient's Taylor
        // coefficients are r's, shifted by the offset (no division by eps)
        let offset = shift - form.pole_shift;
        let s = &vakint::symbols::S;
        let alias = function!(alias_symbol(), self.aliases.len() as i64);
        let mut written = Atom::num(1);
        for ((i, j), e) in exponents {
            for _ in 0..*e {
                *next += 1;
                written = written
                    * function!(s.k, *i, function!(s.dot_dummy_ind, *next))
                    * function!(s.k, *j, function!(s.dot_dummy_ind, *next));
            }
        }
        let piece = written * Atom::var(eps).pow(Atom::num(-shift));
        self.aliases.push((
            alias.clone(),
            form.r.clone(),
            loops,
            shift,
            Some((from, through, offset)),
        ));
        self.cached_taylor.push(form.taylor.clone());
        // the memo key holds the signed shift: the requested window
        self.pieces.push((
            integral.clone(),
            piece.clone(),
            format!("{exponents:?}|P{shift}"),
        ));
        Ok(Some((piece * alias, requested)))
    }

    /// The integral requests of the aliases with the node's number of terms
    /// `nterms`: per alias, its scalar problem (the integral's canonical form
    /// and the loop monomial's exponents) and the order of `eps` through
    /// which the integral is requested (`kmax + P`).
    pub(crate) fn requests(&self, nterms: i64) -> Vec<(String, i64)> {
        self.aliases
            .iter()
            .zip(&self.pieces)
            .map(|((_, _, loops, shift, _), (integral, _, key))| {
                let exponents = key.rsplit_once("|P").map_or(key.as_str(), |(e, _)| e);
                (
                    format!("{}|{exponents}", integral.to_canonical_string()),
                    -loops + nterms - 1 + shift,
                )
            })
            .collect()
    }

    /// Every term whose loop momenta are all in loop scalar products and whose
    /// coefficients are regular at `epsilon = 0` gets its coefficients
    /// aliased; other terms stay as they are (exact: the value is linear in
    /// the terms).
    pub(crate) fn hide(expression: &mut VakintExpression) -> Self {
        let s = &vakint::symbols::S;
        let eps = GS.dim_epsilon;
        let minkowski = Minkowski::selfless_symbol();
        let dimension = Atom::num(4) - Atom::num(2) * Atom::var(eps);
        let placeholder = Atom::var(symbol!("gammalooprs::coefficient_alias_dimension"));
        let l = LoopSymbols {
            k: s.k,
            ddi: s.dot_dummy_ind,
        };
        let mut aliases = Self::default();
        for (term_index, term) in expression.0.iter_mut().enumerate() {
            if !term.vectors.is_empty() {
                continue;
            }
            let Some(scalar) = scalar_form(&l, term.numerator.as_view()) else {
                continue;
            };
            let loops = loop_count(&l, term.integral.as_view());
            let symbols: Vec<((i64, i64), Atom)> = (1..=loops.max(1))
                .flat_map(|i| (i..=loops.max(1)).map(move |j| (i, j)))
                .map(|(i, j)| ((i, j), product_symbol(i, j)))
                .collect();
            let present: Vec<Atom> = symbols
                .iter()
                .filter(|(_, x)| contains_atom(scalar.as_view(), x.as_view()))
                .map(|(_, x)| x.clone())
                .collect();
            let list = if present.is_empty() {
                vec![(Atom::num(1), scalar.clone())]
            } else {
                scalar.coefficient_list::<u8>(&present)
            };
            let mut next = max_dot_dummy(&l, term.numerator.as_view()) + 1000;
            let mut numerator = Atom::Zero;
            let mut ok = true;
            let mut added = Vec::new();
            let mut added_pieces = Vec::new();
            for (monomial, coefficient) in list {
                let Some(exponents) = monomial_exponents(monomial.as_view(), &symbols) else {
                    ok = false;
                    break;
                };
                if symbols
                    .iter()
                    .any(|(_, x)| contains_atom(coefficient.as_view(), x.as_view()))
                {
                    ok = false;
                    break;
                }
                // A coefficient with a pole at epsilon = 0 needs deeper masters
                // than the call's order: such a term keeps its written form.
                let protected = coefficient
                    .replace(function!(minkowski, &dimension, W_.x___))
                    .with(function!(minkowski, &placeholder, W_.x___));
                if pole_at_zero(protected.as_view(), eps) {
                    ok = false;
                    break;
                }
                let alias = function!(alias_symbol(), (aliases.aliases.len() + added.len()) as i64);
                let mut written = Atom::num(1);
                let exponent_text = format!("{exponents:?}");
                for ((i, j), e) in exponents {
                    for _ in 0..e {
                        next += 1;
                        let ki = function!(l.k, i, function!(l.ddi, next));
                        let kj = function!(l.k, j, function!(l.ddi, next));
                        written = written * ki * kj;
                    }
                }
                numerator += &written * &alias;
                added.push((alias, coefficient, loops, 0, None));
                added_pieces.push((term.integral.clone(), written, exponent_text));
            }
            if ok {
                term.numerator = numerator;
                let n_added = added.len();
                aliases.aliases.extend(added);
                aliases
                    .cached_taylor
                    .extend(std::iter::repeat_n(None, n_added));
                aliases.pieces.extend(added_pieces);
                aliases.aliased_terms.push(term_index);
            }
        }
        aliases
    }

    /// The integration of `expression` after [`Self::hide`]: the terms that
    /// were not aliased by `evaluate` (Vakint's call), each aliased term as
    /// the sum over its aliases of alias x the scalar integral of its loop
    /// monomial, taken from the process-wide memo or, for the integrals not in
    /// it yet, from ONE call of `outcomes`, which answers per integral.
    /// Returns the value, linear in the aliases, for [`Self::restore`].
    pub(crate) fn evaluate(
        &self,
        expression: VakintExpression,
        settings: &VakintSettings,
        evaluate: impl Fn(&mut VakintExpression) -> Result<()>,
        outcomes: impl Fn(&[VakintTerm]) -> Result<IntegralOutcomes>,
    ) -> Result<Atom> {
        let mut rest = VakintExpression(Vec::new());
        for (index, term) in expression.0.into_iter().enumerate() {
            if !self.aliased_terms.contains(&index) {
                rest.0.push(term);
            }
        }
        let mut value = Atom::Zero;
        if !rest.0.is_empty() {
            evaluate(&mut rest)?;
            value += Atom::from(rest);
        }
        value += self.evaluate_pieces(settings, &outcomes)?;
        Ok(value)
    }

    /// Whether every alias has its scalar integral recorded (the memo can
    /// serve the whole aliased expression).
    pub(crate) fn has_all_pieces(&self) -> bool {
        self.pieces.len() == self.aliases.len()
    }

    /// The sum over the aliases of alias x the scalar integral of its loop
    /// monomial (process-wide memo; the integrals not in it yet in ONE call of
    /// `evaluate`, which answers per integral).
    pub(crate) fn evaluate_pieces(
        &self,
        settings: &VakintSettings,
        evaluate: &impl Fn(&[VakintTerm]) -> Result<IntegralOutcomes>,
    ) -> Result<Atom> {
        Ok(self.evaluate_pieces_counted(settings, evaluate)?.0)
    }

    /// [`Self::evaluate_pieces`] with the memo's part in THIS call
    /// ([`MemoCall`]: counted against the memo as it was when the call read it,
    /// never as a difference of the process-wide counters, which another
    /// thread's call moves too).
    pub(crate) fn evaluate_pieces_counted(
        &self,
        settings: &VakintSettings,
        evaluate: &impl Fn(&[VakintTerm]) -> Result<IntegralOutcomes>,
    ) -> Result<(Atom, MemoCall)> {
        self.evaluate_pieces_counted_with(settings, None, evaluate)
    }

    /// [`Self::evaluate_pieces_counted`] with Vakint's scalar vacuum fast path
    /// for the missing pieces ([`fast_scalar_mode`]): `fast` is the engine
    /// the `evaluate` closure calls.
    pub(crate) fn evaluate_pieces_counted_with(
        &self,
        settings: &VakintSettings,
        fast: Option<&vakint::Vakint>,
        evaluate: &impl Fn(&[VakintTerm]) -> Result<IntegralOutcomes>,
    ) -> Result<(Atom, MemoCall)> {
        self.evaluate_pieces_counted_with_mode(settings, fast, fast_scalar_mode(), evaluate)
    }

    pub(crate) fn evaluate_pieces_counted_with_mode(
        &self,
        settings: &VakintSettings,
        fast: Option<&vakint::Vakint>,
        mode: FastScalarMode,
        evaluate: &impl Fn(&[VakintTerm]) -> Result<IntegralOutcomes>,
    ) -> Result<(Atom, MemoCall)> {
        let mut value = Atom::Zero;
        if self.pieces.is_empty() {
            return Ok((value, MemoCall::default()));
        }
        if !self.has_all_pieces() {
            return Err(eyre!("an alias without its scalar integral"));
        }
        // Bind the process-wide scalar memo to the admitted Vakint engine's
        // data snapshot and validate before touching the memo: an engine with
        // `forbid_vacuum_data()` or a different data snapshot fails cold and
        // can never read a warm hit from another engine.
        let engine_id = match fast {
            Some(vakint) => vakint
                .scalar_memo_identity(settings)
                .map_err(|e| eyre!("scalar vacuum engine validation failed: {e}"))?,
            None => "custom_evaluator".to_owned(),
        };
        let fingerprint = format!("{engine_id}|{settings:?}");
        let keys: Vec<String> = self
            .pieces
            .iter()
            .map(|(integral, _, exponents)| {
                format!(
                    "{fingerprint}|{}|{exponents}",
                    integral.to_canonical_string()
                )
            })
            .collect();
        // Option C's planned aliases (signed shifts, `keep` set): a request
        // for the window of shift `P` is served from a longer window `P' > P`
        // of the same scalar problem (in the memo, or requested in this call
        // for another alias), truncated at the node's cut; per scalar problem
        // only the longest missing window is requested. Every other alias:
        // as before (one request per missing key).
        let nterms = settings.number_of_terms_in_epsilon_expansion;
        // Every value this call needs is held LOCALLY from the moment it is
        // read or computed, so that another thread's clear of the memo
        // (`clear_scalar_memo`) between the steps cannot take a needed entry
        // away.
        let mut local: HashMap<String, IntegralOutcome> = HashMap::new();
        let (derived, missing): (BTreeMap<usize, (String, i64)>, Vec<usize>) = {
            let memo = SCALAR_MEMO
                .lock()
                .map_err(|_| eyre!("scalar memo poisoned"))?;
            let derived = self.derive_planned_windows(&keys, &memo)?;
            for key in keys
                .iter()
                .chain(derived.values().map(|(source, _)| source))
            {
                if let Some(value) = memo.get(key) {
                    local.insert(key.clone(), value.clone());
                }
            }
            let mut seen = std::collections::HashSet::new();
            let missing = (0..keys.len())
                .filter(|i| {
                    !derived.contains_key(i)
                        && !local.contains_key(&keys[*i])
                        && seen.insert(keys[*i].clone())
                })
                .collect();
            (derived, missing)
        };
        // the memo's part, read against the memo as this call found it (`local`
        // holds exactly the memo's values so far): a hit is an alias served by
        // a value in the memo, directly or derived from a longer window there;
        // a window derived from a longer window requested in THIS call is no
        // hit, and neither is an alias whose key another alias of this call
        // requested (a same-call duplicate)
        let hits = (0..keys.len())
            .filter(|i| match derived.get(i) {
                Some((source, _)) => local.contains_key(source),
                None => local.contains_key(&keys[*i]),
            })
            .count() as u64;
        let derived_in_call = derived
            .values()
            .filter(|(source, _)| !local.contains_key(source))
            .count() as u64;
        let misses = missing.len() as u64;
        let mut call = MemoCall {
            hits,
            misses,
            derived: derived_in_call,
            duplicates: keys.len() as u64 - hits - derived_in_call - misses,
            requested: RequestedIntegrals::default(),
        };
        SCALAR_MEMO_HITS.fetch_add(call.hits, Ordering::Relaxed);
        SCALAR_WINDOWS_DERIVED.fetch_add(call.derived, Ordering::Relaxed);
        SCALAR_MEMO_MISSES.fetch_add(call.misses, Ordering::Relaxed);
        // Vakint's scalar vacuum fast path: a
        // missing piece it serves is held locally and memoised like an answer
        // of `evaluate`, which gets the pieces it declines. In shadow mode the
        // served outcome is compared with that answer for the same piece, and
        // the latter is kept.
        let term = |i: usize| VakintTerm {
            integral: self.pieces[i].0.clone(),
            numerator: self.pieces[i].1.clone(),
            vectors: Vec::new(),
        };
        let mut missing = missing;
        let mut served: Vec<(usize, IntegralOutcome)> = Vec::new();
        let mut shadow: Vec<(usize, IntegralOutcome)> = Vec::new();
        if mode != FastScalarMode::Off
            && let Some(vakint) = fast
        {
            let mut batch = Vec::with_capacity(missing.len());
            for i in missing {
                let piece = term(i);
                let outcome = idenso::strict::owned_by_vakint(|| {
                    vakint.evaluate_scalar_vacuum_fast_outcome(settings, &piece)
                });
                let outcome = outcome.map(|outcome| answered(&piece, Ok(outcome))).transpose()?;
                match (mode, outcome) {
                    (FastScalarMode::On, Some(outcome)) => served.push((i, outcome)),
                    (FastScalarMode::Shadow, Some(outcome)) => {
                        shadow.push((i, outcome));
                        batch.push(i);
                    }
                    _ => batch.push(i),
                }
            }
            missing = batch;
        }
        let mut batch_to_publish: Vec<(String, IntegralOutcome)> = Vec::new();
        if !missing.is_empty() {
            let terms: Vec<VakintTerm> = missing.iter().map(|i| term(*i)).collect();
            let outcomes = every_outcome(&terms, evaluate(&terms)?)?;
            for (i, outcome) in missing.iter().zip(outcomes) {
                let outcome = match outcome {
                    IntegralOutcome::Value(value) => IntegralOutcome::Value(value.expand()),
                    zero => zero,
                };
                local.insert(keys[*i].clone(), outcome.clone());
                batch_to_publish.push((keys[*i].clone(), outcome));
            }
        }
        // Verify all shadow comparisons BEFORE publishing to `SCALAR_MEMO`: a shadow failure leaves
        // the memo unpopulated so retries repeat the comparison and fail again.
        for (i, fast_outcome) in &shadow {
            let legacy = local
                .get(&keys[*i])
                .ok_or_else(|| eyre!("a shadowed scalar integral missing from the batch"))?;
            record_shadow(
                &SHADOW_PIECES,
                "scalar piece",
                &keys[*i],
                &fast_outcome.clone().into_atom(),
                &legacy.clone().into_atom(),
            )?;
            if fast_outcome.zero_reason() != legacy.zero_reason() {
                return Err(eyre!(
                    "shadow fast path mismatch in the reason of a zero for key {}: {:?} against {:?}",
                    keys[*i],
                    fast_outcome.zero_reason(),
                    legacy.zero_reason()
                ));
            }
        }
        call.requested.fast = served.len() as u64;
        for outcome in served
            .iter()
            .map(|(_, outcome)| outcome)
            .chain(batch_to_publish.iter().map(|(_, outcome)| outcome))
        {
            call.requested.count(outcome);
        }
        if !batch_to_publish.is_empty() || !served.is_empty() {
            let mut memo = SCALAR_MEMO
                .lock()
                .map_err(|_| eyre!("scalar memo poisoned"))?;
            for (key, integral) in batch_to_publish {
                memo.insert(key, integral);
            }
            for (i, integral) in served {
                local.insert(keys[i].clone(), integral.clone());
                memo.insert(keys[i].clone(), integral);
            }
        }
        if !derived.is_empty() {
            // the shorter windows from the longer ones, held locally
            let mut memo = SCALAR_MEMO
                .lock()
                .map_err(|_| eyre!("scalar memo poisoned"))?;
            for (i, (source, extra)) in &derived {
                let longer = local
                    .get(source)
                    .ok_or_else(|| eyre!("a planned window's source missing from the memo"))?;
                let loops = self.aliases[*i].2;
                let kmax = -loops + nterms - 1;
                let lowest = -loops - self.aliases[*i].3;
                let shorter = shorter_window(longer, *extra, lowest, kmax)?;
                local.insert(keys[*i].clone(), shorter.clone());
                memo.insert(keys[*i].clone(), shorter);
            }
        }
        for ((alias, _, _, _, _), key) in self.aliases.iter().zip(&keys) {
            let outcome = local
                .get(key)
                .ok_or_else(|| eyre!("a scalar integral missing from the memo"))?;
            if let IntegralOutcome::Value(integral) = outcome {
                value += alias * integral;
            }
        }
        Ok((value, call))
    }

    /// For the planned aliases (option C) whose window is not in the memo:
    /// alias index -> (the memo key of a longer window of the same scalar
    /// problem, the difference of the shifts `P' - P > 0`). A longer window
    /// in the memo (up to 8 more orders), or else the longest missing one of
    /// this call (which is requested), serves every shorter one.
    fn derive_planned_windows(
        &self,
        keys: &[String],
        memo: &HashMap<String, IntegralOutcome>,
    ) -> Result<BTreeMap<usize, (String, i64)>> {
        let mut derived = BTreeMap::new();
        // per scalar problem (the key without its shift): the planned aliases
        let mut by_base: BTreeMap<&str, Vec<(usize, i64)>> = BTreeMap::new();
        for (i, ((_, _, _, shift, keep), key)) in self.aliases.iter().zip(keys).enumerate() {
            if keep.is_none() || memo.contains_key(key) {
                continue;
            }
            let Some((base, _)) = key.rsplit_once("|P") else {
                return Err(eyre!("a planned alias without its shift in the memo key"));
            };
            by_base.entry(base).or_default().push((i, *shift));
        }
        for (base, members) in by_base {
            let longest = members
                .iter()
                .map(|(_, p)| *p)
                .max()
                .ok_or_else(|| eyre!("an empty scalar problem"))?;
            let stored = (1..=8)
                .rev()
                .map(|extra| longest + extra)
                .find(|p| memo.contains_key(&format!("{base}|P{p}")));
            let source = stored.unwrap_or(longest);
            for (i, shift) in &members {
                if *shift < source {
                    derived.insert(*i, (format!("{base}|P{source}"), source - shift));
                }
            }
        }
        Ok(derived)
    }

    /// The number of aliases.
    pub(crate) fn len(&self) -> usize {
        self.aliases.len()
    }

    /// `value` (linear in the aliases) with every alias replaced by its
    /// coefficient, truncated in `epsilon` as the integration truncated
    /// (`nterms` orders from `-L`).
    pub(crate) fn restore(&self, value: &Atom, nterms: i64) -> Result<Atom> {
        if self.aliases.is_empty() {
            return Ok(value.clone());
        }
        let eps = GS.dim_epsilon;
        let dimension = Atom::num(4) - Atom::num(2) * Atom::var(eps);
        let placeholder = Atom::var(symbol!("gammalooprs::coefficient_alias_dimension"));
        let protect = |a: &Atom| remap_mink_dim_arg(a, &dimension, &placeholder);
        let unprotect = |a: &Atom| remap_mink_dim_arg(a, &placeholder, &dimension);
        let alias_atoms: Vec<Atom> = self
            .aliases
            .iter()
            .map(|(a, _, _, _, _)| a.clone())
            .collect();
        let by_alias = index_guards::expand("integrated value", value.as_view())?
            .coefficient_list::<u8>(&alias_atoms);
        let mut restored_terms: Vec<Atom> = Vec::with_capacity(by_alias.len() * 4);
        for (monomial, laurent) in by_alias {
            if monomial == Atom::num(1) {
                // the terms that were not aliased
                restored_terms.push(laurent);
                continue;
            }
            let (alias_idx, (_, coefficient, loops, shift, keep)) = self
                .aliases
                .iter()
                .enumerate()
                .find(|(_, (a, _, _, _, _))| *a == monomial)
                .ok_or_else(|| {
                    eyre!(
                        "the integrated value is not linear in the coefficient aliases: {monomial}"
                    )
                })?;
            let kmax = -loops + nterms - 1;
            let lowest = -loops - shift;
            // the orders of the product kept: through the node's cut, or the
            // planned window of option C at a ghost-number-one root
            let (from, through) =
                keep.map_or((i64::MIN, kmax), |(from, through, _)| (from, through));
            // the alias's Laurent polynomial: orders lowest..=kmax
            let shifted = (&laurent * Atom::var(eps).pow(Atom::num(-lowest))).expand();
            let mut orders: BTreeMap<i64, Atom> = BTreeMap::new();
            for (m, c) in shifted.coefficient_list::<u8>(&[Atom::var(eps)]) {
                let k = if m == Atom::num(1) {
                    0
                } else if m == Atom::var(eps) {
                    1
                } else if let AtomView::Pow(p) = m.as_view() {
                    small_int(p.get_base_exp().1)
                        .ok_or_else(|| eyre!("epsilon power {m} in an aliased integral"))?
                } else {
                    return Err(eyre!("epsilon monomial {m} in an aliased integral"));
                };
                // an order below the integral's leading pole would truncate the coefficient's
                // Taylor polynomial silently: refused (a negative power of eps is not split off as
                // a monomial: it stays inside the coefficient of eps^0); index labels protected, so
                // that the refusal means `eps` left in a scalar coefficient only
                if k < 0 || protect(&c).contains_symbol(eps) {
                    return Err(eyre!(
                        "an aliased integral has an order below its leading pole epsilon^{lowest}"
                    ));
                }
                *orders.entry(k + lowest).or_insert(Atom::Zero) += c;
            }
            if let Some(k) = orders.keys().find(|k| **k > kmax) {
                return Err(eyre!(
                    "an aliased integral has the order epsilon^{k} beyond the kept {kmax}"
                ));
            }
            // option C's planned alias: the stored coefficient is the regular
            // form r with eps^shift c = eps^offset r; its Taylor coefficients
            // through order through - lowest are r's, shifted by the offset
            if let Some((_, _, offset)) = keep {
                let last = through - lowest - offset;
                let max_order = last.max(-offset - 1);
                let restore_mode = fast_restore_mode();
                let r_owned: Vec<Atom>;
                let r: &[Atom] = if restore_mode == FastScalarMode::On
                    && let Some(Some(cached)) = self.cached_taylor.get(alias_idx)
                    && (max_order < 0 || cached.len() > max_order as usize)
                {
                    cached.as_slice()
                } else {
                    let protected = protect(coefficient);
                    if pole_at_zero(protected.as_view(), eps) {
                        return Err(eyre!("a planned coefficient's regular form has a pole"));
                    }
                    r_owned = match restore_mode {
                        FastScalarMode::On => match exact_taylor(&protected, max_order) {
                            Some(exact) => exact,
                            None => taylor_coefficients(&protected, max_order)?,
                        },
                        FastScalarMode::Shadow => {
                            let legacy = taylor_coefficients(&protected, max_order)?;
                            if let Some(exact) = exact_taylor(&protected, max_order) {
                                let fast = Atom::add_many(exact.iter().enumerate().map(|(m, c)| {
                                    c * Atom::var(eps).pow(Atom::num(m as i64))
                                }));
                                let reference =
                                    Atom::add_many(legacy.iter().enumerate().map(|(m, c)| {
                                        c * Atom::var(eps).pow(Atom::num(m as i64))
                                    }));
                                record_shadow(
                                    &SHADOW_RESTORE,
                                    "planned restore exact_taylor",
                                    &monomial.to_canonical_string(),
                                    &fast.expand(),
                                    &reference.expand(),
                                )?;
                            }
                            if let Some(Some(cached)) = self.cached_taylor.get(alias_idx)
                                && (max_order < 0 || cached.len() > max_order as usize)
                            {
                                let n_check = if max_order < 0 { 0 } else { (max_order + 1) as usize };
                                let fast = Atom::add_many(
                                    cached.iter().take(n_check).enumerate().map(|(m, c)| {
                                        c * Atom::var(eps).pow(Atom::num(m as i64))
                                    }),
                                );
                                let reference =
                                    Atom::add_many(legacy.iter().take(n_check).enumerate().map(
                                        |(m, c)| c * Atom::var(eps).pow(Atom::num(m as i64)),
                                    ));
                                record_shadow(
                                    &SHADOW_CACHED_TAYLOR,
                                    "planned restore cached_taylor",
                                    &monomial.to_canonical_string(),
                                    &fast.expand(),
                                    &reference.expand(),
                                )?;
                            }
                            legacy
                        }
                        FastScalarMode::Off => taylor_coefficients(&protected, max_order)?,
                    };
                    r_owned.as_slice()
                };
                // the skipped coefficients of r must vanish (the valuation was
                // certified on them)
                for j in 0..(-offset).max(0) {
                    if let Some(r_j) = r.get(j as usize)
                        && !r_j.is_zero()
                        && !r_j.expand().is_zero()
                    {
                        return Err(eyre!(
                            "a planned coefficient's Taylor coefficient {j} does not vanish below its offset {offset}"
                        ));
                    }
                }
                let unprotected: Vec<Option<Atom>> = r
                    .iter()
                    .map(|c| (!c.is_zero()).then(|| unprotect(c)))
                    .collect();
                for (k, l_k) in &orders {
                    for m in 0..=(through - lowest) {
                        let order = k + m;
                        let j = m - offset;
                        if j < 0 || order < from || order > through {
                            continue;
                        }
                        if let Some(Some(c_m)) = unprotected.get(j as usize) {
                            restored_terms.push(
                                l_k * c_m * Atom::var(eps).pow(Atom::num(order)),
                            );
                        }
                    }
                }
                continue;
            }
            // the coefficient's Taylor polynomial up to order through - lowest
            let protected = protect(coefficient);
            if pole_at_zero(protected.as_view(), eps) {
                return Err(eyre!("a coefficient has a pole at epsilon = 0"));
            }
            // the reference `derivative_taylor` IS the exact Taylor reader `taylor_coefficients` (exact integers, guard
            // 4: each derivative divided exactly by its order, no i64 factorial), independent of the fast
            // `exact_taylor` exact (no derivative) when switched on and of rational form; otherwise, and always as the
            // shadow's reference, the derivatives
            let restore_mode = fast_restore_mode();
            let exact = match restore_mode {
                FastScalarMode::Off => None,
                _ => exact_taylor(&protected, through - lowest),
            };
            let taylor = match (restore_mode, exact) {
                (FastScalarMode::On, Some(exact)) => exact,
                (mode, exact) => {
                    let legacy = derivative_taylor(&protected, through - lowest)?;
                    if mode == FastScalarMode::Shadow
                        && let Some(exact) = exact
                    {
                        let fast = Atom::add_many(exact.iter().enumerate().map(|(m, c)| {
                            c * Atom::var(eps).pow(Atom::num(m as i64))
                        }));
                        let reference = Atom::add_many(legacy.iter().enumerate().map(|(m, c)| {
                            c * Atom::var(eps).pow(Atom::num(m as i64))
                        }));
                        record_shadow(
                            &SHADOW_RESTORE,
                            "restore Taylor step",
                            &monomial.to_canonical_string(),
                            &fast.expand(),
                            &reference.expand(),
                        )?;
                    }
                    legacy
                }
            };
            let unprotected: Vec<Option<Atom>> = taylor
                .iter()
                .map(|c| (!c.is_zero()).then(|| unprotect(c)))
                .collect();
            for (k, l_k) in &orders {
                for (m, c_m) in unprotected.iter().enumerate() {
                    let order = k + m as i64;
                    if order >= from && order <= through
                        && let Some(c_m) = c_m
                    {
                        restored_terms.push(
                            l_k * c_m * Atom::var(eps).pow(Atom::num(order)),
                        );
                    }
                }
            }
        }
        let restored = Atom::add_many(restored_terms);
        if restored.contains_symbol(alias_symbol()) {
            return Err(eyre!("a coefficient alias is left after the restoration"));
        }
        Ok(restored)
    }
}

/// Option C's planning and restoration arithmetic on exact
/// examples: `I = 3/e + 5 + 7e + 11e^2`, `J = 13/e^2 + I`, a root pair
/// whose cut is `kmax = -1`. The "integration" returns `eps^-P I` through the
/// cut, as Vakint does for the piece of an alias with shift `P`.
#[cfg(test)]
mod option_c_arithmetic_tests {
    use super::*;

    /// One test of the process-wide scalar memo at a time in this test process:
    /// `clear_scalar_memo` empties EVERY key, so no choice of keys isolates a
    /// test that clears it from one that counts the requests or the hits
    /// between two calls; nextest's process per test hid the race, a threaded
    /// `cargo test` does not. Each such test holds this lock for its whole body
    /// (a test that failed while holding it leaves it usable).
    static MEMO_TESTS: std::sync::Mutex<()> = std::sync::Mutex::new(());

    fn memo_test_lock() -> std::sync::MutexGuard<'static, ()> {
        MEMO_TESTS
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }

    fn e() -> Atom {
        Atom::var(GS.dim_epsilon)
    }

    fn n(value: i64) -> Atom {
        Atom::num(value)
    }

    /// `I = 3/e + 5 + 7e + 11e^2` (its leading pole `1/e`: one loop).
    fn i_series() -> Atom {
        n(3) / e() + n(5) + n(7) * e() + n(11) * e().pow(n(2))
    }

    /// `J = 13/e^2 + I` (two loops).
    fn j_series() -> Atom {
        n(13) / e().pow(n(2)) + i_series()
    }

    fn symbol_atom(name: &str) -> Atom {
        Atom::var(symbol!(format!("option_c_tests::{name}")))
    }

    /// A synthetic integration that rewrites its terms in place, as an answer
    /// per term.
    fn in_place(
        integrate: impl Fn(&mut VakintExpression) -> Result<()>,
    ) -> impl Fn(&[VakintTerm]) -> Result<IntegralOutcomes> {
        move |terms| {
            let mut expression = VakintExpression(terms.to_vec());
            integrate(&mut expression)?;
            Ok(expression
                .0
                .into_iter()
                .map(|term| {
                    let value = Atom::from(term).expand();
                    Ok(if value.is_zero() {
                        IntegralOutcome::Zero(ZeroReason::ZeroReduction)
                    } else {
                        IntegralOutcome::Value(value)
                    })
                })
                .collect())
        }
    }

    /// The coefficient of `e^k` of a Laurent polynomial.
    fn order(value: &Atom, k: i64) -> Atom {
        let shifted = (value * e().pow(n(16))).expand();
        let mut out = Atom::Zero;
        for (m, c) in shifted.coefficient_list::<u8>(&[e()]) {
            let p = if m == Atom::num(1) {
                0
            } else if m == e() {
                1
            } else if let AtomView::Pow(p) = m.as_view() {
                small_int(p.get_base_exp().1).unwrap()
            } else {
                panic!("{m}")
            };
            if p - 16 == k {
                out += c;
            }
        }
        out.expand()
    }

    /// The planned alias of `coefficient` (its valuation computed) on the
    /// integral `laurent` of `loops` loops at a root pair with cut `-1`, its
    /// product kept in `keep`: (the order through which the integral is
    /// requested, the restored product); `None` for an empty window.
    fn planned(
        coefficient: &Atom,
        laurent: &Atom,
        loops: i64,
        keep: (i64, i64),
    ) -> (Option<i64>, Atom) {
        planned_at(coefficient, laurent, loops, loops, keep)
    }

    /// [`planned`] at a node with `nterms` terms (the cut `kmax = -loops +
    /// nterms - 1`; a depth margin above zero for `nterms > loops`).
    fn planned_at(
        coefficient: &Atom,
        laurent: &Atom,
        loops: i64,
        nterms: i64,
        keep: (i64, i64),
    ) -> (Option<i64>, Atom) {
        let kmax = -loops + nterms - 1;
        let mut aliases = CoefficientAliases::default();
        let mut next = 0;
        let integral = symbol_atom("integral");
        let Some(form) = regular_form(coefficient, keep.1 + loops).unwrap() else {
            return (None, Atom::Zero);
        };
        let Some(valuation) = form.valuation() else {
            return (None, Atom::Zero);
        };
        let Some((_, requested)) = aliases
            .alias_planned(
                &integral,
                &[],
                &form,
                loops,
                &mut next,
                kmax,
                keep,
                valuation,
            )
            .unwrap()
        else {
            return (None, Atom::Zero);
        };
        let (alias, _, _, shift, _) = &aliases.aliases[0];
        let returned =
            truncate_laurent(&(laurent * e().pow(n(-shift))), -loops - shift, kmax).unwrap();
        // what was requested is exactly what the integration needed
        assert_eq!(kmax + shift, requested);
        (
            Some(requested),
            aliases.restore(&(alias * returned), nterms).unwrap(),
        )
    }

    const CONSTANT: (i64, i64) = (0, 0);
    const POLE: (i64, i64) = (i64::MIN, -1);
    const COMPLETE: (i64, i64) = (i64::MIN, 0);

    #[test]
    fn coloured_constant_6i() {
        let (requested, value) = planned(&n(6), &i_series(), 1, CONSTANT);
        assert_eq!(requested, Some(0));
        assert_eq!(order(&value, 0), n(30));
    }

    #[test]
    fn physical_coloured_pole_4i_over_e() {
        let (requested, value) = planned(&(n(4) / e()), &i_series(), 1, CONSTANT);
        assert_eq!(requested, Some(1));
        assert_eq!(order(&value, 0), n(28));
    }

    #[test]
    fn hatted_pole_contracted_before_restore() {
        // 8 H/e with H -> -2e before the restore: the coefficient -16
        let c = n(8) * (n(-2) * e()) / e();
        let (requested, value) = planned(&c, &i_series(), 1, CONSTANT);
        assert_eq!(requested, Some(0));
        assert_eq!(order(&value, 0), n(-80));
    }

    #[test]
    fn ordinary_pole_times_source_trace() {
        let c = (n(2) / e()) * (n(-2) * e());
        let (requested, value) = planned(&c, &i_series(), 1, CONSTANT);
        assert_eq!(requested, Some(0));
        assert_eq!(order(&value, 0), n(-20));
    }

    #[test]
    fn coloured_constant_times_ordinary_pole() {
        let c = n(6) * n(2) / e();
        let (requested, value) = planned(&c, &i_series(), 1, CONSTANT);
        assert_eq!(requested, Some(1));
        assert_eq!(order(&value, 0), n(84));
    }

    #[test]
    fn explicit_power_e2_j() {
        let (requested, value) = planned(&e().pow(n(2)), &j_series(), 2, CONSTANT);
        assert_eq!(requested, Some(-2));
        assert_eq!(order(&value, 0), n(13));
    }

    #[test]
    fn bare_trace_minus_2e_i() {
        let (requested, value) = planned(&(n(-2) * e()), &i_series(), 1, CONSTANT);
        assert_eq!(requested, Some(-1));
        assert_eq!(order(&value, 0), n(-6));
    }

    /// The full regular tail: `(2+3e+4e^2) I/e` has the constant
    /// `2*7 + 3*5 + 4*3 = 41` (the leading term alone would give 14) and the
    /// poles `6/e^2 + 19/e`.
    #[test]
    fn regular_tail_kept_41() {
        let c = (n(2) + n(3) * e() + n(4) * e().pow(n(2))) / e();
        let (requested, value) = planned(&c, &i_series(), 1, CONSTANT);
        assert_eq!(requested, Some(1));
        assert_eq!(
            order(&value, 0),
            n(41),
            "the regular tail through t - v - ord(I)"
        );
        let (requested, poles) = planned(&c, &i_series(), 1, POLE);
        assert_eq!(requested, Some(0));
        assert_eq!(order(&poles, -2), n(6));
        assert_eq!(order(&poles, -1), n(19));
        assert_eq!(
            order(&poles, 0),
            Atom::Zero,
            "the pole readout keeps no constant"
        );
    }

    /// A mixed open tensor `c = H + e B` with `P H = 0`: the open pole of
    /// `c I` is `3H/e`, the projected constant `3B`; both readouts request
    /// `I` through `-1`; one complete window at the whole coefficient's
    /// valuation would request the unused `I_0`.
    #[test]
    fn mixed_tensor_two_readouts() {
        let h = symbol_atom("H");
        let b = symbol_atom("B");
        let c = &h + e() * &b;
        let (requested, poles) = planned(&c, &i_series(), 1, POLE);
        assert_eq!(requested, Some(-1));
        assert_eq!(order(&poles, -1), (n(3) * &h).expand());
        assert_eq!(order(&poles, 0), Atom::Zero);
        let projected = e() * &b;
        let (requested, constant) = planned(&projected, &i_series(), 1, CONSTANT);
        assert_eq!(requested, Some(-1));
        assert_eq!(order(&constant, 0), (n(3) * &b).expand());
        assert_eq!(
            order(&constant, -1),
            Atom::Zero,
            "the constant readout keeps no pole"
        );
        let (requested, _) = planned(&c, &i_series(), 1, COMPLETE);
        assert_eq!(
            requested,
            Some(0),
            "a single complete window requests the unused I_0"
        );
    }

    /// The late algebra: `H` an uncontracted internal trace that the final
    /// pass closes to `-2e`. The complete product (the fallback) through
    /// zero, then `H -> -2e`, gives `-6`. A late regular structure `X` that
    /// the final pass maps to a physical unit needs `I_0`: a pole-only window
    /// would lose `5` (why an uncertified split keeps the complete product).
    #[test]
    fn late_algebra_needs_the_complete_product() {
        let h = symbol_atom("H");
        let (requested, value) = planned(&h, &i_series(), 1, COMPLETE);
        assert_eq!(requested, Some(0));
        let closed = value.replace(h.clone()).with(n(-2) * e()).expand();
        assert_eq!(order(&closed, 0), n(-6));
        let x = symbol_atom("X");
        let (_, complete) = planned(&x, &i_series(), 1, COMPLETE);
        assert_eq!(order(&complete.replace(x.clone()).with(n(1)), 0), n(5));
        let (_, pole_only) = planned(&x, &i_series(), 1, POLE);
        assert_eq!(
            order(&pole_only.replace(x.clone()).with(n(1)), 0),
            Atom::Zero,
            "the negative control: a pole-only window loses I_0"
        );
    }

    /// Signed valuations: positive, negative, zero coefficient, cancellation;
    /// labels `mink(4 - 2 eps, x)` are not `eps`.
    #[test]
    fn signed_valuations() {
        assert_eq!(epsilon_valuation(&Atom::Zero).unwrap(), None);
        assert_eq!(epsilon_valuation(&n(3)).unwrap(), Some(0));
        assert_eq!(
            epsilon_valuation(&(n(3) / e().pow(n(2)))).unwrap(),
            Some(-2)
        );
        let cancelling = e() * symbol_atom("X") - e() * symbol_atom("X") + e().pow(n(2));
        assert_eq!(epsilon_valuation(&cancelling).unwrap(), Some(2));
        let rational = (n(-2) * e()) / (n(4) - n(2) * e());
        assert_eq!(epsilon_valuation(&rational).unwrap(), Some(1));
        let minkowski = Minkowski::selfless_symbol();
        let label = function!(minkowski, n(4) - n(2) * e(), symbol_atom("mu"));
        let tensor = function!(symbol!("option_c_tests::T"), label);
        assert_eq!(epsilon_valuation(&(e() * tensor)).unwrap(), Some(1));
    }

    /// An empty window: `e^3 J` needed through `0` asks `J` through `-3`,
    /// below its leading pole: no alias, no request.
    #[test]
    fn empty_window_is_no_request() {
        let (requested, value) = planned(&e().pow(n(3)), &j_series(), 2, CONSTANT);
        assert_eq!(requested, None);
        assert_eq!(value, Atom::Zero);
    }

    /// A valuation above the true one is refused before any request (the
    /// request would be short).
    #[test]
    fn a_wrong_valuation_is_refused() {
        let mut aliases = CoefficientAliases::default();
        let mut next = 0;
        let form = regular_form(&(symbol_atom("H") + e()), 0).unwrap().unwrap();
        let refused = aliases.alias_planned(
            &symbol_atom("integral"),
            &[],
            &form,
            1,
            &mut next,
            -1,
            POLE,
            1,
        );
        assert!(refused.is_err());
        // also when the window would be empty
        let form = regular_form(&symbol_atom("H"), 0).unwrap().unwrap();
        let refused = aliases.alias_planned(
            &symbol_atom("integral"),
            &[],
            &form,
            1,
            &mut next,
            -1,
            POLE,
            1,
        );
        assert!(refused.is_err());
    }

    /// The memo: windows are distinguished (the signed shift is in the key);
    /// a shorter window is served from a longer one of the same scalar
    /// problem, never a longer from a shorter; per scalar problem only the
    /// longest missing window is requested.
    #[test]
    fn memo_windows() {
        let _memo = memo_test_lock();
        let settings = vakint::VakintSettings {
            number_of_terms_in_epsilon_expansion: 2,
            ..Default::default()
        };
        let calls = std::sync::Mutex::new(Vec::<usize>::new());
        // the integration: each term `piece` becomes `[piece J]` through the cut
        let integrate = in_place(|expression| {
            calls.lock().unwrap().push(expression.0.len());
            for term in expression.0.iter_mut() {
                let full = (&term.numerator * j_series()).expand();
                term.numerator = truncate_laurent(&full, -8, -1)?;
                term.integral = Atom::num(1);
            }
            Ok(())
        });
        let unique = symbol_atom(&format!("memo_integral_{}", std::process::id()));
        let c = n(-2) * e();
        let plan = |keeps: &[(i64, i64)]| -> CoefficientAliases {
            let mut aliases = CoefficientAliases::default();
            let mut next = 0;
            for keep in keeps {
                let form = regular_form(&c, keep.1 + 2).unwrap().unwrap();
                aliases
                    .alias_planned(&unique, &[], &form, 2, &mut next, -1, *keep, 1)
                    .unwrap()
                    .unwrap();
            }
            aliases
        };
        // the short window alone (the pole readout: J through -2, P = -1)
        let short = plan(&[POLE]);
        let value = short.evaluate_pieces(&settings, &integrate).unwrap();
        let poles = short.restore(&value, 2).unwrap();
        assert_eq!(order(&poles, -1), n(-26));
        assert_eq!(calls.lock().unwrap().as_slice(), &[1]);
        // the long window (the constant readout: J through -1, P = 0) is NOT
        // served from the short one: it is requested
        let long = plan(&[CONSTANT]);
        let value = long.evaluate_pieces(&settings, &integrate).unwrap();
        let constant = long.restore(&value, 2).unwrap();
        assert_eq!(
            order(&constant, 0),
            n(-6),
            "a longer request gets a longer window"
        );
        assert_eq!(calls.lock().unwrap().as_slice(), &[1, 1]);
        // both in one call, fresh problem: only the longest is requested, the
        // shorter derived from it
        let fresh = symbol_atom(&format!("memo_integral_fresh_{}", std::process::id()));
        let mut both = CoefficientAliases::default();
        let mut next = 0;
        for keep in [POLE, CONSTANT] {
            let form = regular_form(&c, keep.1 + 2).unwrap().unwrap();
            both.alias_planned(&fresh, &[], &form, 2, &mut next, -1, keep, 1)
                .unwrap()
                .unwrap();
        }
        let derived_before = scalar_windows_derived();
        let value = both.evaluate_pieces(&settings, &integrate).unwrap();
        let restored = both.restore(&value, 2).unwrap();
        assert_eq!(order(&restored, -1), n(-26));
        assert_eq!(order(&restored, 0), n(-6));
        assert_eq!(calls.lock().unwrap().as_slice(), &[1, 1, 1], "one request");
        // the shorter window derived in the call: counted as derived, no memo hit
        assert!(scalar_windows_derived() > derived_before, "a derived window is counted");
        // the LONGER window already in the memo, then a shorter request of the same problem: served
        // from the memo by truncation, no further request, the pole readout's value
        let stored = symbol_atom(&format!("memo_integral_stored_{}", std::process::id()));
        let single = |keep: (i64, i64)| -> CoefficientAliases {
            let mut aliases = CoefficientAliases::default();
            let mut next = 0;
            let form = regular_form(&c, keep.1 + 2).unwrap().unwrap();
            aliases
                .alias_planned(&stored, &[], &form, 2, &mut next, -1, keep, 1)
                .unwrap()
                .unwrap();
            aliases
        };
        let long = single(CONSTANT);
        let value = long.evaluate_pieces(&settings, &integrate).unwrap();
        assert_eq!(order(&long.restore(&value, 2).unwrap(), 0), n(-6));
        assert_eq!(calls.lock().unwrap().as_slice(), &[1, 1, 1, 1]);
        let short = single(POLE);
        let value = short.evaluate_pieces(&settings, &integrate).unwrap();
        assert_eq!(order(&short.restore(&value, 2).unwrap(), -1), n(-26));
        assert_eq!(
            calls.lock().unwrap().as_slice(),
            &[1, 1, 1, 1],
            "the shorter window from the longer one in the memo: no request"
        );
    }

    /// The integration of the memo tests: each term `piece` becomes
    /// `[piece J]` through the cut (as [`memo_windows`]).
    fn j_integration(terms: &[VakintTerm]) -> Result<IntegralOutcomes> {
        in_place(|expression| {
            for term in expression.0.iter_mut() {
                let full = (&term.numerator * j_series()).expand();
                term.numerator = truncate_laurent(&full, -8, -1)?;
                term.integral = Atom::num(1);
            }
            Ok(())
        })(terms)
    }

    /// Planned aliases of `-2 e` on the scalar problem `integral`, one per
    /// kept window.
    fn planned_aliases(integral: &Atom, keeps: &[(i64, i64)]) -> CoefficientAliases {
        let c = n(-2) * e();
        let mut aliases = CoefficientAliases::default();
        let mut next = 0;
        for keep in keeps {
            let form = regular_form(&c, keep.1 + 2).unwrap().unwrap();
            aliases
                .alias_planned(integral, &[], &form, 2, &mut next, -1, *keep, 1)
                .unwrap()
                .unwrap();
        }
        aliases
    }

    /// A same-call duplicate is no memo hit: two planned aliases of ONE key in
    /// one call on a cold memo (as the pole and the constant readout of `H + e
    /// B` with `P H = 0`, which both request order -1) request the integral
    /// once and neither read a cached value: the process's counters move by one
    /// miss and no hit. Before, the second alias counted as a memo hit beside
    /// the miss.
    #[test]
    fn a_same_call_duplicate_is_no_memo_hit() {
        let _memo = memo_test_lock();
        let settings = vakint::VakintSettings {
            number_of_terms_in_epsilon_expansion: 2,
            ..Default::default()
        };
        let unique = symbol_atom(&format!("memo_integral_duplicate_{}", std::process::id()));
        let aliases = planned_aliases(&unique, &[POLE, POLE]);
        let (hits, misses, _) = scalar_memo_counts();
        let value = aliases.evaluate_pieces(&settings, &j_integration).unwrap();
        let (hits_after, misses_after, _) = scalar_memo_counts();
        assert_eq!(misses_after - misses, 1, "one request");
        assert_eq!(hits_after - hits, 0, "no memo hit");
        assert_eq!(order(&aliases.restore(&value, 2).unwrap(), -1), n(-52), "both aliases' value");
    }

    /// The memo's part in ONE call (the node trace reads it, never a difference
    /// of the process-wide counters): a cold call of two aliases of one key: 0
    /// hits, 1 miss, 1 duplicate; the same call again: 2 hits; the pole and the
    /// constant readout of a fresh problem in one call: the longer window
    /// requested, the shorter derived from it.
    #[test]
    fn the_memo_count_of_one_call() {
        let _memo = memo_test_lock();
        let settings = vakint::VakintSettings {
            number_of_terms_in_epsilon_expansion: 2,
            ..Default::default()
        };
        let unique = symbol_atom(&format!("memo_integral_call_{}", std::process::id()));
        let aliases = planned_aliases(&unique, &[POLE, POLE]);
        let (_, cold) = aliases.evaluate_pieces_counted(&settings, &j_integration).unwrap();
        let expected = MemoCall { misses: 1, duplicates: 1, ..Default::default() };
        assert_eq!(cold, expected, "cold");
        let (_, warm) = aliases.evaluate_pieces_counted(&settings, &j_integration).unwrap();
        let expected = MemoCall { hits: 2, ..Default::default() };
        assert_eq!(warm, expected, "warm");
        let fresh = symbol_atom(&format!("memo_integral_call_fresh_{}", std::process::id()));
        let both = planned_aliases(&fresh, &[POLE, CONSTANT]);
        let (_, derived) = both.evaluate_pieces_counted(&settings, &j_integration).unwrap();
        let expected = MemoCall { misses: 1, derived: 1, ..Default::default() };
        assert_eq!(derived, expected, "derived in the call");
    }

    /// An integral that Vakint does not answer fails the call and does not
    /// enter the memo: neither an error in its place nor a list that is too
    /// short is read as zero.
    #[test]
    fn an_unanswered_integral_is_an_error() {
        let _memo = memo_test_lock();
        let settings = vakint::VakintSettings {
            number_of_terms_in_epsilon_expansion: 2,
            ..Default::default()
        };
        let [first, second] = ["first", "second"]
            .map(|name| symbol_atom(&format!("memo_unanswered_{name}_{}", std::process::id())));
        let mut aliases = CoefficientAliases::default();
        let mut next = 0;
        for integral in [&first, &second] {
            aliases.alias_scalar(integral, &[], &n(2), 2, &mut next).unwrap();
        }
        let entries = scalar_memo_counts().2;
        let refusal = |evaluate: &dyn Fn(&[VakintTerm]) -> Result<IntegralOutcomes>| {
            let error = aliases
                .evaluate_pieces(&settings, &|terms: &[VakintTerm]| evaluate(terms))
                .unwrap_err();
            let Some(LorentzError::MissingIntegral(what)) = error.downcast_ref() else {
                panic!("not the named refusal: {error:?}");
            };
            what.clone()
        };
        let refused = |terms: &[VakintTerm]| -> Result<IntegralOutcomes> {
            let mut outcomes = j_integration(terms)?;
            outcomes[1] = Err(VakintError::MissingIntegral {
                integral: terms[1].integral.to_string(),
                numerator: terms[1].numerator.to_string(),
                highest_order: -1,
                detail: "taken out".into(),
            });
            Ok(outcomes)
        };
        let error = refusal(&refused);
        assert!(error.contains("memo_unanswered_second"), "{error}");
        let short = |terms: &[VakintTerm]| -> Result<IntegralOutcomes> {
            let mut outcomes = j_integration(terms)?;
            outcomes.remove(1);
            Ok(outcomes)
        };
        let error = refusal(&short);
        assert!(error.contains("1 answers for 2 scalar integrals"), "{error}");
        assert!(error.contains("memo_unanswered_second"), "{error}");
        let empty = |terms: &[VakintTerm]| -> Result<IntegralOutcomes> {
            let mut outcomes = j_integration(terms)?;
            // zero only after an expansion
            outcomes[1] = Ok(IntegralOutcome::Value(e() * (e() + n(1)) - e() * e() - e()));
            Ok(outcomes)
        };
        let error = refusal(&empty);
        assert!(error.contains("a value that is zero"), "{error}");
        assert!(error.contains("memo_unanswered_second"), "{error}");
        // an ordinary error of Vakint is no refusal of the scheme
        let other = |terms: &[VakintTerm]| -> Result<IntegralOutcomes> {
            Ok(terms.iter().map(|_| Err(VakintError::Unknown)).collect())
        };
        let error = aliases.evaluate_pieces(&settings, &other).unwrap_err();
        assert!(error.downcast_ref::<LorentzError>().is_none(), "{error:?}");
        assert_eq!(scalar_memo_counts().2, entries, "nothing published");
        aliases.evaluate_pieces(&settings, &j_integration).unwrap();
        assert_eq!(scalar_memo_counts().2, entries + 2);
    }

    /// Vakint's own answers through the three modes of the fast path: a value,
    /// an odd integral and a finite one below the window's end are the same,
    /// each zero is counted once under its reason, and the memo serves them
    /// without a new request.
    #[test]
    fn zeros_are_counted_by_their_reason() {
        let _memo = memo_test_lock();
        crate::initialisation::test_initialise().unwrap();
        let vakint = crate::utils::vakint().unwrap();
        let mut settings = crate::uv::settings::VakintSettings {
            evaluation_methods: vec!["rustred".into()],
            ..Default::default()
        }
        .true_settings();
        settings.number_of_terms_in_epsilon_expansion = 2;
        let sunset = |powers: [i64; 3]| {
            let [a, b, c] = powers;
            let short = format!("topo(I2L(mUVsq,{a},{b},{c}))");
            let short = Atom::parse(&short, "vakint", Default::default()).unwrap();
            let mut expression = VakintExpression::try_from(short).unwrap();
            expression.canonicalize(&settings, &vakint.topologies, false).unwrap();
            assert_eq!(expression.0.len(), 1);
            expression.0.remove(0).integral
        };
        let mut aliases = CoefficientAliases::default();
        let mut next = 0;
        for (integral, exponents) in [
            (sunset([1, 1, 1]), vec![]),
            (sunset([2, 2, 0]), vec![((1, 2), 1)]),
            (sunset([2, 2, 2]), vec![]),
        ] {
            aliases.alias_scalar(&integral, &exponents, &n(1), 2, &mut next).unwrap();
        }
        let evaluate = |terms: &[VakintTerm]| vakint_outcomes(vakint, &settings, terms);
        let mut values = Vec::new();
        for mode in [FastScalarMode::Off, FastScalarMode::Shadow, FastScalarMode::On] {
            clear_scalar_memo();
            let ask = || {
                aliases
                    .evaluate_pieces_counted_with_mode(&settings, Some(vakint), mode, &evaluate)
                    .unwrap()
            };
            let (value, call) = ask();
            assert_eq!((call.misses, call.requested.above_window), (3, 1), "{mode:?}");
            assert_eq!(
                call.requested.odd_numerator + call.requested.zero_reduction,
                1,
                "{mode:?}"
            );
            assert_eq!(call.requested.fast > 0, mode == FastScalarMode::On);
            let (again, call) = ask();
            assert_eq!(
                (call.hits, call.requested),
                (3, Default::default()),
                "{mode:?}"
            );
            assert_eq!(value, again);
            values.push(value.expand());
        }
        assert!(!values[0].is_zero());
        assert_eq!(values[0], values[1]);
        assert_eq!(values[0], values[2]);
    }

    /// A window cut from a longer one: its value, the reason of the longer one,
    /// or the first order that is now above the cut.
    #[test]
    fn a_shorter_window_states_its_reason() {
        let above = |first_order| IntegralOutcome::Zero(ZeroReason::AboveWindow { first_order });
        let longer = IntegralOutcome::Value(n(3) / e() + n(5) + n(7) * e());
        let cut = |extra| shorter_window(&longer, extra, -4, 1).unwrap();
        assert_eq!(cut(1), IntegralOutcome::Value((n(3) + n(5) * e()).expand()));
        assert_eq!(cut(3), above(2));
        assert_eq!(shorter_window(&above(2), 1, -4, 1).unwrap(), above(3));
        for reason in [ZeroReason::NoScale, ZeroReason::OddNumerator, ZeroReason::ZeroReduction] {
            let zero = IntegralOutcome::Zero(reason);
            assert_eq!(shorter_window(&zero, 2, -4, 1).unwrap(), zero);
        }
    }

    /// Removable poles of a regular coefficient written as an uncombined sum:
    /// `1/(1-e) - 1` (valuation +1: no open pole at one loop, constant `1 x
    /// I_-1 = 3`), `1/(4-2e) - 1/4` (`e/8 + e^2/16 + ...`) on `J` (open pole
    /// `13/8`, constant `3/8 + 13/16 = 19/16`), its quotient by `e` on `I`
    /// (open pole `3/8`, constant `13/16`): planned and restored without a
    /// refusal, each equal to its factored form.
    #[test]
    fn removable_poles_of_regular_coefficients() {
        let e1 = n(1) / (n(1) - e()) - n(1);
        let f1 = e() / (n(1) - e());
        for (c, label) in [(&e1, "sum"), (&f1, "factored")] {
            let (requested, poles) = planned(c, &i_series(), 1, POLE);
            assert_eq!(requested, None, "{label}: an empty pole window");
            assert_eq!(poles, Atom::Zero);
            let (_, constant) = planned(c, &i_series(), 1, CONSTANT);
            assert_eq!(order(&constant, 0), n(3), "{label}");
        }
        let e2 = n(1) / (n(4) - n(2) * e()) - Atom::num((1, 4));
        let f2 = e() / (n(2) * (n(4) - n(2) * e()));
        for (c, label) in [(&e2, "sum"), (&f2, "factored")] {
            let (_, poles) = planned(c, &j_series(), 2, POLE);
            assert_eq!(order(&poles, -1), Atom::num((13, 8)), "{label}");
            assert_eq!(order(&poles, 0), Atom::Zero, "{label}");
            let (_, constant) = planned(c, &j_series(), 2, CONSTANT);
            assert_eq!(order(&constant, 0), Atom::num((19, 16)), "{label}");
        }
        let e3 = &e2 / e();
        let f3 = n(1) / (n(2) * (n(4) - n(2) * e()));
        for (c, label) in [(&e3, "sum"), (&f3, "factored")] {
            let (_, poles) = planned(c, &i_series(), 1, POLE);
            assert_eq!(order(&poles, -1), Atom::num((3, 8)), "{label}");
            let (_, constant) = planned(c, &i_series(), 1, CONSTANT);
            assert_eq!(order(&constant, 0), Atom::num((13, 16)), "{label}");
        }
    }

    /// An uncombined zero (`1/(4-2e) - 1/(2(2-e))`) and a coefficient
    /// suppressed beyond every order that can reach the window (`e^17 B` at one
    /// loop): empty windows, no refusal; beside a non-zero contribution in one
    /// node the readout is that contribution's.
    #[test]
    fn deeply_suppressed_and_uncombined_zero_coefficients_are_empty_windows() {
        let zero = n(1) / (n(4) - n(2) * e()) - n(1) / (n(2) * (n(2) - e()));
        let suppressed = e().pow(n(17)) * symbol_atom("B");
        for c in [&zero, &suppressed] {
            for keep in [POLE, CONSTANT] {
                let (requested, value) = planned(c, &i_series(), 1, keep);
                assert_eq!(requested, None, "{c}: an empty window");
                assert_eq!(value, Atom::Zero);
            }
        }
        // in one node with a non-zero coefficient
        let mut aliases = CoefficientAliases::default();
        let mut next = 0;
        let integral = symbol_atom("integral_node");
        let mut value = Atom::Zero;
        for c in [&suppressed, &n(6)] {
            let form = regular_form(c, CONSTANT.1 + 1).unwrap().unwrap();
            let Some(valuation) = form.valuation() else {
                continue;
            };
            if let Some(_) = aliases
                .alias_planned(&integral, &[], &form, 1, &mut next, -1, CONSTANT, valuation)
                .unwrap()
            {
                let (alias, _, _, shift, _) = aliases.aliases.last().unwrap();
                value += alias
                    * truncate_laurent(&(i_series() * e().pow(n(-shift))), -1 - shift, -1).unwrap();
            }
        }
        let restored = aliases.restore(&value, 1).unwrap();
        assert_eq!(order(&restored, 0), n(30));
    }

    /// The Taylor series of a planned coefficient at a depth margin of 19 at
    /// one loop (A's cut 19, the complete product through order 20, a regular
    /// multiplier `1/(1-e)` with a non-zero tail): the old factorial reached
    /// `21!` in an `i64`; the exact step-by-step division does not.
    #[test]
    fn a_long_taylor_series_without_factorial_overflow() {
        let c = n(1) / (n(1) - e());
        let (requested, value) = planned_at(&c, &i_series(), 1, 21, (i64::MIN, 20));
        assert_eq!(requested, Some(20));
        // [I / (1 - e)]_20 = I_-1 + I_0 + I_1 + I_2 = 3 + 5 + 7 + 11
        assert_eq!(order(&value, 20), n(26));
        assert_eq!(order(&value, 0), n(8));
    }

    /// `restore` refuses an aliased integral that holds an order below the
    /// leading pole its shift implies, instead of truncating the coefficient's
    /// Taylor polynomial silently. `truncate_laurent` refuses a pole deeper
    /// than the declared lowest order (`coefficient_list` keeps `eps^-2` inside
    /// the coefficient of the monomial `1`, which was kept silently).
    #[test]
    fn a_root_fallback_reaches_the_census() {
        // The link root plan -> census (a root pair's channel counts, fallbacks included, are added
        // to the running census)
        let guard = CensusGuard::start().expect("a census");
        let channels = crate::uv::evaluation::RootChannels {
            certified: 1,
            fallbacks: 2,
            ..Default::default()
        };
        census_record(&[("problem".to_owned(), 0)], true, Some(&channels));
        census_record(&[("problem".to_owned(), -1)], false, None);
        let census = guard.finish().expect("its counts");
        assert_eq!(census.root.fallbacks, 2);
        assert_eq!(census.root.certified, 1);
        assert_eq!(census.root_scalar_order_max(), Some(0));
    }

    #[test]
    fn a_nested_census_is_refused_and_none_is_left_behind() {
        let outer = CensusGuard::start().expect("a first census");
        assert!(CensusGuard::start().is_err(), "a nested census is refused");
        drop(outer);
        assert!(census_take().is_none(), "nothing left on the thread");
        let again = CensusGuard::start().expect("a census after the first ended");
        assert!(again.finish().is_some());
    }

    #[test]
    fn truncate_laurent_refuses_a_pole_below_the_lowest_order() {
        let laurent = e().pow(n(-3)) + e().pow(n(-1));
        assert!(truncate_laurent(&laurent, -1, 0).is_err(), "eps^-3 below the lowest order -1");
        assert!(truncate_laurent(&laurent, -3, 0).is_ok());
    }

    #[test]
    fn restore_refuses_an_order_below_the_leading_pole() {
        let mut aliases = CoefficientAliases::default();
        let mut next = 0;
        let term = aliases
            .alias_scalar(&symbol_atom("integral_low"), &[], &n(2), 1, &mut next)
            .unwrap();
        let alias = term.replace(e()).with(n(1));
        // a one-loop integral returned with an eps^-3 term
        let value = &alias * (n(3) / e().pow(n(3)) + n(1) / e());
        assert!(aliases.restore(&value, 1).is_err());
    }

    /// The memo holds the values of a call locally: another thread's clear of the memo during the
    /// integration (here inside the integration itself) cannot take away a value the call already
    /// found.
    #[test]
    fn a_concurrent_memo_clear_does_not_break_an_evaluation() {
        let _memo = memo_test_lock();
        let settings = vakint::VakintSettings {
            number_of_terms_in_epsilon_expansion: 1,
            ..Default::default()
        };
        let hit = symbol_atom(&format!("memo_clear_hit_{}", std::process::id()));
        let miss = symbol_atom(&format!("memo_clear_miss_{}", std::process::id()));
        let integrate_plain = in_place(|expression| {
            for term in expression.0.iter_mut() {
                let full = (&term.numerator * i_series()).expand();
                term.numerator = truncate_laurent(&full, -8, -1)?;
                term.integral = Atom::num(1);
            }
            Ok(())
        });
        // the first call fills the memo with the `hit` integral
        let mut first = CoefficientAliases::default();
        let mut next = 0;
        first.alias_scalar(&hit, &[], &n(2), 1, &mut next).unwrap();
        first.evaluate_pieces(&settings, &integrate_plain).unwrap();
        // the second call finds `hit` in the memo and requests `miss`; the memo
        // is cleared while `miss` is integrated
        let integrate_clearing = |terms: &[VakintTerm]| -> Result<IntegralOutcomes> {
            clear_scalar_memo();
            integrate_plain(terms)
        };
        let mut second = CoefficientAliases::default();
        let mut next = 0;
        second.alias_scalar(&hit, &[], &n(2), 1, &mut next).unwrap();
        second
            .alias_scalar(&miss, &[], &n(5), 1, &mut next)
            .unwrap();
        let value = second
            .evaluate_pieces(&settings, &integrate_clearing)
            .expect("a clear during the evaluation does not lose the found value");
        let restored = second.restore(&value, 1).unwrap();
        assert_eq!(order(&restored, -1), n(21));
    }

    /// Unplanned `derivative_taylor` uses exact recurrence dividing by `m` so degree 21 never
    /// overflows `i64` factorial (`21! > i64::MAX`).
    #[test]
    fn derivative_taylor_degree_21_exact_without_factorial_overflow() {
        let x = symbol_atom("taylor_deg21_x");
        let geom = (n(1) - &x * e()).pow(n(-1));
        let coeffs = derivative_taylor(&geom, 21).expect("degree 21 must succeed");
        assert_eq!(coeffs.len(), 22);
        assert_eq!(coeffs[20].expand(), x.pow(n(20)));
        assert_eq!(coeffs[21].expand(), x.pow(n(21)));
    }

    /// `SCALAR_MEMO` validates the Vakint engine BEFORE lookup so a
    /// `forbid_vacuum_data()` engine fails cold even after a valid engine warms
    /// the memo, and a shadow mismatch never publishes to `SCALAR_MEMO` so a
    /// retry repeats shadow verification and fails again.
    #[test]
    fn scalar_memo_enforces_engine_identity_and_shadow_nonpublication() {
        let _memo = memo_test_lock();
        clear_scalar_memo();
        let valid = vakint::Vakint::new().expect("default vakint");
        let mut forbidden = vakint::Vakint::new().expect("forbidden vakint");
        forbidden.forbid_vacuum_data().expect("forbid vacuum data");
        let mut settings = crate::uv::settings::VakintSettings {
            evaluation_methods: vec!["rustred".into()],
            ..Default::default()
        }
        .true_settings();
        settings.number_of_terms_in_epsilon_expansion = 2;
        let integral = Atom::parse("I1L(mUVsq, 1)", "vakint", Default::default())
            .expect("parse I1L");

        // 1. Warm the process-wide SCALAR_MEMO using the valid engine.
        let mut warm = CoefficientAliases::default();
        let mut next = 0;
        let _ = warm.alias_scalar(&integral, &[], &n(1), 1, &mut next)
            .expect("alias warm");
        let eval_valid = |terms: &[VakintTerm]| vakint_outcomes(&valid, &settings, terms);
        let (_, call_warm) = warm
            .evaluate_pieces_counted_with_mode(
                &settings,
                Some(&valid),
                FastScalarMode::On,
                &eval_valid,
            )
            .expect("valid engine warms scalar memo");
        assert_eq!(call_warm.misses, 1);

        // 2. Submit the EXACT same piece with `forbidden`: MUST fail cold
        //    instead of reading the warm hit from `valid`.
        let err = warm
            .evaluate_pieces_counted_with_mode(
                &settings,
                Some(&forbidden),
                FastScalarMode::On,
                &eval_valid,
            )
            .expect_err("forbid_vacuum_data engine must fail cold against warm SCALAR_MEMO");
        assert!(
            err.to_string().contains("forbids vacuum data"),
            "unexpected error: {err}"
        );

        // 3. Shadow failure MUST NOT publish to SCALAR_MEMO: retrying the same
        //    piece in Shadow mode must re-run shadow and fail a second time.
        clear_scalar_memo();
        let poisoned_calls = std::sync::atomic::AtomicUsize::new(0);
        let eval_poisoned = in_place(|expr| {
            poisoned_calls.fetch_add(1, Ordering::Relaxed);
            for term in expr.0.iter_mut() {
                term.numerator = (&term.numerator * n(999_999)).expand();
                term.integral = Atom::num(1);
            }
            Ok(())
        });
        let mut fresh = CoefficientAliases::default();
        let mut next2 = 0;
        let _ = fresh
            .alias_scalar(&integral, &[], &n(1), 1, &mut next2)
            .expect("alias fresh");
        let e1 = fresh
            .evaluate_pieces_counted_with_mode(
                &settings,
                Some(&valid),
                FastScalarMode::Shadow,
                &eval_poisoned,
            )
            .expect_err("first poisoned shadow call must fail");
        assert!(e1.to_string().contains("mismatch"), "unexpected e1: {e1}");
        let e2 = fresh
            .evaluate_pieces_counted_with_mode(
                &settings,
                Some(&valid),
                FastScalarMode::Shadow,
                &eval_poisoned,
            )
            .expect_err("retry after shadow failure must fail again (not cached)");
        assert!(e2.to_string().contains("mismatch"), "unexpected e2: {e2}");
        assert_eq!(
            poisoned_calls.load(Ordering::Relaxed),
            2,
            "both attempts must have missed SCALAR_MEMO and executed shadow comparison"
        );
    }
}
