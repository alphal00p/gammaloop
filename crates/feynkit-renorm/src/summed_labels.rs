//! One canonical form of summed (dummy) labels, for key texts of the forest
//! and for the terms of the exact reducer.
//!
//! A summed label is bound inside ONE monomial: renaming it inside one term,
//! independently of the other terms, never changes the value. The canonical
//! form is therefore defined per term of the expanded expression, and an
//! expression is the sum of its canonical terms (Symbolica adds them, so terms
//! that are equal up to a renaming of their summed labels merge).
//!
//! # The marker
//!
//! Nothing is read from the spelling of a symbol except one marker:
//!
//! - [`Vocabulary::Forest`] (GammaLoop/Spenso key text): a summed label is a
//!   variable whose symbol carries Spenso's tag `spenso::dummy-index`. It must
//!   occur at least twice in its term (positive integer powers counted); a
//!   tagged label that occurs once is refused ([`SummedLabelError::Unpaired`]).
//! - [`Vocabulary::Port`] (the port's coefficient vocabulary): a label is an
//!   atom whose head is a label head of [`crate::functional::heads`] (compared
//!   as symbols); it is summed when it occurs at least twice in its term. Open
//!   labels are never touched; every term of a sum must have the same open
//!   labels ([`SummedLabelError::InconsistentOpen`]).
//!
//! # The form (an orbit minimum)
//!
//! For the summed labels `L` of a term `t` (`m` of them), a bijection
//! `s: L -> {0, .., m-1}` gives `s(t)`, every label replaced by its canonical
//! label ([`AbstractIndex::Dummy`] `k`, Spenso's own tagged `d_k`, for forest
//! text; the same head and leading arguments with the `k`-th number from
//! [`PORT_BASE`] on that no open label of the term uses, for port labels).
//! The canonical term is the `s(t)` with the least text of its monomial
//! without its numerical factor (then of that factor; one monomial with two
//! numbers is a term equal to a multiple of itself, which is zero) over the
//! candidate bijections. Every text compared here is read from names and
//! structure only (`structural`: products, sums and the arguments of symmetric
//! heads sorted, of antisymmetric heads sorted with the parity as a sign), never
//! from Symbolica's internal order, which follows the order in which a process
//! made its symbols; so the form, and the text written from it, are the same in
//! every process. Candidates: the
//! labels are split into classes by signatures that do not depend on the
//! names (per factor that holds the label, the factor's text without its
//! sign, with that label written as a placeholder `SELF` and every
//! other summed label as `OTHER(c)`, `c` its class of the previous round;
//! refined until the number of classes is stable); classes are ordered by
//! their signatures, and every order inside each class is a candidate. For
//! `t2 = r(t1)` (`r` a renaming) the candidate texts of `t2` are those of
//! `t1`, so the minimum is the same; and the result is `s(t)` for one
//! bijection, so two terms with the same canonical form are equal up to a
//! renaming. When the candidates exceed [`MAX_TIE_ORDERS`] the term is
//! refused by name ([`SummedLabelError::TooManyTies`]), never guessed.
//!
//! The only reordering is that of Symbolica's commutative product (and its own
//! normalisation of symbols with a symmetry attribute, which carries its sign):
//! no factor of either vocabulary is Grassmann-odd (a Dirac word of the forest
//! is a product of commuting components linked by `bis` labels; a line of the
//! reducer is an ordered list built after this form). Argument symmetries of
//! tensors that Symbolica does not know (a symmetric metric, an antisymmetric
//! `eps`) are not used: such terms keep different texts and are equal after
//! the exact reduction.
//!
//! # Users
//!
//! The key writer ([`canonical_keys`], records of [`KEY_FORM`]), the key
//! reader ([`crate::forest_keys::package_keys`] canonicalises every key it
//! reads, older records included), every comparison of keys ([`keys_equal`],
//! [`equal`]) and the reducer ([`merge_terms`], terms merged before the
//! reduction; [`canonical_factors`], the group step).

use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

use spenso::structure::abstract_index::{AbstractIndex, DUMMY_INDEX_TAG};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
    symbol,
};
use thiserror::Error;

/// The `key_form` of a record whose keys are written in this form (records
/// version 2). Version 1 (`canonical`) and `raw` keys are canonicalised when
/// they are read.
pub const KEY_FORM: &str = "canonical_summed_labels/2";

/// The largest number of candidate orders of tied labels searched for one term
/// (8!); above it the term is refused ([`SummedLabelError::TooManyTies`]).
pub const MAX_TIE_ORDERS: u128 = 40_320;

/// The first number of the canonical summed labels of the port's vocabulary.
pub const PORT_BASE: i64 = 9_000_000_000;

/// The default namespace of key texts (that of the record reader).
pub const NAMESPACE: &str = "feynkit_renorm_forest";

/// Which atoms are labels and which of them are summed (module documentation).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Vocabulary {
    /// GammaLoop/Spenso key text: variables tagged `spenso::dummy-index`.
    Forest,
    /// The port's coefficient vocabulary: `lor`, `spin`, `adj`, `fund`, `flav`
    /// labels that occur at least twice in their term.
    Port,
}

/// Refusals of the canonical form.
#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum SummedLabelError {
    /// A label marked summed that occurs once in its term.
    #[error("summed label {label} occurs once in its term")]
    Unpaired {
        /// The label.
        label: String,
    },
    /// A label under a power that is not a positive integer.
    #[error("label {label} under a power that is not a positive integer")]
    UnderPower {
        /// The label.
        label: String,
    },
    /// Too many candidate orders of tied labels.
    #[error(
        "{labels} summed labels with {orders} candidate orders of tied labels, above the bound {bound}"
    )]
    TooManyTies {
        /// The summed labels of the term.
        labels: usize,
        /// The candidate orders.
        orders: u128,
        /// The bound ([`MAX_TIE_ORDERS`]).
        bound: u128,
    },
    /// A port label open (once) in some terms of a sum but not in all: the
    /// sum has no one set of open labels (a summed label whose partner
    /// vanished in a zero argument reads as open), so no form is given.
    #[error("label {label} is open in some terms of the sum and not in others")]
    InconsistentOpen {
        /// The label.
        label: String,
    },
    /// A key text that does not parse.
    #[error("key text does not parse: {0}")]
    Parse(String),
    /// A key written as canonical that is not.
    #[error("key ({key}) is recorded in the canonical form of summed labels but is not in it")]
    NotCanonical {
        /// The key.
        key: String,
    },
}

fn is_label(view: AtomView, voc: Vocabulary) -> bool {
    match voc {
        Vocabulary::Forest => {
            matches!(view, AtomView::Var(v) if v.get_symbol().has_tag(DUMMY_INDEX_TAG))
        }
        Vocabulary::Port => crate::functional::label_kind(view).is_some(),
    }
}

fn positive_integer(view: AtomView) -> Option<u64> {
    match view {
        AtomView::Num(_) => view
            .to_canonical_string()
            .parse::<u64>()
            .ok()
            .filter(|n| *n > 0),
        _ => None,
    }
}

fn contains_label(view: AtomView, voc: Vocabulary) -> bool {
    let mut found = false;
    view.visitor(&mut |v| {
        if found {
            return false;
        }
        if is_label(v, voc) {
            found = true;
            return false;
        }
        true
    });
    found
}

/// The labels of `view` with their counts (in order of first visit).
fn count(
    view: AtomView,
    voc: Vocabulary,
    times: u64,
    out: &mut Vec<(Atom, u64)>,
) -> Result<(), SummedLabelError> {
    if is_label(view, voc) {
        let label = view.to_owned();
        match out.iter_mut().find(|(l, _)| *l == label) {
            Some((_, n)) => *n += times,
            None => out.push((label, times)),
        }
        return Ok(());
    }
    match view {
        AtomView::Fun(f) => f.iter().try_for_each(|a| count(a, voc, times, out)),
        AtomView::Mul(m) => m.iter().try_for_each(|a| count(a, voc, times, out)),
        AtomView::Add(a) => a.iter().try_for_each(|x| count(x, voc, times, out)),
        AtomView::Pow(p) => {
            let (base, exp) = p.get_base_exp();
            match positive_integer(exp) {
                Some(n) if !contains_label(exp, voc) => count(base, voc, times * n, out),
                _ => {
                    let mut labels = Vec::new();
                    count(base, voc, 1, &mut labels)?;
                    count(exp, voc, 1, &mut labels)?;
                    match labels.iter().map(|(l, _)| l.to_canonical_string()).min() {
                        Some(label) => Err(SummedLabelError::UnderPower { label }),
                        None => Ok(()),
                    }
                }
            }
        }
        _ => Ok(()),
    }
}

/// `view` rebuilt bottom-up with every label `l` replaced by `map(l)` when it
/// gives one.
fn substitute(view: AtomView, voc: Vocabulary, map: &dyn Fn(AtomView) -> Option<Atom>) -> Atom {
    if is_label(view, voc) {
        return map(view).unwrap_or_else(|| view.to_owned());
    }
    match view {
        AtomView::Fun(fun) => {
            let mut b = FunctionBuilder::new(fun.get_symbol());
            for x in fun.iter() {
                b = b.add_arg(substitute(x, voc, map));
            }
            b.finish()
        }
        AtomView::Mul(mul) => Atom::mul_many(
            mul.iter()
                .map(|x| substitute(x, voc, map))
                .collect::<Vec<_>>()
                .iter(),
        ),
        AtomView::Add(add) => Atom::add_many(
            add.iter()
                .map(|x| substitute(x, voc, map))
                .collect::<Vec<_>>()
                .iter(),
        ),
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            substitute(b, voc, map).pow(substitute(e, voc, map))
        }
        other => other.to_owned(),
    }
}

/// The label `label` with its number (forest: the whole variable; port: the
/// last argument) replaced by `number`.
fn relabel(label: AtomView, voc: Vocabulary, number: Atom) -> Atom {
    match (voc, label) {
        (Vocabulary::Port, AtomView::Fun(f)) => {
            let args: Vec<AtomView> = f.iter().collect();
            let mut b = FunctionBuilder::new(f.get_symbol());
            for a in &args[..args.len().saturating_sub(1)] {
                b = b.add_arg(*a);
            }
            b.add_arg(number).finish()
        }
        _ => number,
    }
}

fn placeholders() -> (Symbol, Symbol) {
    (
        symbol!("feynkit_renorm::summed_labels_self"),
        symbol!("feynkit_renorm::summed_labels_other"),
    )
}

/// The number of a port label (its last argument), if an integer.
fn label_number(label: AtomView) -> Option<i64> {
    let AtomView::Fun(f) = label else { return None };
    let last = f.iter().last()?;
    match last {
        AtomView::Num(_) => last.to_canonical_string().parse::<i64>().ok(),
        _ => None,
    }
}

fn factorial(n: usize) -> u128 {
    (1..=n as u128).fold(1u128, |a, b| a.saturating_mul(b))
}

/// The canonical form of one term (a product; module documentation).
///
/// # Errors
///
/// [`SummedLabelError`] by name.
pub fn canonical_term(term: AtomView, voc: Vocabulary) -> Result<Atom, SummedLabelError> {
    Ok(match renaming(term, voc)? {
        Some((_, a)) => a,
        None => term.to_owned(),
    })
}

/// Pairs `(label, canonical label)` and the renamed term.
type Renaming = (Vec<(Atom, Atom)>, Atom);

/// The renaming of the summed labels of `term` that gives its canonical form
/// (pairs `(label, canonical label)`) and that form; `None` without summed
/// labels.
fn renaming(term: AtomView, voc: Vocabulary) -> Result<Option<Renaming>, SummedLabelError> {
    let mut counts = Vec::new();
    count(term, voc, 1, &mut counts)?;
    let mut summed: Vec<Atom> = Vec::new();
    // numbers of open port labels at or above the base: skipped by the
    // canonical numbers (open labels do not change under a renaming)
    let mut taken: Vec<i64> = Vec::new();
    // the least unpaired label by its text (not the first visited: the order of
    // a visit follows Symbolica's internal order)
    if voc == Vocabulary::Forest
        && let Some(label) = counts
            .iter()
            .filter(|(_, n)| *n < 2)
            .map(|(l, _)| l.to_canonical_string())
            .min()
    {
        return Err(SummedLabelError::Unpaired { label });
    }
    for (label, n) in &counts {
        match voc {
            Vocabulary::Port if *n < 2 => {
                if let Some(x) = label_number(label.as_view()).filter(|x| *x >= PORT_BASE) {
                    taken.push(x);
                }
            }
            _ => summed.push(label.clone()),
        }
    }
    if summed.is_empty() {
        return Ok(None);
    }
    let numbers: Vec<i64> = (PORT_BASE..)
        .filter(|x| !taken.contains(x))
        .take(summed.len())
        .collect();
    let canonical_label = |label: AtomView, k: usize| -> Atom {
        match voc {
            Vocabulary::Forest => Atom::from(AbstractIndex::Dummy(k)),
            Vocabulary::Port => relabel(label, voc, Atom::num(numbers[k])),
        }
    };
    let factors: Vec<AtomView> = match term {
        AtomView::Mul(m) => m.iter().collect(),
        other => vec![other],
    };
    let index_of = |v: AtomView| summed.iter().position(|l| l.as_view() == v);
    // the factors that hold each label
    let holds: Vec<Vec<usize>> = summed
        .iter()
        .map(|l| {
            factors
                .iter()
                .enumerate()
                .filter(|(_, f)| {
                    let mut found = false;
                    f.visitor(&mut |v| {
                        if found {
                            return false;
                        }
                        if v == l.as_view() {
                            found = true;
                        }
                        !found
                    });
                    found
                })
                .map(|(j, _)| j)
                .collect()
        })
        .collect();
    let (selfs, other) = placeholders();
    let m = summed.len();
    let mut class: Vec<usize> = vec![0; m];
    let mut classes = 1usize;
    loop {
        let signatures: Vec<(usize, Vec<String>)> = (0..m)
            .map(|i| {
                let mut ctx: Vec<String> = holds[i]
                    .iter()
                    .map(|&j| {
                        substitute(factors[j], voc, &|v| {
                            let k = index_of(v)?;
                            let number = if k == i {
                                Atom::var(selfs)
                            } else {
                                FunctionBuilder::new(other)
                                    .add_arg(Atom::num(class[k] as i64))
                                    .finish()
                            };
                            Some(relabel(v, voc, number))
                        })
                    })
                    // without its sign: a symmetry attribute may move a sign
                    // between the arguments and the number
                    .map(|f| structural(f.as_view()).1)
                    .collect();
                ctx.sort_unstable();
                (class[i], ctx)
            })
            .collect();
        let mut distinct: Vec<&(usize, Vec<String>)> = signatures.iter().collect();
        distinct.sort();
        distinct.dedup();
        let next: Vec<usize> = signatures
            .iter()
            .map(|s| distinct.binary_search(&s).unwrap_or(0))
            .collect();
        let n = distinct.len();
        class = next;
        if n == classes || n == m {
            break;
        }
        classes = n;
    }
    // the labels by class, classes in the order of their signatures
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by_key(|&i| class[i]);
    for i in order {
        match groups.last_mut() {
            Some(g) if class[g[0]] == class[i] => g.push(i),
            _ => groups.push(vec![i]),
        }
    }
    let orders = groups
        .iter()
        .fold(1u128, |a, g| a.saturating_mul(factorial(g.len())));
    if orders > MAX_TIE_ORDERS {
        return Err(SummedLabelError::TooManyTies {
            labels: m,
            orders,
            bound: MAX_TIE_ORDERS,
        });
    }
    let rename = |seq: &[usize]| -> Atom {
        // seq[k] = the label that gets number k
        let mut number = vec![0usize; m];
        for (k, &i) in seq.iter().enumerate() {
            number[i] = k;
        }
        substitute(term, voc, &|v| {
            index_of(v).map(|i| canonical_label(v, number[i]))
        })
    };
    // candidates are compared by the text of their monomial without its number
    // (a symmetry attribute of a symbol may change that number's sign), then by
    // the number; one monomial with two different numbers is a term equal to a
    // multiple of itself, i.e. zero
    let mut best: Option<((String, String), Vec<usize>, Atom)> = None;
    let mut zero = false;
    let mut seen: std::collections::HashMap<String, String> = std::collections::HashMap::new();
    let mut seq: Vec<usize> = Vec::with_capacity(m);
    let mut visit = |seq: &[usize]| {
        let a = rename(seq);
        let Some(t) = split_number(&a) else {
            // a renaming of a nonzero term never gives a zero; Symbolica would
            // have made such a term zero already
            zero = true;
            return;
        };
        if seen.entry(t.0.clone()).or_insert_with(|| t.1.clone()) != &t.1 {
            zero = true;
        }
        if best.as_ref().is_none_or(|(b, _, _)| t < *b) {
            best = Some((t, seq.to_vec(), a));
        }
    };
    each_order(&groups, 0, &mut seq, &mut visit);
    if zero {
        return Ok(Some((Vec::new(), Atom::Zero)));
    }
    Ok(best.map(|(_, seq, a)| {
        let pairs = seq
            .iter()
            .enumerate()
            .map(|(k, &i)| (summed[i].clone(), canonical_label(summed[i].as_view(), k)))
            .collect();
        (pairs, a)
    }))
}

/// The texts of the monomial of a term without its numerical factor, and of
/// that factor (with the sign of the antisymmetric heads in it), read from
/// [`structural`] texts only; `None` when the term is zero.
fn split_number(term: &Atom) -> Option<(String, String)> {
    let factors: Vec<AtomView> = match term.as_view() {
        AtomView::Mul(m) => m.iter().collect(),
        v => vec![v],
    };
    let (mut number, mut sign, mut texts) = (Vec::new(), 1i8, Vec::new());
    for f in factors {
        if matches!(f, AtomView::Num(_)) {
            number.push(f);
        } else {
            let (s, t) = structural(f);
            sign *= s;
            texts.push(t);
        }
    }
    if sign == 0 {
        return None;
    }
    texts.sort();
    let n = Atom::mul_many(number.iter().copied()) * Atom::num(i64::from(sign));
    Some((texts.join("*"), n.to_canonical_string()))
}

/// [`structural`] of an atom (for tests).
#[doc(hidden)]
#[must_use]
pub fn structural_text(atom: &Atom) -> (i8, String) {
    structural(atom.as_view())
}

/// A text of `view` that is read from the names of its symbols and numbers
/// and from its structure only, never from Symbolica's internal order (which
/// follows the order in which a process made its symbols): the factors of a
/// product and the terms of a sum sorted by their texts, the arguments of a
/// symmetric head sorted, of a cyclically symmetric head rotated to the least
/// text, of an antisymmetric head sorted with the parity of the sort as the
/// sign (zero for two equal arguments). Returns the sign (`1`, `-1`, `0` for a
/// zero) and the text without it.
fn structural(view: AtomView) -> (i8, String) {
    fn signed((s, t): (i8, String)) -> String {
        match s {
            0 => "0".into(),
            -1 => format!("-{t}"),
            _ => t,
        }
    }
    match view {
        AtomView::Num(_) => {
            let t = view.to_canonical_string();
            match t.strip_prefix('-') {
                Some(_) => (-1, (-view.to_owned()).to_canonical_string()),
                None => (1, t),
            }
        }
        AtomView::Var(_) => (1, view.to_canonical_string()),
        AtomView::Fun(f) => {
            let sym = f.get_symbol();
            let name = Atom::var(sym).to_canonical_string();
            let mut args: Vec<String> = f.iter().map(|a| signed(structural(a))).collect();
            let mut sign = 1i8;
            if sym.is_symmetric() {
                args.sort();
            } else if sym.is_antisymmetric() {
                // insertion sort, counting the transpositions
                for i in 1..args.len() {
                    let mut j = i;
                    while j > 0 && args[j - 1] > args[j] {
                        args.swap(j - 1, j);
                        sign = -sign;
                        j -= 1;
                    }
                }
                if args.windows(2).any(|w| w[0] == w[1]) {
                    return (0, "0".into());
                }
            } else if sym.is_cyclesymmetric() && !args.is_empty() {
                let best = (0..args.len())
                    .map(|r| {
                        let mut v = args.clone();
                        v.rotate_left(r);
                        v
                    })
                    .min()
                    .unwrap_or_default();
                args = best;
            }
            (sign, format!("{name}({})", args.join(",")))
        }
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            let base = structural(b);
            match positive_integer(e) {
                Some(n) => {
                    let sign = if base.0 == -1 && n % 2 == 1 {
                        -1
                    } else {
                        base.0.abs()
                    };
                    (sign, format!("({})^{n}", base.1))
                }
                None => (1, format!("({})^({})", signed(base), signed(structural(e)))),
            }
        }
        AtomView::Mul(m) => {
            // the numbers as one coefficient, its sign pulled out with the
            // signs of the factors
            let mut sign = 1i8;
            let mut number = Atom::num(1);
            let mut texts = Vec::new();
            for x in m.iter() {
                if matches!(x, AtomView::Num(_)) {
                    number *= x.to_owned();
                    continue;
                }
                let (s, t) = structural(x);
                sign *= s;
                texts.push(t);
            }
            if number.is_zero() {
                return (0, "0".into());
            }
            if number.to_canonical_string().starts_with('-') {
                number = -number;
                sign = -sign;
            }
            texts.sort();
            if number != Atom::num(1) {
                texts.insert(0, number.to_canonical_string());
            }
            (sign, texts.join("*"))
        }
        AtomView::Add(a) => {
            let mut texts: Vec<String> = a.iter().map(|x| signed(structural(x))).collect();
            texts.sort();
            (1, format!("({})", texts.join("+")))
        }
    }
}

/// Calls `visit` with every concatenation of orders of `groups[g..]` after `seq`.
fn each_order(
    groups: &[Vec<usize>],
    g: usize,
    seq: &mut Vec<usize>,
    visit: &mut dyn FnMut(&[usize]),
) {
    let Some(group) = groups.get(g) else {
        visit(seq);
        return;
    };
    let mut items = group.clone();
    permutations(&mut items, 0, &mut |perm| {
        let len = seq.len();
        seq.extend_from_slice(perm);
        each_order(groups, g + 1, seq, visit);
        seq.truncate(len);
    });
}

fn permutations(items: &mut Vec<usize>, k: usize, visit: &mut dyn FnMut(&[usize])) {
    if k + 1 >= items.len() {
        visit(items);
        return;
    }
    for j in k..items.len() {
        items.swap(k, j);
        permutations(items, k + 1, visit);
        items.swap(k, j);
    }
}

fn terms_of(e: &Atom) -> Vec<AtomView<'_>> {
    match e.as_view() {
        AtomView::Add(a) => a.iter().collect(),
        _ if e.is_zero() => Vec::new(),
        v => vec![v],
    }
}

/// The canonical form of an expression: expanded, every term in its canonical
/// form, the terms added (terms equal up to renaming merge).
///
/// # Errors
///
/// [`SummedLabelError`] of a term, by name.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::summed_labels::{canonical, Vocabulary};
/// use symbolica::atom::{Atom, AtomCore};
/// let parse = |s: &str| Atom::parse(s, "example", Default::default()).unwrap();
/// let d = |n: usize| {
///     Atom::from(spenso::structure::abstract_index::AbstractIndex::Dummy(n)).to_canonical_string()
/// };
/// let a = parse(&format!("f(x, {0})*g({0}, {1})*h({1})", d(3), d(7)));
/// let b = parse(&format!("f(x, {1})*g({1}, {0})*h({0})", d(0), d(1)));
/// let (ca, cb) = (canonical(&a, Vocabulary::Forest).unwrap(), canonical(&b, Vocabulary::Forest).unwrap());
/// assert_eq!(ca, cb);
/// // a different contraction is a different form
/// let c = parse(&format!("f(x, {0})*g({1}, {0})*h({1})", d(0), d(1)));
/// assert_ne!(canonical(&c, Vocabulary::Forest).unwrap(), ca);
/// ```
pub fn canonical(expr: &Atom, voc: Vocabulary) -> Result<Atom, SummedLabelError> {
    let e = expr.expand();
    if voc == Vocabulary::Port {
        consistent_open(&terms_of(&e))?;
    }
    let mut out = Vec::new();
    for t in terms_of(&e) {
        out.push(canonical_term(t, voc)?);
    }
    Ok(Atom::add_many(out.iter()))
}

/// Port vocabulary: every term of a sum has the same open labels (those that
/// occur once).
fn consistent_open(terms: &[AtomView]) -> Result<(), SummedLabelError> {
    let mut first: Option<Vec<String>> = None;
    for t in terms {
        let mut counts = Vec::new();
        count(*t, Vocabulary::Port, 1, &mut counts)?;
        let mut open: Vec<String> = counts
            .iter()
            .filter(|(_, n)| *n == 1)
            .map(|(l, _)| structural(l.as_view()).1)
            .collect();
        open.sort();
        match &first {
            None => first = Some(open),
            Some(f) if *f != open => {
                let label = f
                    .iter()
                    .find(|l| !open.contains(l))
                    .or_else(|| open.iter().find(|l| !f.contains(l)))
                    .cloned()
                    .unwrap_or_default();
                return Err(SummedLabelError::InconsistentOpen { label });
            }
            Some(_) => {}
        }
    }
    Ok(())
}

static MERGE_FALLBACKS: AtomicU64 = AtomicU64::new(0);

thread_local! {
    static DISABLED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Runs `f` on this thread with the form switched off in the key reader and
/// in the reducer's merge (keys read as written, terms not merged): the
/// comparison of decisions with and without the form (tests only).
#[doc(hidden)]
pub fn with_form_disabled<R>(f: impl FnOnce() -> R) -> R {
    let before = DISABLED.with(|d| d.replace(true));
    let out = f();
    DISABLED.with(|d| d.set(before));
    out
}

/// Whether [`with_form_disabled`] is active on this thread.
#[must_use]
pub fn form_disabled() -> bool {
    DISABLED.with(std::cell::Cell::get)
}

/// The reducer's merge (port vocabulary): every term in its canonical form,
/// the terms added. A term the form refuses is kept as it is (merging only
/// saves work; the reduction stays exact) and counted ([`merge_fallbacks`]);
/// a sum whose terms have different open labels is kept unmerged (and its
/// terms counted).
pub fn merge_terms(expr: &Atom) -> Atom {
    if form_disabled() {
        return expr.clone();
    }
    let e = expr.expand();
    if consistent_open(&terms_of(&e)).is_err() {
        MERGE_FALLBACKS.fetch_add(terms_of(&e).len() as u64, Relaxed);
        return e;
    }
    let out: Vec<Atom> = terms_of(&e)
        .into_iter()
        .map(|t| {
            canonical_term(t, Vocabulary::Port).unwrap_or_else(|_| {
                MERGE_FALLBACKS.fetch_add(1, Relaxed);
                t.to_owned()
            })
        })
        .collect();
    Atom::add_many(out.iter())
}

/// The terms [`merge_terms`] kept unmerged in this process.
#[must_use]
pub fn merge_fallbacks() -> u64 {
    MERGE_FALLBACKS.load(Relaxed)
}

/// The factors of a product (port vocabulary) with their summed labels
/// renamed by the canonical renaming of the product, factor by factor (the
/// group step: a product of opaque group and flavour factors).
///
/// # Errors
///
/// When the form refuses the product (above the tie bound,
/// [`SummedLabelError::TooManyTies`], or a label it cannot pair): the caller
/// refuses the object by name; the factors are never kept or dropped
/// silently.
pub fn canonical_factors(factors: &[Atom]) -> Result<Vec<Atom>, SummedLabelError> {
    let product = Atom::mul_many(factors.iter());
    let Some((pairs, _)) = renaming(product.as_view(), Vocabulary::Port)? else {
        return Ok(factors.to_vec());
    };
    let map = |v: AtomView| {
        pairs
            .iter()
            .find(|(l, _)| l.as_view() == v)
            .map(|(_, n)| n.clone())
    };
    Ok(factors
        .iter()
        .map(|f| substitute(f.as_view(), Vocabulary::Port, &map))
        .collect())
}

/// Parses a key text (default namespace [`NAMESPACE`]).
///
/// # Errors
///
/// [`SummedLabelError::Parse`].
pub fn parse(text: &str) -> Result<Atom, SummedLabelError> {
    Atom::parse(text, NAMESPACE, Default::default())
        .map_err(|e| SummedLabelError::Parse(format!("{text:.80}: {e}")))
}

/// The canonical text of a forest key text (process-independent).
///
/// # Errors
///
/// As [`canonical`]; [`SummedLabelError::Parse`].
pub fn canonical_text(text: &str) -> Result<String, SummedLabelError> {
    Ok(canonical(&parse(text)?, Vocabulary::Forest)?.to_canonical_string())
}

/// Whether two forest keys have one canonical form (equal up to renamings of
/// their summed labels, term by term). `true` means equal keys; `false` means
/// only "different texts", never different values: a difference of two keys is
/// decided as an identity by [`crate::dirac_basis::decide_key_difference`].
///
/// # Errors
///
/// As [`canonical`].
pub fn equal(a: &Atom, b: &Atom) -> Result<bool, SummedLabelError> {
    Ok(canonical(a, Vocabulary::Forest)? == canonical(b, Vocabulary::Forest)?)
}

/// [`equal`] of two key texts.
///
/// # Errors
///
/// As [`canonical_text`].
pub fn keys_equal(a: &str, b: &str) -> Result<bool, SummedLabelError> {
    equal(&parse(a)?, &parse(b)?)
}

/// The key writer: every key in the canonical form, zero keys dropped.
///
/// # Errors
///
/// As [`canonical`].
pub fn canonical_keys<K: Ord + Clone>(
    keys: &std::collections::BTreeMap<K, Atom>,
) -> Result<std::collections::BTreeMap<K, Atom>, SummedLabelError> {
    let mut out = std::collections::BTreeMap::new();
    for (k, v) in keys {
        let c = canonical(v, Vocabulary::Forest)?;
        if !c.is_zero() {
            out.insert(k.clone(), c);
        }
    }
    Ok(out)
}
