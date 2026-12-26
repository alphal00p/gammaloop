//! The exact zero decision of BMHV keys with open spinor lines: the route from
//! the engine's objects to the port's exact reduction
//! ([`feynkit_renorm::dirac_basis`], the decision for objects held as text).
//!
//! A key with an open spinor line is not reduced by the four-dimensional
//! Dirac identities in the scheme's canonical form: `eps x gamma^5` words of
//! different lengths (Levi-Civita times three gamma matrices against
//! Levi-Civita times five) can be equal values with different text, and
//! which form the algebra writes can depend on what ran before. Such a sum is
//! decided here by value: every term is read onto the reducer's input
//! [`Term`] (barred, hatted and full gamma matrices and slashes, `gamma5` and
//! the projectors on lines chained through their spinor indices; embeddings
//! `PiBar`/`PiHat`, the written atoms `pbar`/`phat`/`gbar`/`ghat`, metrics,
//! vectors and scalar products of the three spaces; the Levi-Civita tensor;
//! the scalar hatted dimension; every other scalar factor, a coupling, a
//! logarithm, a mass, the evanescent tag, kept whole as a named scalar), and
//! the sum is exactly zero when every coordinate on the basis
//! `gammabar^S gammahat^[T]` is the zero polynomial in `dh`.
//!
//! Conventions: the engine's `gammalooprs::levi_civita` has
//! `levi_civita(0, 1, 2, 3) = +1` with upper indices, the reducer's `eps` has
//! `eps^{0123} = +1`: the same tensor. Idenso's `epsilon` (normalised
//! `epsilon^{0123} = -i`) is converted by
//! [`crate::uv::blocks::convert_idenso_levi_civita`], the one place of that
//! conversion, before the terms are read. `gamma5 = i gamma^0 gamma^1 gamma^2
//! gamma^3`, `projm = (1 - gamma5)/2`, `projp = (1 + gamma5)/2` on both sides.
//!
//! What the route cannot read it REFUSES by name ([`ExactZeroRefusal`]): an
//! object with a Lorentz or spinor slot outside the vocabulary, a closed
//! spinor chain, terms with different open spinor ends, a floating-point
//! number, a full scalar dimension, a sum too large. A refusal is never a
//! zero: the caller then behaves as without the route.
//!
//! Uses: the record's cleanliness ([`remove_zero_remainders`], called where
//! the forest sets `logarithm` / `auxiliary_mass`), the comparison of records
//! ([`difference_is_zero`], the last rule of `gammaloop-compare-records`).

use std::collections::{BTreeMap, BTreeSet};

use feynkit_renorm::dirac_basis::{self, Bosonic, C, Coordinates, Dirac, Slot, Space, Term};
use idenso::{
    dirac::{AGS, BMHV},
    representations::Bispinor,
};
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::representation::{BaseRepName, Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    coefficient::CoefficientView,
    domains::rational::Rational,
};

use crate::{
    utils::GS,
    uv::{
        admission::AdmissionContext,
        blocks::{
            gbar_symbol, ghat_symbol, levi_civita_symbol, convert_idenso_levi_civita, pbar_symbol,
            phat_symbol, qbar_symbol, qhat_symbol,
        },
        evaluation::LaurentKeys,
        lorentz::LorentzCtx,
        records::ForestChecks,
    },
};

/// The largest number of terms (after expansion) the route sends to the
/// reduction; a larger sum is refused (the reducer's own step limit guards
/// each term).
pub const MAX_TERMS: usize = dirac_basis::MAX_TEXT_TERMS;

/// Why the route did not decide (never a zero).
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum ExactZeroRefusal {
    /// A factor the route does not read onto the reducer's input.
    #[error("not translated to the exact reduction: {0}")]
    Untranslatable(String),
    /// The reduction refused (size, a label used more than twice, ...).
    #[error("the exact reduction refused: {0}")]
    Reduction(String),
    /// The settings do not select the BMHV scheme.
    #[error("the exact reduction is a decision of the BMHV scheme")]
    NotBmhv,
}

fn refuse<T>(what: impl Into<String>) -> Result<T, ExactZeroRefusal> {
    Err(ExactZeroRefusal::Untranslatable(what.into()))
}

/// The spaces of the engine's Minkowski dimensions: `4` barred, the scheme's
/// hatted dimension `dh` hatted, GammaLoop's `d` full.
#[derive(Debug, Clone, Copy)]
pub struct Vocabulary {
    hat: Symbol,
}

impl Vocabulary {
    /// The vocabulary of a scheme whose hatted dimension is `hat`.
    pub fn new(hat: Symbol) -> Self {
        Self { hat }
    }

    fn space(&self, dimension: AtomView<'_>) -> Result<Space, ExactZeroRefusal> {
        match dimension {
            AtomView::Num(_) if dimension == Atom::num(4).as_view() => Ok(Space::Bar),
            AtomView::Var(v) if v.get_symbol() == self.hat => Ok(Space::Hat),
            AtomView::Var(v) if v.get_symbol() == GS.dim => Ok(Space::Full),
            other => refuse(format!("a Minkowski dimension {other}")),
        }
    }
}

/// A Minkowski slot `mink(D, label)` as `(space, Some(label))`, a compact
/// slot `mink(D)` as `(space, None)`.
fn mink_slot(
    vocabulary: &Vocabulary,
    view: AtomView<'_>,
) -> Result<Option<(Space, Option<String>)>, ExactZeroRefusal> {
    let AtomView::Fun(f) = view else {
        return Ok(None);
    };
    if f.get_symbol() != Minkowski::selfless_symbol() {
        return Ok(None);
    }
    let space = vocabulary.space(f.get(0))?;
    Ok(Some((
        space,
        (f.get_nargs() >= 2).then(|| f.get(1).to_canonical_string()),
    )))
}

/// The head of the spinor representation `bis`.
fn bispinor_symbol() -> Symbol {
    let representation = (Bispinor {}).to_symbolic([Atom::Zero]);
    match representation.as_view() {
        AtomView::Fun(f) => f.get_symbol(),
        _ => unreachable!("a representation is a function"),
    }
}

/// A spinor slot `bis(4, label)` as its label.
fn spinor_label(view: AtomView<'_>) -> Option<String> {
    match view {
        AtomView::Fun(f) if f.get_symbol() == bispinor_symbol() && f.get_nargs() == 2 => {
            Some(f.get(1).to_canonical_string())
        }
        _ => None,
    }
}

/// Whether `view` holds a Minkowski or spinor slot anywhere.
fn holds_slot(view: AtomView<'_>) -> bool {
    let (minkowski, bispinor) = (Minkowski::selfless_symbol(), bispinor_symbol());
    let mut found = false;
    view.visitor(&mut |part| {
        if let AtomView::Fun(f) = part
            && (f.get_symbol() == minkowski || f.get_symbol() == bispinor)
        {
            found = true;
        }
        !found
    });
    found
}

/// A vector `v(args.., mink(D, ..))` (a rank-one tensor head): its name
/// (head and leading arguments) and its last slot.
fn vector(
    vocabulary: &Vocabulary,
    view: AtomView<'_>,
) -> Result<Option<(String, Space, Option<String>)>, ExactZeroRefusal> {
    let AtomView::Fun(f) = view else {
        return Ok(None);
    };
    if !f.get_symbol().has_tag(&SPENSO_TAG.rank1) || f.get_nargs() == 0 {
        return Ok(None);
    }
    let n = f.get_nargs();
    let Some((space, label)) = mink_slot(vocabulary, f.get(n - 1))? else {
        return Ok(None);
    };
    let leading: Vec<String> = f
        .iter()
        .take(n - 1)
        .map(|a| a.to_canonical_string())
        .collect();
    if leading
        .iter()
        .any(|a| a.contains("mink(") || a.contains("bis("))
    {
        return refuse(format!(
            "a vector with a slot among its leading arguments: {view}"
        ));
    }
    Ok(Some((
        format!(
            "{}({})",
            f.get_symbol().get_stripped_name(),
            leading.join(",")
        ),
        space,
        label,
    )))
}

fn number(view: AtomView<'_>) -> Result<Option<C>, ExactZeroRefusal> {
    let AtomView::Num(n) = view else {
        return Ok(None);
    };
    match n.get_coeff_view() {
        CoefficientView::Natural(a, b, c, d) => Ok(Some(C {
            re: Rational::from((a, b)),
            im: Rational::from((c, d)),
        })),
        CoefficientView::Large(re, im) => Ok(Some(C {
            re: re.to_rat(),
            im: im.to_rat(),
        })),
        _ => refuse(format!("a number that is not a complex rational: {view}")),
    }
}

/// One term read: the reducer's term and the end labels of its open lines.
struct Read {
    term: Term,
    ends: Vec<(String, String)>,
}

/// Reads one expanded term (a product of factors) onto the reducer's input.
fn read_term(vocabulary: &Vocabulary, view: AtomView<'_>) -> Result<Read, ExactZeroRefusal> {
    let mut coef = C::int(1);
    let mut bosonic: Vec<Bosonic> = Vec::new();
    let mut links: Vec<(Vec<Dirac>, String, String)> = Vec::new();
    let mut fresh = 0usize;
    let mut factors: Vec<(AtomView<'_>, u32)> = match view {
        AtomView::Mul(m) => m.iter().map(|f| (f, 1)).collect(),
        other => vec![(other, 1)],
    };
    let levi_civita = levi_civita_symbol();
    let mut k = 0;
    while k < factors.len() {
        let (factor, times) = factors[k];
        k += 1;
        if let Some(c) = number(factor)? {
            for _ in 0..times {
                coef = coef.mul(&c);
            }
            continue;
        }
        if !holds_slot(factor) {
            match factor {
                AtomView::Var(v) if v.get_symbol() == vocabulary.hat => {
                    bosonic.extend(std::iter::repeat_n(Bosonic::Dh, times as usize));
                }
                AtomView::Var(v) if v.get_symbol() == GS.dim => {
                    return refuse("the full dimension d as a scalar");
                }
                AtomView::Pow(p) => {
                    let (base, exponent) = p.get_base_exp();
                    let integer = number(exponent)
                        .ok()
                        .flatten()
                        .filter(|c| c.im.is_zero() && c.re.is_integer() && !c.re.is_negative())
                        .and_then(|c| c.re.numerator().to_string().parse::<u32>().ok());
                    match (base, integer) {
                        (AtomView::Var(v), Some(n)) if v.get_symbol() == vocabulary.hat => {
                            bosonic.extend(std::iter::repeat_n(Bosonic::Dh, (n * times) as usize));
                        }
                        (AtomView::Var(v), _) if v.get_symbol() == GS.dim => {
                            return refuse("a power of the full dimension d");
                        }
                        _ if factor.contains_symbol(vocabulary.hat)
                            || factor.contains_symbol(GS.dim) =>
                        {
                            return refuse(format!("a scalar dimension inside {factor}"));
                        }
                        _ => {
                            for _ in 0..times {
                                bosonic.push(Bosonic::Opaque(factor.to_canonical_string()));
                            }
                        }
                    }
                }
                _ if factor.contains_symbol(vocabulary.hat) || factor.contains_symbol(GS.dim) => {
                    return refuse(format!("a scalar dimension inside {factor}"));
                }
                _ => {
                    for _ in 0..times {
                        bosonic.push(Bosonic::Opaque(factor.to_canonical_string()));
                    }
                }
            }
            continue;
        }
        // a tensor object
        if let AtomView::Pow(p) = factor {
            let (base, exponent) = p.get_base_exp();
            let n = number(exponent)
                .ok()
                .flatten()
                .filter(|c| c.im.is_zero() && c.re.is_integer() && !c.re.is_negative())
                .and_then(|c| c.re.numerator().to_string().parse::<u32>().ok());
            match (base, n) {
                (AtomView::Fun(f), Some(n)) if f.get_symbol() == SPENSO_TAG.dot => {
                    factors.push((base, n * times));
                    continue;
                }
                _ => return refuse(format!("a power of a tensor object: {factor}")),
            }
        }
        let AtomView::Fun(f) = factor else {
            return refuse(format!("a tensor factor that is not a function: {factor}"));
        };
        let head = f.get_symbol();
        let args: Vec<AtomView<'_>> = f.iter().collect();
        let repeat =
            |b: Bosonic, out: &mut Vec<Bosonic>| out.extend(std::iter::repeat_n(b, times as usize));
        if head == SPENSO_TAG.chain {
            // the engine's internal form: chain(bis(start), bis(end), factors with the
            // placeholder slots (in, out)), one link from start to end
            if times != 1 || args.len() < 2 {
                return refuse(format!("a Dirac chain {factor}"));
            }
            let (Some(a), Some(b)) = (spinor_label(args[0]), spinor_label(args[1])) else {
                return refuse(format!("the end slots of the chain {factor}"));
            };
            let placeholder =
                |v: AtomView<'_>, s: Symbol| matches!(v, AtomView::Var(x) if x.get_symbol() == s);
            let mut word = Vec::with_capacity(args.len() - 2);
            for link in &args[2..] {
                let AtomView::Fun(g) = link else {
                    return refuse(format!("a factor {link} of a Dirac chain"));
                };
                let gargs: Vec<AtomView<'_>> = g.iter().collect();
                let gh = g.get_symbol();
                let ends_ok = gargs.len() >= 2
                    && placeholder(gargs[0], SPENSO_TAG.chain_in)
                    && placeholder(gargs[1], SPENSO_TAG.chain_out);
                if !ends_ok {
                    return refuse(format!(
                        "a factor {link} of a Dirac chain without the slots (in, out)"
                    ));
                }
                if gh == AGS.gamma && gargs.len() == 3 {
                    if let Some((space, Some(label))) = mink_slot(vocabulary, gargs[2])? {
                        word.push(Dirac::Gamma(space, Slot::Index(label)));
                    } else if let Some((name, space, None)) = vector(vocabulary, gargs[2])? {
                        word.push(Dirac::Gamma(space, Slot::Mom(name)));
                    } else {
                        return refuse(format!("the Lorentz slot of {link}"));
                    }
                } else if gh == AGS.gamma5 && gargs.len() == 2 {
                    word.push(Dirac::Gamma5);
                } else if gh == AGS.projm && gargs.len() == 2 {
                    word.push(Dirac::PL);
                } else if gh == AGS.projp && gargs.len() == 2 {
                    word.push(Dirac::PR);
                } else {
                    return refuse(format!("a factor {link} of a Dirac chain"));
                }
            }
            links.push((word, a, b));
            continue;
        }
        if head == AGS.gamma || head == AGS.gamma5 || head == AGS.projm || head == AGS.projp {
            if times != 1 {
                return refuse(format!("a power of a Dirac matrix: {factor}"));
            }
            let (row, column, dirac) = if head == AGS.gamma {
                if args.len() != 3 {
                    return refuse(format!("a gamma matrix with {} arguments", args.len()));
                }
                let slot = if let Some((space, label)) = mink_slot(vocabulary, args[2])? {
                    let Some(label) = label else {
                        return refuse(format!("a gamma matrix with a compact slot: {factor}"));
                    };
                    Dirac::Gamma(space, Slot::Index(label))
                } else if let Some((name, space, None)) = vector(vocabulary, args[2])? {
                    Dirac::Gamma(space, Slot::Mom(name))
                } else {
                    return refuse(format!("the Lorentz slot of {factor}"));
                };
                (args[0], args[1], slot)
            } else {
                if args.len() != 2 {
                    return refuse(format!("{factor}: not two spinor slots"));
                }
                let d = if head == AGS.gamma5 {
                    Dirac::Gamma5
                } else if head == AGS.projm {
                    Dirac::PL
                } else {
                    Dirac::PR
                };
                (args[0], args[1], d)
            };
            let (Some(a), Some(b)) = (spinor_label(row), spinor_label(column)) else {
                return refuse(format!("the spinor slots of {factor}"));
            };
            links.push((vec![dirac], a, b));
            continue;
        }
        if head == ETS.metric && args.len() == 2 {
            if let (Some(a), Some(b)) = (spinor_label(args[0]), spinor_label(args[1])) {
                if times != 1 {
                    return refuse(format!("a power of a spinor identity: {factor}"));
                }
                links.push((Vec::new(), a, b));
                continue;
            }
            match (
                mink_slot(vocabulary, args[0])?,
                mink_slot(vocabulary, args[1])?,
            ) {
                (Some((s1, Some(a))), Some((s2, Some(b)))) if s1 == s2 => {
                    repeat(Bosonic::Metric(s1, a, b), &mut bosonic);
                    continue;
                }
                _ => {
                    return refuse(format!(
                        "a metric between slots of different spaces: {factor}"
                    ));
                }
            }
        }
        if (head == BMHV.bar || head == BMHV.hat) && args.len() == 2 {
            let space = if head == BMHV.bar {
                Space::Bar
            } else {
                Space::Hat
            };
            match (
                mink_slot(vocabulary, args[0])?,
                mink_slot(vocabulary, args[1])?,
            ) {
                (Some((_, Some(a))), Some((_, Some(b)))) => {
                    repeat(Bosonic::Metric(space, a, b), &mut bosonic);
                    continue;
                }
                _ => return refuse(format!("an embedding without two labelled slots: {factor}")),
            }
        }
        if (head == gbar_symbol() || head == ghat_symbol()) && args.len() == 2 {
            let space = if head == gbar_symbol() {
                Space::Bar
            } else {
                Space::Hat
            };
            match (
                mink_slot(vocabulary, args[0])?,
                mink_slot(vocabulary, args[1])?,
            ) {
                (Some((_, Some(a))), Some((_, Some(b)))) => {
                    repeat(Bosonic::Metric(space, a, b), &mut bosonic);
                    continue;
                }
                _ => {
                    return refuse(format!(
                        "a written metric without two labelled slots: {factor}"
                    ));
                }
            }
        }
        // `pbar`/`phat` (an external momentum `P(i)`) and, in element values,
        // `qbar`/`qhat` (an edge momentum `Q(e)`): the barred or hatted part
        // with an open full index (key form `bmhv_blocks/2`)
        let written_momentum = if head == pbar_symbol() || head == phat_symbol() {
            Some(GS.external_mom)
        } else if head == qbar_symbol() || head == qhat_symbol() {
            Some(GS.emr_mom)
        } else {
            None
        };
        if let Some(momentum) = written_momentum
            && args.len() == 2
        {
            let space = if head == pbar_symbol() || head == qbar_symbol() {
                Space::Bar
            } else {
                Space::Hat
            };
            let Some((_, Some(label))) = mink_slot(vocabulary, args[1])? else {
                return refuse(format!(
                    "a written momentum without a labelled slot: {factor}"
                ));
            };
            if holds_slot(args[0]) {
                return refuse(format!("the momentum number of {factor}"));
            }
            let name = format!(
                "{}({})",
                momentum.get_stripped_name(),
                args[0].to_canonical_string()
            );
            repeat(Bosonic::Mom(space, name, label), &mut bosonic);
            continue;
        }
        if head == levi_civita {
            if args.len() != 4 {
                return refuse(format!("a Levi-Civita tensor with {} slots", args.len()));
            }
            let mut labels: Vec<String> = Vec::with_capacity(4);
            let mut vectors: Vec<Bosonic> = Vec::new();
            for a in &args {
                if let Some((space, label)) = mink_slot(vocabulary, *a)? {
                    if space == Space::Hat {
                        return refuse(format!(
                            "a hatted slot of the Levi-Civita tensor: {factor}"
                        ));
                    }
                    let Some(label) = label else {
                        return refuse(format!(
                            "a compact slot of the Levi-Civita tensor: {factor}"
                        ));
                    };
                    labels.push(label);
                } else if let Some((name, space, None)) = vector(vocabulary, *a)? {
                    if space == Space::Hat {
                        return refuse(format!(
                            "a hatted vector in the Levi-Civita tensor: {factor}"
                        ));
                    }
                    // the barred tensor projects the vector onto its barred part
                    let label = format!("\u{1}eps{fresh}");
                    fresh += 1;
                    vectors.push(Bosonic::Mom(Space::Bar, name, label.clone()));
                    labels.push(label);
                } else {
                    return refuse(format!("a slot of the Levi-Civita tensor: {a}"));
                }
            }
            if times != 1 {
                return refuse(format!("a power of a Levi-Civita tensor: {factor}"));
            }
            bosonic.push(Bosonic::Eps([
                labels[0].clone(),
                labels[1].clone(),
                labels[2].clone(),
                labels[3].clone(),
            ]));
            bosonic.extend(vectors);
            continue;
        }
        if head == SPENSO_TAG.dot && args.len() == 2 {
            match (vector(vocabulary, args[0])?, vector(vocabulary, args[1])?) {
                (Some((a, s1, None)), Some((b, s2, None))) if s1 == s2 => {
                    repeat(Bosonic::Dot(s1, a, b), &mut bosonic);
                    continue;
                }
                _ => {
                    return refuse(format!(
                        "a scalar product of vectors of different spaces: {factor}"
                    ));
                }
            }
        }
        if let Some((name, space, label)) = vector(vocabulary, factor)? {
            let Some(label) = label else {
                return refuse(format!(
                    "a compact vector outside a scalar product or a slash: {factor}"
                ));
            };
            repeat(Bosonic::Mom(space, name, label), &mut bosonic);
            continue;
        }
        return refuse(format!(
            "an object with a Lorentz or spinor slot: {}",
            head.get_name()
        ));
    }
    let (lines, ends) = chains(&links)?;
    Ok(Read {
        term: Term {
            coef,
            lines,
            bosonic,
        },
        ends,
    })
}

/// The spinor links chained into open lines, ordered by their end labels; a
/// closed chain or a label that starts or ends two links is refused.
#[allow(clippy::type_complexity)]
fn chains(
    links: &[(Vec<Dirac>, String, String)],
) -> Result<(Vec<Vec<Dirac>>, Vec<(String, String)>), ExactZeroRefusal> {
    let mut by_start: BTreeMap<&String, usize> = BTreeMap::new();
    let mut ends: BTreeSet<&String> = BTreeSet::new();
    for (i, (_, a, b)) in links.iter().enumerate() {
        if by_start.insert(a, i).is_some() {
            return refuse(format!("the spinor index {a} starts two links"));
        }
        if !ends.insert(b) {
            return refuse(format!("the spinor index {b} ends two links"));
        }
    }
    let mut used = vec![false; links.len()];
    let mut open: Vec<(String, String, Vec<Dirac>)> = Vec::new();
    for (i, (_, a, _)) in links.iter().enumerate() {
        if ends.contains(a) {
            continue;
        }
        let mut word = Vec::new();
        let mut j = i;
        loop {
            used[j] = true;
            let (d, _, b) = &links[j];
            word.extend(d.iter().cloned());
            match by_start.get(b) {
                Some(&n) => j = n,
                None => {
                    open.push((a.clone(), b.clone(), word));
                    break;
                }
            }
        }
    }
    if used.iter().any(|u| !u) {
        return refuse("a closed spinor chain (a trace)");
    }
    open.sort_by(|x, y| (&x.0, &x.1).cmp(&(&y.0, &y.1)));
    let ends = open
        .iter()
        .map(|(a, b, _)| (a.clone(), b.clone()))
        .collect();
    Ok((open.into_iter().map(|(_, _, w)| w).collect(), ends))
}

/// The reducer's input of a sum (the Levi-Civita tensor of Idenso converted
/// first, then expanded): one [`Term`] per term; the open spinor ends must be
/// equal in every term.
///
/// # Errors
///
/// [`ExactZeroRefusal::Untranslatable`] for anything the route does not read.
pub fn reducer_terms(vocabulary: &Vocabulary, value: &Atom) -> Result<Vec<Term>, ExactZeroRefusal> {
    let expanded = convert_idenso_levi_civita(value).expand();
    let views: Vec<AtomView<'_>> = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        _ if expanded.is_zero() => Vec::new(),
        other => vec![other],
    };
    if views.len() > MAX_TERMS {
        return Err(ExactZeroRefusal::Reduction(format!(
            "{} terms > {MAX_TERMS}",
            views.len()
        )));
    }
    let mut ends: Option<Vec<(String, String)>> = None;
    let mut out = Vec::with_capacity(views.len());
    for view in views {
        let read = read_term(vocabulary, view)?;
        match &ends {
            None => ends = Some(read.ends.clone()),
            Some(e) if *e != read.ends => {
                return refuse(format!(
                    "terms of one sum with different open spinor ends: {e:?} and {:?}",
                    read.ends
                ));
            }
            Some(_) => {}
        }
        out.push(read.term);
    }
    Ok(out)
}

/// The exact coordinates of `value` on the basis `gammabar^S gammahat^[T]`
/// (full bosonic objects not linked to a spinor line kept whole).
///
/// # Errors
///
/// A refusal of the route or of the reduction (never a zero).
pub fn coordinates(vocabulary: &Vocabulary, value: &Atom) -> Result<Coordinates, ExactZeroRefusal> {
    let terms = reducer_terms(vocabulary, value)?;
    dirac_basis::reduce(&terms, false).map_err(|e| ExactZeroRefusal::Reduction(e.to_string()))
}

/// Whether `value` is exactly zero (every coordinate the zero polynomial).
///
/// # Errors
///
/// A refusal of the route or of the reduction (never a zero).
pub fn is_exactly_zero(vocabulary: &Vocabulary, value: &Atom) -> Result<bool, ExactZeroRefusal> {
    Ok(coordinates(vocabulary, value)?.is_zero())
}

/// The vocabulary of the scheme `settings` selects with `model`.
///
/// # Errors
///
/// [`ExactZeroRefusal::NotBmhv`] when `settings` do not select the BMHV
/// scheme; the scheme's own errors (symbols missing) as a refusal.
pub fn vocabulary_of(
    settings: &crate::uv::UVgenerationSettings,
    model: &crate::model::Model,
) -> Result<Vocabulary, ExactZeroRefusal> {
    let ctx = LorentzCtx::new(settings, model)
        .map_err(|e| ExactZeroRefusal::Untranslatable(format!("the scheme: {e}")))?;
    ctx.hatted_dimension()
        .map(Vocabulary::new)
        .ok_or(ExactZeroRefusal::NotBmhv)
}

/// Whether the difference of two keys of the engine's key form is exactly zero
/// (the last rule of the comparison of records).
///
/// # Errors
///
/// A refusal (never a zero).
pub fn difference_is_zero(
    settings: &crate::uv::UVgenerationSettings,
    model: &crate::model::Model,
    difference: &Atom,
) -> Result<bool, ExactZeroRefusal> {
    is_exactly_zero(&vocabulary_of(settings, model)?, difference)
}

/// [`remove_zero_remainders`] for a caller outside the forest (keys of a
/// record, e.g. `gammaloop-compare-records --decide-flagged-records`): the
/// scheme `settings` select with `model`; `admission` the record's admission
/// context (`AdmissionContext::replay_record`; `None`: nothing admitted).
///
/// # Errors
///
/// [`ExactZeroRefusal::NotBmhv`], or the scheme's own errors as a refusal.
pub fn remove_zero_remainders_in(
    settings: &crate::uv::UVgenerationSettings,
    model: &crate::model::Model,
    keys: &LaurentKeys,
    admission: Option<AdmissionContext>,
) -> Result<(LaurentKeys, ExactZeroReport), ExactZeroRefusal> {
    let ctx = LorentzCtx::new(settings, model)
        .map_err(|e| ExactZeroRefusal::Untranslatable(format!("the scheme: {e}")))?;
    if !ctx.is_bmhv() {
        return Err(ExactZeroRefusal::NotBmhv);
    }
    Ok(remove_zero_remainders(&ctx, keys, admission))
}

/// THE record-level checks of the engine ([`crate::uv::records::checks_on_canonical_keys`], the rule the forest
/// evaluation applies to a record's keys, `evaluation.rs` at the checks of the keys and again after the exact
/// reduction) for a caller outside the forest (the contraction tool's erased copy of a direct record): the scheme
/// `settings` select with `model`. Beside the flags, the number of keys whose canonical form could not be computed (the
/// engine's `canonical_fallbacks`: their flags are those of the keys as written). No rule of its own: the context and
/// the function are the engine's; `admission` is the record's admission context (`AdmissionContext::replay_record`;
/// `None`: nothing admitted).
///
/// # Errors
///
/// The scheme's own errors (symbols missing, a colour group the model does not declare) as a refusal.
pub fn record_checks_in(
    settings: &crate::uv::UVgenerationSettings,
    model: &crate::model::Model,
    keys: &LaurentKeys,
    admission: Option<AdmissionContext>,
) -> Result<(ForestChecks, usize), ExactZeroRefusal> {
    let ctx = LorentzCtx::new(settings, model)
        .map_err(|e| ExactZeroRefusal::Untranslatable(format!("the scheme: {e}")))?;
    let mut fallbacks = 0;
    let (checks, _) = crate::uv::records::checks_on_canonical_keys(&ctx, keys, admission, &mut fallbacks);
    Ok((checks, fallbacks))
}

/// The display form of a record's keys (`value_symbolic_colour`, the keys before the numeric step of the colour group)
/// without the groups of the non-local factors `groups` (per key), in the mass state `state`: the engine's
/// [`without_removed_groups_at`] for a caller outside the forest (the display form of an erased copy loses the same
/// groups, as the engine's display keys lose the groups its exact reduction removed). `admission`: the record's or
/// element's admission context (the engine's).
pub fn display_keys_without_groups(
    keys: &LaurentKeys,
    groups: &BTreeMap<(u32, u32), BTreeSet<String>>,
    state: MassState,
    admission: Option<AdmissionContext>,
) -> LaurentKeys {
    without_removed_groups_at(keys, groups, state, admission)
}

/// The mass state a value is read in: after the identification `mUVexp -> mUV`
/// (the records' keys), or before it (a coloured element's value as the forest
/// built it). C1's flags differ by one rule: before the identification the
/// expansion and vacuum masses are the IR rearrangement's expected monomials,
/// not a flag.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum MassState {
    /// After the identification `mUVexp -> mUV`.
    #[default]
    Identified,
    /// Before the identification.
    BeforeIdentification,
}

impl MassState {
    /// The state's name in a record.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Identified => "identified",
            Self::BeforeIdentification => "before_mass_identification",
        }
    }

    /// C1's flags of `keys` in this state (with the key `(0, 0)` when
    /// `constant`), a constant admitted only under `admission`: THE one rule
    /// of both states.
    pub fn checks(self, keys: &LaurentKeys, constant: bool, admission: Option<AdmissionContext>) -> ForestChecks {
        let mut checks = ForestChecks::of_keys_in(keys, constant, admission);
        if self == Self::BeforeIdentification {
            checks.auxiliary_mass = false;
        }
        checks
    }
}

/// A flagged group of the direct method's projected constant, retained: its
/// coordinate, its mass state, its non-local factor, the text of its terms, and
/// what the exact reduction said of it (information only: it decides nothing).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RetainedGroup {
    /// The key `(r, k)` (`(0, 0)`).
    pub key: (u32, u32),
    /// The mass state of the value the group was read in.
    pub mass_state: MassState,
    /// The group's non-local factor (canonical text).
    pub factor: String,
    /// The group's terms (canonical text of their sum).
    pub terms: String,
    /// The reader's outcome: `zero`, `not_zero`, or `refused: <reason>`.
    pub reader_outcome: String,
}

/// What a run's direct constants were: constants with no flagged group, with flagged groups the
/// reader found all zero (retained still), with a group the reader did not find zero or refused.
pub fn constant_status(retained: &[RetainedGroup]) -> &'static str {
    // "resolved" means the two-decider resolution only: the engine's single
    // reader resolves nothing, so a retained constant group leaves the constant
    // unresolved whatever the reader said (its outcome stays in the group as
    // information)
    if retained.iter().any(|group| group.key == (0, 0)) {
        "unresolved"
    } else {
        "no_flagged_group"
    }
}

/// What [`remove_zero_remainders`] did to the pole keys of one record.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ExactZeroReport {
    /// Per key `(r, k)`: the number of terms removed because their group
    /// (terms with one non-local factor) is exactly zero.
    pub removed: BTreeMap<(u32, u32), usize>,
    /// Per key `(r, k)`: the groups the route refused (the reason), kept and
    /// flagged as without the route.
    pub refused: BTreeMap<(u32, u32), Vec<String>>,
    /// Per key `(r, k)`: the non-local factors (canonical text) of the groups
    /// removed, so that the same groups leave the keys' display form
    /// ([`without_removed_groups`]).
    pub removed_groups: BTreeMap<(u32, u32), BTreeSet<String>>,
    /// The flagged groups of the direct method's projected constant `(0, 0)`,
    /// every one RETAINED in the key (nothing is removed at the constant on the
    /// exact reduction alone; the deletion comes back only through the
    /// two-decider gate), each with the reader's outcome as information; empty
    /// for the tagged method.
    pub retained: Vec<RetainedGroup>,
    /// Groups tested.
    pub groups_tested: usize,
    /// Wall time in seconds.
    pub seconds: f64,
}

impl ExactZeroReport {
    /// Nothing was tested.
    pub fn is_empty(&self) -> bool {
        self.groups_tested == 0
            && self.removed.is_empty()
            && self.refused.is_empty()
            && self.retained.is_empty()
    }
}

/// The non-local factor of a term of the key `key`: the product of its factors
/// that raise a flag of C1 ([`ForestChecks`]) alone (a power of a logarithm, an
/// auxiliary mass, a constant not admitted at `key` under `admission`); `None`
/// for a term that raises none. Each is probed AT `key`: an admitted constant
/// is no group factor at its own key, a non-admitted one is.
pub(super) fn non_local_factor(
    term: AtomView<'_>,
    state: MassState,
    admission: Option<AdmissionContext>,
    key: (u32, u32),
) -> Option<Atom> {
    let flagged = |v: AtomView<'_>| {
        !state
            .checks(&BTreeMap::from([(key, v.to_owned())]), true, admission)
            .is_clean()
    };
    if !flagged(term) {
        return None;
    }
    let factors: Vec<AtomView<'_>> = match term {
        AtomView::Mul(m) => m.iter().collect(),
        other => vec![other],
    };
    let flagged_factors: Vec<AtomView<'_>> = factors.into_iter().filter(|f| flagged(*f)).collect();
    Some(Atom::mul_many(&flagged_factors))
}

/// The pole keys `(r, k >= 1)` of `keys` with every group of flagged terms that
/// is exactly zero removed: in a key that raises a check flag, the terms that
/// raise one are grouped by their non-local factor ([`non_local_factor`]: the
/// logarithms, the auxiliary mass) and each group's sum is decided by the exact
/// reduction ([`is_exactly_zero`]); a zero group is removed and counted, a
/// group that is not zero or that the route refuses is kept (the record is
/// flagged as without the route). A key that raises no flag is not read.
/// Conventional scheme: `keys` unchanged. The direct method reads its projected
/// constant `(0, 0)` too, but NOTHING is removed there: every flagged group of
/// the constant is retained in the key (so the key keeps its locality flag) and
/// listed in `retained` with the reader's outcome as information.
pub(crate) fn remove_zero_remainders(
    lorentz: &LorentzCtx,
    keys: &LaurentKeys,
    admission: Option<AdmissionContext>,
) -> (LaurentKeys, ExactZeroReport) {
    remove_zero_remainders_at(lorentz, keys, MassState::Identified, admission)
}

/// [`remove_zero_remainders`] on keys of the mass state `state` (C1's flags of
/// that state, [`MassState::checks`]; every retained group labelled with it),
/// a constant admitted only under `admission`.
pub(crate) fn remove_zero_remainders_at(
    lorentz: &LorentzCtx,
    keys: &LaurentKeys,
    state: MassState,
    admission: Option<AdmissionContext>,
) -> (LaurentKeys, ExactZeroReport) {
    let started = std::time::Instant::now();
    let mut report = ExactZeroReport::default();
    let Some(hat) = lorentz.hatted_dimension() else {
        return (keys.clone(), report);
    };
    let vocabulary = Vocabulary::new(hat);
    // the direct method decides its projected constant `(0, 0)` too
    let constant = lorentz.is_direct();
    let mut out = LaurentKeys::new();
    for (key, value) in keys {
        let read = key.1 >= 1 || (constant && *key == (0, 0));
        if !read
            || state
                .checks(&BTreeMap::from([(*key, value.clone())]), constant, admission)
                .is_clean()
        {
            out.insert(*key, value.clone());
            continue;
        }
        let expanded = value.expand();
        let terms: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect(),
            other => vec![other],
        };
        let mut kept: Vec<AtomView<'_>> = Vec::new();
        let mut groups: BTreeMap<String, Vec<AtomView<'_>>> = BTreeMap::new();
        for term in terms {
            match non_local_factor(term, state, admission, *key) {
                Some(factor) => groups
                    .entry(factor.to_canonical_string())
                    .or_default()
                    .push(term),
                None => kept.push(term),
            }
        }
        for (factor, group) in groups {
            report.groups_tested += 1;
            let sum = Atom::add_many(&group);
            let outcome = is_exactly_zero(&vocabulary, &sum);
            // the direct constant: retained whatever the reader says; its outcome is recorded as
            // information
            if constant && *key == (0, 0) {
                report.retained.push(RetainedGroup {
                    key: *key,
                    mass_state: state,
                    factor,
                    terms: sum.to_canonical_string(),
                    reader_outcome: match &outcome {
                        Ok(true) => "zero".to_owned(),
                        Ok(false) => "not_zero".to_owned(),
                        Err(refusal) => format!("refused: {refusal}"),
                    },
                });
                kept.extend(group);
                continue;
            }
            match outcome {
                Ok(true) => {
                    *report.removed.entry(*key).or_default() += group.len();
                    report
                        .removed_groups
                        .entry(*key)
                        .or_default()
                        .insert(factor);
                }
                Ok(false) => kept.extend(group),
                Err(refusal) => {
                    report
                        .refused
                        .entry(*key)
                        .or_default()
                        .push(refusal.to_string());
                    kept.extend(group);
                }
            }
        }
        let value = Atom::add_many(&kept);
        if !value.is_zero() {
            out.insert(*key, value);
        }
    }
    report.seconds = started.elapsed().as_secs_f64();
    (out, report)
}

/// `keys` without the groups that [`remove_zero_remainders`] removed from
/// the same record's canonical keys (`removed_groups`: per key, the
/// non-local factors of the zero groups): the display form of the keys
/// (`value_symbolic_colour`, the keys before the numeric step of the colour
/// group) loses the same terms. The numeric step changes no non-local factor
/// (it writes colour invariants as numbers), so a group of the display form
/// maps onto the group of the canonical keys with the same factor, whose sum
/// is exactly zero; its terms are dropped as a whole. A key whose groups are
/// all removed and that holds nothing else is dropped.
pub(crate) fn without_removed_groups(
    keys: &LaurentKeys,
    removed_groups: &BTreeMap<(u32, u32), BTreeSet<String>>,
    admission: Option<AdmissionContext>,
) -> LaurentKeys {
    without_removed_groups_at(keys, removed_groups, MassState::Identified, admission)
}

/// [`without_removed_groups`] on keys of the mass state `state` (the groups
/// [`remove_zero_remainders_at`] removed in that state, under the same
/// `admission`).
pub(crate) fn without_removed_groups_at(
    keys: &LaurentKeys,
    removed_groups: &BTreeMap<(u32, u32), BTreeSet<String>>,
    state: MassState,
    admission: Option<AdmissionContext>,
) -> LaurentKeys {
    let mut out = LaurentKeys::new();
    for (key, value) in keys {
        let Some(factors) = removed_groups.get(key) else {
            out.insert(*key, value.clone());
            continue;
        };
        let expanded = value.expand();
        let terms: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect(),
            other => vec![other],
        };
        let kept: Vec<AtomView<'_>> = terms
            .into_iter()
            .filter(|term| {
                non_local_factor(*term, state, admission, *key)
                    .is_none_or(|factor| !factors.contains(&factor.to_canonical_string()))
            })
            .collect();
        let value = Atom::add_many(&kept);
        if !value.is_zero() {
            out.insert(*key, value);
        }
    }
    out
}
