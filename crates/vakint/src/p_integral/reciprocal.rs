//! Reciprocal line squares in a scalar p-integral numerator, absorbed into
//! the line powers term by term before any key is collected.
//!
//! Convention (`docs/p_integrals.md`, section 1): a line of momentum `q` and
//! power `a` is the Minkowski propagator `1/(q^2)^a = 1/dot(q,q)^a`, and a
//! negative power is the numerator factor `dot(q,q)^(-a)` with no sign
//! ([`super::parts`] forms exactly that factor for a negative power). So for
//! any numerator `N` free of the line,
//!
//! ```text
//! [powers] · N / dot(q,q)^n  =  [powers + n·e_line] · N
//! ```
//!
//! with no sign and no other factor, whatever the external head's sign `σ`
//! (`dot(-q,-q) = dot(q,q)`). The reduction tests of
//! `rustred_evaluation::p_reciprocal_tests` prove this relation on reduced and
//! finalized values.
//!
//! The numerator is decomposed as `Σ_v Π_l x_l^(v_l) · N_v` in the markers
//! `x_l = 1/dot(q_l,q_l)` of the family's lines, without expanding it: only
//! the subexpressions that hold a reciprocal are rebuilt, sums and products
//! free of one are kept as they are. Every `N_v` is then a request on the same
//! family with powers `powers + v` and a numerator free of reciprocal line
//! squares; terms without a reciprocal (`v = 0`) keep the original powers.
//!
//! A reciprocal base is any loop-dependent factor whose expansion is
//! `λ·dot(q,q)^m` for a line momentum `q` (up to its sign), an integer
//! `m >= 1` and a rational `λ != 0` (for instance an unexpanded sum such as
//! `(dot(k,p)-dot(p,p))*(-2)+...` that expands to `-dot(k(1),k(1))`); a power
//! `-n` of it contributes `λ^(-n)` and raises the line by `n·m`. A
//! loop-dependent reciprocal that matches no line, a loop-dependent base to a
//! non-integer power, or a base that matches two lines is refused with an
//! error naming it.

use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap};

use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::function;

use super::parts::{CanonicalLine, canonical_lines, split_rational};
use super::{Normalized, PFamilyData, PGraph, PropagatorRequest, external_head};
use crate::symbols::S;
use crate::{Vakint, VakintError};

/// The highest power `m` of a line square tried for one reciprocal base.
const MAX_SQUARE_POWER: i64 = 8;

/// One request derived from a numerator with reciprocal line squares: the
/// shifted powers and the reciprocal-free numerator of one shift vector.
#[derive(Clone, Debug)]
pub(crate) struct DerivedRequest {
    pub powers: Vec<i64>,
    pub numerator: Atom,
    /// The shift `v` of the line powers (`powers = original + v`), for
    /// diagnostics and tests.
    #[cfg_attr(not(test), allow(dead_code))]
    pub shift: Vec<i64>,
}

/// The requests of one numerator with its reciprocal line squares absorbed,
/// one per shift vector in increasing order; `None` when the numerator holds
/// no loop-dependent reciprocal (the request is used as it is).
pub(crate) fn absorb(
    family: &PFamilyData,
    powers: &[i64],
    numerator: AtomView,
    external: &Atom,
) -> Result<Option<Vec<DerivedRequest>>, VakintError> {
    // One allocation-free pass decides; polynomial numerators stop here.
    if !has_reciprocal_loop_factor(numerator) {
        return Ok(None);
    }
    let mut absorber = Absorber::for_family(family, external)?;
    let Some(terms) = absorber.decompose(numerator)? else {
        return Ok(None);
    };
    if powers.len() != absorber.squares.len() {
        return Err(VakintError::InvalidGenericExpression(format!(
            "{}: {} powers for {} lines",
            family.name,
            powers.len(),
            absorber.squares.len()
        )));
    }
    Ok(Some(
        terms
            .into_iter()
            .filter(|(_, numerator)| !numerator.is_zero())
            .map(|(shift, numerator)| DerivedRequest {
                powers: powers.iter().zip(&shift).map(|(a, v)| a + v).collect(),
                numerator,
                shift,
            })
            .collect(),
    ))
}

/// [`absorb`] on a backend request.
pub(crate) fn absorb_request(
    request: &PropagatorRequest,
) -> Result<Option<Vec<DerivedRequest>>, VakintError> {
    absorb(
        request.family,
        request.powers,
        request.canonical_numerator,
        &request.external,
    )
}

/// The requests of a batch with every numerator's reciprocal line squares
/// absorbed ([`absorb`]); a batch without any is used as it is, unchanged
/// and uncopied.
#[derive(Default)]
pub(crate) struct Absorbed {
    /// Per request, its derived requests; empty when no request has one.
    derived: Vec<Option<Vec<DerivedRequest>>>,
}

impl Absorbed {
    pub(crate) fn of(requests: &[PropagatorRequest]) -> Result<Self, VakintError> {
        let mut derived = Vec::new();
        for (index, request) in requests.iter().enumerate() {
            if let Some(requests) = absorb_request(request)? {
                if derived.is_empty() {
                    derived.resize(index, None);
                }
                derived.push(Some(requests));
            } else if !derived.is_empty() {
                derived.push(None);
            }
        }
        Ok(Self { derived })
    }

    /// `requests` with each request that has reciprocal line squares replaced
    /// by its derived requests, in order.
    pub(crate) fn requests<'s>(
        &'s self,
        requests: &'s [PropagatorRequest<'s>],
    ) -> Cow<'s, [PropagatorRequest<'s>]> {
        if self.derived.is_empty() {
            return Cow::Borrowed(requests);
        }
        let mut expanded = Vec::with_capacity(requests.len());
        for (request, derived) in requests.iter().zip(&self.derived) {
            match derived {
                None => expanded.push(request.clone()),
                Some(derived) => expanded.extend(derived.iter().map(|derived| PropagatorRequest {
                    family: request.family,
                    powers: &derived.powers,
                    canonical_numerator: derived.numerator.as_view(),
                    external: request.external.clone(),
                })),
            }
        }
        Cow::Owned(expanded)
    }
}

/// Whether `expression` holds a loop-dependent factor to a power that is not
/// a positive integer (a reciprocal or a non-integer power): what the
/// polynomial readers decline or refuse.
pub(crate) fn has_reciprocal_loop_factor(expression: AtomView) -> bool {
    let mut found = false;
    expression.visitor(&mut |part| {
        if found {
            return false;
        }
        if let AtomView::Pow(power) = part {
            let (base, exponent) = power.get_base_exp();
            if positive_integer(exponent).is_none() && base.contains_symbol(S.k) {
                found = true;
                return false;
            }
        }
        true
    });
    found
}

fn positive_integer(exponent: AtomView) -> Option<i64> {
    i64::try_from(exponent).ok().filter(|n| *n > 0)
}

/// Numerator terms by shift vector of the line powers.
type Terms = BTreeMap<Vec<i64>, Atom>;

/// The decomposition of one numerator: the family's line squares and the
/// matches of the reciprocal bases met so far.
struct Absorber {
    /// The family or graph named in a refusal.
    label: String,
    /// The momentum of every line, named in a refusal.
    names: Vec<String>,
    /// `dot(q,q)` of every line, in the user's head, expanded; zero for a
    /// line without loop momentum (never matched).
    squares: Vec<Atom>,
    /// `(line, m) -> dot(q,q)^m` expanded.
    powers: HashMap<(usize, i64), Atom>,
    /// Reciprocal base -> `(line, m, λ)`.
    matches: HashMap<Atom, (usize, i64, Atom)>,
}

impl Absorber {
    fn for_family(family: &PFamilyData, external: &Atom) -> Result<Self, VakintError> {
        Vakint::initialize_vakint_symbols();
        let lines = canonical_lines(family)?;
        // The canonical `p(1)` is `external = σ·p(i)`: every line momentum in
        // the user's head, as the numerator writes it.
        let (head, sigma) = external_head(external)?;
        let squares = lines
            .iter()
            .map(|line| {
                let mut vectors = line
                    .loops
                    .iter()
                    .enumerate()
                    .map(|(index, c)| (function!(S.k, Atom::num(index as i64 + 1)), *c))
                    .collect::<Vec<_>>();
                vectors.push((head.clone(), sigma * line.external));
                let mut square = Atom::Zero;
                for (a, ca) in &vectors {
                    for (b, cb) in &vectors {
                        if ca * cb != 0 {
                            square += function!(S.dot, a, b) * Atom::num(ca * cb);
                        }
                    }
                }
                square.expand()
            })
            .collect();
        Ok(Self {
            label: family.name.to_string(),
            names: lines
                .iter()
                .map(|line| line_momentum(line).to_string())
                .collect(),
            squares,
            powers: HashMap::new(),
            matches: HashMap::new(),
        })
    }

    /// The lines of a user graph, in the user's momenta (lines that merge in
    /// [`PGraph::normalize`] have equal squares).
    fn for_graph(graph: &PGraph) -> Result<Self, VakintError> {
        Vakint::initialize_vakint_symbols();
        let mut squares = Vec::with_capacity(graph.lines.len());
        for line in &graph.lines {
            let mut square = Atom::Zero;
            if line.momentum.contains_symbol(S.k) {
                let momentum = crate::routing::linear_momentum(line.momentum.as_view())?;
                for (a, ca) in &momentum {
                    for (b, cb) in &momentum {
                        square += function!(S.dot, a, b) * Atom::num(ca * cb);
                    }
                }
            }
            squares.push(square.expand());
        }
        Ok(Self {
            label: format!("the graph {}", graph.to_atom()),
            names: graph
                .lines
                .iter()
                .map(|line| line.momentum.to_string())
                .collect(),
            squares,
            powers: HashMap::new(),
            matches: HashMap::new(),
        })
    }

    fn zero_shift(&self) -> Vec<i64> {
        vec![0; self.squares.len()]
    }

    /// The terms of `view` by shift vector, or `None` when it holds no
    /// loop-dependent reciprocal (nothing is built for such a subexpression).
    fn decompose(&mut self, view: AtomView) -> Result<Option<Terms>, VakintError> {
        match view {
            AtomView::Add(sum) => {
                let mut pending: Option<BTreeMap<Vec<i64>, Vec<Atom>>> = None;
                for (index, term) in sum.iter().enumerate() {
                    match self.decompose(term)? {
                        None => {
                            if let Some(pending) = &mut pending {
                                pending
                                    .entry(self.zero_shift())
                                    .or_default()
                                    .push(term.to_owned());
                            }
                        }
                        Some(terms) => {
                            let pending = pending.get_or_insert_with(|| {
                                let earlier = sum.iter().take(index).map(|t| t.to_owned());
                                let earlier = earlier.collect::<Vec<_>>();
                                let mut pending = BTreeMap::new();
                                if !earlier.is_empty() {
                                    pending.insert(vec![0; self.squares.len()], earlier);
                                }
                                pending
                            });
                            for (shift, value) in terms {
                                pending.entry(shift).or_default().push(value);
                            }
                        }
                    }
                }
                Ok(pending.map(|pending| {
                    pending
                        .into_iter()
                        .map(|(shift, values)| (shift, Atom::add_many(values.iter())))
                        .collect()
                }))
            }
            AtomView::Mul(product) => {
                let mut split: Option<Terms> = None;
                for (index, factor) in product.iter().enumerate() {
                    if let Some(terms) = self.decompose(factor)? {
                        split = Some(match split {
                            None if index == 0 => terms,
                            None => {
                                // The plain factors before this one.
                                let plain = Atom::mul_many(
                                    product.iter().take(index).map(|f| f.to_owned()),
                                );
                                terms
                                    .into_iter()
                                    .map(|(shift, value)| (shift, &plain * &value))
                                    .collect()
                            }
                            Some(previous) => convolve(&previous, &terms),
                        });
                    } else if let Some(split) = &mut split {
                        for value in split.values_mut() {
                            *value = &*value * &factor.to_owned();
                        }
                    }
                }
                Ok(split)
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                if let Some(n) = positive_integer(exponent) {
                    let Some(terms) = self.decompose(base)? else {
                        return Ok(None);
                    };
                    let mut result = terms.clone();
                    for _ in 1..n {
                        result = convolve(&result, &terms);
                    }
                    return Ok(Some(result));
                }
                if !base.contains_symbol(S.k) {
                    return Ok(None);
                }
                let n = i64::try_from(exponent)
                    .ok()
                    .filter(|n| *n < 0)
                    .map(|n| -n)
                    .ok_or_else(|| {
                        refused(format!(
                            "the loop-dependent factor {view} has a non-integer power"
                        ))
                    })?;
                let (shift, coefficient) = self.reciprocal(base, n)?;
                Ok(Some(Terms::from([(shift, coefficient)])))
            }
            _ => Ok(None),
        }
    }

    /// `1/base^n` as a shift of the line powers and a loop-free coefficient.
    fn reciprocal(&mut self, base: AtomView, n: i64) -> Result<(Vec<i64>, Atom), VakintError> {
        let mut shift = self.zero_shift();
        let mut coefficient = Atom::num(1);
        let factors = match base {
            AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
            _ => vec![base],
        };
        for factor in factors {
            if !factor.contains_symbol(S.k) {
                coefficient *= factor.to_owned().pow(Atom::num(-n));
                continue;
            }
            let (line, m, lambda) = self.matched(factor)?;
            shift[line] += n * m;
            coefficient *= lambda.pow(Atom::num(-n));
        }
        Ok((shift, coefficient))
    }

    /// The line `l`, power `m` and rational `λ` with `base = λ·dot(q_l,q_l)^m`.
    /// Every term of `dot(q,q)^m` holds exactly `m` scalar products, so the
    /// first term of the expanded base fixes the only `m` to try.
    fn matched(&mut self, base: AtomView) -> Result<(usize, i64, Atom), VakintError> {
        let key = base.to_owned();
        if let Some(found) = self.matches.get(&key) {
            return Ok(found.clone());
        }
        let expanded = key.expand();
        let first = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().next().map(|term| term.to_owned()),
            _ => Some(expanded.clone()),
        };
        let degree = first
            .and_then(|term| dot_degree(term.as_view()))
            .filter(|m| (1..=MAX_SQUARE_POWER).contains(m));
        let mut found: Vec<(usize, i64, Atom)> = Vec::new();
        if let Some(m) = degree {
            for line in 0..self.squares.len() {
                if self.squares[line].is_zero()
                    || found
                        .iter()
                        .any(|(other, ..)| self.squares[*other] == self.squares[line])
                {
                    // No loop momentum, or the quadric of a line matched
                    // already (lines of a user graph that merge).
                    continue;
                }
                let square = self
                    .powers
                    .entry((line, m))
                    .or_insert_with(|| self.squares[line].pow(Atom::num(m)).expand())
                    .clone();
                if let Some(lambda) = proportion(&expanded, &square) {
                    found.push((line, m, lambda));
                }
            }
        }
        match found.as_slice() {
            [single] => {
                self.matches.insert(key, single.clone());
                Ok(single.clone())
            }
            [] => Err(refused(format!(
                "1/({key}) is not the reciprocal of a power of a line square of {} (lines {})",
                self.label,
                self.names
                    .iter()
                    .enumerate()
                    .map(|(i, name)| format!("{}: {name}", i + 1))
                    .collect::<Vec<_>>()
                    .join(", ")
            ))),
            several => Err(refused(format!(
                "1/({key}) matches the lines {:?} of {}",
                several.iter().map(|(l, ..)| l + 1).collect::<Vec<_>>(),
                self.label
            ))),
        }
    }
}

/// The number of scalar products in a term, with multiplicity; `None` when
/// it holds a momentum outside a scalar product.
fn dot_degree(term: AtomView) -> Option<i64> {
    let momentum = |view: AtomView| view.contains_symbol(S.k) || view.contains_symbol(S.p);
    match term {
        AtomView::Fun(function) if function.get_symbol() == S.dot => Some(1),
        AtomView::Pow(power) => match power.get_base_exp() {
            (AtomView::Fun(function), exponent) if function.get_symbol() == S.dot => {
                positive_integer(exponent)
            }
            _ if momentum(term) => None,
            _ => Some(0),
        },
        AtomView::Mul(product) => product.iter().map(dot_degree).sum(),
        _ if momentum(term) => None,
        _ => Some(0),
    }
}

/// A p-integral graph that is scaleless by its line powers alone
/// ([`PGraph::normalize`] returns [`Normalized::Zero`]) with a numerator
/// holding reciprocal line squares: a term whose shift `v` raises the graph
/// out of the scaleless sector does not vanish. `None` when every term stays
/// scaleless (or none holds a reciprocal): the term is an exact zero.
/// Otherwise the graph raised by `M = max v` over the terms that are not
/// scaleless, and the numerator `Σ_v N_v·Π_l dot(q_l,q_l)^(M_l-v_l)` of those
/// terms, which equals them exactly (the scaleless terms are dropped; the
/// numerator is then polynomial in the graph's line squares and the ordinary
/// path takes it). A reciprocal that is no line square of the graph is
/// refused, as in [`absorb`].
pub(crate) fn lift_scaleless(
    graph: &PGraph,
    numerator: AtomView,
) -> Result<Option<(PGraph, Atom)>, VakintError> {
    if !has_reciprocal_loop_factor(numerator) {
        return Ok(None);
    }
    let mut absorber = Absorber::for_graph(graph)?;
    let Some(terms) = absorber.decompose(numerator)? else {
        return Ok(None);
    };
    let raised = |shift: &[i64]| {
        let mut raised = graph.clone();
        for (line, v) in raised.lines.iter_mut().zip(shift) {
            line.power += v;
        }
        raised
    };
    let mut kept = Vec::new();
    for (shift, value) in terms {
        if value.is_zero() || matches!(raised(&shift).normalize()?, Normalized::Zero) {
            continue;
        }
        kept.push((shift, value));
    }
    if kept.is_empty() {
        return Ok(None);
    }
    let mut top = absorber.zero_shift();
    for (shift, _) in &kept {
        for (m, v) in top.iter_mut().zip(shift) {
            *m = (*m).max(*v);
        }
    }
    let mut cleared = Vec::with_capacity(kept.len());
    for (shift, value) in kept {
        let mut term = value;
        for ((line, m), v) in graph.lines.iter().zip(&top).zip(&shift) {
            if m > v {
                term *= function!(S.dot, &line.momentum, &line.momentum).pow(Atom::num(m - v));
            }
        }
        cleared.push(term);
    }
    let lifted = raised(&top);
    if matches!(lifted.clone().normalize()?, Normalized::Zero) {
        // Raising the union of the lines left the graph scaleless.
        return Err(refused(format!(
            "the reciprocal line squares of {numerator} lift {} only term by term",
            absorber.label
        )));
    }
    Ok(Some((lifted, Atom::add_many(cleared.iter()))))
}

/// The canonical momentum of a line, as the family writes it.
fn line_momentum(line: &CanonicalLine) -> Atom {
    line.momentum(&function!(S.p, Atom::num(1)))
}

fn refused(detail: String) -> VakintError {
    VakintError::InvalidNumerator(format!("p-integral: reciprocal numerator factor: {detail}"))
}

/// The rational `λ` with `expression = λ·reference` (both expanded), if any.
fn proportion(expression: &Atom, reference: &Atom) -> Option<Atom> {
    let first = match reference.as_view() {
        AtomView::Add(sum) => sum.iter().next()?.to_owned(),
        _ => reference.clone(),
    };
    let (_, monomial) = split_rational(&first);
    let terms = match expression.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
        _ => vec![expression.clone()],
    };
    let term = terms
        .into_iter()
        .find(|term| split_rational(term).1 == monomial)?;
    let lambda = &term / &first;
    if !matches!(lambda.as_view(), AtomView::Num(_)) || lambda.is_zero() {
        return None;
    }
    (expression - &(&lambda * reference))
        .expand()
        .is_zero()
        .then_some(lambda)
}

/// `Σ_(v,w) a_v·b_w` collected by `v + w`.
fn convolve(left: &Terms, right: &Terms) -> Terms {
    let mut pending = BTreeMap::<Vec<i64>, Vec<Atom>>::new();
    for (v, a) in left {
        for (w, b) in right {
            let shift = v.iter().zip(w).map(|(x, y)| x + y).collect();
            pending.entry(shift).or_default().push(a * b);
        }
    }
    pending
        .into_iter()
        .map(|(shift, values)| (shift, Atom::add_many(values.iter())))
        .collect()
}

#[cfg(test)]
#[path = "reciprocal_tests.rs"]
mod tests;
