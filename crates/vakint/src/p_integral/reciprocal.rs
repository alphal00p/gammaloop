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
//! Matching rule. A reciprocal base `B` (a loop-dependent factor to a negative
//! integer power `-n`) is expanded, after contracted indices are written as
//! scalar products. Then:
//! - a nonzero loop-free expansion `c` is a spectator: `B^(-n)` contributes
//!   `c^(-n)` and no shift; an identically zero expansion is refused;
//! - otherwise `B` must expand to `λ·dot(q,q)^m` for the square of a line
//!   momentum `q` (up to its sign), an integer `m >= 1` (any size: the degree
//!   of the first expanded term fixes `m`, the lines tried are those whose
//!   square has exactly the scalar products of `B`, and `dot(q,q)^m` is
//!   expanded only when `B` has its number of terms) and an exact rational
//!   `λ != 0` (any size); `B^(-n)` contributes `λ^(-n)` and raises the line by
//!   `n·m`. A product base is matched factor by factor.
//! - Lines whose squares are equal (equal or opposite momenta of a user graph,
//!   which [`PGraph::normalize`] merges into one line of summed power) are one
//!   class: the shift goes to the class's first line, and a lift before
//!   normalization ([`lift_graph`]) reads the class's aggregate initial power
//!   and aggregate shift, so the order of the lines and their signs do not
//!   matter. A base proportional to the squares of two different lines is
//!   refused as ambiguous (it cannot happen for distinct quadrics, which are
//!   not proportional).
//! - A loop-dependent reciprocal that matches no line, or a loop-dependent base
//!   to a non-integer power, is refused with an error naming it.
//!
//! Range: every line power of a request with a reciprocal, every exponent,
//! shift and derived line power is checked; a power of absolute value above
//! [`MAX_ABS_POWER`] (or one that does not fit a machine integer) is refused
//! as out of range, never wrapped. The polynomial split checks the powers of
//! every request the same way (`parts::split_with`).
//!
//! Zeros decided from the topology. A graph that is scaleless by its line
//! powers, or a massless vacuum graph, vanishes only when all of these hold;
//! otherwise the input is refused with a typed error, never set to zero:
//! - its graph data are validated (integer ids, vertices and powers, line
//!   momenta integer combinations of `k(j)` and, for a p-integral, one
//!   `p(i)`), and every loop momentum of the numerator is a bound one: a `k(j)`
//!   of the graph's lines ([`Bound`]);
//! - the numerator is domain-valid ([`certify_domain`]): no non-finite number
//!   anywhere (coefficients, exponents, function and vector arguments), and no
//!   base of a power that is not a positive integer is identically zero over a
//!   common denominator in the rational algebra (a generic symbol is an
//!   admissible denominator);
//! - its residual is a polynomial in the bound loop momenta with loop-free
//!   spectators ([`certify_polynomial`]; a reciprocal of a pinched line can
//!   lift the graph first, [`lift_graph`]), or, on a massless vacuum graph,
//!   its only loop-dependent denominators are products of powers of squares of
//!   that graph's own lines ([`certify_vacuum`]). A general homogeneous
//!   denominator such as `1/dot(k(1),k(2))^2` is refused.
//!
//! No guaranteed support: a reciprocal of the square of a momentum that is no
//! line of the user's graph. At the request level it matches when it is a line
//! of the family completion that normalization selects, and is refused by name
//! otherwise; the completion is chosen from the graph's lines alone, so which
//! of two symmetric inputs matches is not specified (a completion-only match
//! that is evaluated is a correct value). To guarantee the match, write the
//! line into the graph at power 0 (for example `P2L(p,1,1,0,0,1)` times
//! `1/dot(k(1)+p,k(1)+p)` rather than the three-line sunset with the same
//! reciprocal).

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::coefficient::CoefficientView;
use symbolica::function;

use super::parts::{CanonicalLine, canonical_lines};
use super::{Normalized, PFamilyData, PGraph, PropagatorRequest, external_head};
use crate::symbols::S;
use crate::{Vakint, VakintError};

/// The largest absolute line power the absorption produces (`2^20`); a
/// larger one is refused as out of range.
pub(crate) const MAX_ABS_POWER: i64 = 1 << 20;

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
    let mut derived = Vec::with_capacity(terms.len());
    for (shift, numerator) in terms {
        if numerator.is_zero() {
            continue;
        }
        derived.push(DerivedRequest {
            powers: shifted(powers, &shift)?,
            numerator,
            shift,
        });
    }
    Ok(Some(derived))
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

/// Whether `power` is within the supported range `|power| <= MAX_ABS_POWER`.
pub(crate) fn in_range(power: i64) -> bool {
    power.unsigned_abs() <= MAX_ABS_POWER as u64
}

/// The typed refusal of line powers outside [`in_range`] (`what` names them),
/// at the request boundary: no power arithmetic runs on them.
pub(crate) fn check_powers(
    what: impl std::fmt::Display,
    powers: &[i64],
) -> Result<(), VakintError> {
    match powers.iter().find(|power| !in_range(**power)) {
        None => Ok(()),
        Some(power) => Err(out_of_range(format!("the line power {power} of {what}"))),
    }
}

/// `powers + shift`, every power (moved or not) and every sum checked within
/// [`MAX_ABS_POWER`].
fn shifted(powers: &[i64], shift: &[i64]) -> Result<Vec<i64>, VakintError> {
    powers
        .iter()
        .zip(shift)
        .map(|(a, v)| {
            if !in_range(*a) {
                return Err(out_of_range(format!("the line power {a}")));
            }
            a.checked_add(*v)
                .filter(|power| in_range(*power))
                .ok_or_else(|| out_of_range(format!("the line power {a} raised by {v}")))
        })
        .collect()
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

/// An integer exponent: `Some(Ok(n))` for a machine integer, `Some(Err(()))`
/// for an integer that does not fit one, `None` for any other exponent.
fn integer_exponent(exponent: AtomView) -> Option<Result<i64, ()>> {
    let AtomView::Num(number) = exponent else {
        return None;
    };
    if !number.get_coeff_view().is_integer() {
        return None;
    }
    Some(i64::try_from(exponent).map_err(|_| ()))
}

/// Whether `view` is a non-finite number (`⧞`, a directed infinity or an
/// indeterminate value): what symbolica makes of a division by an
/// identically zero expression once it is expanded.
pub(crate) fn non_finite_number(view: AtomView) -> bool {
    matches!(view, AtomView::Num(number) if matches!(
        number.get_coeff_view(),
        CoefficientView::Infinity(_) | CoefficientView::Indeterminate
    ))
}

/// The loop momenta `k(j)` a graph integrates over, by label `j`: a zero
/// decided from the topology admits no other loop momentum.
pub(crate) type Bound = BTreeSet<i64>;

/// The integer label `j` of a momentum `k(j)` or `p(j)` (`head` its symbol).
fn momentum_label(view: AtomView, head: symbolica::atom::Symbol) -> Option<i64> {
    let AtomView::Fun(function) = view else {
        return None;
    };
    if function.get_symbol() != head || function.get_nargs() != 1 {
        return None;
    }
    let label = function.iter().next()?;
    matches!(label, AtomView::Num(_))
        .then(|| crate::get_integer_from_atom(label))
        .flatten()
}

/// The loop labels of a validated momentum (every `k(j)` in it), `None` when
/// a `k(..)` in it is not a unary function of an integer.
pub(crate) fn loop_labels(view: AtomView) -> Option<Bound> {
    let mut labels = Bound::new();
    let mut valid = true;
    view.visitor(&mut |part| {
        if !valid {
            return false;
        }
        if let AtomView::Fun(function) = part
            && function.get_symbol() == S.k
        {
            match momentum_label(part, S.k) {
                Some(label) => {
                    labels.insert(label);
                }
                None => valid = false,
            }
            return false;
        }
        true
    });
    valid.then_some(labels)
}

/// The loop momenta bound by the topology `topology` of a closure or a term:
/// the loop labels of its lines, after validating its graph data (a massless
/// vacuum long form, else a p-integral).
pub(crate) fn bound_loop_momenta(topology: AtomView) -> Result<Bound, VakintError> {
    if !super::input::mentions_external_momentum(topology)
        && super::input::is_massless_vacuum(topology)
    {
        return Ok(super::input::massless_vacuum_lines(topology)?.1);
    }
    Ok(PGraph::parse(topology)?.loop_labels())
}

/// Whether `base`, the base of a power that is not a positive integer, is
/// identically zero: after contracted indices are written as scalar
/// products, its expansion is zero or not finite, or it is zero over a common
/// denominator in the rational algebra of its atoms (scalar products,
/// symbols and functions are independent variables, so a generic symbol is
/// an admissible denominator).
fn identically_zero(base: AtomView) -> bool {
    let base = if Vakint::has_indexed_vectors(base) {
        Vakint::convert_to_dot_notation(base)
    } else {
        base.to_owned()
    };
    let expanded = base.expand();
    if expanded.is_zero() || !AtomCore::is_finite(&expanded) {
        return true;
    }
    // A sum of products of atoms to positive integer powers, expanded and
    // nonzero, is not identically zero; only a division can cancel further.
    let mut division = false;
    expanded.as_view().visitor(&mut |part| {
        if let AtomView::Pow(power) = part
            && positive_integer(power.get_base_exp().1).is_none()
        {
            division = true;
        }
        !division
    });
    division && expanded.together().expand().is_zero()
}

/// The domain of a numerator at a zero decided from the topology: no
/// non-finite number anywhere in its tree (coefficients, exponents, function
/// and vector arguments), and no base of a power that is not a positive
/// integer is identically zero ([`identically_zero`]). Otherwise the
/// offending part, and whether it is a non-finite number.
fn domain_violation(numerator: AtomView) -> Option<(Atom, bool)> {
    let mut checked = HashSet::new();
    let mut found = None;
    numerator.visitor(&mut |part| {
        if found.is_some() {
            return false;
        }
        if non_finite_number(part) {
            found = Some((part.to_owned(), true));
            return false;
        }
        if let AtomView::Pow(power) = part {
            let (base, exponent) = power.get_base_exp();
            if positive_integer(exponent).is_none()
                && checked.insert(base.to_owned())
                && identically_zero(base)
            {
                found = Some((part.to_owned(), false));
                return false;
            }
        }
        true
    });
    found
}

/// Whether `view` has no [`domain_violation`].
pub(crate) fn domain_valid(view: AtomView) -> bool {
    domain_violation(view).is_none()
}

/// [`domain_violation`] as a typed refusal naming `label`.
pub(crate) fn certify_domain(label: &str, numerator: AtomView) -> Result<(), VakintError> {
    match domain_violation(numerator) {
        None => Ok(()),
        Some((part, true)) => Err(non_finite(label, &part)),
        Some((part, false)) => Err(VakintError::InvalidNumerator(format!(
            "p-integral: the numerator of {label} divides by an identically zero expression: \
             {part}"
        ))),
    }
}

/// Whether `numerator` is a polynomial in the loop momenta `bound`
/// whose loop-free factors (spectators) are arbitrary: sums, products and
/// positive integer powers of scalar products `dot(a,b)` of integer linear
/// combinations of momenta `k(j)`, `j` in `bound`, and `p(i)`, of contracted
/// components `k(j,mu)` (`mu` loop-free) and of loop-free expressions.
/// Otherwise the first factor that is not, for a refusal. One pass; the
/// domain is [`certify_domain`]'s. `Ok(true)`: a loop-dependent
/// polynomial, `Ok(false)`: loop-free.
fn polynomial(view: AtomView, bound: &Bound) -> Result<bool, Atom> {
    match view {
        AtomView::Num(_) if non_finite_number(view) => Err(view.to_owned()),
        AtomView::Num(_) | AtomView::Var(_) => Ok(false),
        AtomView::Add(sum) => {
            let mut loops = false;
            for term in sum.iter() {
                loops |= polynomial(term, bound)?;
            }
            Ok(loops)
        }
        AtomView::Mul(product) => {
            let mut loops = false;
            for factor in product.iter() {
                loops |= polynomial(factor, bound)?;
            }
            Ok(loops)
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            if exponent.contains_symbol(S.k) {
                return Err(view.to_owned());
            }
            if !polynomial(base, bound)? {
                return Ok(false);
            }
            positive_integer(exponent)
                .map(|_| true)
                .ok_or_else(|| view.to_owned())
        }
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            if symbol == S.dot {
                if !view.contains_symbol(S.k) {
                    return Ok(false);
                }
                return if function.get_nargs() == 2
                    && function.iter().all(|vector| linear_momentum(vector, bound))
                {
                    Ok(true)
                } else {
                    Err(view.to_owned())
                };
            }
            if symbol == S.k {
                // A contracted component k(j,mu) of a bound loop momentum with
                // a loop-free index; a bare k(j) is malformed.
                let mut arguments = function.iter();
                return match (arguments.next(), arguments.next(), arguments.next()) {
                    (Some(label), Some(index), None)
                        if matches!(label, AtomView::Num(_))
                            && crate::get_integer_from_atom(label)
                                .is_some_and(|label| bound.contains(&label))
                            && !index.contains_symbol(S.k)
                            && !index.contains_symbol(S.p) =>
                    {
                        Ok(true)
                    }
                    _ => Err(view.to_owned()),
                };
            }
            if view.contains_symbol(S.k) {
                Err(view.to_owned())
            } else {
                Ok(false)
            }
        }
    }
}

/// A linear combination of momenta `k(j)` (`j` in `bound`) and `p(i)`, with
/// integer labels and coefficients free of momenta: every term holds exactly
/// one momentum.
fn linear_momentum(view: AtomView, bound: &Bound) -> bool {
    let momentum = |view: AtomView| {
        momentum_label(view, S.k).is_some_and(|label| bound.contains(&label))
            || momentum_label(view, S.p).is_some()
    };
    let term = |view: AtomView| match view {
        _ if momentum(view) => true,
        AtomView::Mul(product) => {
            let mut vectors = 0;
            for factor in product.iter() {
                if momentum(factor) {
                    vectors += 1;
                } else if factor.contains_symbol(S.k) || factor.contains_symbol(S.p) {
                    return false;
                }
            }
            vectors == 1
        }
        _ => false,
    };
    match view {
        AtomView::Add(sum) => sum.iter().all(term),
        _ => term(view),
    }
}

/// The refusal of a non-polynomial numerator on a scaleless graph `label`.
pub(crate) fn not_certified(label: impl std::fmt::Display, factor: &Atom) -> VakintError {
    if non_finite_number(factor.as_view()) {
        return non_finite(label, factor);
    }
    VakintError::InvalidNumerator(format!(
        "p-integral: {label} is scaleless by its line powers, so it vanishes only for a \
         numerator polynomial in its loop momenta with loop-free spectators; found {factor}"
    ))
}

/// Whether `numerator` certifies a zero decided from the topology: its
/// domain ([`certify_domain`]) and a polynomial in the loop momenta `bound`
/// ([`polynomial`]).
pub(crate) fn certified(numerator: AtomView, bound: &Bound) -> bool {
    domain_violation(numerator).is_none() && polynomial(numerator, bound).is_ok()
}

/// [`certified`] as a typed refusal naming `label`: the numerator of a graph
/// that is scaleless by its line powers.
pub(crate) fn certify_polynomial(
    label: impl std::fmt::Display,
    numerator: AtomView,
    bound: &Bound,
) -> Result<(), VakintError> {
    let label = label.to_string();
    certify_domain(&label, numerator)?;
    polynomial(numerator, bound)
        .map(|_| ())
        .map_err(|factor| not_certified(&label, &factor))
}

/// The zero of the massless vacuum graph `integral` (a graph without any
/// scale), certified. Its graph data are validated
/// ([`super::input::massless_vacuum_lines`]: integer ids, vertices and powers,
/// momenta integer combinations of loop momenta alone) and its loop momenta
/// are the bound ones. The numerator must be domain-valid and its only
/// loop-dependent denominators products of powers of squares of the graph's
/// own lines (matched as the absorption matches them, [`Absorber::decompose`]),
/// leaving in every term a polynomial in the bound loop momenta with
/// loop-free spectators. Each term then scales homogeneously under `k -> λ·k`
/// and its dimensionally regulated integral vanishes. Anything else, a general
/// homogeneous denominator such as `1/dot(k(1),k(2))^2` included (for which
/// the scaling argument alone does not give a defined integral), is refused.
pub(crate) fn certify_vacuum(integral: AtomView, numerator: AtomView) -> Result<(), VakintError> {
    let (lines, bound) = super::input::massless_vacuum_lines(integral)?;
    let label = format!("the vacuum graph {integral}");
    // A contracted-index spelling such as `1/(k(1,mu)*k(1,mu))` is the
    // power `k(1,mu)^-2` until it is written as scalar products.
    let converted;
    let numerator = if Vakint::has_indexed_vectors(numerator) {
        converted = Vakint::convert_to_dot_notation(numerator);
        converted.as_view()
    } else {
        numerator
    };
    certify_domain(&label, numerator)?;
    let mut squares = Vec::with_capacity(lines.len());
    for momentum in &lines {
        let parts = crate::routing::linear_momentum(momentum.as_view())?;
        let mut square = Atom::Zero;
        for (a, ca) in &parts {
            for (b, cb) in &parts {
                square += function!(S.dot, a, b) * Atom::num(ca * cb);
            }
        }
        squares.push(square.expand());
    }
    let names = lines.iter().map(Atom::to_string).collect();
    let mut absorber = Absorber::new(label.clone(), names, squares);
    let refusal = |factor: Atom| {
        VakintError::InvalidNumerator(format!(
            "p-integral: {label} is a massless vacuum graph, so it vanishes only for a numerator \
             polynomial in its loop momenta, with loop-free spectators and reciprocals of its \
             own line squares; found {factor}"
        ))
    };
    match absorber.decompose(numerator)? {
        None => polynomial(numerator, &bound).map(|_| ()).map_err(refusal),
        Some(terms) => terms.values().try_for_each(|value| {
            polynomial(value.as_view(), &bound)
                .map(|_| ())
                .map_err(&refusal)
        }),
    }
}

/// The refusal of a numerator holding a non-finite number (the expansion of
/// a division by an identically zero expression).
pub(crate) fn non_finite(label: impl std::fmt::Display, factor: &Atom) -> VakintError {
    VakintError::InvalidNumerator(format!(
        "p-integral: the numerator of {label} holds the non-finite number {factor} \
         (a division by an identically zero expression)"
    ))
}

/// Numerator terms by shift vector of the line powers.
type Terms = BTreeMap<Vec<i64>, Atom>;

/// A reciprocal base: the line, power and `λ` of `λ·dot(q,q)^m`, or a
/// nonzero loop-free value.
#[derive(Clone)]
enum Match {
    Line { line: usize, m: i64, lambda: Atom },
    Free(Atom),
}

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
    /// The scalar products of every square.
    dots: Vec<BTreeSet<Atom>>,
    /// `(line, m) -> dot(q,q)^m` expanded.
    powers: HashMap<(usize, i64), Atom>,
    /// Reciprocal base -> its match.
    matches: HashMap<Atom, Match>,
}

impl Absorber {
    fn new(label: String, names: Vec<String>, squares: Vec<Atom>) -> Self {
        let dots = squares
            .iter()
            .map(|square| scalar_products(square.as_view()))
            .collect();
        Self {
            label,
            names,
            squares,
            dots,
            powers: HashMap::new(),
            matches: HashMap::new(),
        }
    }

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
        Ok(Self::new(
            family.name.to_string(),
            lines
                .iter()
                .map(|line| line_momentum(line).to_string())
                .collect(),
            squares,
        ))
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
        Ok(Self::new(
            format!("the graph {}", graph.to_atom()),
            graph
                .lines
                .iter()
                .map(|line| line.momentum.to_string())
                .collect(),
            squares,
        ))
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
                            Some(previous) => convolve(&previous, &terms)?,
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
                    if n > MAX_ABS_POWER {
                        return Err(out_of_range(format!("the power {n} of {base}")));
                    }
                    let mut result = terms.clone();
                    for _ in 1..n {
                        result = convolve(&result, &terms)?;
                    }
                    return Ok(Some(result));
                }
                if !base.contains_symbol(S.k) {
                    return Ok(None);
                }
                let n = match integer_exponent(exponent) {
                    None => {
                        return Err(refused(format!(
                            "the loop-dependent factor {view} has a non-integer power"
                        )));
                    }
                    Some(Err(())) => {
                        return Err(out_of_range(format!("the exponent of {view}")));
                    }
                    // Only negative here: a positive integer took the branch above.
                    Some(Ok(n)) => n
                        .checked_neg()
                        .filter(|n| *n <= MAX_ABS_POWER)
                        .ok_or_else(|| out_of_range(format!("the exponent of {view}")))?,
                };
                if n == 0 {
                    return Ok(None);
                }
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
            match self.matched(factor)? {
                Match::Free(value) => coefficient *= value.pow(Atom::num(-n)),
                Match::Line { line, m, lambda } => {
                    shift[line] = n
                        .checked_mul(m)
                        .and_then(|raise| shift[line].checked_add(raise))
                        .filter(|raise| *raise <= MAX_ABS_POWER)
                        .ok_or_else(|| out_of_range(format!("the line raise of 1/({base})^{n}")))?;
                    coefficient *= lambda.pow(Atom::num(-n));
                }
            }
        }
        Ok((shift, coefficient))
    }

    /// The match of a loop-dependent reciprocal base (see the module's
    /// matching rule).
    fn matched(&mut self, base: AtomView) -> Result<Match, VakintError> {
        let key = base.to_owned();
        if let Some(found) = self.matches.get(&key) {
            return Ok(found.clone());
        }
        let expanded = if Vakint::has_indexed_vectors(base) {
            Vakint::convert_to_dot_notation(base).expand()
        } else {
            key.expand()
        };
        if !expanded.contains_symbol(S.k) {
            if expanded.is_zero() || !AtomCore::is_finite(&expanded) {
                return Err(refused(format!(
                    "the base of 1/({key}) is identically zero (or not finite: {expanded})"
                )));
            }
            let found = Match::Free(expanded);
            self.matches.insert(key, found.clone());
            return Ok(found);
        }
        let terms = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
            other => vec![other],
        };
        let degree = terms
            .first()
            .and_then(|term| dot_degree(*term))
            .filter(|m| *m >= 1);
        let dots = scalar_products(expanded.as_view());
        let mut found: Vec<Match> = Vec::new();
        if let Some(m) = degree {
            for line in 0..self.squares.len() {
                if self.squares[line].is_zero()
                    || self.dots[line] != dots
                    || found.iter().any(|other| {
                        matches!(other, Match::Line { line: other, .. }
                            if self.squares[*other] == self.squares[line])
                    })
                {
                    // No loop momentum, other scalar products, or the quadric
                    // of a line matched already (lines of a user graph that
                    // merge).
                    continue;
                }
                // `dot(q,q)^m` of r distinct scalar products has exactly
                // binomial(m+r-1, r-1) terms.
                if monomial_count(m, dots.len()) != Some(terms.len() as u128) {
                    continue;
                }
                let square = self
                    .powers
                    .entry((line, m))
                    .or_insert_with(|| self.squares[line].pow(Atom::num(m)).expand())
                    .clone();
                if let Some(lambda) = proportion(&expanded, &square) {
                    found.push(Match::Line { line, m, lambda });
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
                several
                    .iter()
                    .filter_map(|found| match found {
                        Match::Line { line, .. } => Some(line + 1),
                        Match::Free(_) => None,
                    })
                    .collect::<Vec<_>>(),
                self.label
            ))),
        }
    }
}

/// `binomial(m + r - 1, r - 1)`, the number of monomials of degree `m` in `r`
/// variables; `None` beyond `u128`.
fn monomial_count(m: i64, r: usize) -> Option<u128> {
    let m = u128::try_from(m).ok()?;
    let mut count: u128 = 1;
    for i in 1..r as u128 {
        // count = binomial(m + i, i), exact at every step.
        count = count.checked_mul(m + i)? / i;
    }
    Some(count)
}

/// The distinct momentum scalar products `dot(..)` of an expression.
fn scalar_products(view: AtomView) -> BTreeSet<Atom> {
    let mut dots = BTreeSet::new();
    view.visitor(&mut |part| {
        if let AtomView::Fun(function) = part
            && function.get_symbol() == S.dot
        {
            dots.insert(part.to_owned());
            return false;
        }
        true
    });
    dots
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
        AtomView::Mul(product) => product
            .iter()
            .map(dot_degree)
            .try_fold(0i64, |total, degree| total.checked_add(degree?)),
        _ if momentum(term) => None,
        _ => Some(0),
    }
}

/// How [`lift_graph`] leaves a graph and its numerator.
pub(crate) enum GraphLift {
    /// No reciprocal of a line was found: graph and numerator as they are.
    Unchanged,
    /// Every term vanishes (each certified polynomial on its scaleless graph).
    Zero,
    /// The graph with its pinched lines raised and the numerator over them.
    Lifted(PGraph, Atom),
}

/// The reciprocal line squares of a user graph's numerator, seen before
/// [`PGraph::normalize`] contracts the graph's pinched lines (power `<= 0`)
/// and chooses a canonical completion for the rest (which can lose the very
/// line a reciprocal raises).
///
/// Lines with equal squares (equal or opposite momenta, which
/// [`PGraph::normalize`] merges into one line of summed power) form one
/// class: the matcher puts a class's shift on its first line, and the class
/// is pinched when its aggregate initial power is `<= 0`. The numerator is
/// decomposed by shift vector `v`. A term whose graph raised by `v` is
/// scaleless vanishes, provided its residual is a certified polynomial in the
/// graph's loop momenta (else refused). For the other terms, each pinched
/// class is raised by the largest of their shifts `M` and each term is
/// multiplied by `dot(q,q)^(M-v)` of the class (exactly the term on the
/// raised powers); the shifts of unpinched classes stay reciprocal factors
/// `dot(q,q)^(-v)` for the request-level absorption ([`absorb`]), once the
/// remaining lines are matched to a family.
pub(crate) fn lift_graph(graph: &PGraph, numerator: AtomView) -> Result<GraphLift, VakintError> {
    let mut absorber = Absorber::for_graph(graph)?;
    let Some(terms) = absorber.decompose(numerator)? else {
        return Ok(GraphLift::Unchanged);
    };
    let bound = graph.loop_labels();
    let lines = graph.lines.len();
    // The first line of each line's class of equal nonzero squares.
    let class = (0..lines)
        .map(|line| {
            let square = &absorber.squares[line];
            if square.is_zero() {
                return line;
            }
            (0..line)
                .find(|other| absorber.squares[*other] == *square)
                .unwrap_or(line)
        })
        .collect::<Vec<_>>();
    let mut aggregate = vec![0i64; lines];
    for (line, representative) in class.iter().enumerate() {
        aggregate[*representative] = aggregate[*representative]
            .checked_add(graph.lines[line].power)
            .ok_or_else(|| {
                out_of_range(format!(
                    "the merged power of the lines with the square of {}",
                    graph.lines[line].momentum
                ))
            })?;
    }
    let pinched = (0..lines)
        .map(|line| {
            class[line] == line && aggregate[line] <= 0 && !absorber.squares[line].is_zero()
        })
        .collect::<Vec<_>>();
    // A shift by class (on the class's first line).
    let by_class = |shift: &[i64]| -> Result<Vec<i64>, VakintError> {
        let mut folded = vec![0i64; lines];
        for (line, v) in shift.iter().enumerate() {
            folded[class[line]] = folded[class[line]]
                .checked_add(*v)
                .ok_or_else(|| out_of_range(format!("the line raise {v}")))?;
        }
        Ok(folded)
    };
    let raised = |shift: &[i64]| -> Result<PGraph, VakintError> {
        let mut raised = graph.clone();
        let powers = raised
            .lines
            .iter()
            .map(|line| line.power)
            .collect::<Vec<_>>();
        for (line, power) in raised.lines.iter_mut().zip(shifted(&powers, shift)?) {
            line.power = power;
        }
        Ok(raised)
    };
    let mut kept = Vec::new();
    for (shift, value) in terms {
        if value.is_zero() {
            continue;
        }
        let shift = by_class(&shift)?;
        if matches!(raised(&shift)?.normalize()?, Normalized::Zero) {
            certify_polynomial(
                format_args!("{} raised by {shift:?}", absorber.label),
                value.as_view(),
                &bound,
            )?;
            continue;
        }
        kept.push((shift, value));
    }
    if kept.is_empty() {
        return Ok(GraphLift::Zero);
    }
    let mut top = absorber.zero_shift();
    for (shift, _) in &kept {
        for ((m, v), pinched) in top.iter_mut().zip(shift).zip(&pinched) {
            if *pinched {
                *m = (*m).max(*v);
            }
        }
    }
    let square = |line: &super::input::PLine| function!(S.dot, &line.momentum, &line.momentum);
    let mut cleared = Vec::with_capacity(kept.len());
    for (shift, value) in kept {
        let mut term = value;
        for (((line, m), v), pinched) in graph.lines.iter().zip(&top).zip(&shift).zip(&pinched) {
            let power = if *pinched { m - v } else { -v };
            if power != 0 {
                term *= square(line).pow(Atom::num(power));
            }
        }
        cleared.push(term);
    }
    let lifted = raised(&top)?;
    if matches!(lifted.clone().normalize()?, Normalized::Zero) {
        // Raising the union of the classes left the graph scaleless.
        return Err(refused(format!(
            "the reciprocal line squares of {numerator} lift {} only term by term",
            absorber.label
        )));
    }
    Ok(GraphLift::Lifted(lifted, Atom::add_many(cleared.iter())))
}

/// Whether `graph` has a loop line of power `<= 0` (which
/// [`PGraph::normalize`] contracts).
pub(crate) fn has_pinched_loop_line(graph: &PGraph) -> bool {
    graph
        .lines
        .iter()
        .any(|line| line.power <= 0 && line.momentum.contains_symbol(S.k))
}

/// The canonical momentum of a line, as the family writes it.
fn line_momentum(line: &CanonicalLine) -> Atom {
    line.momentum(&function!(S.p, Atom::num(1)))
}

fn refused(detail: String) -> VakintError {
    VakintError::InvalidNumerator(format!("p-integral: reciprocal numerator factor: {detail}"))
}

fn out_of_range(what: String) -> VakintError {
    refused(format!(
        "{what} is outside the supported range of line powers (absolute value at most {MAX_ABS_POWER})"
    ))
}

/// The rational coefficient and the rest of an expanded term (any number of
/// words: `split_rational` reads machine rationals only).
fn coefficient_and_monomial(term: AtomView) -> (Atom, Atom) {
    match term {
        AtomView::Num(_) => (term.to_owned(), Atom::num(1)),
        AtomView::Mul(product) => {
            let mut coefficient = Atom::num(1);
            let mut rest = Vec::new();
            for factor in product.iter() {
                if matches!(factor, AtomView::Num(_)) {
                    coefficient *= factor.to_owned();
                } else {
                    rest.push(factor);
                }
            }
            (
                coefficient,
                Atom::mul_many(rest.into_iter().map(|f| f.to_owned())),
            )
        }
        _ => (Atom::num(1), term.to_owned()),
    }
}

/// The exact rational `λ` with `expression = λ·reference` (both expanded),
/// if any.
fn proportion(expression: &Atom, reference: &Atom) -> Option<Atom> {
    let first = match reference.as_view() {
        AtomView::Add(sum) => sum.iter().next()?,
        other => other,
    };
    let (first_coefficient, monomial) = coefficient_and_monomial(first);
    let terms = match expression.as_view() {
        AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
        other => vec![other],
    };
    let coefficient = terms.into_iter().find_map(|term| {
        let (coefficient, rest) = coefficient_and_monomial(term);
        (rest == monomial).then_some(coefficient)
    })?;
    let lambda = &coefficient / &first_coefficient;
    if !matches!(lambda.as_view(), AtomView::Num(_)) || lambda.is_zero() {
        return None;
    }
    (expression - &(&lambda * reference))
        .expand()
        .is_zero()
        .then_some(lambda)
}

/// `Σ_(v,w) a_v·b_w` collected by `v + w`, every shift sum checked.
fn convolve(left: &Terms, right: &Terms) -> Result<Terms, VakintError> {
    let mut pending = BTreeMap::<Vec<i64>, Vec<Atom>>::new();
    for (v, a) in left {
        for (w, b) in right {
            let shift = v
                .iter()
                .zip(w)
                .map(|(x, y)| {
                    x.checked_add(*y)
                        .filter(|sum| in_range(*sum))
                        .ok_or_else(|| out_of_range(format!("the line raise {x} + {y}")))
                })
                .collect::<Result<Vec<_>, _>>()?;
            pending.entry(shift).or_default().push(a * b);
        }
    }
    Ok(pending
        .into_iter()
        .map(|(shift, values)| (shift, Atom::add_many(values.iter())))
        .collect())
}

#[cfg(test)]
#[path = "reciprocal_tests.rs"]
mod tests;
