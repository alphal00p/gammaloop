//! Exact key support of a verified witness's weighted lowering, without
//! native collection over symbolic coefficients.
//!
//! Weighted lowering is linear over the scalar coefficients. A numerator that
//! is a sum of terms `q * s * P`, with `q` rational, `s` a polynomial or rational
//! function of plain variables free of loop momenta, and `P` a homogeneous
//! polynomial in loop scalar products, is grouped as `sum_(s, r) s * P_(s, r)`,
//! where `P_(s, r)` has rational coefficients and scalar-product degree `r`.
//! Each group then follows the unchanged matcher route (momentum replacement,
//! parent routing) and lowers through RustRed's rational path at unit mass.
//!
//! The family coordinate change is affine with constant terms proportional to
//! the common mass, so a degree-`r` group contributes `m^(r - |b|)` times its
//! unit-mass weight to the key with denominator shift `b`. If the distinct `s`
//! are linearly independent over Q (proven by a nonsingular exact evaluation
//! matrix) and the mass is a nonzero rational or a non-constant function of
//! variables absent from every `s`, a lowered key vanishes exactly if and only
//! if every rational group weight of that key vanishes. The result is the exact
//! key support of the full weighted lowering: its admission and its smallest
//! key decide most witness comparisons. Inputs outside this grammar return
//! `None`, and the caller uses the full lowering instead.
//!
//! Tensor-reduced numerators carry loop-free tensor structures in their
//! coefficients: external vectors with open indices `p(i, hedge(..))`, metrics
//! `g(hedge(..), hedge(..))` and scalar products of external vectors
//! `dot(p(i), p(j))`. Such an atom is never lowered and never looked inside: the
//! full key's zero test of a lowered weight (RustRed's common-factor and
//! rational collection, `collect_factors` and `together`) treats each distinct
//! function atom as an independent indeterminate. The screen therefore treats
//! them as opaque coefficient atoms: linear independence of the distinct `s` is
//! proven over Q with every opaque atom evaluated as its own variable, which is
//! exactly linear independence in the ring of that zero test. Other function
//! atoms (`log`, ...) stay outside the grammar, as does any atom with a loop
//! momentum inside. Tensor-reduced numerators come as products of sums
//! (a sum of coefficient * scalar-product terms times a scalar product and a
//! metric, say); in this tensor grammar such a product is distributed over the
//! scalar products (`expand_in(dot)`, coefficients kept whole) before the
//! grouping, which changes the form of the numerator, not its value. Its
//! coefficients are typically dependent over Q (for instance `1`, `1/(4-2ε)`
//! and `ε/(4-2ε)`), so the tensor grammar folds each coefficient whose exact
//! values depend on earlier ones onto that basis, after verifying the relation
//! symbolically ([`NumeratorGroups::fold_onto_basis`]); the basis is then
//! proven independent as before. A numerator without opaque atoms keeps the
//! plain grammar unchanged.
//! `VAKINT_WITNESS_SCREEN_OPAQUE=0` (or `off`) restores the plain grammar for
//! every numerator (debug switch for the A/B of the selection).

use std::collections::{BTreeMap, BTreeSet};

use rustred::family::IntegralKey;
use rustred::resources::ResourceLimitError;
use rustred::scalar_numerator::FamilyScalarNumeratorService;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

use super::super::numerator::{MatchedScalarInput, ScalarNumeratorForm};
use crate::execution;
use crate::symbols::S;
use crate::utils::vakint_macros::vk_parse;
use crate::{ReplacementRules, VakintError, VakintSettings, VakintTerm};

/// One `P_(s, r)`: rational scalar-product polynomial of degree `degree`
/// multiplying the distinct coefficient `coefficient`.
struct Group {
    coefficient: usize,
    degree: u32,
    part: Atom,
}

/// Witness-independent grouping of one scalar numerator.
pub(super) struct NumeratorGroups {
    coefficients: Vec<Atom>,
    /// Plain variables of all coefficients, for the mass independence check.
    symbols: BTreeSet<Symbol>,
    /// Distinct opaque coefficient atoms, each an independent variable of the
    /// independence proof.
    opaque: Vec<Atom>,
    groups: Vec<Group>,
    /// Tensor grammar, regulated route: the lowering parts with
    /// regulator-dependent weights (then `groups` is empty and `coefficients`
    /// are the regulator-free classes).
    regulated: Option<Regulated>,
}

/// The regulated form `sum_(class c, part j) c * R_(c,j)(ε) * P_j` of a
/// tensor-reduced numerator: `P_j` a homogeneous rational scalar-product
/// polynomial of degree `d_j`, `R_(c,j)` a rational function of the regulator
/// alone, given by its exact values at `points` regulator values. Every
/// `R_(c,j)` times the common denominator `Q` of all of them is a polynomial
/// of degree below `points`, and `Q` does not vanish at the points, so a sum
/// `sum_j R_(c,j) * w_j` with rational `w_j` vanishes identically if and only
/// if it vanishes at every point.
struct Regulated {
    /// Distinct `(d_j, P_j)`.
    parts: Vec<(u32, Atom)>,
    /// `(class, part, values of R at the points)`, one per distinct pair.
    entries: Vec<(usize, usize, Vec<Rational>)>,
}

/// Exact weights of one lowered key, by independent slot: distinct
/// coefficient, and group degree when the mass is symbolic.
type KeyWeights = BTreeMap<(usize, u32), Rational>;

/// The expansion of every dependent coefficient (by original index) over the
/// basis: `(basis position, lambda)`.
type Lambdas = BTreeMap<usize, Vec<(usize, Rational)>>;

/// Why a numerator is outside the exactly decidable grammar (the selection
/// then lowers every witness in full). Diagnostics only.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) enum Refusal {
    /// Screening is off by the settings (identification checks, diagnostics).
    DisabledBySettings,
    /// A factor with loop momenta that is not a homogeneous rational
    /// polynomial in loop scalar products.
    LoopFactor(String),
    /// A number that is not rational.
    NonRationalNumber(String),
    /// A loop-free factor outside the plain-coefficient grammar.
    Coefficient(String),
    /// The distinct coefficients were not proven independent over Q.
    DependentCoefficients(usize),
    /// Cancellation or a resource limit stopped the screen: the request
    /// stops as well, instead of falling back to the full lowering.
    Stopped(ResourceLimitError),
}

impl std::fmt::Display for Refusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::DisabledBySettings => write!(f, "disabled by settings"),
            Self::LoopFactor(factor) => write!(f, "loop factor outside the grammar: {factor}"),
            Self::NonRationalNumber(number) => write!(f, "non-rational number: {number}"),
            Self::Coefficient(factor) => {
                write!(f, "coefficient factor outside the grammar: {factor}")
            }
            Self::DependentCoefficients(count) => {
                write!(f, "{count} coefficients not proven independent")
            }
            Self::Stopped(error) => write!(f, "stopped: {error}"),
        }
    }
}

/// A short excerpt of an atom for a refusal.
fn excerpt(view: AtomView) -> String {
    const LIMIT: usize = 160;
    let text = view.to_string();
    if text.chars().count() <= LIMIT {
        text
    } else {
        text.chars().take(LIMIT).chain("...".chars()).collect()
    }
}

/// Exact admission decision for one witness.
pub(super) enum Screen {
    /// A certainly nonzero lowered key lies outside the saved entry union.
    Rejected,
    /// The complete sorted key support; every key is admitted.
    Admitted(Vec<IntegralKey>),
}

fn rational(view: AtomView) -> Option<Rational> {
    Rational::try_from(view).ok()
}

/// The regulator symbol of `settings` (its `epsilon_symbol`, if that parses
/// as a variable): the tensor grammar's regulated route keys on it.
pub(super) fn regulator_symbol(settings: &VakintSettings) -> Option<Symbol> {
    let regulator = vk_parse!(&settings.epsilon_symbol).ok()?;
    match regulator.as_view() {
        AtomView::Var(variable) => Some(variable.get_symbol()),
        _ => None,
    }
}

/// Whether the opaque coefficient atoms are on (debug switch
/// `VAKINT_WITNESS_SCREEN_OPAQUE=0` or `off` turns them off).
pub(super) fn opaque_coefficients_enabled() -> bool {
    !matches!(
        std::env::var("VAKINT_WITNESS_SCREEN_OPAQUE").as_deref(),
        Ok("0") | Ok("off") | Ok("false")
    )
}

/// A factor that belongs to the scalar-product part: with `opaque`, one that
/// contains a loop momentum; otherwise also any scalar product.
fn contains_loop_momentum(view: AtomView, opaque: bool) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        if let AtomView::Fun(function) = part
            && (function.get_symbol() == S.k || !opaque && function.get_symbol() == S.dot)
        {
            found = true;
        }
        !found
    });
    found
}

/// A loop-free tensor structure of a tensor-reduced coefficient: an external
/// vector `p(..)`, a metric `g(..)` or a scalar product `dot(..)`.
fn is_opaque_atom(view: AtomView) -> bool {
    matches!(view, AtomView::Fun(function)
        if [S.p, S.g, S.dot].contains(&function.get_symbol()))
        && !contains_loop_momentum(view, true)
}

/// [`is_plain`], with opaque coefficient atoms as further variables.
fn is_plain_or_opaque(view: AtomView) -> bool {
    match view {
        AtomView::Num(_) => rational(view).is_some(),
        AtomView::Var(_) => true,
        AtomView::Fun(_) => is_opaque_atom(view),
        AtomView::Add(sum) => sum.iter().all(is_plain_or_opaque),
        AtomView::Mul(product) => product.iter().all(is_plain_or_opaque),
        AtomView::Pow(power) => {
            rational(power.get_exp()).is_some_and(|exponent| exponent.is_integer())
                && is_plain_or_opaque(power.get_base())
        }
    }
}

/// Whether `view` contains an opaque coefficient atom (a tensor-reduced
/// numerator).
fn has_opaque_atom(view: AtomView) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        if is_opaque_atom(part) {
            found = true;
        }
        !found
    });
    found
}

/// Distinct function atoms of a coefficient in the [`is_plain_or_opaque`]
/// grammar (its opaque atoms), in first-appearance order.
fn collect_opaque(view: AtomView, opaque: &mut Vec<Atom>) {
    match view {
        AtomView::Fun(_) => {
            if !opaque.iter().any(|known| known.as_view() == view) {
                opaque.push(view.to_owned());
            }
        }
        AtomView::Add(sum) => sum.iter().for_each(|term| collect_opaque(term, opaque)),
        AtomView::Mul(product) => product
            .iter()
            .for_each(|factor| collect_opaque(factor, opaque)),
        AtomView::Pow(power) => collect_opaque(power.get_base(), opaque),
        AtomView::Num(_) | AtomView::Var(_) => {}
    }
}

/// Whether `view` has the variable `symbol` outside function atoms (opaque
/// atoms may carry it inside: they are independent of it in the zero test).
fn has_free_variable(view: AtomView, symbol: Symbol) -> bool {
    match view {
        AtomView::Var(variable) => variable.get_symbol() == symbol,
        AtomView::Num(_) | AtomView::Fun(_) => false,
        AtomView::Add(sum) => sum.iter().any(|term| has_free_variable(term, symbol)),
        AtomView::Mul(product) => product
            .iter()
            .any(|factor| has_free_variable(factor, symbol)),
        AtomView::Pow(power) => {
            has_free_variable(power.get_base(), symbol)
                || has_free_variable(power.get_exp(), symbol)
        }
    }
}

/// Degree of a polynomial in `regulator` with rational coefficients, or
/// `None` for anything else.
fn regulator_degree(view: AtomView, regulator: Symbol) -> Option<u32> {
    match view {
        AtomView::Num(_) => rational(view).map(|_| 0),
        AtomView::Var(variable) => (variable.get_symbol() == regulator).then_some(1),
        AtomView::Add(sum) => sum.iter().try_fold(0u32, |degree, term| {
            Some(degree.max(regulator_degree(term, regulator)?))
        }),
        AtomView::Mul(product) => product.iter().try_fold(0u32, |degree, factor| {
            degree.checked_add(regulator_degree(factor, regulator)?)
        }),
        AtomView::Pow(power) => {
            let exponent = rational(power.get_exp())?;
            if !exponent.is_integer() || exponent.is_negative() {
                return None;
            }
            let exponent = u32::try_from(exponent.numerator().to_i64()?).ok()?;
            regulator_degree(power.get_base(), regulator)?.checked_mul(exponent)
        }
        AtomView::Fun(_) => None,
    }
}

/// A rational function of the regulator alone as `number * prod_b b^(e_b)`
/// with polynomial bases `b` (the regulator itself or a polynomial in it). A
/// sum that is not a polynomial is first brought to one fraction (`together`),
/// only if [`fraction_size`] bounds that fraction; the number is accumulated
/// exactly within [`MAX_EVALUATED_BITS`] ([`power`], [`bounded`]). `None`
/// outside this grammar or these bounds.
fn decompose_regulator(
    view: AtomView,
    regulator: Symbol,
) -> Option<(Rational, BTreeMap<Atom, i64>)> {
    fn collect(
        view: AtomView,
        exponent: i64,
        regulator: Symbol,
        rewrite: bool,
        number: &mut Rational,
        bases: &mut BTreeMap<Atom, i64>,
    ) -> Option<()> {
        match view {
            AtomView::Num(_) => {
                *number = bounded(&*number * &power(&rational(view)?, exponent)?)?;
            }
            AtomView::Var(variable) if variable.get_symbol() == regulator => {
                let total = bases.entry(view.to_owned()).or_insert(0);
                *total = total.checked_add(exponent)?;
            }
            AtomView::Add(_) if regulator_degree(view, regulator).is_some() => {
                let total = bases.entry(view.to_owned()).or_insert(0);
                *total = total.checked_add(exponent)?;
            }
            AtomView::Add(_) if rewrite => {
                // Bounded before `together` expands anything: a nested power
                // such as ((ε+1)^4096+1)^4096 + 1/ε is refused here.
                fraction_size(view)?;
                let fraction = view.to_owned().together();
                collect(
                    fraction.as_view(),
                    exponent,
                    regulator,
                    false,
                    number,
                    bases,
                )?;
            }
            AtomView::Mul(product) => {
                for factor in product.iter() {
                    collect(factor, exponent, regulator, rewrite, number, bases)?;
                }
            }
            AtomView::Pow(power) => {
                let power_exponent = rational(power.get_exp())?;
                if !power_exponent.is_integer() {
                    return None;
                }
                let power_exponent = power_exponent.numerator().to_i64()?;
                collect(
                    power.get_base(),
                    exponent.checked_mul(power_exponent)?,
                    regulator,
                    rewrite,
                    number,
                    bases,
                )?;
            }
            _ => return None,
        }
        Some(())
    }
    let mut number = Rational::one();
    let mut bases = BTreeMap::new();
    collect(view, 1, regulator, true, &mut number, &mut bases)?;
    bases.retain(|_, exponent| *exponent != 0);
    Some((number, bases))
}

/// Deterministic, well spread sample value of variable `index` at `point`.
/// `generic` (tensor grammar) draws each value independently; otherwise the
/// plain grammar's original points (each variable a quadratic in the point).
fn sample_value(index: usize, point: usize, generic: bool) -> Rational {
    let numerator = if generic {
        let mut z = ((index as u64) << 32 | point as u64).wrapping_add(0x9e37_79b9_7f4a_7c15);
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) % 999_983) as i64 + 1
    } else {
        7919 * (index as i64 + 1)
            + 104_729 * (point as i64 + 1)
            + (index as i64 + 3) * (point as i64 + 5) * (point as i64 + 7)
    };
    Rational::new(numerator, 1_000_003)
}

/// Polynomial or rational function of plain variables with rational numbers
/// and integer exponents. Function atoms and non-rational numbers are refused.
fn is_plain(view: AtomView) -> bool {
    match view {
        AtomView::Num(_) => rational(view).is_some(),
        AtomView::Var(_) => true,
        AtomView::Fun(_) => false,
        AtomView::Add(sum) => sum.iter().all(is_plain),
        AtomView::Mul(product) => product.iter().all(is_plain),
        AtomView::Pow(power) => {
            rational(power.get_exp()).is_some_and(|exponent| exponent.is_integer())
                && is_plain(power.get_base())
        }
    }
}

/// A loop momentum combination: rational multiples and sums of `k(i)`.
fn is_loop_vector(view: AtomView) -> bool {
    match view {
        AtomView::Num(_) => rational(view).is_some(),
        AtomView::Fun(function) => {
            function.get_symbol() == S.k
                && function.get_nargs() == 1
                && function.iter().all(|axis| rational(axis).is_some())
        }
        AtomView::Add(sum) => sum.iter().all(is_loop_vector),
        AtomView::Mul(product) => product.iter().all(is_loop_vector),
        AtomView::Var(_) | AtomView::Pow(_) => false,
    }
}

/// Degree in loop scalar products of a homogeneous factor with rational
/// coefficients, or `None` outside that grammar.
fn scalar_product_degree(view: AtomView) -> Option<u32> {
    match view {
        AtomView::Num(_) => rational(view).map(|_| 0),
        AtomView::Fun(function) => (function.get_symbol() == S.dot
            && function.get_nargs() == 2
            && function.iter().all(is_loop_vector))
        .then_some(1),
        AtomView::Var(_) => None,
        AtomView::Add(sum) => {
            let mut degree = None;
            for term in sum.iter() {
                let term = scalar_product_degree(term)?;
                if degree.is_some_and(|degree| degree != term) {
                    return None;
                }
                degree = Some(term);
            }
            degree
        }
        AtomView::Mul(product) => product.iter().try_fold(0u32, |sum, factor| {
            sum.checked_add(scalar_product_degree(factor)?)
        }),
        AtomView::Pow(power) => {
            let exponent = rational(power.get_exp())?;
            if !exponent.is_integer() || exponent.is_negative() {
                return None;
            }
            let exponent = u32::try_from(exponent.numerator().to_i64()?).ok()?;
            scalar_product_degree(power.get_base())?.checked_mul(exponent)
        }
    }
}

/// Largest integer exponent magnitude [`power`] evaluates; a larger one is
/// left to the full lowering.
const MAX_EVALUATED_EXPONENT: u64 = 4096;

/// Largest bit length of the numerator or the denominator of an exact value
/// that [`evaluate`] and [`power`] produce; a larger one (a nested power, say)
/// is left to the full lowering. Every operand is within the bound, so an
/// operation's result before this check has at most about twice its bits,
/// and a power above it is refused before its digits are allocated.
const MAX_EVALUATED_BITS: u64 = 1 << 18;

/// The larger bit length of the numerator and the denominator of `value`.
fn bit_length(value: &Rational) -> u64 {
    value
        .numerator_ref()
        .significant_bits()
        .max(value.denominator_ref().significant_bits())
}

/// `value`, or `None` above [`MAX_EVALUATED_BITS`].
fn bounded(value: Rational) -> Option<Rational> {
    (bit_length(&value) <= MAX_EVALUATED_BITS).then_some(value)
}

/// `total + value * weight`, or `None` when the product or the sum exceeds
/// [`MAX_EVALUATED_BITS`].
fn add_product(total: &Rational, value: &Rational, weight: &Rational) -> Option<Rational> {
    bounded(total + &bounded(value * weight)?)
}

/// `base^exponent` exactly, or `None` for a negative power of zero, an
/// exponent above [`MAX_EVALUATED_EXPONENT`] in magnitude, or a power that
/// could exceed [`MAX_EVALUATED_BITS`].
fn power(base: &Rational, exponent: i64) -> Option<Rational> {
    let magnitude = exponent.unsigned_abs();
    if magnitude > MAX_EVALUATED_EXPONENT || (exponent < 0 && base.is_zero()) {
        return None;
    }
    // A number below 2^b has its m-th power below 2^(b m): checked before
    // the power is computed.
    if bit_length(base).checked_mul(magnitude)? > MAX_EVALUATED_BITS {
        return None;
    }
    let value = base.pow(magnitude);
    Some(if exponent < 0 { value.inv() } else { value })
}

/// Largest number of terms of the numerator or the denominator that
/// [`fraction_size`] admits for `together`.
const MAX_TOGETHER_TERMS: u64 = 1 << 14;

/// Largest total degree of the numerator or the denominator that
/// [`fraction_size`] admits for `together`.
const MAX_TOGETHER_DEGREE: u64 = 256;

/// Largest coefficient bit length (of the sum of the absolute values of the
/// integer coefficients) of the numerator or the denominator that
/// [`fraction_size`] admits for `together`.
const MAX_TOGETHER_BITS: u64 = 1 << 12;

/// Largest number of terms that [`expansion`] admits for `expand` or
/// `expand_in(dot)`.
const MAX_EXPANDED_TERMS: u64 = 1 << 18;

/// Largest bit length of the numerator or the denominator of a coefficient
/// of an expanded term that [`expansion`] admits.
const MAX_EXPANDED_BITS: u64 = MAX_EVALUATED_BITS;

/// Largest total size of the coefficients (number of terms times the bits
/// of a coefficient, at least a machine word each) that [`expansion`]
/// admits: 4 MiB.
const MAX_EXPANDED_TOTAL_BITS: u64 = 1 << 25;

/// Largest total size of an expansion (number of terms times the bits of a
/// term: its coefficient and its other factors) that [`expansion`] admits:
/// 128 MiB.
const MAX_EXPANDED_FOOTPRINT_BITS: u64 = 1 << 30;

/// The bits that Symbolica's encoding (`atom/representation.rs`) adds around
/// the parts of a power, a sum or a product, rounded up to 16 bytes: a power
/// adds its tag and its exponent, a number of at most 11 bytes for any `i64`
/// (`Pow::set_from_base_and_exp`), and a sum or a product its tag and its
/// packed argument count and byte length, at most 10 bytes below 4 GiB. A
/// rational coefficient takes at most 13 bytes more than its
/// [`Expansion::coefficient_bits`]: its tag, that of its packed form, and
/// either at most 16 bytes for a numerator and a denominator of one machine
/// word each, or, for multi-precision ones, their packed byte lengths and
/// their bytes. Normalization raises each factor of a product separately to
/// the power of an enclosing multinomial term (`(∏ᵢ fᵢ)^p` becomes `∏ᵢ fᵢ^p`,
/// `normalize.rs:1008`), so every factor of a term can carry its own power:
/// [`Expansion::width`] charges each one these bits, and
/// [`Expansion::footprint`] charges them twice per term (its product and its
/// coefficient) and once for the sum of the terms.
const FRAME_BITS: u64 = 128;

/// Largest number of steps of Symbolica's recursive expansion that
/// [`expansion`] admits for `expand` or `expand_in(dot)` ([`Expansion`]): 64
/// per term at the term limit, so that expanding again the terms of a power of
/// a sum stays admitted, while nested inverses whose expansion doubles at
/// every level (with linearly many terms) are refused.
const MAX_EXPANSION_WORK: u64 = 1 << 24;

/// The steps of expanding again each atom of a factor of a normalized product
/// ([`leaf_reexpansion`]): the test for `dot` of the product, that of the
/// factor, and the expansion of the factor, which tests its base again.
const LEAF_REEXPANSION: u64 = 3;

/// [`Expansion::reexpansion`] of a subexpression of `nodes` atoms that the
/// expansion leaves whole (a number, a variable, a function, or with
/// `expand_in(dot)` a subexpression without `dot` raised whole,
/// [`DotFree::whole`], whose products are raised factor by factor,
/// [`DotFree::reexpansion`]).
/// Normalization raises it to the power of an enclosing multinomial term
/// (`normalize.rs:1008`), two atoms more, which `expand_in(dot)` tests for
/// `dot` in the product (`expand.rs:198`), again in the power and once more in
/// its base: [`LEAF_REEXPANSION`] walks through the `nodes + 2` atoms, and
/// [`LEAF_REEXPANSION`] steps for the power, its base and its exponent. A
/// function of one atom has 12, against the 6 to 9 atoms of its tests and its
/// steps, and a scalar product of 5 atoms 24.
fn leaf_reexpansion(nodes: u64) -> Option<u64> {
    nodes
        .checked_add(2)?
        .checked_mul(LEAF_REEXPANSION)?
        .checked_add(LEAF_REEXPANSION)
}

/// [`Expansion::expanded`] of a subexpression of `nodes` atoms that the
/// expansion leaves whole, or splits into `terms` parts of these atoms: each
/// part with the power and the exponent that an enclosing power puts around it.
fn leaf_expanded(nodes: u64, terms: u64) -> Option<u64> {
    nodes.checked_add(terms.checked_mul(2)?)
}

/// The bits of `view` as a factor of a term of an expansion that leaves it
/// whole: its encoded bytes and the power that an enclosing power can put
/// around it ([`FRAME_BITS`]).
fn frame_width(view: AtomView) -> Option<u64> {
    u64::try_from(view.get_byte_size())
        .ok()?
        .checked_mul(8)?
        .checked_add(FRAME_BITS)
}

/// `C(terms + exponent - 1, exponent)`, the number of monomials of the
/// `exponent`-th power of a sum of `terms` monomials, or `None` above `limit`.
fn power_terms(terms: u64, exponent: u64, limit: u64) -> Option<u64> {
    if terms <= 1 || exponent == 0 {
        return Some(1);
    }
    let top = terms.checked_add(exponent)? - 1;
    let mut count = 1u128;
    // count = C(top, step + 1) after each step: an exact division.
    for step in 0..exponent.min(terms - 1) {
        count = count * u128::from(top - step) / u128::from(step + 1);
        if count > u128::from(limit) {
            return None;
        }
    }
    u64::try_from(count).ok()
}

/// `ceil(log2(count))`: the bits that adding up `count` numbers of at most
/// `2^b` in magnitude adds to `b`.
fn ceil_log2(count: u64) -> u64 {
    match count {
        0 | 1 => 0,
        count => u64::from(u64::BITS - (count - 1).leading_zeros()),
    }
}

/// Bit lengths of a sum of rationals brought to their common denominator,
/// as normalization merges them (`a/P + b/Q = (a Q + b P) / (P Q)`): with
/// summands of numerators at most `2^nᵢ` and denominators at most `2^dᵢ` in
/// magnitude, the denominator is at most `2^d` with `d = Σ dᵢ`, and the
/// numerator `Σ aᵢ d/dᵢ` at most `2^(max(nᵢ - dᵢ) + d + ceil(log2 k))` for
/// `k` summands. Sums of unit coefficients add only `ceil(log2 k)` bits.
#[derive(Clone, Copy, Debug, Default)]
struct RationalSum {
    count: u64,
    denominator: u64,
    /// `max(nᵢ - dᵢ)` over the summands so far.
    excess: Option<i128>,
}

impl RationalSum {
    /// The sum with one more summand of `numerator` and `denominator` bits.
    fn add(self, numerator: u64, denominator: u64) -> Option<Self> {
        let excess = i128::from(numerator) - i128::from(denominator);
        Some(Self {
            count: self.count.checked_add(1)?,
            denominator: self.denominator.checked_add(denominator)?,
            excess: Some(self.excess.map_or(excess, |known| known.max(excess))),
        })
    }

    /// `(numerator, denominator)` bits of the sum.
    fn bits(self) -> Option<(u64, u64)> {
        let numerator =
            self.excess? + i128::from(self.denominator) + i128::from(ceil_log2(self.count));
        Some((u64::try_from(numerator.max(0)).ok()?, self.denominator))
    }
}

/// The atoms of `view`, also inside the arguments of its functions, or `None`
/// above [`MAX_EXPANSION_WORK`]. `expand_in(dot)` tests every subexpression
/// it visits for the symbol `dot` (`contains_literally_or_as_symbol`,
/// `id.rs`), which walks into function arguments, so a function atom costs
/// its whole size at each visit.
fn atom_nodes(view: AtomView) -> Option<u64> {
    let mut nodes = 0u64;
    view.visitor(&mut |_| {
        nodes = nodes.saturating_add(1);
        nodes <= MAX_EXPANSION_WORK
    });
    (nodes <= MAX_EXPANSION_WORK).then_some(nodes)
}

/// Upper bounds on a polynomial with integer coefficients in expanded form:
/// its number of terms, its total degree, and the bit length of the sum of the
/// absolute values of its coefficients (a bound on each coefficient that is
/// subadditive under sums and submultiplicative under products).
#[derive(Clone, Copy, Debug)]
struct Size {
    terms: u64,
    degree: u64,
    bits: u64,
}

impl Size {
    fn term(degree: u64, bits: u64) -> Self {
        Self {
            terms: 1,
            degree,
            bits,
        }
    }

    /// These bounds, or `None` above the `together` limits.
    fn within(self) -> Option<Self> {
        (self.terms <= MAX_TOGETHER_TERMS
            && self.degree <= MAX_TOGETHER_DEGREE
            && self.bits <= MAX_TOGETHER_BITS)
            .then_some(self)
    }

    fn times(self, other: Self) -> Option<Self> {
        Self {
            terms: self.terms.checked_mul(other.terms)?,
            degree: self.degree.checked_add(other.degree)?,
            bits: self.bits.checked_add(other.bits)?,
        }
        .within()
    }

    fn pow(self, exponent: u64) -> Option<Self> {
        Self {
            terms: power_terms(self.terms, exponent, MAX_TOGETHER_TERMS)?,
            degree: self.degree.checked_mul(exponent)?,
            bits: self.bits.checked_mul(exponent)?,
        }
        .within()
    }

    fn sum(sizes: &[Self]) -> Option<Self> {
        let mut total = Self {
            terms: 0,
            degree: 0,
            bits: 0,
        };
        for size in sizes {
            total.terms = total.terms.checked_add(size.terms)?;
            total.degree = total.degree.max(size.degree);
            total.bits = total.bits.max(size.bits);
        }
        // A sum of n coefficients below 2^b lies below 2^(b + log2(n) + 1).
        let count = u64::try_from(sizes.len().max(1)).ok()?;
        total.bits = total.bits.checked_add(u64::from(count.ilog2()) + 1)?;
        total.within()
    }
}

/// Upper bounds on the form that `together` gives an expression: a numerator
/// over the product of the denominator bases (each base atom with its power
/// and the bounds of its polynomial) and an integer `constant`.
#[derive(Clone, Debug)]
struct FractionSize {
    numerator: Size,
    denominator: BTreeMap<Atom, (u64, Size)>,
    constant: Integer,
}

impl FractionSize {
    /// Bounds of the expanded denominator; the integer constant is bounded
    /// even without denominator bases.
    fn denominator(&self) -> Option<Size> {
        self.denominator.values().try_fold(
            Size::term(0, self.constant.significant_bits()).within()?,
            |size, (exponent, base)| size.times(base.pow(*exponent)?),
        )
    }
}

/// Upper bounds on the expanded numerator and denominator that `together`
/// produces for `view`, or `None` above the limits of [`Size::within`], above
/// [`MAX_EVALUATED_EXPONENT`] or outside rational expressions with integer
/// powers. Variables and function atoms are indeterminates; a sum is brought
/// to the product of its terms' distinct denominator bases at their highest
/// powers and the lcm of their integer denominators, each numerator times its
/// missing factors. The estimate is linear in the size of `view`, so it bounds
/// the work of `together` (expansion, multiplication, gcd) before it starts.
/// A built-in function anywhere in `view` is refused: normalization does not
/// keep it an indeterminate ([`contains_builtin_function`]).
fn fraction_size(view: AtomView) -> Option<FractionSize> {
    if contains_builtin_function(view) {
        return None;
    }
    bounded_fraction(view)
}

/// [`fraction_size`] of a `view` without built-in functions.
fn bounded_fraction(view: AtomView) -> Option<FractionSize> {
    let fraction = match view {
        AtomView::Num(_) => {
            let value = rational(view)?;
            FractionSize {
                numerator: Size::term(0, value.numerator_ref().significant_bits()),
                denominator: BTreeMap::new(),
                constant: value.denominator(),
            }
        }
        AtomView::Var(_) | AtomView::Fun(_) => FractionSize {
            numerator: Size::term(1, 0),
            denominator: BTreeMap::new(),
            constant: Integer::one(),
        },
        AtomView::Mul(product) => {
            let mut total = FractionSize {
                numerator: Size::term(0, 0),
                denominator: BTreeMap::new(),
                constant: Integer::one(),
            };
            for factor in product.iter() {
                let factor = bounded_fraction(factor)?;
                total.numerator = total.numerator.times(factor.numerator)?;
                // Checked before the product is allocated.
                if total
                    .constant
                    .significant_bits()
                    .checked_add(factor.constant.significant_bits())?
                    > MAX_TOGETHER_BITS
                {
                    return None;
                }
                total.constant = &total.constant * &factor.constant;
                for (base, (exponent, size)) in factor.denominator {
                    let entry = total.denominator.entry(base).or_insert((0, size));
                    entry.0 = entry.0.checked_add(exponent)?;
                }
                total.denominator()?;
            }
            total
        }
        AtomView::Add(sum) => {
            let terms = sum
                .iter()
                .map(bounded_fraction)
                .collect::<Option<Vec<_>>>()?;
            let mut denominator = BTreeMap::<Atom, (u64, Size)>::new();
            let mut constant = Integer::one();
            for term in &terms {
                // Both operands are within the bound, so the lcm has at most
                // twice its bits before this check.
                constant = constant.lcm(&term.constant);
                if constant.significant_bits() > MAX_TOGETHER_BITS {
                    return None;
                }
                for (base, (exponent, size)) in &term.denominator {
                    let entry = denominator.entry(base.clone()).or_insert((0, *size));
                    entry.0 = entry.0.max(*exponent);
                }
            }
            let common = FractionSize {
                numerator: Size::term(0, 0),
                denominator,
                constant,
            };
            common.denominator()?;
            let numerators = terms
                .iter()
                .map(|term| {
                    let cofactor = (&common.constant / &term.constant).significant_bits();
                    let mut numerator = term.numerator.times(Size::term(0, cofactor))?;
                    for (base, (exponent, size)) in &common.denominator {
                        let own = term.denominator.get(base).map_or(0, |(own, _)| *own);
                        numerator = numerator.times(size.pow(exponent - own)?)?;
                    }
                    Some(numerator)
                })
                .collect::<Option<Vec<_>>>()?;
            FractionSize {
                numerator: Size::sum(&numerators)?,
                ..common
            }
        }
        AtomView::Pow(pow) => {
            let exponent = rational(pow.get_exp())?;
            if !exponent.is_integer() {
                return None;
            }
            let exponent = exponent.numerator().to_i64()?;
            let magnitude = exponent.unsigned_abs();
            if magnitude > MAX_EVALUATED_EXPONENT {
                return None;
            }
            let base = bounded_fraction(pow.get_base())?;
            if exponent >= 0 {
                if base.constant.significant_bits().checked_mul(magnitude)? > MAX_TOGETHER_BITS {
                    return None;
                }
                FractionSize {
                    numerator: base.numerator.pow(magnitude)?,
                    denominator: base
                        .denominator
                        .into_iter()
                        .map(|(atom, (power, size))| {
                            Some((atom, (power.checked_mul(magnitude)?, size)))
                        })
                        .collect::<Option<_>>()?,
                    constant: base.constant.pow(magnitude),
                }
            } else {
                // The base's numerator becomes a denominator base, its
                // denominator (with its integer constant) a numerator.
                FractionSize {
                    numerator: base.denominator()?.pow(magnitude)?,
                    denominator: BTreeMap::from([(
                        pow.get_base().to_owned(),
                        (magnitude, base.numerator),
                    )]),
                    constant: Integer::one(),
                }
            }
        }
    };
    fraction.denominator()?;
    Some(fraction)
}

/// `b` with `|value| <= 2^b`: zero for a magnitude of at most one.
fn magnitude_bits(value: &Integer) -> u64 {
    match value.significant_bits() {
        0 | 1 => 0,
        bits => bits,
    }
}

/// Upper bounds on an expression in expanded form, term by term as the
/// expansion produces them (before like terms merge): the number of terms,
/// bit lengths `numerator` and `denominator` with a common denominator of all
/// rational coefficients at most `2^denominator` and the absolute values of
/// the coefficients times it summing to at most `2^numerator`, and the bits
/// `width` of the other factors of a term (their encoded atoms, each with the
/// power that an enclosing power can put around it, [`FRAME_BITS`]), on
/// average: `terms` times `width` bounds the bits of the other factors of all
/// terms. Like terms that merge keep that common denominator and that sum, so
/// every coefficient of the merged form, also raised by an enclosing power, is
/// within the bit lengths too: a sum adds the bits of the denominators of its
/// summands ([`Expansion::sum`]), a product those of its factors, and a power
/// multiplies them by its exponent.
///
/// `work` bounds the steps (calls of `expand_no_norm`) of Symbolica's
/// recursive expansion (`src/expand.rs`), which can far exceed the terms: a
/// power of a sum normalizes each multinomial term and expands it again
/// (`expand.rs:325`), and so again each inverse sum `S^-m` in it, expanding
/// `S` and the multinomial terms of `S^m`. With `F₀ = D₂` and
/// `Fₙ₊₁ = (D₁ + Fₙ)^-1`, `F₄₀` has 41 terms but about `2^40` steps.
#[derive(Clone, Copy, Debug)]
struct Expansion {
    terms: u64,
    numerator: u64,
    denominator: u64,
    width: u64,
    /// The steps of the expansion: one per atom it visits, a sum and a
    /// product with their parts, a product one more per distributed term
    /// (`expand.rs:414`, distributed terms are not expanded again), and a
    /// power as in [`Self::pow`]. With `expand_in(dot)`, also the atoms of
    /// its tests for `dot` ([`Self::tested`]).
    work: u64,
    /// The steps of expanding again, in a normalized product of powers of
    /// terms of the expansion (a multinomial term of an enclosing power of a
    /// sum), the factors that one of these terms contributes, besides the
    /// step of the product itself: [`leaf_reexpansion`] for each leaf of the
    /// term and, for each inverse sum `S^-1` in it, with `S` the expansion of
    /// a power of `t` terms, `a` atoms ([`Self::expanded`]) and this bound
    /// `r`, `3 + 4 (a + 3) + (t + 1) (1 + r)`: the power `S^-m`, its base and
    /// its exponent, the four tests for `dot` that walk through it (in the
    /// product, in the power, in its base and in the terms of its base,
    /// `expand.rs:198,247`), `S` expanded again (`1 + t (1 + r)`) and a share
    /// of `1 + r` of each multinomial term of `S^m`, which an enclosing power
    /// counts among its own terms. Like [`Self::width`], the largest over the
    /// summands of a sum, the sum over the factors of a product, and for a
    /// power that of its base times the exponent, at most the terms of the
    /// base: a multinomial term multiplies the powers of at most that many
    /// terms of the base, and normalization merges the powers of one atom.
    /// The bound counts the terms of a sum individually where `expand_in(dot)`
    /// groups those without `dot` into one factor (`expand.rs:233`), whose
    /// steps the multinomial terms of the bound that raise each of them alone
    /// cover.
    reexpansion: u64,
    /// The atoms of the expression before its expansion, also inside the
    /// arguments of its functions ([`atom_nodes`]): those that a test for
    /// `dot` of `expand_in(dot)` walks through ([`Self::tested`]).
    nodes: u64,
    /// The atoms of the terms of the expansion, also inside the arguments of
    /// their functions, before like terms merge: two for the product and the
    /// coefficient of each term, and its factors, each with the power and the
    /// exponent that an enclosing power puts around it ([`leaf_expanded`]).
    /// The expanded expression has at most one atom more, its sum. Additive
    /// over sums; the distributed terms of a product of factors with `tᵢ`
    /// terms of `aᵢ` atoms have `Σᵢ aᵢ Π_{j≠i} tⱼ` atoms in their factors
    /// ([`Self::times`]); and a term of a base of `t` terms is a factor of
    /// `C(t + e - 2, e - 1)` multinomial terms of its `e`-th power
    /// ([`Self::pow`]). An inverse sum `S^-1` keeps the terms of `S` in the
    /// bound, which an enclosing power raises as the terms of `S^m`, so it
    /// has the atoms of `S`, three more for the power, its exponent and the
    /// sum, and two more per term of `S` for the product and the coefficient
    /// of each multinomial term of `S^m`: `C(t + m - 1, m)` is at most
    /// `t C(t + m - 2, m - 1)`.
    expanded: u64,
}

impl Expansion {
    /// One term with the rational `coefficient` and other factors of `width`
    /// bits ([`frame_width`] of an atom that the expansion leaves whole, or
    /// zero for none).
    fn term(coefficient: &Rational, width: u64) -> Option<Self> {
        Self {
            terms: 1,
            numerator: magnitude_bits(coefficient.numerator_ref()),
            denominator: magnitude_bits(coefficient.denominator_ref()),
            width,
            work: 1,
            reexpansion: leaf_reexpansion(1)?,
            nodes: 1,
            expanded: leaf_expanded(1, 1)?,
        }
        .within()
    }

    /// The empty product: the step and the atom of a product itself, and the
    /// product and the coefficient of its term.
    fn unit() -> Self {
        Self {
            terms: 1,
            numerator: 0,
            denominator: 0,
            width: 0,
            work: 1,
            reexpansion: 0,
            nodes: 1,
            expanded: 2,
        }
    }

    /// The bits of the coefficient of a term, at least a machine word.
    fn coefficient_bits(self) -> Option<u64> {
        Some(self.numerator.checked_add(self.denominator)?.max(64))
    }

    /// The bits of the whole expression: its sum of terms, each a product of
    /// its coefficient and its other factors ([`FRAME_BITS`]).
    fn footprint(self) -> Option<u64> {
        let term = self
            .coefficient_bits()?
            .checked_add(self.width)?
            .checked_add(2 * FRAME_BITS)?;
        self.terms.checked_mul(term)?.checked_add(FRAME_BITS)
    }

    /// The atoms of the expanded expression: its terms and their sum.
    fn expanded_nodes(self) -> Option<u64> {
        self.expanded.checked_add(1)
    }

    /// These bounds, or `None` above the expansion limits.
    fn within(self) -> Option<Self> {
        (self.terms <= MAX_EXPANDED_TERMS
            && self.numerator <= MAX_EXPANDED_BITS
            && self.denominator <= MAX_EXPANDED_BITS
            && self.terms.checked_mul(self.coefficient_bits()?)? <= MAX_EXPANDED_TOTAL_BITS
            && self.footprint()? <= MAX_EXPANDED_FOOTPRINT_BITS
            && self.work <= MAX_EXPANSION_WORK
            && self.reexpansion <= MAX_EXPANSION_WORK
            && self.nodes <= MAX_EXPANSION_WORK)
            .then_some(self)
    }

    /// With `in_dots`, these bounds with the tests for `dot` of
    /// `expand_in(dot)` in the expression (a sum, a product or a power):
    /// [`Self::nodes`] and the `expanded` atoms of its expanded parts; `None`
    /// above the expansion limits. Before it expands one, `expand_no_norm`
    /// tests it for `dot` (`expand.rs:198`, `contains_literally_or_as_symbol`,
    /// `id.rs`), walking through all its atoms when `dot` comes last. A
    /// product then tests each expanded factor that is a sum
    /// (`expand.rs:402`), and a power each term of its expanded base
    /// (`expand.rs:247`): `expanded` is the [`Self::expanded_nodes`] of those
    /// factors or of that base, which their expansion can make far larger
    /// than their atoms (`F (D + x₁ + … + x₁₈₀) - F D` expands to 180 copies
    /// of `F`). Every enclosing sum, product and power tests the expression
    /// again, so these walks grow with its depth: quadratically for a chain of
    /// nested sums and products around one large function. The multinomial
    /// terms of an enclosing power that are expanded again are products of
    /// powers of leaves and of inverse sums of the expanded base, without the
    /// nesting of the expression: their tests are within
    /// [`Self::reexpansion`] ([`leaf_reexpansion`]).
    fn tested(self, in_dots: bool, expanded: u64) -> Option<Self> {
        if !in_dots {
            return self.within();
        }
        Self {
            work: self.work.checked_add(self.nodes)?.checked_add(expanded)?,
            ..self
        }
        .within()
    }

    /// The distributed product, a factor of a product (one step per
    /// distributed term).
    fn times(self, other: Self) -> Option<Self> {
        let terms = self.terms.checked_mul(other.terms)?;
        Self {
            terms,
            numerator: self.numerator.checked_add(other.numerator)?,
            denominator: self.denominator.checked_add(other.denominator)?,
            width: self.width.checked_add(other.width)?,
            work: self.work.checked_add(other.work)?.checked_add(terms)?,
            reexpansion: self.reexpansion.checked_add(other.reexpansion)?,
            nodes: self.nodes.checked_add(other.nodes)?,
            expanded: self
                .expanded
                .checked_mul(other.terms)?
                .checked_add(other.expanded.checked_mul(self.terms)?)?,
        }
        .within()
    }

    /// The `exponent`-th power by the multinomial theorem: a term is a
    /// multinomial coefficient times a product of powers of at most
    /// `exponent` distinct terms. Over the common denominator raised to the
    /// power, the absolute values of its coefficients, multinomial
    /// coefficients included, sum to the power of those of the base, so the
    /// bit lengths multiply by the exponent.
    ///
    /// Its steps (`expand.rs:204-330`): the power, its base, and its exponent
    /// (a number); a single term is raised factor by factor and normalized,
    /// not expanded again, while a sum normalizes each multinomial term and
    /// expands it again, at most `1 + reexpansion` steps per term of the
    /// power ([`Self::reexpansion`] of the power). A normalized multinomial
    /// term has leaves and inverse sums of the base only, and the multinomial
    /// terms of the powers `S^m` of its inverse sums that it expands again
    /// number, over all its multinomial terms, at most the terms of the
    /// power: they are counted among them, and a product of counts of at
    /// least two bounds their sum.
    fn pow(self, exponent: u64) -> Option<Self> {
        let terms = power_terms(self.terms, exponent, MAX_EXPANDED_TERMS)?;
        // The distinct terms of the base in a multinomial term.
        let factors = exponent.min(self.terms);
        let reexpansion = self.reexpansion.checked_mul(factors)?;
        let again = match self.terms {
            0 | 1 => 0,
            _ => terms.checked_mul(reexpansion.checked_add(1)?)?,
        };
        // The multinomial terms that have a given term of the base as a
        // factor: those of the power `exponent - 1`.
        let sharing = match exponent {
            0 => 0,
            _ => power_terms(self.terms, exponent - 1, MAX_EXPANDED_TERMS)?,
        };
        Self {
            terms,
            numerator: self.numerator.checked_mul(exponent)?,
            denominator: self.denominator.checked_mul(exponent)?,
            // Each factor of a term of the base has the bits of its own power
            // in `width` already ([`FRAME_BITS`]).
            width: self.width.checked_mul(factors)?,
            work: self.work.checked_add(2)?.checked_add(again)?,
            reexpansion,
            // The power and its exponent.
            nodes: self.nodes.checked_add(2)?,
            expanded: terms
                .checked_mul(2)?
                .checked_add(self.expanded.checked_mul(sharing)?)?,
        }
        .within()
    }

    /// The sum: the terms of every summand, their coefficients brought to a
    /// common denominator ([`RationalSum`]: terms of different summands can
    /// be like terms that normalization merges, `(D₁ + 1) (x + 1/P) - x + 1/Q`
    /// has the term `1/P + 1/Q`), and the steps of the sum and of every
    /// summand.
    fn sum(summands: impl IntoIterator<Item = Self>) -> Option<Self> {
        let mut bits = RationalSum::default();
        let mut total = None::<Self>;
        for summand in summands {
            bits = bits.add(summand.numerator, summand.denominator)?;
            let (numerator, denominator) = bits.bits()?;
            total = Some(
                match total {
                    None => summand,
                    Some(total) => Self {
                        terms: total.terms.checked_add(summand.terms)?,
                        numerator,
                        denominator,
                        width: total.width.max(summand.width),
                        work: total.work.checked_add(summand.work)?,
                        reexpansion: total.reexpansion.max(summand.reexpansion),
                        nodes: total.nodes.checked_add(summand.nodes)?,
                        expanded: total.expanded.checked_add(summand.expanded)?,
                    },
                }
                .within()?,
            );
        }
        let total = total?;
        Self {
            work: total.work.checked_add(1)?,
            nodes: total.nodes.checked_add(1)?,
            ..total
        }
        .within()
    }
}

/// Whether `view` contains a function that Symbolica defines
/// ([`Symbol::is_builtin`]: `abs`, `exp`, `log`, `sin`, `cos`, `sqrt`,
/// `conj`, `if`, `coeff`, `arg`, `der`, ...), also inside the arguments of
/// another function. Normalization rewrites such functions in the expressions
/// that `expand` and `together` build, so they are not the indeterminates that
/// [`expansion`] and [`fraction_size`] assume: `abs(x)^(2k)` becomes `x^(2k)`
/// for a real `x` (`normalize.rs:1031`), exposing a sum that an enclosing
/// expansion expands again, and `abs`, `conj`, `log`, `if`, `coeff`, `sin`
/// and `cos` rewrite themselves or their arguments (`normalize.rs:1323-1560`).
/// (`exp` and `sqrt` normalize to powers, `normalize.rs:851,862`, refused for
/// their exponents.)
/// Built-in constants (`𝑒`, `𝜋`) are variables and stay admitted, as do the
/// functions of Vakint (`dot`, `k`, `p`, `g`, ...) and of the user.
fn contains_builtin_function(view: AtomView) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        found |= matches!(part, AtomView::Fun(function) if function.get_symbol().is_builtin());
        !found
    });
    found
}

/// Whether `view` contains the symbol `dot` (as a function or a variable),
/// as Symbolica's `expand_in(dot)` decides which subexpressions it expands.
fn contains_dot(view: AtomView) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        found |= match part {
            AtomView::Fun(function) => function.get_symbol() == S.dot,
            AtomView::Var(variable) => variable.get_symbol() == S.dot,
            _ => false,
        };
        !found
    });
    found
}

/// Upper bounds on a subexpression without `dot`, which `expand_in(dot)`
/// leaves whole but which the expansion around it can still take apart.
///
/// `expand_in(dot)` leaves a subexpression without `dot` as one factor, but
/// distributes the sums around it and normalizes the results, which can
/// expose any term of a sum in it (`(D₁ + 1) (x + N) - x` becomes
/// `D₁ (x + N) + N`) and raise it, or any factor of a product, to an
/// enclosing power, where normalization evaluates a numeric power
/// (`normalize.rs:983`) or an exact complex coefficient (`coefficient.rs`).
/// Normalization merges the exposed terms that are numbers or like terms
/// (`(D₁ + 1) (x + 1/P) - x + 1/Q` becomes `D₁ (x + 1/P) + 1/P + 1/Q`), so a
/// sum has the bits of its terms brought to a common denominator
/// ([`RationalSum`]), a product the sum of the bits of its factors, and a
/// power the bits of its base times its exponent, whichever part survives.
/// Function arguments are neither normalized again nor expanded, but
/// `expand_in(dot)` walks through them in its test for `dot`, so a function
/// counts all its atoms ([`atom_nodes`]).
#[derive(Clone, Copy, Debug)]
struct DotFree {
    /// Bit lengths with the numerator and the denominator of every numeric
    /// coefficient that normalization can take out of a part of the
    /// subexpression, or merge from the exposed terms of its sums, at most
    /// `2^numerator` and `2^denominator` in magnitude.
    numerator: u64,
    denominator: u64,
    /// Its atoms, also those inside the arguments of its functions
    /// ([`atom_nodes`]).
    nodes: u64,
    /// The most terms it can split into: a sum that the expansion leaves
    /// bare (a product with the term `1` of a distributed sum, or with the
    /// inverse of its other factors) becomes terms of the enclosing sum,
    /// which further factors multiply.
    terms: u64,
    /// [`Expansion::reexpansion`]: normalization raises a product to the
    /// power of an enclosing multinomial term factor by factor (`(∏ᵢ fᵢ)^p`
    /// becomes `∏ᵢ fᵢ^p`, `normalize.rs:1008`), each factor in its own power,
    /// so a product has the sum over its factors, a sum the largest over its
    /// terms (each raised alone once exposed), and each at least the
    /// [`leaf_reexpansion`] of its atoms (raised whole).
    reexpansion: u64,
    /// [`Expansion::expanded`]: its atoms, with the power and the exponent
    /// that an enclosing power puts around each of its factors (a product) or
    /// each of its exposed terms (a sum), and at least the [`leaf_expanded`]
    /// of its atoms and terms.
    expanded: u64,
    /// The bits of the subexpression as one factor of a term, with the power
    /// that an enclosing power can put around it, or around each factor of a
    /// product (`normalize.rs:1008`, [`FRAME_BITS`]): a leaf has its
    /// [`frame_width`], a product the sum over its factors and its own frame,
    /// a sum the sum over its terms, its own frame and that of its power, and
    /// a power that of its base. Each term that it splits into, a part of it,
    /// has at most these bits.
    encoded: u64,
    /// [`Expansion::width`] of the terms that it splits into, or of itself
    /// left whole: at least [`Self::encoded`] over [`Self::terms`], and for a
    /// sum also the bits of the terms that its own terms split into
    /// ([`Self::terms`] times [`Self::width`] each) over all of them.
    width: u64,
}

impl DotFree {
    /// A number, a variable or a function, or `None` for a number that is
    /// not rational or above [`MAX_EVALUATED_BITS`], or atoms above
    /// [`MAX_EXPANSION_WORK`].
    fn leaf(view: AtomView) -> Option<Self> {
        let (numerator, denominator) = match view {
            AtomView::Num(_) => {
                let value = bounded(rational(view)?)?;
                (
                    magnitude_bits(value.numerator_ref()),
                    magnitude_bits(value.denominator_ref()),
                )
            }
            _ => (0, 0),
        };
        let nodes = atom_nodes(view)?;
        let encoded = frame_width(view)?;
        Self {
            numerator,
            denominator,
            nodes,
            terms: 1,
            reexpansion: leaf_reexpansion(nodes)?,
            expanded: leaf_expanded(nodes, 1)?,
            encoded,
            width: encoded,
        }
        .within()
    }

    /// The sum of `terms`.
    fn sum(terms: impl IntoIterator<Item = Self>) -> Option<Self> {
        let mut bits = RationalSum::default();
        // The bits of the terms that its terms split into.
        let mut split = 0u64;
        // The sum itself, with its frame and that of its power.
        let mut total = Self {
            numerator: 0,
            denominator: 0,
            nodes: 1,
            terms: 0,
            reexpansion: 0,
            expanded: 1,
            encoded: 2 * FRAME_BITS,
            width: 0,
        };
        for term in terms {
            bits = bits.add(term.numerator, term.denominator)?;
            let (numerator, denominator) = bits.bits()?;
            split = split.checked_add(term.terms.checked_mul(term.width)?)?;
            total = Self {
                numerator,
                denominator,
                nodes: total.nodes.checked_add(term.nodes)?,
                terms: total.terms.checked_add(term.terms)?,
                reexpansion: total.reexpansion.max(term.reexpansion),
                expanded: total.expanded.checked_add(term.expanded)?,
                encoded: total.encoded.checked_add(term.encoded)?,
                width: 0,
            }
            .within()?;
        }
        Self {
            width: total.encoded.max(split).div_ceil(total.terms.max(1)),
            ..total
        }
        .whole()
    }

    /// The product of `factors`.
    fn product(factors: impl IntoIterator<Item = Self>) -> Option<Self> {
        let product = factors.into_iter().try_fold(
            // The product itself, with its frame.
            Self {
                numerator: 0,
                denominator: 0,
                nodes: 1,
                terms: 1,
                reexpansion: 0,
                expanded: 1,
                encoded: FRAME_BITS,
                width: 0,
            },
            |total, factor| {
                Self {
                    numerator: total.numerator.checked_add(factor.numerator)?,
                    denominator: total.denominator.checked_add(factor.denominator)?,
                    nodes: total.nodes.checked_add(factor.nodes)?,
                    // Only one factor can be left bare, and it splits
                    // within its own bounds.
                    terms: total.terms.max(factor.terms),
                    // Each factor is raised in its own power.
                    reexpansion: total.reexpansion.checked_add(factor.reexpansion)?,
                    expanded: total.expanded.checked_add(factor.expanded)?,
                    encoded: total.encoded.checked_add(factor.encoded)?,
                    width: 0,
                }
                .within()
            },
        )?;
        // A term that it splits into has a term of the bare factor, a part of
        // that factor, and the other factors whole.
        Self {
            width: product.encoded,
            ..product
        }
        .whole()
    }

    /// The `exponent`-th power of `base`, a sum if `sum`.
    fn power(base: Self, exponent: i64, sum: bool) -> Option<Self> {
        let magnitude = exponent.unsigned_abs();
        let (numerator, denominator) = match (exponent < 0, sum) {
            (false, _) => (base.numerator, base.denominator),
            // An inverse sum keeps its coefficients on either side.
            (true, true) => {
                let bits = base.numerator.max(base.denominator);
                (bits, bits)
            }
            (true, false) => (base.denominator, base.numerator),
        };
        Self {
            numerator: numerator.checked_mul(magnitude)?,
            denominator: denominator.checked_mul(magnitude)?,
            // The power, its base and its exponent.
            nodes: base.nodes.checked_add(2)?,
            terms: base.terms,
            // An enclosing power distributes over the factors of a product
            // base, each in its own power, and merges with this power
            // otherwise.
            reexpansion: base.reexpansion,
            expanded: base.expanded,
            // The power of a product is the product of the powers of its
            // factors, and that of another base merges with an enclosing one:
            // its frame is that of its base or of each of its factors.
            encoded: base.encoded,
            width: base.width,
        }
        .whole()
    }

    /// These bounds with at least the [`leaf_reexpansion`] and the
    /// [`leaf_expanded`] of all its atoms, as an enclosing power can raise the
    /// subexpression whole, or `None` above the limits of [`Self::within`].
    fn whole(self) -> Option<Self> {
        Self {
            reexpansion: self.reexpansion.max(leaf_reexpansion(self.nodes)?),
            expanded: self.expanded.max(leaf_expanded(self.nodes, self.terms)?),
            ..self
        }
        .within()
    }

    /// These bounds, or `None` above [`MAX_EVALUATED_BITS`] or
    /// [`MAX_EXPANSION_WORK`].
    fn within(self) -> Option<Self> {
        (self.numerator <= MAX_EVALUATED_BITS
            && self.denominator <= MAX_EVALUATED_BITS
            && self.nodes <= MAX_EXPANSION_WORK
            && self.reexpansion <= MAX_EXPANSION_WORK
            && self.expanded <= MAX_EXPANSION_WORK)
            .then_some(self)
    }

    /// [`Expansion`] of a subexpression with these bounds under
    /// `expand_in(dot)`: its worst coefficient bits, the terms it can split
    /// into with their [`Self::width`], work for each of its atoms, as the
    /// test for `dot` of `expand_in(dot)` walks through all of it once,
    /// leaving it whole, and its [`Self::reexpansion`] and
    /// [`Self::expanded`], as normalization and expansion visit each factor
    /// of a power or a product of it again, each in its own power
    /// (`normalize.rs:1008`, `expand.rs:397`).
    fn expansion(self) -> Option<Expansion> {
        Expansion {
            terms: self.terms,
            numerator: self.numerator,
            denominator: self.denominator,
            width: self.width,
            work: self.nodes,
            reexpansion: self.reexpansion,
            nodes: self.nodes,
            expanded: self.expanded,
        }
        .within()
    }
}

/// The integer exponent of a power, or `None` for one that is not an integer
/// number of magnitude at most [`MAX_EVALUATED_EXPONENT`].
fn integer_exponent(exponent: AtomView) -> Option<i64> {
    let exponent = rational(exponent).filter(Rational::is_integer)?;
    let exponent = exponent.numerator().to_i64()?;
    (exponent.unsigned_abs() <= MAX_EVALUATED_EXPONENT).then_some(exponent)
}

/// Upper bounds ([`Expansion`]) on the result of `expand` on `view`, or with
/// `in_dots` of `expand_in(dot)`, and on the steps of that expansion, or
/// `None` above the limits of [`Expansion::within`] or above
/// [`MAX_EVALUATED_EXPONENT`]. It follows Symbolica's expansion
/// (`src/expand.rs`): a product distributes its expanded factors and a sum
/// expands its terms; a power with an integer exponent `e` expands its
/// expanded base to the power `|e|` (multinomial theorem, the multinomial
/// coefficients included), expanding each multinomial term again, and, for
/// `e < 0`, inverts that: a single term inverts its coefficient, and a sum
/// stays one factor but keeps its terms in the bound. An enclosing power or
/// product brings such inverses together (`(a + S^-1)^n` has the term
/// `S^-n`, which a power expands again), and the terms of the expanded `S^-1`
/// raised and multiplied as if they were terms bound the expansions of the
/// `S^-k` (`C(C(s+a-1, a)+b-1, b) >= C(s+ab-1, ab)` and
/// `C(s+a-1, a) C(s+b-1, b) >= C(s+a+b-1, a+b)` for `s` terms of `S`).
/// Function arguments are never expanded, but `expand_in(dot)` walks through
/// them in its test for `dot`, a step for each of their atoms
/// ([`atom_nodes`]), and tests every sum, product and power that it visits
/// ([`Expansion::tested`]). The terms of a sum are brought to a common
/// denominator ([`Expansion::sum`]), as like terms merge. `expand_in(dot)`
/// leaves a subexpression without the symbol `dot` as it is: one factor,
/// which the distribution and normalization around it can still split into
/// its terms or strip to one of them, whose numeric coefficient
/// normalization raises ([`DotFree`]).
///
/// A number that is not rational, a power whose exponent is not an integer
/// number, and a built-in function anywhere in `view`
/// ([`contains_builtin_function`]) are refused (`None`), as the grammar
/// refuses them anyway: normalization raises an exact complex coefficient
/// like a rational one, Symbolica expands an exponent before it tests it for
/// an integer, so that `4096 + (a+b)^2 - a^2 - 2*a*b - b^2` becomes one, and
/// normalization rewrites a built-in function, so that
/// `(D₅ + abs(abs(D₁) + abs(D₂) + abs(D₃) - 1))^4096` has the multinomial
/// terms `D₅^(4096-2k) (abs(D₁) + abs(D₂) + abs(D₃) - 1)^(2k)`, which it
/// expands again.
///
/// The estimate is a single pass over `view` ([`bounds`]), linear in its
/// size, so it bounds the work and the memory of the expansion before it
/// starts.
fn expansion(view: AtomView, in_dots: bool) -> Option<Expansion> {
    if contains_builtin_function(view) {
        return None;
    }
    bounded_expansion(view, in_dots)
}

/// [`expansion`] of a `view` without built-in functions.
fn bounded_expansion(view: AtomView, in_dots: bool) -> Option<Expansion> {
    bounds(view, in_dots)?.expansion()
}

/// [`bounds`] of a subexpression: with `in_dots`, one without `dot` keeps its
/// [`DotFree`] bounds until an enclosing subexpression with `dot` takes it
/// as a whole term or factor ([`DotFree::expansion`]).
#[derive(Clone, Copy, Debug)]
enum Bounds {
    Expanded(Expansion),
    DotFree(DotFree),
}

impl Bounds {
    /// The [`Expansion`] of the subexpression with these bounds.
    fn expansion(self) -> Option<Expansion> {
        match self {
            Self::Expanded(expansion) => Some(expansion),
            Self::DotFree(size) => size.expansion(),
        }
    }
}

/// [`Bounds`] of `view` for [`bounded_expansion`], in a single bottom-up pass:
/// whether a subexpression contains `dot` follows from its parts, and each
/// function is tested for `dot` once ([`contains_dot`]), so the pass is
/// linear in the size of `view` however deep it is.
fn bounds(view: AtomView, in_dots: bool) -> Option<Bounds> {
    /// The bounds of the parts of a subexpression.
    fn parts<'a>(parts: impl Iterator<Item = AtomView<'a>>, in_dots: bool) -> Option<Vec<Bounds>> {
        parts.map(|part| bounds(part, in_dots)).collect()
    }
    /// The [`DotFree`] bounds of all `parts`, or `None` if one has `dot`.
    fn dot_free(parts: &[Bounds]) -> Option<Vec<DotFree>> {
        parts
            .iter()
            .map(|part| match part {
                Bounds::DotFree(size) => Some(*size),
                Bounds::Expanded(_) => None,
            })
            .collect()
    }

    let expanded = match view {
        AtomView::Num(_) if in_dots => return DotFree::leaf(view).map(Bounds::DotFree),
        AtomView::Num(_) => Expansion::term(&rational(view)?, 0)?,
        AtomView::Var(variable) if in_dots && variable.get_symbol() != S.dot => {
            return DotFree::leaf(view).map(Bounds::DotFree);
        }
        AtomView::Var(_) => Expansion::term(&Rational::one(), frame_width(view)?)?,
        AtomView::Fun(_) if in_dots && !contains_dot(view) => {
            return DotFree::leaf(view).map(Bounds::DotFree);
        }
        // A step for each of its atoms: the test for `dot` of `expand_in(dot)`
        // walks through its arguments ([`atom_nodes`]).
        AtomView::Fun(_) => {
            let nodes = atom_nodes(view)?;
            Expansion {
                work: nodes,
                reexpansion: leaf_reexpansion(nodes)?,
                nodes,
                expanded: leaf_expanded(nodes, 1)?,
                ..Expansion::term(&Rational::one(), frame_width(view)?)?
            }
            .within()?
        }
        AtomView::Mul(product) => {
            let factors = parts(product.iter(), in_dots)?;
            if let Some(sizes) = dot_free(&factors) {
                return DotFree::product(sizes).map(Bounds::DotFree);
            }
            let factors = factors
                .into_iter()
                .map(Bounds::expansion)
                .collect::<Option<Vec<_>>>()?;
            // The test of each expanded factor that is a sum (`expand.rs:402`).
            let expanded = factors.iter().try_fold(0u64, |total, factor| {
                total.checked_add(factor.expanded_nodes()?)
            })?;
            factors
                .into_iter()
                .try_fold(Expansion::unit(), Expansion::times)?
                .tested(in_dots, expanded)?
        }
        AtomView::Add(sum) => {
            let terms = parts(sum.iter(), in_dots)?;
            if let Some(sizes) = dot_free(&terms) {
                return DotFree::sum(sizes).map(Bounds::DotFree);
            }
            Expansion::sum(
                terms
                    .into_iter()
                    .map(Bounds::expansion)
                    .collect::<Option<Vec<_>>>()?,
            )?
            .tested(in_dots, 0)?
        }
        AtomView::Pow(pow) => {
            let exponent = integer_exponent(pow.get_exp())?;
            let sum = matches!(pow.get_base(), AtomView::Add(_));
            let base = match bounds(pow.get_base(), in_dots)? {
                Bounds::DotFree(base) => {
                    return DotFree::power(base, exponent, sum).map(Bounds::DotFree);
                }
                Bounds::Expanded(base) => base,
            };
            let single = base.terms == 1;
            // A negative power expands the positive one before inverting it.
            let power = base.pow(exponent.unsigned_abs())?;
            let power = if exponent >= 0 {
                power
            } else if single {
                // A single term inverts its coefficient.
                Expansion {
                    numerator: power.denominator,
                    denominator: power.numerator,
                    ..power
                }
            } else {
                // The expanded power stays one factor under its inverse but
                // keeps its terms, which an enclosing power or product may
                // expand again; its coefficients go to either side. An inverse
                // sum, as `Expansion::reexpansion` and `Expansion::expanded`
                // count it.
                let coefficient = power.numerator.max(power.denominator);
                let walks = power.expanded.checked_add(3)?.checked_mul(4)?;
                let reexpansion = power
                    .terms
                    .checked_add(1)?
                    .checked_mul(power.reexpansion.checked_add(1)?)?
                    .checked_add(walks)?
                    .checked_add(3)?;
                let expanded = power
                    .expanded
                    .checked_add(3)?
                    .checked_add(power.terms.checked_mul(2)?)?;
                Expansion {
                    numerator: coefficient,
                    denominator: coefficient,
                    // The frames of the sum and of its power.
                    width: power.width.checked_add(2 * FRAME_BITS)?,
                    reexpansion,
                    expanded,
                    ..power
                }
            };
            // The test of each term of the expanded base (`expand.rs:247`).
            power.tested(in_dots, base.expanded_nodes()?)?
        }
    };
    Some(Bounds::Expanded(expanded))
}

/// Whether `expand_in(dot)` returns `view` unchanged, following
/// `expand_no_norm` (`src/expand.rs`): a subexpression without `dot`, a
/// number, a variable and a function (whose arguments are never expanded) are
/// left as they are, a sum if all its terms are, a product if all its factors
/// are and none is a sum with `dot` (which it would distribute), and a power
/// if its base and exponent are and its base is neither a sum nor a product
/// (which an integer exponent expands or distributes over). An unchanged
/// result is not normalized again, so `expand_in(dot)` is then the identity.
/// Conservative: `false` may also be returned for some unchanged `view`.
fn expands_trivially_in_dot(view: AtomView) -> bool {
    /// `(contains dot, unchanged)`.
    fn visit(view: AtomView) -> (bool, bool) {
        let (dot, unchanged) = match view {
            AtomView::Num(_) => (false, true),
            AtomView::Var(variable) => (variable.get_symbol() == S.dot, true),
            AtomView::Fun(_) => (contains_dot(view), true),
            AtomView::Add(sum) => sum.iter().fold((false, true), |(dot, unchanged), term| {
                let (term_dot, term_unchanged) = visit(term);
                (dot || term_dot, unchanged && term_unchanged)
            }),
            AtomView::Mul(product) => {
                product
                    .iter()
                    .fold((false, true), |(dot, unchanged), factor| {
                        let (factor_dot, factor_unchanged) = visit(factor);
                        let distributed = factor_dot && matches!(factor, AtomView::Add(_));
                        (
                            dot || factor_dot,
                            unchanged && factor_unchanged && !distributed,
                        )
                    })
            }
            AtomView::Pow(pow) => {
                let (base_dot, base_unchanged) = visit(pow.get_base());
                let (exponent_dot, exponent_unchanged) = visit(pow.get_exp());
                let expanded = matches!(pow.get_base(), AtomView::Add(_) | AtomView::Mul(_));
                (
                    base_dot || exponent_dot,
                    base_unchanged && exponent_unchanged && !expanded,
                )
            }
        };
        (dot, !dot || unchanged)
    }
    visit(view).1
}

/// `numerator` distributed over the scalar products (`expand_in(dot)`), or
/// `None` when that distribution is beyond the limits of [`expansion`]. A
/// numerator that `expand_in(dot)` leaves unchanged
/// ([`expands_trivially_in_dot`]) is returned as it is, whatever its bounds:
/// its terms are already distinct, so no coefficients merge.
fn distribute_in_dots(numerator: AtomView) -> Option<Atom> {
    if expands_trivially_in_dot(numerator) {
        return Some(numerator.to_owned());
    }
    expansion(numerator, true)?;
    Some(numerator.to_owned().expand_in(Atom::var(S.dot)))
}

/// Exact value of a coefficient with its variables at `point` and its opaque
/// atoms at `values`, or `None` at a pole, at an unassigned variable or
/// function atom, outside the rational grammar, or when a number, partial
/// sum, partial product or power exceeds [`MAX_EVALUATED_BITS`].
fn evaluate(
    view: AtomView,
    point: &BTreeMap<Symbol, Rational>,
    opaque: &[Atom],
    values: &[Rational],
) -> Option<Rational> {
    match view {
        AtomView::Num(_) => rational(view).and_then(bounded),
        AtomView::Var(variable) => point.get(&variable.get_symbol()).cloned().and_then(bounded),
        AtomView::Fun(_) => opaque
            .iter()
            .position(|known| known.as_view() == view)
            .and_then(|index| bounded(values[index].clone())),
        AtomView::Add(sum) => sum.iter().try_fold(Rational::zero(), |total, term| {
            bounded(&total + &evaluate(term, point, opaque, values)?)
        }),
        AtomView::Mul(product) => product.iter().try_fold(Rational::one(), |total, factor| {
            bounded(&total * &evaluate(factor, point, opaque, values)?)
        }),
        AtomView::Pow(pow) => {
            let exponent = rational(pow.get_exp())?;
            if !exponent.is_integer() {
                return None;
            }
            let exponent = exponent.numerator().to_i64()?;
            power(&evaluate(pow.get_base(), point, opaque, values)?, exponent)
        }
    }
}

/// Exact rank test over Q by Gaussian elimination; `false` (not proven) when
/// an entry exceeds [`MAX_EVALUATED_BITS`].
fn full_row_rank(mut rows: Vec<Vec<Rational>>) -> bool {
    let n = rows.len();
    let columns = rows.first().map_or(0, Vec::len);
    let mut rank = 0;
    for column in 0..columns {
        if rank == n {
            break;
        }
        let Some(pivot) = (rank..n).find(|row| !rows[*row][column].is_zero()) else {
            continue;
        };
        rows.swap(rank, pivot);
        let pivot = rows[rank].clone();
        for row in rows.iter_mut().skip(rank + 1) {
            if row[column].is_zero() {
                continue;
            }
            let Some(factor) = bounded(&row[column] / &pivot[column]) else {
                return false;
            };
            for (entry, value) in row.iter_mut().zip(&pivot).skip(column) {
                let Some(reduced) = bounded(&*entry - &(&factor * value)) else {
                    return false;
                };
                *entry = reduced;
            }
        }
        rank += 1;
    }
    rank == n
}

impl NumeratorGroups {
    /// Group a scalar-product-form numerator, or `None` if it is outside the
    /// exactly decidable grammar described in the module documentation.
    #[cfg(test)]
    pub(super) fn new(numerator: AtomView) -> Option<Self> {
        Self::try_new_with(numerator, opaque_coefficients_enabled()).ok()
    }

    /// Build numerator groups with the reason of a refusal; opaque coefficient
    /// atoms as set by the debug switch ([`opaque_coefficients_enabled`]).
    pub(super) fn try_new(numerator: AtomView, regulator: Option<Symbol>) -> Result<Self, Refusal> {
        Self::try_new_regulated(numerator, opaque_coefficients_enabled(), regulator)
    }

    /// [`Self::try_new_with`]; a tensor-reduced numerator first tries the
    /// regulated route ([`Regulated`]) with the regulator symbol `regulator`.
    pub(super) fn try_new_regulated(
        numerator: AtomView,
        opaque: bool,
        regulator: Option<Symbol>,
    ) -> Result<Self, Refusal> {
        // A distribution beyond the limits of [`expansion`] skips this route.
        if let Some(regulator) = regulator
            && opaque
            && has_opaque_atom(numerator)
            && let Some(distributed) = distribute_in_dots(numerator)
        {
            let regulated = Self::regulated(distributed.as_view(), regulator);
            // A stopped screen is not retried through another grammar.
            if matches!(regulated, Ok(_) | Err(Refusal::Stopped(_))) {
                return regulated;
            }
        }
        Self::try_new_with(numerator, opaque)
    }

    /// [`Self::try_new`]; with `opaque`, a tensor-reduced numerator (one
    /// with an opaque atom) uses the tensor grammar of the module
    /// documentation: opaque coefficient atoms, and products of sums
    /// distributed over the scalar products. Every other numerator, and every
    /// numerator without `opaque`, uses the plain grammar unchanged.
    pub(super) fn try_new_with(numerator: AtomView, opaque: bool) -> Result<Self, Refusal> {
        let tensor = opaque && has_opaque_atom(numerator);
        match Self::group(numerator, tensor) {
            // A product of sums (a sum of coefficient * scalar-product terms
            // times further factors) is distributed over the scalar products;
            // the coefficients stay whole. A distribution beyond the limits
            // of [`expansion`] keeps the refusal.
            Err(Refusal::LoopFactor(reason)) if tensor => match distribute_in_dots(numerator) {
                Some(distributed) => Self::group(distributed.as_view(), true),
                None => Err(Refusal::LoopFactor(reason)),
            },
            grouped => grouped,
        }
    }

    /// The grouping proper, in the tensor grammar when `opaque`.
    fn group(numerator: AtomView, opaque: bool) -> Result<Self, Refusal> {
        let mut coefficients = Vec::<Atom>::new();
        let mut parts = BTreeMap::<(usize, u32), Vec<Atom>>::new();
        let terms = match numerator {
            AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
            term => vec![term],
        };
        for term in terms {
            let factors = match term {
                AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                factor => vec![factor],
            };
            let mut number = Atom::one();
            let mut coefficient = Atom::one();
            let mut scalar_products = Atom::one();
            let mut degree = 0u32;
            for factor in factors {
                if contains_loop_momentum(factor, opaque) {
                    degree = scalar_product_degree(factor)
                        .and_then(|factor| degree.checked_add(factor))
                        .ok_or_else(|| Refusal::LoopFactor(excerpt(factor)))?;
                    scalar_products *= factor.to_owned();
                } else if let AtomView::Num(_) = factor {
                    rational(factor).ok_or_else(|| Refusal::NonRationalNumber(excerpt(factor)))?;
                    number *= factor.to_owned();
                } else if is_plain(factor) || opaque && is_plain_or_opaque(factor) {
                    coefficient *= factor.to_owned();
                } else {
                    return Err(Refusal::Coefficient(excerpt(factor)));
                }
            }
            if coefficient.is_zero() || number.is_zero() {
                continue;
            }
            let index = match coefficients.iter().position(|known| *known == coefficient) {
                Some(index) => index,
                None => {
                    coefficients.push(coefficient);
                    coefficients.len() - 1
                }
            };
            parts
                .entry((index, degree))
                .or_default()
                .push(number * scalar_products);
        }
        let symbols = coefficients
            .iter()
            .flat_map(|coefficient| coefficient.get_all_symbols(true))
            .collect::<BTreeSet<_>>();
        let mut opaque_atoms = Vec::new();
        for coefficient in &coefficients {
            collect_opaque(coefficient.as_view(), &mut opaque_atoms);
        }
        let groups = parts
            .into_iter()
            .map(|((coefficient, degree), terms)| Group {
                coefficient,
                degree,
                part: Atom::sum(terms),
            })
            .collect();
        let decomposition = Self {
            coefficients,
            symbols,
            opaque: opaque_atoms,
            groups,
            regulated: None,
        };
        let count = decomposition.coefficients.len();
        if opaque {
            // Tensor grammar: dependent coefficients are folded onto a basis.
            return decomposition
                .fold_onto_basis()
                .map_err(Refusal::Stopped)?
                .ok_or(Refusal::DependentCoefficients(count));
        }
        if decomposition
            .coefficients_are_independent()
            .map_err(Refusal::Stopped)?
        {
            Ok(decomposition)
        } else {
            Err(Refusal::DependentCoefficients(count))
        }
    }

    /// The regulated route of the tensor grammar on a distributed numerator
    /// (see [`Regulated`]); `regulator` is the symbol of ε. Each term's
    /// coefficient factors split into a regulator part (plain factors in ε
    /// alone) and a class (every other coefficient factor: couplings, opaque
    /// atoms; ε may occur only inside opaque atoms, which the zero test treats
    /// as independent of it). The distinct classes are free of ε, so their
    /// independence over Q (proven, or folded onto an exactly verified basis)
    /// is their independence over Q(ε): a lowered key vanishes exactly if and
    /// only if every class's regulator sum vanishes identically.
    fn regulated(numerator: AtomView, regulator: Symbol) -> Result<Self, Refusal> {
        let terms = match numerator {
            AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
            term => vec![term],
        };
        let mut classes = Vec::<Atom>::new();
        let mut parts = Vec::<(u32, Atom)>::new();
        let mut decomposed = BTreeMap::<Atom, (Rational, BTreeMap<Atom, i64>)>::new();
        // (class, part) -> its terms' numbers and regulator factorizations.
        let mut contributions = BTreeMap::<(usize, usize), Vec<(Atom, Atom)>>::new();
        for term in terms {
            let factors = match term {
                AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                factor => vec![factor],
            };
            let mut number = Atom::one();
            let mut regulated = Atom::one();
            let mut class = Atom::one();
            let mut scalar_products = Atom::one();
            let mut degree = 0u32;
            for factor in factors {
                if contains_loop_momentum(factor, true) {
                    degree = scalar_product_degree(factor)
                        .and_then(|factor| degree.checked_add(factor))
                        .ok_or_else(|| Refusal::LoopFactor(excerpt(factor)))?;
                    scalar_products *= factor.to_owned();
                } else if let AtomView::Num(_) = factor {
                    rational(factor).ok_or_else(|| Refusal::NonRationalNumber(excerpt(factor)))?;
                    number *= factor.to_owned();
                } else if is_plain(factor)
                    && factor
                        .get_all_symbols(true)
                        .iter()
                        .all(|symbol| *symbol == regulator)
                {
                    regulated *= factor.to_owned();
                } else if is_plain_or_opaque(factor) && !has_free_variable(factor, regulator) {
                    class *= factor.to_owned();
                } else {
                    return Err(Refusal::Coefficient(excerpt(factor)));
                }
            }
            if number.is_zero() || class.is_zero() || regulated.is_zero() {
                continue;
            }
            if !decomposed.contains_key(&regulated) {
                let factorization = decompose_regulator(regulated.as_view(), regulator)
                    .ok_or_else(|| Refusal::Coefficient(excerpt(regulated.as_view())))?;
                decomposed.insert(regulated.clone(), factorization);
            }
            let class = match classes.iter().position(|known| *known == class) {
                Some(index) => index,
                None => {
                    classes.push(class);
                    classes.len() - 1
                }
            };
            let part = (degree, scalar_products);
            let part = match parts.iter().position(|known| *known == part) {
                Some(index) => index,
                None => {
                    parts.push(part);
                    parts.len() - 1
                }
            };
            contributions
                .entry((class, part))
                .or_default()
                .push((number, regulated));
        }
        // Common denominator: each base's lowest exponent; the degree bound of
        // every regulator part times it.
        let mut lowest = BTreeMap::<Atom, i64>::new();
        for (_, bases) in decomposed.values() {
            for (base, exponent) in bases {
                let low = lowest.entry(base.clone()).or_insert(0);
                *low = (*low).min(*exponent);
            }
        }
        let degrees = lowest
            .keys()
            .map(|base| Some((base.clone(), regulator_degree(base.as_view(), regulator)?)))
            .collect::<Option<BTreeMap<_, _>>>()
            .ok_or_else(|| Refusal::Coefficient("regulator base".into()))?;
        let mut bound = 0u64;
        for (_, bases) in decomposed.values() {
            let mut degree = 0u64;
            for (base, low) in &lowest {
                let exponent = bases.get(base).copied().unwrap_or(0);
                // `low` is the lowest exponent of `base`, so the excess is
                // never negative.
                degree = exponent
                    .checked_sub(*low)
                    .and_then(|excess| u64::try_from(excess).ok())
                    .and_then(|excess| u64::from(degrees[base]).checked_mul(excess))
                    .and_then(|excess| degree.checked_add(excess))
                    .ok_or_else(|| {
                        Refusal::Coefficient("regulator degree bound overflow".into())
                    })?;
            }
            bound = bound.max(degree);
        }
        if bound > 256 {
            return Err(Refusal::Coefficient(format!(
                "regulator degree bound {bound} above 256"
            )));
        }
        // bound + 1 distinct regulator values where no base vanishes.
        let mut points = Vec::<Vec<Rational>>::new();
        let mut candidate = 0i64;
        while points.len() as u64 <= bound {
            candidate += 1;
            if candidate > 4 * (bound as i64 + 8) {
                return Err(Refusal::Coefficient("no regulator points".into()));
            }
            let point = BTreeMap::from([(regulator, Rational::new(2 * candidate + 1, 17))]);
            let values = lowest
                .keys()
                .map(|base| {
                    evaluate(base.as_view(), &point, &[], &[]).filter(|value| !value.is_zero())
                })
                .collect::<Option<Vec<_>>>();
            if let Some(values) = values {
                points.push(values);
            }
        }
        let regulator_values = |regulated: &Atom, number: &Atom| -> Option<Vec<Rational>> {
            let (factor, bases) = &decomposed[regulated];
            let number = bounded(&rational(number.as_view())? * factor)?;
            points
                .iter()
                .map(|values| {
                    let mut value = number.clone();
                    for (base, base_value) in lowest.keys().zip(values) {
                        if let Some(exponent) = bases.get(base) {
                            value = bounded(&value * &power(base_value, *exponent)?)?;
                        }
                    }
                    Some(value)
                })
                .collect()
        };
        let mut entries = BTreeMap::<(usize, usize), Vec<Rational>>::new();
        for ((class, part), terms) in &contributions {
            let mut sum = vec![Rational::zero(); points.len()];
            for (number, regulated) in terms {
                let values = regulator_values(regulated, number)
                    .ok_or_else(|| Refusal::Coefficient("regulator value".into()))?;
                for (total, value) in sum.iter_mut().zip(&values) {
                    *total = bounded(&*total + value)
                        .ok_or_else(|| Refusal::Coefficient("regulator value sum".into()))?;
                }
            }
            entries.insert((*class, *part), sum);
        }
        // The classes: proven independent over Q, or folded onto a basis.
        let symbols = classes
            .iter()
            .flat_map(|class| class.get_all_symbols(true))
            .chain(std::iter::once(regulator))
            .collect::<BTreeSet<_>>();
        let mut opaque = Vec::new();
        for class in &classes {
            collect_opaque(class.as_view(), &mut opaque);
        }
        let class_groups = Self {
            coefficients: classes,
            symbols,
            opaque,
            groups: Vec::new(),
            regulated: None,
        };
        let count = class_groups.coefficients.len();
        // A single class too: an unexpanded identically zero class reduces
        // to a zero row, whose relation is verified and folded away.
        let (basis, lambdas) = if count == 0 {
            ((0..count).collect::<Vec<_>>(), BTreeMap::new())
        } else {
            class_groups
                .basis_relations()
                .map_err(Refusal::Stopped)?
                .ok_or(Refusal::DependentCoefficients(count))?
        };
        let position = basis
            .iter()
            .enumerate()
            .map(|(position, original)| (*original, position))
            .collect::<BTreeMap<_, _>>();
        let mut folded = BTreeMap::<(usize, usize), Vec<Rational>>::new();
        for ((class, part), values) in entries {
            let targets = match lambdas.get(&class) {
                None => vec![(position[&class], Rational::one())],
                Some(lambda) => lambda.clone(),
            };
            for (target, weight) in targets {
                let total = folded
                    .entry((target, part))
                    .or_insert_with(|| vec![Rational::zero(); values.len()]);
                for (total, value) in total.iter_mut().zip(&values) {
                    *total = add_product(total, value, &weight)
                        .ok_or_else(|| Refusal::Coefficient("folded regulator value".into()))?;
                }
            }
        }
        let entries = folded
            .into_iter()
            .filter(|(_, values)| values.iter().any(|value| !value.is_zero()))
            .map(|((class, part), values)| (class, part, values))
            .collect();
        let Self {
            coefficients,
            symbols,
            opaque,
            ..
        } = class_groups;
        Ok(Self {
            coefficients: basis
                .iter()
                .map(|original| coefficients[*original].clone())
                .collect(),
            symbols,
            opaque,
            groups: Vec::new(),
            regulated: Some(Regulated { parts, entries }),
        })
    }

    /// Distinct coefficients and groups, for diagnostics (regulated route:
    /// classes and scalar-product parts).
    pub(super) fn shape(&self) -> (usize, usize) {
        match &self.regulated {
            Some(regulated) => (self.coefficients.len(), regulated.parts.len()),
            None => (self.coefficients.len(), self.groups.len()),
        }
    }

    /// Regulator points of the regulated route (`None`: not regulated).
    pub(super) fn regulator_points(&self) -> Option<usize> {
        self.regulated.as_ref().map(|regulated| {
            regulated
                .entries
                .first()
                .map_or(0, |(_, _, values)| values.len())
        })
    }

    /// Number of distinct opaque coefficient atoms, for diagnostics.
    pub(super) fn opaque_atoms(&self) -> usize {
        self.opaque.len()
    }

    /// Prove linear independence of the distinct coefficients over Q with a
    /// nonsingular matrix of exact values at deterministic rational points.
    fn coefficients_are_independent(&self) -> Result<bool, ResourceLimitError> {
        // A single coefficient needs one nonzero exact value too: an
        // unexpanded identically zero coefficient is refused.
        if self.coefficients.is_empty() {
            return Ok(true);
        }
        Ok(self.evaluation_rows(false)?.is_some_and(full_row_rank))
    }

    /// Tensor grammar: an exact basis of the coefficients' span over Q, with
    /// every other coefficient folded onto it. Rows of exact values at
    /// deterministic rational points (opaque atoms as further variables) are
    /// reduced in order; a row that reduces to zero gives a candidate relation
    /// `c_i = sum_b lambda_b * c_b` over the earlier independent rows, which is
    /// accepted only if `c_i - sum_b lambda_b * c_b` vanishes identically
    /// (`together`, the canonical rational form with function atoms as
    /// variables: the ring of the full key's zero test). The parts of `c_i`
    /// are then added with weights `lambda_b` to the parts of the basis.
    /// The basis rows are independent, so the remaining coefficients are
    /// proven independent as before. `None` (full lowering) at a pole or when
    /// a candidate relation does not hold.
    fn fold_onto_basis(self) -> Result<Option<Self>, ResourceLimitError> {
        // A single coefficient too: identically zero, it is folded away.
        if self.coefficients.is_empty() {
            return Ok(Some(self));
        }
        let Some((basis, lambdas)) = self.basis_relations()? else {
            return Ok(None);
        };
        if lambdas.is_empty() {
            return Ok(Some(self));
        }
        let position = basis
            .iter()
            .enumerate()
            .map(|(position, original)| (*original, position))
            .collect::<BTreeMap<_, _>>();
        Ok(self.fold_parts(basis, lambdas, position))
    }

    /// The basis of [`Self::fold_onto_basis`] (original indices, in order) and,
    /// for every other coefficient, its exactly verified expansion
    /// `(basis position, lambda)`. `None` at a pole, above 96 coefficients
    /// (cubic cost), when an elimination value exceeds [`MAX_EVALUATED_BITS`],
    /// when [`fraction_size`] does not bound the `together` of a candidate
    /// relation, or when a candidate relation does not hold; an error when
    /// cancellation or a resource limit stops it.
    fn basis_relations(&self) -> Result<Option<(Vec<usize>, Lambdas)>, ResourceLimitError> {
        if self.coefficients.len() > 96 {
            return Ok(None);
        }
        let Some(rows) = self.evaluation_rows(true)? else {
            return Ok(None);
        };
        // Echelon rows with their pivot column and their combination of
        // original rows (only basis rows occur in a combination).
        let mut echelon = Vec::<(Vec<Rational>, usize, BTreeMap<usize, Rational>)>::new();
        let mut basis = Vec::<usize>::new();
        let mut relations = Vec::<(usize, BTreeMap<usize, Rational>)>::new();
        for (index, row) in rows.into_iter().enumerate() {
            execution::checkpoint()?;
            let mut reduced = row;
            let mut combination = BTreeMap::from([(index, Rational::one())]);
            for (echelon_row, pivot, echelon_combination) in &echelon {
                if reduced[*pivot].is_zero() {
                    continue;
                }
                let Some(factor) = bounded(&reduced[*pivot] / &echelon_row[*pivot]) else {
                    return Ok(None);
                };
                let factor = -factor;
                for (entry, value) in reduced.iter_mut().zip(echelon_row) {
                    let Some(value) = add_product(entry, value, &factor) else {
                        return Ok(None);
                    };
                    *entry = value;
                }
                for (original, weight) in echelon_combination {
                    let total = combination.entry(*original).or_insert_with(Rational::zero);
                    let Some(weight) = add_product(total, weight, &factor) else {
                        return Ok(None);
                    };
                    *total = weight;
                }
            }
            match reduced.iter().position(|value| !value.is_zero()) {
                Some(pivot) => {
                    basis.push(index);
                    echelon.push((reduced, pivot, combination));
                }
                None => relations.push((index, combination)),
            }
        }
        if relations.is_empty() {
            return Ok(Some((basis, BTreeMap::new())));
        }
        // Verify every candidate relation exactly.
        for (_, combination) in &relations {
            execution::checkpoint()?;
            let relation = Atom::sum(
                combination
                    .iter()
                    .map(|(original, weight)| {
                        Atom::num(weight.clone()) * &self.coefficients[*original]
                    })
                    .collect::<Vec<_>>(),
            );
            if fraction_size(relation.as_view()).is_none() || !relation.together().is_zero() {
                return Ok(None);
            }
        }
        let position = basis
            .iter()
            .enumerate()
            .map(|(position, original)| (*original, position))
            .collect::<BTreeMap<_, _>>();
        let lambdas = relations
            .into_iter()
            .map(|(dependent, combination)| {
                let lambda = combination
                    .into_iter()
                    .filter(|(original, _)| *original != dependent)
                    .map(|(original, weight)| (position[&original], -weight))
                    .collect::<Vec<_>>();
                (dependent, lambda)
            })
            .collect::<BTreeMap<_, _>>();
        Ok(Some((basis, lambdas)))
    }

    /// Fold the coefficients' parts onto the basis (see [`Self::fold_onto_basis`]);
    /// `None` when [`expansion`] does not bound the expansion of a
    /// folded part.
    fn fold_parts(
        self,
        basis: Vec<usize>,
        lambdas: Lambdas,
        position: BTreeMap<usize, usize>,
    ) -> Option<Self> {
        let mut parts = BTreeMap::<(usize, u32), Vec<Atom>>::new();
        for group in self.groups {
            match lambdas.get(&group.coefficient) {
                None => parts
                    .entry((position[&group.coefficient], group.degree))
                    .or_default()
                    .push(group.part),
                Some(lambda) => {
                    for (target, weight) in lambda {
                        parts
                            .entry((*target, group.degree))
                            .or_default()
                            .push(Atom::num(weight.clone()) * &group.part);
                    }
                }
            }
        }
        // Parts that cancel on folding leave no group; a basis coefficient
        // without a group is dropped (renumbering keeps the group order).
        let parts = parts
            .into_iter()
            .map(|(slot, terms)| {
                let part = Atom::sum(terms);
                expansion(part.as_view(), false)?;
                Some((slot, part.expand()))
            })
            .collect::<Option<Vec<_>>>()?
            .into_iter()
            .filter(|(_, part)| !part.is_zero())
            .collect::<Vec<_>>();
        let used = parts
            .iter()
            .map(|((coefficient, _), _)| *coefficient)
            .collect::<BTreeSet<_>>();
        let renumbered = used
            .iter()
            .enumerate()
            .map(|(new, old)| (*old, new))
            .collect::<BTreeMap<_, _>>();
        let groups = parts
            .into_iter()
            .map(|((coefficient, degree), part)| Group {
                coefficient: renumbered[&coefficient],
                degree,
                part,
            })
            .collect();
        let coefficients = used
            .iter()
            .map(|position| self.coefficients[basis[*position]].clone())
            .collect();
        Some(Self {
            coefficients,
            symbols: self.symbols,
            opaque: self.opaque,
            groups,
            regulated: None,
        })
    }

    /// Exact values of every coefficient at `count + 2` deterministic rational
    /// points ([`sample_value`]), or `None` at a pole; an error when
    /// cancellation or a resource limit stops it.
    fn evaluation_rows(
        &self,
        generic: bool,
    ) -> Result<Option<Vec<Vec<Rational>>>, ResourceLimitError> {
        let count = self.coefficients.len();
        let symbols = self.symbols.iter().copied().collect::<Vec<_>>();
        // Two extra points tolerate an unlucky singular square sample.
        // A large prime denominator avoids the small rational poles of
        // physical coefficients. A pole or an unlucky singular sample only
        // fails the proof (full lowering).
        let points = (0..count + 2)
            .map(|point| {
                symbols
                    .iter()
                    .enumerate()
                    .map(|(index, symbol)| (*symbol, sample_value(index, point, generic)))
                    .collect::<BTreeMap<_, _>>()
            })
            .collect::<Vec<_>>();
        // Each opaque atom is a further independent variable.
        let opaque_values = (0..count + 2)
            .map(|point| {
                (0..self.opaque.len())
                    .map(|atom| sample_value(symbols.len() + atom, point, generic))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let mut rows = Vec::with_capacity(count);
        for coefficient in &self.coefficients {
            execution::checkpoint()?;
            let mut row = Vec::with_capacity(points.len());
            for (point, values) in points.iter().zip(&opaque_values) {
                let Some(value) = evaluate(coefficient.as_view(), point, &self.opaque, values)
                else {
                    return Ok(None);
                };
                row.push(value);
            }
            rows.push(row);
        }
        Ok(Some(rows))
    }

    /// Decide the admission of `witness` from the exact key support of the
    /// full weighted lowering of the numerator through it: `Rejected` as soon
    /// as a key that is certainly nonzero lies outside the saved entry union,
    /// otherwise `Admitted` with the complete sorted support. `None` if this
    /// route cannot decide it (unsupported mass, or any refusal or error of the
    /// unit-mass lowering); the caller then runs the unchanged full lowering,
    /// which reproduces any genuine error. Admission errors propagate.
    ///
    /// Groups are ordered by coefficient and then degree, so each independent
    /// weight slot (a group for a symbolic mass, a coefficient for a numeric
    /// mass) is complete before the next one starts. A key with a nonzero
    /// complete slot weight is certainly in the support, which permits the
    /// early rejection.
    pub(super) fn screen(
        &self,
        settings: &VakintSettings,
        witness: &ReplacementRules,
        scalar: &FamilyScalarNumeratorService<'_>,
        admitted: &(dyn Fn(&IntegralKey) -> Result<bool, VakintError> + Sync),
    ) -> Result<Option<Screen>, VakintError> {
        let mut matched = witness.clone();
        if matched.apply_replacement_rules().is_err() {
            return Ok(None);
        }
        let Ok(descriptor) = super::select(&matched.canonical_topology) else {
            return Ok(None);
        };
        if let Some(regulated) = &self.regulated {
            return self
                .screen_regulated(regulated, settings, &matched, descriptor, scalar, admitted);
        }
        // Numeric masses scale each group weight; a symbolic mass separates
        // group degrees instead and must be independent of all coefficients.
        let mut numeric_mass = None;
        let mut weights = BTreeMap::<IntegralKey, KeyWeights>::new();
        let mut checked = BTreeSet::<IntegralKey>::new();
        for (index, group) in self.groups.iter().enumerate() {
            let Some(lowered) = self.lower_group(
                settings,
                &matched,
                descriptor,
                group,
                scalar,
                &mut numeric_mass,
            ) else {
                return Ok(None);
            };
            let numeric = numeric_mass.as_ref().expect("mass mode is set");
            for (key, weight) in lowered {
                let slot = match numeric {
                    Some(_) => (group.coefficient, 0),
                    None => (group.coefficient, group.degree),
                };
                let total = weights
                    .entry(key)
                    .or_default()
                    .entry(slot)
                    .or_insert_with(Rational::zero);
                let Some(sum) = bounded(&*total + &weight) else {
                    return Ok(None);
                };
                *total = sum;
            }
            let slot_complete = numeric.is_none()
                || self
                    .groups
                    .get(index + 1)
                    .is_none_or(|next| next.coefficient != group.coefficient);
            if !slot_complete {
                continue;
            }
            let slot = match numeric {
                Some(_) => (group.coefficient, 0),
                None => (group.coefficient, group.degree),
            };
            for (key, weights) in &weights {
                if !checked.contains(key)
                    && weights.get(&slot).is_some_and(|weight| !weight.is_zero())
                {
                    if !admitted(key)? {
                        return Ok(Some(Screen::Rejected));
                    }
                    checked.insert(key.clone());
                }
            }
        }
        // Every key with a nonzero slot was checked when its slot completed.
        Ok(Some(Screen::Admitted(
            weights
                .into_iter()
                .filter(|(_, weights)| weights.values().any(|weight| !weight.is_zero()))
                .map(|(key, _)| key)
                .collect(),
        )))
    }

    /// [`Self::screen`] on the regulated route: each distinct part is lowered
    /// once; a key's weight in a slot (class, and degree for a symbolic mass)
    /// is a rational function of ε given by its values at the regulator
    /// points, and it vanishes identically exactly when all of them vanish.
    fn screen_regulated(
        &self,
        regulated: &Regulated,
        settings: &VakintSettings,
        matched: &ReplacementRules,
        descriptor: &super::ParentDescriptor,
        scalar: &FamilyScalarNumeratorService<'_>,
        admitted: &(dyn Fn(&IntegralKey) -> Result<bool, VakintError> + Sync),
    ) -> Result<Option<Screen>, VakintError> {
        if regulated.entries.is_empty() {
            return Ok(Some(Screen::Admitted(Vec::new())));
        }
        // Folding can cancel every entry of a part; such a part contributes
        // nothing and is not lowered.
        let referenced = regulated
            .entries
            .iter()
            .map(|(_, part, _)| *part)
            .collect::<BTreeSet<_>>();
        let mut numeric_mass = None;
        let mut lowered = Vec::with_capacity(regulated.parts.len());
        for (index, (degree, part)) in regulated.parts.iter().enumerate() {
            if !referenced.contains(&index) {
                lowered.push(Vec::new());
                continue;
            }
            let group = Group {
                coefficient: 0,
                degree: *degree,
                part: part.clone(),
            };
            let Some(keys) = self.lower_group(
                settings,
                matched,
                descriptor,
                &group,
                scalar,
                &mut numeric_mass,
            ) else {
                return Ok(None);
            };
            lowered.push(keys);
        }
        let numeric = numeric_mass.as_ref().expect("mass mode is set").is_some();
        let mut sums = BTreeMap::<IntegralKey, BTreeMap<(usize, u32), Vec<Rational>>>::new();
        for (class, part, values) in &regulated.entries {
            let slot = (*class, if numeric { 0 } else { regulated.parts[*part].0 });
            for (key, weight) in &lowered[*part] {
                let total = sums
                    .entry(key.clone())
                    .or_default()
                    .entry(slot)
                    .or_insert_with(|| vec![Rational::zero(); values.len()]);
                for (total, value) in total.iter_mut().zip(values) {
                    let Some(sum) = add_product(total, value, weight) else {
                        return Ok(None);
                    };
                    *total = sum;
                }
            }
        }
        let support = sums
            .into_iter()
            .filter(|(_, slots)| {
                slots
                    .values()
                    .any(|values| values.iter().any(|value| !value.is_zero()))
            })
            .map(|(key, _)| key)
            .collect::<Vec<_>>();
        for key in &support {
            if !admitted(key)? {
                return Ok(Some(Screen::Rejected));
            }
        }
        Ok(Some(Screen::Admitted(support)))
    }

    /// Lower one group through the unchanged matcher route at unit mass and
    /// restore its exact rational weights (times the mass power for a numeric
    /// mass), each within [`MAX_EVALUATED_BITS`]. Sets the mass mode on the
    /// first group.
    fn lower_group(
        &self,
        settings: &VakintSettings,
        matched: &ReplacementRules,
        descriptor: &super::ParentDescriptor,
        group: &Group,
        scalar: &FamilyScalarNumeratorService<'_>,
        numeric_mass: &mut Option<Option<Rational>>,
    ) -> Option<Vec<(IntegralKey, Rational)>> {
        let mut term = VakintTerm {
            integral: Atom::one(),
            numerator: group.part.clone(),
            vectors: Vec::new(),
        };
        term.apply_numerator_replacement_rules(matched, settings)
            .ok()?;
        let input = MatchedScalarInput::prepare(
            term.numerator.as_view(),
            matched,
            &descriptor.momenta,
            descriptor.physical_slots,
            15,
            settings,
            ScalarNumeratorForm::PreserveProducts,
        )
        .ok()?;
        if numeric_mass.is_none() {
            *numeric_mass = Some(self.mass_mode(&input.mass_squared)?);
        }
        let mass = numeric_mass.as_ref().expect("mass mode is set");
        let lowered = scalar
            .lower_weighted(&input.numerator, &input.target, &Atom::one())
            .ok()?;
        lowered
            .terms()
            .iter()
            .map(|lowered| {
                let weight = lowered.coefficient().to_expression() * lowered.scalar_spectator();
                let weight = bounded(rational(weight.as_view())?)?;
                let shift = input
                    .target
                    .powers()
                    .iter()
                    .zip(lowered.integral().powers())
                    .try_fold(0i64, |sum, (target, key)| {
                        sum.checked_add(target.checked_sub(*key)?)
                    })?;
                let mass_power = u32::try_from(i64::from(group.degree).checked_sub(shift)?).ok()?;
                let weight = match mass {
                    Some(mass) => bounded(&weight * &power(mass, i64::from(mass_power))?)?,
                    None => weight,
                };
                Some((lowered.integral().clone(), weight))
            })
            .collect()
    }

    /// The exact sorted key support, without admission (for tests).
    #[cfg(test)]
    fn support(
        &self,
        settings: &VakintSettings,
        witness: &ReplacementRules,
        scalar: &FamilyScalarNumeratorService<'_>,
    ) -> Option<Vec<IntegralKey>> {
        match self.screen(settings, witness, scalar, &|_| Ok(true)) {
            Ok(Some(Screen::Admitted(support))) => Some(support),
            _ => None,
        }
    }

    /// `Some(Some(m))` for a nonzero rational mass, `Some(None)` for a plain
    /// non-constant mass in variables absent from every coefficient.
    fn mass_mode(&self, mass: &Atom) -> Option<Option<Rational>> {
        if let AtomView::Num(_) = mass.as_view() {
            return rational(mass.as_view())
                .filter(|mass| !mass.is_zero())
                .map(Some);
        }
        let symbols = mass.get_all_symbols(true);
        (is_plain(mass.as_view())
            && !symbols.is_empty()
            && symbols.iter().all(|symbol| !self.symbols.contains(symbol)))
        .then_some(None)
    }
}

#[cfg(test)]
mod tests {
    use std::ops::RangeInclusive;

    use super::*;
    use crate::utils::vakint_macros::vk_parse;
    use crate::{Cancellation, Vakint};

    fn variable(name: &str) -> Symbol {
        match vk_parse!(name).unwrap().as_view() {
            AtomView::Var(variable) => variable.get_symbol(),
            other => panic!("{other} is not a variable"),
        }
    }

    /// [`DotFree`] bounds of a subexpression without `dot`.
    fn dot_free_size(view: AtomView) -> Option<DotFree> {
        match bounds(view, true)? {
            Bounds::DotFree(size) => Some(size),
            Bounds::Expanded(_) => None,
        }
    }

    /// [`DotFree::expansion`] of a subexpression without `dot`.
    fn dot_free_leaf(view: AtomView) -> Option<Expansion> {
        dot_free_size(view)?.expansion()
    }

    /// Exact evaluation: rational values, integer powers (negative ones
    /// inverted), opaque atoms at their values, and `None` at a pole, at an
    /// unassigned variable or function atom, or above the exponent bound.
    #[test]
    fn exact_evaluation_handles_powers_poles_and_opaque_atoms() {
        Vakint::initialize_vakint_symbols();
        let x = variable("x");
        let opaque = [vk_parse!("dot(p(1),p(2))").unwrap()];
        let values = [Rational::new(2, 1)];
        let at = |value: (i64, i64)| BTreeMap::from([(x, Rational::new(value.0, value.1))]);
        let coefficient = vk_parse!("x^-2*(1+x)^3/3 + dot(p(1),p(2))").unwrap();
        assert_eq!(
            evaluate(coefficient.as_view(), &at((1, 2)), &opaque, &values),
            Some(Rational::new(13, 2))
        );
        assert_eq!(
            evaluate(coefficient.as_view(), &at((0, 1)), &opaque, &values),
            None
        );
        assert_eq!(evaluate(coefficient.as_view(), &at((1, 2)), &[], &[]), None);
        for outside in ["y*x", "log(x)", "x^(1/2)", "x^5000"] {
            let outside = vk_parse!(outside).unwrap();
            assert_eq!(
                evaluate(outside.as_view(), &at((1, 2)), &opaque, &values),
                None,
                "{outside}"
            );
        }
    }

    /// Nested powers whose exponents are each within the exponent bound, and
    /// long products of admissible powers, are refused by the bit bound
    /// before their digits are allocated: one sampled value of
    /// `(((x+1)^4096+1)^4096+1)^4096` alone would need far more than 100 GiB.
    /// The full lowering decides them instead. Values within the bound are
    /// still exact.
    #[test]
    fn exact_evaluation_bounds_the_bits_of_nested_powers_and_products() {
        Vakint::initialize_vakint_symbols();
        let x = variable("x");
        let point = BTreeMap::from([(x, Rational::new(1, 2))]);
        let within = vk_parse!("(x+1)^4096*x^-4096").unwrap();
        assert_eq!(
            evaluate(within.as_view(), &point, &[], &[]),
            Some(Rational::new(3, 1).pow(4096))
        );
        assert_eq!(
            power(&Rational::new(3, 2), 4096),
            Some(Rational::new(3, 2).pow(4096))
        );
        let product = (1..=64)
            .map(|shift| format!("(x+{shift})^4096"))
            .collect::<Vec<_>>()
            .join("*");
        for outside in [
            "((x+1)^4096+1)^4096",
            "(((x+1)^4096+1)^4096+1)^4096",
            "((x+1)^4096+(x+2)^4096)^4096*x",
            product.as_str(),
        ] {
            let outside = vk_parse!(outside).unwrap();
            assert_eq!(
                evaluate(outside.as_view(), &point, &[], &[]),
                None,
                "{outside}"
            );
        }
        let wide = Rational::new(3, 2).pow(4096);
        assert!(bit_length(&wide) * 4096 > MAX_EVALUATED_BITS);
        assert_eq!(power(&wide, 4096), None);
        assert_eq!(power(&wide, -4096), None);
    }

    /// `1 / (2^200000 + offset)`: a number within [`MAX_EVALUATED_BITS`]
    /// whose sum with another one of a coprime denominator is not.
    fn wide_reciprocal(offset: i64) -> String {
        format!(
            "1/{}",
            &Integer::new(2).pow(200_000) + &Integer::new(offset)
        )
    }

    /// `together` and `expand` run only where [`fraction_size`] and
    /// [`expansion`] bound their result: `((ε+1)^4096+1)^4096 + 1/ε` (a
    /// degree of 2^24), a common factor `(x+y+z+w+1)^4096` of a relation (about
    /// 10^13 terms) and a folded part `(sum of 4 scalar products)^4096` (about
    /// 10^10 terms) are refused before anything is expanded, by the helpers
    /// and through the [`NumeratorGroups`] entry points (a clean refusal: the
    /// selection lowers in full). The regulator number is accumulated within
    /// [`MAX_EVALUATED_BITS`]. Physical shapes stay accepted.
    #[test]
    fn together_and_expand_are_bounded_before_they_start() {
        Vakint::initialize_vakint_symbols();
        let regulator = variable("ε");
        let parse = |text: &str| vk_parse!(text).unwrap();
        let nested = parse("((ε+1)^4096+1)^4096+ε^-1");
        assert!(fraction_size(nested.as_view()).is_none());
        assert!(decompose_regulator(nested.as_view(), regulator).is_none());
        assert!(fraction_size(parse("(ε+1)^257+ε^-1").as_view()).is_none());
        assert!(fraction_size(parse("(ε+1)^255+ε^-1").as_view()).is_some());
        let numeric = parse("((3*(ε+1))^4096*ε)^4096*(ε+ε^-1)");
        assert!(decompose_regulator(numeric.as_view(), regulator).is_none());
        let physical =
            parse("(5-2*ε)/(-2*(4-2*ε)+(4-2*ε)^2+(4-2*ε)^3)-2/(-2*(4-2*ε)+(4-2*ε)^2+(4-2*ε)^3)");
        let (number, bases) = decompose_regulator(physical.as_view(), regulator).unwrap();
        assert!(!number.is_zero() && !bases.is_empty());

        let tensor = parse("(((ε+1)^4096+1)^4096+ε^-1)*g(hedge(1,1),hedge(2,1))*dot(k(1),k(1))");
        assert!(matches!(
            NumeratorGroups::regulated(tensor.as_view(), regulator).err(),
            Some(Refusal::Coefficient(_))
        ));
        let refusal = NumeratorGroups::try_new_regulated(tensor.as_view(), true, Some(regulator))
            .err()
            .unwrap();
        assert!(!matches!(refusal, Refusal::Stopped(_)), "{refusal}");

        // c2 = A*(y+1) - A*y equals c1 = A: verifying it would expand A.
        let relation = parse(
            "(x+y+z+w+1)^4096*g(hedge(1,1),hedge(2,1))*dot(k(1),k(1))
            +((x+y+z+w+1)^4096*(y+1)-(x+y+z+w+1)^4096*y)*g(hedge(1,1),hedge(2,1))*dot(k(2),k(2))",
        );
        // c3 = x*(1+x) = c1 + c2: folding would expand its part.
        let folded = parse(
            "x*g(hedge(1,1),hedge(2,1))*dot(k(1),k(1))+x^2*g(hedge(1,1),hedge(2,1))*dot(k(2),k(2))
            +x*(1+x)*g(hedge(1,1),hedge(2,1))*(dot(k(1),k(1))+dot(k(2),k(2))+dot(k(3),k(3))+dot(k(1),k(2)))^4096",
        );
        assert!(expansion(folded.as_view(), true).is_none());
        for given in [None, Some(regulator)] {
            for (numerator, count) in [(&relation, 2), (&folded, 3)] {
                let refusal = NumeratorGroups::try_new_regulated(numerator.as_view(), true, given)
                    .err()
                    .unwrap();
                assert_eq!(refusal, Refusal::DependentCoefficients(count));
            }
        }
        let small = parse("(dot(k(1),k(1))+dot(k(2),k(2)))^2*(a+b)");
        // `expand_in(dot)` leaves `a+b` whole in 3 terms, but the bound
        // counts the terms it could split into ([`DotFree::expansion`]).
        assert_eq!(
            expansion(small.as_view(), true).map(|size| size.terms),
            Some(6)
        );
        assert_eq!(
            expansion(small.as_view(), false).map(|size| size.terms),
            Some(6)
        );
    }

    /// [`expansion`] bounds what Symbolica's expansion does, not only the
    /// terms it returns: a negative power expands the positive one before
    /// inverting it (`(sum of 4 scalar products)^-4096`, about 10^10 terms),
    /// and a power of a sum with a wide coefficient has few terms but
    /// coefficients of about 2^29 bits each (`((2^200000+1)*a+b)^4096`). Both
    /// are refused before `expand` or `expand_in(dot)` runs, by the helper and
    /// through the [`NumeratorGroups`] entry points: the regulated route and
    /// the distribution of a product of sums keep the refusal, and a folded
    /// part is not expanded. Small negative powers and coefficients stay
    /// accepted.
    #[test]
    fn negative_powers_and_wide_coefficients_are_bounded_before_expanding() {
        Vakint::initialize_vakint_symbols();
        let regulator = variable("ε");
        let parse = |text: &str| vk_parse!(text).unwrap();
        let external = "dot(p(1),p(1))+dot(p(2),p(2))+dot(p(3),p(3))+dot(p(4),p(4))";
        let wide = &Integer::new(2).pow(200_000) + &Integer::one();
        let negative = parse(&format!("({external})^-4096"));
        let coefficient = parse(&format!("({wide}*dot(p(1),p(1))+dot(p(2),p(2)))^4096"));
        for in_dots in [false, true] {
            assert!(expansion(negative.as_view(), in_dots).is_none());
            assert!(expansion(coefficient.as_view(), in_dots).is_none());
        }
        let terms = |text: &str, in_dots: bool| {
            expansion(parse(text).as_view(), in_dots).map(|size| size.terms)
        };
        // The expanded square (10 terms) stays one factor under its inverse,
        // but keeps its terms in the bound.
        assert_eq!(terms(&format!("({external})^-2*(a+b)"), false), Some(20));
        // `expand_in(dot)` leaves a sum without a scalar product whole, and
        // the bound counts the terms it could split into ([`DotFree::expansion`]).
        assert_eq!(terms(&format!("({external})^-2*(a+b)"), true), Some(20));
        assert_eq!(terms("(3*dot(p(1),p(1))+dot(p(2),p(2)))^4", true), Some(5));
        assert_eq!(terms("(x+y+z+w)^-4096*dot(p(1),p(1))", true), Some(4));

        let product_of_sums = |factor: &Atom| {
            parse(&format!(
                "({factor})*g(hedge(1,1),hedge(2,1))*(x*dot(k(1),k(1))+dot(k(2),k(2)))"
            ))
        };
        let folded = |part: &str| {
            parse(&format!(
                "x*g(hedge(1,1),hedge(2,1))*dot(k(1),k(1))+x^2*g(hedge(1,1),hedge(2,1))*dot(k(2),k(2))
                +x*(1+x)*g(hedge(1,1),hedge(2,1))*{part}"
            ))
        };
        let wide_part = folded(&format!("({wide}*dot(k(1),k(1))+dot(k(2),k(2)))^4096"));
        for given in [None, Some(regulator)] {
            for factor in [&negative, &coefficient] {
                let numerator = product_of_sums(factor);
                assert!(expansion(numerator.as_view(), true).is_none());
                let refusal = NumeratorGroups::try_new_regulated(numerator.as_view(), true, given)
                    .err()
                    .unwrap();
                assert!(matches!(refusal, Refusal::LoopFactor(_)), "{refusal}");
            }
            let refusal = NumeratorGroups::try_new_regulated(wide_part.as_view(), true, given)
                .err()
                .unwrap();
            assert_eq!(refusal, Refusal::DependentCoefficients(3));
        }
        // With small powers and numbers, the same shapes are grouped.
        let small = product_of_sums(&parse(&format!("({external})^-2")));
        assert!(NumeratorGroups::try_new_regulated(small.as_view(), true, Some(regulator)).is_ok());
        let small = folded("(3*dot(k(1),k(1))+dot(k(2),k(2)))^2");
        assert_eq!(
            NumeratorGroups::try_new_regulated(small.as_view(), true, None)
                .unwrap()
                .shape()
                .0,
            2
        );
    }

    /// [`expansion`] also bounds what Symbolica's expansion exposes, with `S`
    /// a sum of four scalar products: inverse sums that an enclosing power or
    /// product brings together (`(D₅ + S^-1)^4096` has the term `S^-4096`, of
    /// about 10^10 terms once expanded, and so do products of such factors),
    /// an exponent that expands to an integer
    /// (`S^(4096 + (D₁+D₂)^2 - D₁^2 - 2*D₁*D₂ - D₂^2)`), a power whose
    /// exponent is not an integer (`(x^(1/2)*D₁ + D₂)^4096`), and an exact
    /// number that is not rational (`(i*N*D₁ + D₂)^4096` with
    /// `N = 2^50000 + 1`, coefficients of about 2^27 bits). All are refused
    /// before `expand` or `expand_in(dot)` runs, by the helper and through the
    /// [`NumeratorGroups`] entry points. Small inverse sums stay accepted.
    #[test]
    fn exposed_inverses_exponents_and_inexact_numbers_are_bounded_before_expanding() {
        Vakint::initialize_vakint_symbols();
        let regulator = variable("ε");
        let parse = |text: &str| vk_parse!(text).unwrap();
        let dot = |i: usize| format!("dot(p({i}),p({i}))");
        let inverse = format!("({})^-1", (1..=4).map(dot).collect::<Vec<_>>().join("+"));
        let factors = |range: RangeInclusive<usize>| {
            range
                .map(|i| format!("({}+{inverse})", dot(i)))
                .collect::<Vec<_>>()
                .join("*")
        };
        let wide = &Integer::new(2).pow(50_000) + &Integer::one();
        let refused = [
            parse(&format!("({}+{inverse})^4096", dot(5))),
            parse(&factors(5..=12)),
            parse(&format!(
                "({})^(4096+({1}+{2})^2-{1}^2-2*{1}*{2}-{2}^2)",
                (1..=4).map(dot).collect::<Vec<_>>().join("+"),
                dot(1),
                dot(2)
            )),
            parse(&format!("(x^(1/2)*{}+{})^4096", dot(1), dot(2))),
            (Atom::i() * Atom::num(wide) * parse(&dot(1)) + parse(&dot(2))).pow(Atom::num(4096)),
        ];
        let product_of_sums = |factor: &Atom| {
            parse(&format!(
                "({factor})*g(hedge(1,1),hedge(2,1))*(x*dot(k(1),k(1))+dot(k(2),k(2)))"
            ))
        };
        for factor in &refused {
            for in_dots in [false, true] {
                assert!(expansion(factor.as_view(), in_dots).is_none(), "{factor}");
            }
            let numerator = product_of_sums(factor);
            assert!(expansion(numerator.as_view(), true).is_none());
            // A clean refusal: the product of sums is not distributed, or a
            // coefficient that is not rational is refused before it.
            for given in [None, Some(regulator)] {
                let refusal = NumeratorGroups::try_new_regulated(numerator.as_view(), true, given)
                    .err()
                    .unwrap();
                assert!(
                    matches!(refusal, Refusal::LoopFactor(_) | Refusal::Coefficient(_)),
                    "{refusal}"
                );
            }
        }

        // Small inverse sums keep their terms and are grouped.
        let terms = |text: &str, in_dots: bool| {
            expansion(parse(text).as_view(), in_dots).map(|size| size.terms)
        };
        for in_dots in [false, true] {
            assert_eq!(terms(&inverse, in_dots), Some(4));
            assert_eq!(
                terms(&format!("({}+{inverse})^2", dot(5)), in_dots),
                Some(15)
            );
            assert_eq!(terms(&factors(5..=6), in_dots), Some(25));
        }
        for factor in [
            inverse.clone(),
            format!("({}+{inverse})^2", dot(5)),
            factors(5..=6),
        ] {
            let numerator = product_of_sums(&parse(&factor));
            assert!(
                NumeratorGroups::try_new_regulated(numerator.as_view(), true, Some(regulator))
                    .is_ok(),
                "{factor}"
            );
        }
    }

    /// A built-in function is not an opaque atom of [`expansion`]: with
    /// `A = abs(abs(D₁) + abs(D₂) + abs(D₃) - 1)`, `(D₅ + A)^4096` has 4097
    /// terms as if `A` were one, but normalization turns `A^(2k)` into a power
    /// of a sum of four terms, which the expansion expands again (about
    /// 1.1 * 10^10 terms), and so with `x_i` in place of `D_i`, where `A` has
    /// no scalar product. Both are refused before `expand` or `expand_in(dot)`
    /// runs, by the helper and through the [`NumeratorGroups`] entry points,
    /// and [`fraction_size`] refuses built-in functions before `together`.
    /// Vakint's and user functions and built-in constants stay admitted.
    #[test]
    fn builtin_functions_are_refused_before_expanding() {
        Vakint::initialize_vakint_symbols();
        let regulator = variable("ε");
        let parse = |text: &str| vk_parse!(text).unwrap();
        let dot = |i: usize| format!("dot(p({i}),p({i}))");
        let normalizing = |inner: &dyn Fn(usize) -> String| {
            parse(&format!(
                "({}+abs(abs({})+abs({})+abs({})-1))^4096",
                dot(5),
                inner(1),
                inner(2),
                inner(3)
            ))
        };
        let product_of_sums = |factor: &Atom| {
            parse(&format!(
                "({factor})*g(hedge(1,1),hedge(2,1))*(x*dot(k(1),k(1))+dot(k(2),k(2)))"
            ))
        };
        for factor in [normalizing(&dot), normalizing(&|i| format!("x{i}"))] {
            assert!(contains_builtin_function(factor.as_view()), "{factor}");
            for in_dots in [false, true] {
                // Without the refusal, the bound would admit it.
                assert_eq!(
                    bounded_expansion(factor.as_view(), in_dots).map(|size| size.terms),
                    Some(4097)
                );
                assert!(expansion(factor.as_view(), in_dots).is_none(), "{factor}");
            }
            let numerator = product_of_sums(&factor);
            assert!(expansion(numerator.as_view(), true).is_none());
            for given in [None, Some(regulator)] {
                let refusal = NumeratorGroups::try_new_regulated(numerator.as_view(), true, given)
                    .err()
                    .unwrap();
                assert!(
                    matches!(refusal, Refusal::LoopFactor(_) | Refusal::Coefficient(_)),
                    "{refusal}"
                );
            }
        }
        for builtin in ["abs(x)", "log(x)", "sin(x)", "cos(x)", "conj(x)"] {
            let inside = parse(&format!("({}+f({builtin}))^2", dot(1)));
            assert!(contains_builtin_function(inside.as_view()), "{inside}");
            assert!(expansion(inside.as_view(), false).is_none(), "{inside}");
            let fraction = parse(&format!("(ε+{builtin})^2+ε^-1"));
            assert!(fraction_size(fraction.as_view()).is_none(), "{fraction}");
        }
        assert!(fraction_size(parse("(ε+x)^2+ε^-1").as_view()).is_some());
        // `exp` and `sqrt` normalize to powers, refused for their exponents.
        for power in ["exp(x)", "sqrt(x)"] {
            let power = parse(&format!("({}+{power})^2", dot(1)));
            assert!(!contains_builtin_function(power.as_view()), "{power}");
            for in_dots in [false, true] {
                assert!(expansion(power.as_view(), in_dots).is_none(), "{power}");
            }
            assert!(fraction_size(power.as_view()).is_none(), "{power}");
        }

        // Vakint's and user functions and built-in constants stay opaque.
        let opaque = parse(&format!(
            "({}+f(x)+g(hedge(1,1),hedge(2,1))+p(1,hedge(1,1)))^2",
            dot(1)
        )) * Atom::var(Symbol::PI);
        assert!(!contains_builtin_function(opaque.as_view()));
        for in_dots in [false, true] {
            assert!(expansion(opaque.as_view(), in_dots).is_some());
        }
    }

    /// [`expansion`] bounds the steps of Symbolica's expansion, not only its
    /// terms: with `F₀ = D₂` and `Fₙ₊₁ = (D₁ + Fₙ)^-1`, `Fₙ` has `n + 1`
    /// terms, but the expansion of `Fₙ₊₁` expands `Fₙ` with its base and
    /// again as a multinomial term, about `2^n` steps. `F₄₀`, and the chains
    /// through products and squares, are refused before `expand` or
    /// `expand_in(dot)` runs, by the helper and through the
    /// [`NumeratorGroups`] entry points; their bounds increase along the
    /// chain. `F₂` and `F₃`, products of nested sums, and powers of sums with
    /// many terms stay accepted.
    #[test]
    fn recursive_expansion_work_is_bounded_before_expanding() {
        Vakint::initialize_vakint_symbols();
        let regulator = variable("ε");
        let parse = |text: &str| vk_parse!(text).unwrap();
        let dot = |i: usize| parse(&format!("dot(p({i}),p({i}))"));
        let chain = |step: &dyn Fn(Atom) -> Atom, depth: usize| {
            (0..depth).fold(dot(2), |nested, _| step(nested))
        };
        let inverse = |nested: Atom| (dot(1) + nested).pow(Atom::num(-1));
        let squared = |nested: Atom| (dot(1) + nested).pow(Atom::num(-2));
        let product = |nested: Atom| ((dot(1) + &nested) * (dot(3) + nested)).pow(Atom::num(-1));
        let scaled = |nested: Atom| (dot(1) + dot(3) * nested).pow(Atom::num(-1));
        let product_of_sums = |factor: &Atom| {
            parse(&format!(
                "({factor})*g(hedge(1,1),hedge(2,1))*(x*dot(k(1),k(1))+dot(k(2),k(2)))"
            ))
        };
        // The product chain doubles its size at every level.
        let steps: [(&dyn Fn(Atom) -> Atom, usize); 4] = [
            (&inverse, 40),
            (&squared, 40),
            (&scaled, 40),
            (&product, 12),
        ];
        for (step, deepest) in steps {
            for in_dots in [false, true] {
                // The bound increases until it refuses, and refuses deeper.
                let mut previous = Some(0);
                for depth in 0..=deepest {
                    let nested = chain(step, depth);
                    let work = expansion(nested.as_view(), in_dots).map(|size| size.work);
                    match (previous, work) {
                        (Some(previous), Some(work)) => assert!(work > previous, "{nested}"),
                        (_, None) => assert!(depth > 1, "{nested}"),
                        (None, Some(_)) => panic!("{nested} is admitted below a refusal"),
                    }
                    previous = work;
                }
                assert_eq!(previous, None);
            }
            let numerator = product_of_sums(&chain(step, deepest));
            for given in [None, Some(regulator)] {
                let refusal = NumeratorGroups::try_new_regulated(numerator.as_view(), true, given)
                    .err()
                    .unwrap();
                assert!(
                    matches!(refusal, Refusal::LoopFactor(_) | Refusal::Coefficient(_)),
                    "{refusal}"
                );
            }
        }
        for (depth, terms) in [(2, 3), (3, 4)] {
            let nested = chain(&inverse, depth);
            for in_dots in [false, true] {
                assert_eq!(
                    expansion(nested.as_view(), in_dots).map(|size| size.terms),
                    Some(terms)
                );
            }
            let numerator = product_of_sums(&nested);
            assert!(
                NumeratorGroups::try_new_regulated(numerator.as_view(), true, Some(regulator))
                    .is_ok(),
                "{nested}"
            );
        }
        // Powers and products of sums without nested inverses stay accepted
        // near the term limit.
        let sum = |range: RangeInclusive<usize>| {
            range
                .map(|i| format!("dot(p({i}),p({i}))"))
                .collect::<Vec<_>>()
                .join("+")
        };
        for (text, terms) in [
            (format!("({})^100", sum(1..=2)), 101),
            (format!("({})^4", sum(1..=20)), 8855),
            (format!("({})^5", sum(1..=20)), 42504),
            (
                format!("({})*({})*({})", sum(1..=64), sum(65..=128), sum(129..=192)),
                262_144,
            ),
        ] {
            for in_dots in [false, true] {
                assert_eq!(
                    expansion(parse(&text).as_view(), in_dots).map(|size| size.terms),
                    Some(terms),
                    "{text}"
                );
            }
        }
    }

    /// `expand_in(dot)` leaves a subexpression without `dot` whole, but the
    /// distribution and normalization around it take it apart, so
    /// [`expansion`] bounds all of it ([`DotFree::expansion`]):
    /// `(D₁ + 1) (x + T) - x` becomes `D₁ (x + T) + T`, whose 32nd power
    /// raises `T`, here `2^(100000001/2)`, `2^200000` or `i 2^50000`; and
    /// normalization and expansion visit every factor of `U`, a product of
    /// 6000 variables, in each of the `3 × 1023` mixed terms of
    /// `(D₂ + (D₁ + U)^-1024)^-1`, as for `U` a sum of 6000 terms or a power of
    /// such a product. All are refused before `expand` or `expand_in(dot)`
    /// runs, by the helper and through the [`NumeratorGroups`] entry points,
    /// and [`fraction_size`] refuses them before `together`. A sum left bare
    /// becomes terms of the enclosing sum, which the bound counts. Small
    /// subexpressions without `dot` stay accepted.
    #[test]
    fn dot_free_subexpressions_are_bounded_before_expanding() {
        Vakint::initialize_vakint_symbols();
        let regulator = variable("ε");
        let parse = |text: &str| vk_parse!(text).unwrap();
        let dot = |i: usize| parse(&format!("dot(p({i}),p({i}))"));
        let x = parse("x");
        let exposed = |hidden: &Atom, exponent: i64| {
            ((dot(1) + Atom::num(1)) * (&x + hidden) - &x).pow(Atom::num(exponent))
        };
        let nested =
            |inner: &Atom| (dot(2) + (dot(1) + inner).pow(Atom::num(-1024))).pow(Atom::num(-1));
        let product_of_sums = |factor: &Atom| {
            factor * parse("g(hedge(1,1),hedge(2,1))*(x*dot(k(1),k(1))+dot(k(2),k(2)))")
        };
        let variables = |separator: &str| {
            parse(
                &(1..=6000)
                    .map(|i| format!("x{i}"))
                    .collect::<Vec<_>>()
                    .join(separator),
            )
        };
        let half = Atom::num(2).pow(Atom::num(Rational::new(100_000_001, 2)));
        let wide = Atom::num(Integer::new(2).pow(200_000));
        let imaginary = Atom::i() * Atom::num(Integer::new(2).pow(50_000));
        let product = variables("*");
        let large = [
            product.clone(),
            variables("+"),
            product.clone().pow(Atom::num(2)),
        ];

        // Each atom of a large subexpression is charged, with or without `dot`:
        // a sum of variables term by term, as `expand` expands each.
        assert!(!contains_dot(product.as_view()));
        let leaf = dot_free_leaf(product.as_view()).unwrap();
        assert_eq!((leaf.work, leaf.reexpansion), (6001, 6000 * 12));
        for inner in &large {
            for in_dots in [false, true] {
                let size = expansion(inner.as_view(), in_dots).unwrap();
                let reexpansion = size.terms.checked_mul(size.reexpansion).unwrap();
                assert!(size.work >= 6000 && reexpansion >= 18000, "{size:?}");
            }
        }
        // A wide term of a sum without `dot` keeps its bits.
        let sum = &x + &wide;
        assert!(dot_free_leaf(sum.as_view()).unwrap().numerator > 200_000);
        assert!(dot_free_leaf((&x + &half).as_view()).is_none());
        assert!(dot_free_leaf((&x + &imaginary).as_view()).is_none());

        let refused = [&half, &wide, &imaginary]
            .map(|hidden| exposed(hidden, 32))
            .into_iter()
            .chain(large.iter().map(nested));
        for factor in refused {
            let text = excerpt(factor.as_view());
            for in_dots in [false, true] {
                assert!(expansion(factor.as_view(), in_dots).is_none(), "{text}");
            }
            assert!(fraction_size(factor.as_view()).is_none(), "{text}");
            let numerator = product_of_sums(&factor);
            assert!(expansion(numerator.as_view(), true).is_none(), "{text}");
            for given in [None, Some(regulator)] {
                let refusal = NumeratorGroups::try_new_regulated(numerator.as_view(), true, given)
                    .err()
                    .unwrap();
                assert!(
                    matches!(refusal, Refusal::LoopFactor(_) | Refusal::Coefficient(_)),
                    "{text}: {refusal}"
                );
            }
        }

        // The terms of a sum left bare count among the terms of the
        // expansion: `(D₁ + 1) S` has the terms of `S`, which later factors
        // multiply, as does `(D₁ + 1/y) (y S)`.
        let six = parse("x1+x2+x3+x4+x5+x6");
        let shifted = |i: usize| dot(i) + Atom::num(1);
        for bare in [
            shifted(1) * &six,
            shifted(1) * &six * shifted(2) * shifted(3) * shifted(4) * shifted(5),
            parse("f(x)")
                * (shifted(1) * &six * shifted(2) * shifted(3) + dot(6))
                * shifted(4)
                * shifted(5),
            (dot(1) + parse("1/y")) * parse("y") * &six,
            // The terms of `S` times `D₄` are distinct terms of the base.
            ((shifted(1) * &six + dot(6)) * shifted(4)).pow(Atom::num(3)),
        ] {
            let expanded = bare.expand_in(Atom::var(S.dot));
            let actual = match expanded.as_view() {
                AtomView::Add(sum) => sum.get_nargs(),
                _ => 1,
            };
            let bound = expansion(bare.as_view(), true).unwrap().terms;
            assert!(
                bound >= u64::try_from(actual).unwrap(),
                "{bare}: {bound} < {actual}"
            );
        }

        // Small subexpressions without `dot` stay accepted.
        for factor in [
            exposed(&Atom::num(3), 2),
            (dot(2) + (dot(1) + parse("x*y")).pow(Atom::num(-2))).pow(Atom::num(-1)),
        ] {
            for in_dots in [false, true] {
                assert!(expansion(factor.as_view(), in_dots).is_some(), "{factor}");
            }
            let numerator = product_of_sums(&factor);
            assert!(
                NumeratorGroups::try_new_regulated(numerator.as_view(), true, Some(regulator))
                    .is_ok(),
                "{factor}"
            );
        }
    }

    /// Normalization merges like terms of the expansion, so a sum brings the
    /// coefficients of its summands to a common denominator: with
    /// `P = 2^100000` and `Q = P + 1`, `((D₁ + 1) (x + 1/P) - x + 1/Q)^2`
    /// becomes `D₁ (x + 1/P) + 1/P + 1/Q` squared, whose `(1/P + 1/Q)^2` has
    /// a denominator of about 400000 bits, and `expand_in(dot)` walks through
    /// function arguments in its test for `dot`, so `f(U)`, with `U` a product
    /// of 6000 variables, costs as much as `U` in each mixed term of
    /// `(D₂ + (D₁ + f(U))^-1024)^-1`. Both are refused before `expand` or
    /// `expand_in(dot)` runs, by the helper and through the
    /// [`NumeratorGroups`] entry points. The bound covers the merged
    /// coefficients of the actual expansion, small shapes stay accepted, and a
    /// numerator that `expand_in(dot)` leaves unchanged takes the regulated
    /// route whatever the bits of its distinct terms.
    #[test]
    fn merged_coefficients_and_function_arguments_are_bounded_before_expanding() {
        Vakint::initialize_vakint_symbols();
        let regulator = variable("ε");
        let parse = |text: &str| vk_parse!(text).unwrap();
        let dot = |i: usize| parse(&format!("dot(p({i}),p({i}))"));
        let x = parse("x");
        let units_text = |count: usize| {
            (1..=count)
                .map(|i| format!("dot(p({i}),p({i}))"))
                .collect::<Vec<_>>()
                .join("+")
        };
        let merged = |p: &Integer, q: &Integer, exponent: i64| {
            ((dot(1) + Atom::num(1)) * (&x + Atom::num(Rational::from(p.clone()).inv())) - &x
                + Atom::num(Rational::from(q.clone()).inv()))
            .pow(Atom::num(exponent))
        };
        let nested =
            |inner: &Atom| (dot(2) + (dot(1) + inner).pow(Atom::num(-1024))).pow(Atom::num(-1));
        let product_of_sums = |factor: &Atom| {
            factor * parse("g(hedge(1,1),hedge(2,1))*(x*dot(k(1),k(1))+dot(k(2),k(2)))")
        };
        let product = parse(
            &(1..=6000)
                .map(|i| format!("x{i}"))
                .collect::<Vec<_>>()
                .join("*"),
        );
        let function = parse(&format!("f({product})"));

        // Denominators of a sum add up, numerators keep the largest excess.
        let wide = Integer::new(2).pow(100_000);
        let coprime = &wide + &Integer::one();
        let terms = parse(&format!("x/{wide}+y/{coprime}"));
        let leaf = dot_free_leaf(terms.as_view()).unwrap();
        assert_eq!((leaf.numerator, leaf.denominator), (100_002, 200_002));
        let sum = parse(&format!("dot(p(1),p(1))/{wide}+dot(p(2),p(2))/{coprime}"));
        let size = expansion(sum.as_view(), false).unwrap();
        assert_eq!((size.numerator, size.denominator), (100_002, 200_002));
        // Unit coefficients add only the bits of their count.
        let units = parse(&units_text(64));
        let size = expansion(units.as_view(), true).unwrap();
        assert_eq!((size.terms, size.numerator, size.denominator), (64, 6, 0));

        // Each atom inside the arguments of a function is charged.
        assert_eq!(atom_nodes(function.as_view()), Some(6002));
        assert_eq!(atom_nodes(dot(1).as_view()), Some(5));
        assert_eq!(dot_free_size(function.as_view()).unwrap().nodes, 6002);
        let size = bounded_expansion(function.as_view(), false).unwrap();
        assert_eq!((size.work, size.reexpansion), (6002, 18015));
        // A power of a sum of 20 scalar products (5 atoms each) stays within
        // the work limit: 42504 terms of 121 steps each (5 distinct scalar
        // products of 24, [`leaf_reexpansion`]), and with `expand_in(dot)` the
        // tests for `dot` of the sum (101 atoms), of the power (103) and of the
        // terms of its expanded base (141).
        let power = parse(&format!("({})^5", units_text(20)));
        for (in_dots, work) in [(false, 5_143_087), (true, 5_143_432)] {
            let size = expansion(power.as_view(), in_dots).unwrap();
            assert_eq!((size.terms, size.work), (42504, work));
            assert!(size.work < MAX_EXPANSION_WORK);
        }

        for factor in [merged(&wide, &coprime, 2), nested(&function)] {
            let text = excerpt(factor.as_view());
            for in_dots in [false, true] {
                assert!(expansion(factor.as_view(), in_dots).is_none(), "{text}");
            }
            assert!(fraction_size(factor.as_view()).is_none(), "{text}");
            assert!(!expands_trivially_in_dot(factor.as_view()), "{text}");
            let numerator = product_of_sums(&factor);
            assert!(expansion(numerator.as_view(), true).is_none(), "{text}");
            for given in [None, Some(regulator)] {
                let refusal = NumeratorGroups::try_new_regulated(numerator.as_view(), true, given)
                    .err()
                    .unwrap();
                assert!(
                    matches!(refusal, Refusal::LoopFactor(_) | Refusal::Coefficient(_)),
                    "{text}: {refusal}"
                );
            }
        }

        // The bound covers the merged coefficients of the actual expansion.
        let moderate = Integer::new(2).pow(1000);
        let factor = merged(&moderate, &(&moderate + &Integer::one()), 2);
        for in_dots in [false, true] {
            let bound = expansion(factor.as_view(), in_dots).unwrap();
            let expanded = if in_dots {
                factor.expand_in(Atom::var(S.dot))
            } else {
                factor.expand()
            };
            let terms = match expanded.as_view() {
                AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
                term => vec![term],
            };
            let mut widest = 0;
            for term in terms {
                let factors = match term {
                    AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                    factor => vec![factor],
                };
                for coefficient in factors.into_iter().filter_map(rational) {
                    widest = widest.max(magnitude_bits(coefficient.denominator_ref()));
                    assert!(magnitude_bits(coefficient.numerator_ref()) <= bound.numerator);
                    assert!(magnitude_bits(coefficient.denominator_ref()) <= bound.denominator);
                }
            }
            // `(1/P + 1/Q)^2` merges the two denominators.
            assert!(widest > 4000, "{widest}");
        }

        // Small shapes stay within the bound (`f` itself is outside the
        // grammar, and the numerator with it is refused as a coefficient).
        let small = merged(&Integer::new(3), &Integer::new(5), 2);
        for factor in [
            &small,
            &(dot(2) + (dot(1) + parse("f(x*y)")).pow(Atom::num(-2))).pow(Atom::num(-1)),
        ] {
            for in_dots in [false, true] {
                assert!(expansion(factor.as_view(), in_dots).is_some(), "{factor}");
            }
            assert!(expansion(product_of_sums(factor).as_view(), true).is_some());
        }
        let numerator = product_of_sums(&small);
        assert!(
            NumeratorGroups::try_new_regulated(numerator.as_view(), true, Some(regulator)).is_ok()
        );

        // `expand_in(dot)` leaves a distributed numerator unchanged: its
        // distinct terms do not merge, so it skips the bound.
        let distributed = parse(&format!(
            "{}*ε*g(hedge(1,1),hedge(2,1))*dot(k(1),k(1))+{}*ε^-1*g(hedge(1,1),hedge(2,1))*dot(k(2),k(2))",
            wide_reciprocal(1),
            wide_reciprocal(3)
        ));
        assert!(expansion(distributed.as_view(), true).is_none());
        for unchanged in [
            distributed.clone(),
            parse("x*(1+y)*dot(k(1),k(1))^2+f(dot(k(1),k(2))+1)*(x+y)^-3"),
            parse("(x+y)^2+dot(k(1),k(1))^-1"),
        ] {
            assert!(expands_trivially_in_dot(unchanged.as_view()), "{unchanged}");
            assert_eq!(unchanged.expand_in(Atom::var(S.dot)), unchanged);
        }
        for changed in [
            "(dot(k(1),k(1))+1)*x",
            "(dot(k(1),k(1))+dot(k(2),k(2)))^2",
            "(dot(k(1),k(1))+x)^-2",
        ] {
            let changed = parse(changed);
            assert!(!expands_trivially_in_dot(changed.as_view()), "{changed}");
            assert_ne!(changed.expand_in(Atom::var(S.dot)), changed);
        }
        let groups =
            NumeratorGroups::try_new_regulated(distributed.as_view(), true, Some(regulator))
                .unwrap();
        assert_eq!(groups.shape(), (1, 2));
        assert!(groups.regulator_points().is_some());
    }

    /// `expand_in(dot)` tests every sum, product and power that it visits for
    /// `dot`, walking through function arguments, so with
    /// `F = f(D₁, x, …, x)` (100000 trailing `x`), `T₀ = 1 + F` and
    /// `Tₙ₊₁ = 1 + x Tₙ`, the 200 sums and products around `F` in `T₁₀₀` walk
    /// through it about 200 times, above the work limit. [`expansion`] charges
    /// those walks ([`Expansion::tested`]), in proportion to the depth, and
    /// refuses `T₁₀₀`, by the helper and through the [`NumeratorGroups`] entry
    /// points, before `expand_in(dot)` runs; `expand`, which does not test,
    /// stays admitted. The same holds with `F = f(x, …, x, D₁)`, where a test
    /// for `dot` of each subexpression would walk through all of `F`: the
    /// bound finds `dot` in a single pass ([`bounds`]). A small `T₂` stays
    /// accepted.
    #[test]
    fn tests_for_dot_around_a_large_function_are_bounded_before_expanding() {
        Vakint::initialize_vakint_symbols();
        let regulator = variable("ε");
        let parse = |text: &str| vk_parse!(text).unwrap();
        let x = parse("x");
        let function = |trailing: usize, first: bool| {
            let mut arguments = vec!["x"; trailing];
            let dot = "dot(p(1),p(1))";
            if first {
                arguments.insert(0, dot);
            } else {
                arguments.push(dot);
            }
            parse(&format!("f({})", arguments.join(",")))
        };
        let chain = |function: Atom, depth: usize| {
            (0..depth).fold(Atom::num(1) + function, |nested, _| {
                Atom::num(1) + &x * nested
            })
        };
        let product_of_sums = |factor: &Atom| {
            factor * parse("g(hedge(1,1),hedge(2,1))*(x*dot(k(1),k(1))+dot(k(2),k(2)))")
        };

        for first in [true, false] {
            let large = function(100_000, first);
            assert_eq!(atom_nodes(large.as_view()), Some(100_006));
            // Each level, a sum around a product, tests `F` three times.
            let shallow = chain(large.clone(), 10);
            let size = expansion(shallow.as_view(), true).unwrap();
            assert!(size.work > 30 * 100_006, "{size:?}");
            let nested = chain(large, 100);
            assert!(expansion(nested.as_view(), true).is_none());
            assert!(!expands_trivially_in_dot(nested.as_view()));
            let numerator = product_of_sums(&nested);
            assert!(expansion(numerator.as_view(), true).is_none());
            for given in [None, Some(regulator)] {
                let refusal = NumeratorGroups::try_new_regulated(numerator.as_view(), true, given)
                    .err()
                    .unwrap();
                assert!(
                    matches!(refusal, Refusal::LoopFactor(_) | Refusal::Coefficient(_)),
                    "{refusal}"
                );
            }
            // Without the tests, one step per atom of `F`.
            let size = expansion(nested.as_view(), false).unwrap();
            assert!(size.work < 2 * 100_006, "{size:?}");
        }

        // A small `T₂` stays accepted, and its bound covers the expansion.
        for first in [true, false] {
            let nested = chain(function(5, first), 2);
            let tested = expansion(nested.as_view(), true).unwrap();
            let untested = expansion(nested.as_view(), false).unwrap();
            assert!(tested.work > untested.work, "{tested:?}");
            let expanded = nested.expand_in(Atom::var(S.dot));
            let actual = match expanded.as_view() {
                AtomView::Add(sum) => sum.get_nargs(),
                _ => 1,
            };
            assert!(tested.terms >= u64::try_from(actual).unwrap(), "{expanded}");
        }
    }

    /// `expand_in(dot)` tests the expanded factors of a product and the terms
    /// of an expanded base for `dot`, whose expansion can far exceed their
    /// atoms: with `F = f(x, …, x)` (100000 arguments) and `D = D₁`,
    /// `F (D + x₁ + … + x₁₈₀) - F D` expands to 180 copies of `F`, which
    /// `y` times it walks through, above the work limit
    /// ([`Expansion::expanded`]). And normalization raises each of the 800
    /// functions `fᵢ()` in `D ∏ᵢ fᵢ()` to the power of a multinomial term of
    /// `(1 + D ∏ᵢ fᵢ())^4096`, whose tests walk through each power three
    /// times in each of the 4097 terms ([`leaf_reexpansion`]). Both are
    /// refused before `expand_in(dot)` runs, by the helper and through the
    /// [`NumeratorGroups`] entry points, while smaller shapes stay accepted
    /// and the bound covers the atoms of their actual expansions.
    #[test]
    fn tests_of_expanded_factors_and_raised_leaves_are_bounded_before_expanding() {
        Vakint::initialize_vakint_symbols();
        let regulator = variable("ε");
        let parse = |text: &str| vk_parse!(text).unwrap();
        let dot = |i: usize| parse(&format!("dot(p({i}),p({i}))"));
        let product_of_sums = |factor: &Atom| {
            factor * parse("g(hedge(1,1),hedge(2,1))*(x*dot(k(1),k(1))+dot(k(2),k(2)))")
        };
        let sum = |count: usize| {
            parse(
                &(1..=count)
                    .map(|i| format!("x{i}"))
                    .collect::<Vec<_>>()
                    .join("+"),
            )
        };
        let cancelled =
            |function: &Atom, count: usize| function * (dot(1) + sum(count)) - function * dot(1);
        let raised = |count: usize, exponent: i64| {
            let functions = parse(
                &(1..=count)
                    .map(|i| format!("fw{i}()"))
                    .collect::<Vec<_>>()
                    .join("*"),
            );
            (Atom::num(1) + dot(1) * functions).pow(Atom::num(exponent))
        };
        let large = parse(&format!("f({})", vec!["x"; 100_000].join(",")));
        assert_eq!(atom_nodes(large.as_view()), Some(100_001));

        // The bound covers the 180 copies of `F` in the expanded factor, whose
        // own tests stay within the work limit.
        let factor = cancelled(&large, 180);
        let size = expansion(factor.as_view(), true).unwrap();
        assert!(size.expanded_nodes().unwrap() > 181 * 100_001, "{size:?}");
        assert!(size.work < MAX_EXPANSION_WORK);
        // The base of `(1 + D ∏ᵢ fᵢ())^4096` has 800 functions of 12 and a
        // scalar product of 24: its 4097 terms are expanded again in about
        // `2 × 9624` steps each.
        let base = raised(800, 1);
        let size = expansion(base.as_view(), true).unwrap();
        assert_eq!(size.reexpansion, 800 * 12 + 24);

        let refused = [parse("y") * &factor, raised(800, 4096)];
        for numerator in &refused {
            let text = excerpt(numerator.as_view());
            assert!(expansion(numerator.as_view(), true).is_none(), "{text}");
            let numerator = product_of_sums(numerator);
            assert!(expansion(numerator.as_view(), true).is_none(), "{text}");
            for given in [None, Some(regulator)] {
                let refusal = NumeratorGroups::try_new_regulated(numerator.as_view(), true, given)
                    .err()
                    .unwrap();
                assert!(
                    matches!(refusal, Refusal::LoopFactor(_) | Refusal::Coefficient(_)),
                    "{text}: {refusal}"
                );
            }
        }
        // `expand` does not test for `dot`, and expands `F` only once.
        assert!(expansion(refused[0].as_view(), false).is_some());

        // Smaller shapes stay accepted, and the bound covers the atoms of
        // their expansions.
        let small = parse("f(x,x,x,x,x)");
        for shape in [
            parse("y") * cancelled(&small, 20),
            raised(800, 2),
            raised(8, 6),
            (dot(1) + dot(2) * parse("x*y") + parse("z")).pow(Atom::num(4)),
            (dot(1) + (dot(2) + dot(3)).pow(Atom::num(-1))).pow(Atom::num(3)),
            (dot(2) + (dot(1) + parse("x*y")).pow(Atom::num(-2))).pow(Atom::num(-1)),
            (dot(5) + (dot(2) + (dot(1) + dot(3)).pow(Atom::num(-1))).pow(Atom::num(-1)))
                .pow(Atom::num(3)),
        ] {
            for in_dots in [false, true] {
                let size = expansion(shape.as_view(), in_dots).unwrap();
                let expanded = if in_dots {
                    shape.expand_in(Atom::var(S.dot))
                } else {
                    shape.expand()
                };
                let actual = atom_nodes(expanded.as_view()).unwrap();
                assert!(
                    size.expanded_nodes().unwrap() >= actual,
                    "{shape}: {size:?} < {actual}"
                );
            }
            // `f` and `fwᵢ` are outside the grammar, which refuses the
            // numerator as a coefficient, after the bound.
            assert!(
                expansion(product_of_sums(&shape).as_view(), true).is_some(),
                "{shape}"
            );
        }
    }

    /// Normalization raises a product without `dot` to the power of a
    /// multinomial term factor by factor (`normalize.rs:1008`), so
    /// [`DotFree`] charges each factor its own [`leaf_reexpansion`] and
    /// [`leaf_expanded`]: with `P` and `Q` products of 600 and 150 functions
    /// `pfᵢ()` and `qfⱼ()` (registered after `dot`) and `D = D₁`, the 4097
    /// terms of `(P + D Q)^4096` wrap each of the 750 functions in a power
    /// and walk through it again. The bound refuses it before `expand_in(dot)`
    /// runs, by the helper and through the [`NumeratorGroups`] entry points,
    /// while a small version stays accepted and its bound covers the atoms of
    /// its actual expansion.
    #[test]
    fn factors_of_dot_free_products_are_raised_one_by_one() {
        Vakint::initialize_vakint_symbols();
        let regulator = variable("ε");
        let parse = |text: &str| vk_parse!(text).unwrap();
        let dot = parse("dot(p(1),p(1))");
        let product_of_sums = |factor: &Atom| {
            factor * parse("g(hedge(1,1),hedge(2,1))*(x*dot(k(1),k(1))+dot(k(2),k(2)))")
        };
        let functions = |name: &str, count: usize| {
            parse(
                &(1..=count)
                    .map(|i| format!("{name}{i}()"))
                    .collect::<Vec<_>>()
                    .join("*"),
            )
        };
        let raised = |left: usize, right: usize, exponent: i64| {
            (functions("pf", left) + &dot * functions("qf", right)).pow(Atom::num(exponent))
        };

        // Each function of `P` and `Q` is charged on its own, in the product
        // and around it.
        for (name, count) in [("pf", 600u64), ("qf", 150)] {
            let product = functions(name, usize::try_from(count).unwrap());
            let size = dot_free_size(product.as_view()).unwrap();
            assert_eq!(
                (size.reexpansion, size.expanded),
                (count * 12, 1 + count * 3)
            );
            let leaf = dot_free_leaf(product.as_view()).unwrap();
            assert_eq!(
                (leaf.reexpansion, leaf.expanded),
                (count * 12, 1 + count * 3)
            );
        }

        let numerator = raised(600, 150, 4096);
        for in_dots in [false, true] {
            assert!(expansion(numerator.as_view(), in_dots).is_none());
        }
        let numerator = product_of_sums(&numerator);
        assert!(expansion(numerator.as_view(), true).is_none());
        for given in [None, Some(regulator)] {
            let refusal = NumeratorGroups::try_new_regulated(numerator.as_view(), true, given)
                .err()
                .unwrap();
            assert!(
                matches!(refusal, Refusal::LoopFactor(_) | Refusal::Coefficient(_)),
                "{refusal}"
            );
        }

        // A small version stays accepted, and the bound covers the atoms of
        // its expansion.
        let small = raised(3, 2, 2);
        for in_dots in [false, true] {
            let size = expansion(small.as_view(), in_dots).unwrap();
            let expanded = if in_dots {
                small.expand_in(Atom::var(S.dot))
            } else {
                small.expand()
            };
            let actual = atom_nodes(expanded.as_view()).unwrap();
            assert!(
                size.expanded_nodes().unwrap() >= actual,
                "{small}: {size:?} < {actual}"
            );
        }
    }

    /// Normalization raises each factor of a product to the power of a
    /// multinomial term separately (`normalize.rs:1008`), each in its own
    /// power of up to 11 bytes, so [`Expansion::width`] charges every factor
    /// of a term its [`FRAME_BITS`], and [`Expansion::footprint`] the product,
    /// the coefficient and the sum. With `P` and `Q` products of 480 functions
    /// `pfᵢ()` and `qfⱼ()`, one of each padded with three large integers so
    /// that `P` and `D Q` (`D = D₁`) each take about 65150 bytes, the 1021
    /// terms of `(P + D Q)^1024` with both exponents at least two take more
    /// than 128 MiB, while the bytes of `P` and `D Q` alone, once per
    /// multinomial term, fit within it. The bound refuses it before
    /// `expand` or `expand_in(dot)` runs, by the helper and through the
    /// [`NumeratorGroups`] entry points, while a small version stays accepted
    /// and its footprint covers the bytes of its actual expansions.
    #[test]
    fn powers_around_the_factors_of_terms_are_charged_in_the_footprint() {
        Vakint::initialize_vakint_symbols();
        let regulator = variable("ε");
        let parse = |text: &str| vk_parse!(text).unwrap();
        let dot = parse("dot(p(1),p(1))");
        let product_of_sums = |factor: &Atom| {
            factor * parse("g(hedge(1,1),hedge(2,1))*(x*dot(k(1),k(1))+dot(k(2),k(2)))")
        };
        let functions = |name: &str, count: usize, digits: usize| {
            let large = "9".repeat(digits);
            parse(
                &(1..=count)
                    .map(|i| match i {
                        1 => format!("{name}1({large},{large},{large})"),
                        _ => format!("{name}{i}()"),
                    })
                    .collect::<Vec<_>>()
                    .join("*"),
            )
        };
        let bytes = |atom: &Atom| u64::try_from(atom.as_view().get_byte_size()).unwrap();
        let shape = |count: usize, digits: usize| {
            let left = functions("pf", count, digits);
            let right = &dot * functions("qf", count, digits);
            (left, right)
        };
        let power =
            |(left, right): &(Atom, Atom), exponent: i64| (left + right).pow(Atom::num(exponent));

        let parts = shape(480, 49_578);
        let (left, right) = &parts;
        for part in [left, right] {
            assert!((65_100..=65_200).contains(&bytes(part)), "{}", bytes(part));
        }
        // The bytes of `P` and `D Q` alone, once per multinomial term, fit
        // within the limit, but each of their 960 factors carries its own
        // power: the smallest of the 1021 terms with both exponents at least
        // two exceeds a 1021st of it.
        assert!(1025 * 8 * (bytes(left) + bytes(right)) < MAX_EXPANDED_FOOTPRINT_BITS);
        let mixed = left.pow(Atom::num(2)) * right.pow(Atom::num(2));
        assert!(1021 * 8 * bytes(&mixed) > MAX_EXPANDED_FOOTPRINT_BITS);
        // Each function of `P` is charged its own power.
        let size = dot_free_size(left.as_view()).unwrap();
        assert!(size.width >= 8 * bytes(left) + 480 * FRAME_BITS, "{size:?}");
        let numerator = power(&parts, 1024);
        for in_dots in [false, true] {
            assert!(expansion(numerator.as_view(), in_dots).is_none());
            // The footprint alone refuses it.
            let base = expansion((left + right).as_view(), in_dots).unwrap();
            assert!(base.pow(1024).is_none());
            assert!(Expansion { width: 0, ..base }.pow(1024).is_some());
        }
        let numerator = product_of_sums(&numerator);
        assert!(expansion(numerator.as_view(), true).is_none());
        for given in [None, Some(regulator)] {
            let refusal = NumeratorGroups::try_new_regulated(numerator.as_view(), true, given)
                .err()
                .unwrap();
            assert!(
                matches!(refusal, Refusal::LoopFactor(_) | Refusal::Coefficient(_)),
                "{refusal}"
            );
        }

        // A small version stays accepted, and its footprint covers the bytes
        // of its expansions.
        let small = power(&shape(10, 40), 4);
        for in_dots in [false, true] {
            let size = expansion(small.as_view(), in_dots).unwrap();
            let expanded = if in_dots {
                small.expand_in(Atom::var(S.dot))
            } else {
                small.expand()
            };
            let actual = 8 * bytes(&expanded);
            assert!(
                size.footprint().unwrap() >= actual,
                "{small}: {size:?} < {actual}"
            );
        }
    }

    /// [`fraction_size`] bounds the integer denominator of a sum before and
    /// after each lcm, also without symbolic denominators: a sum of `x_i/p_i`
    /// over the primes below 4000 (an lcm of about 5700 bits) and a single
    /// `x/2^5000` are refused, a sum over the first 20 primes is not.
    #[test]
    fn fraction_size_bounds_integer_denominators() {
        Vakint::initialize_vakint_symbols();
        let primes = (2u32..4000)
            .filter(|n| (2..*n).take_while(|d| d * d <= *n).all(|d| n % d != 0))
            .collect::<Vec<_>>();
        let sum = |count: usize| {
            let terms = primes[..count]
                .iter()
                .enumerate()
                .map(|(index, prime)| format!("x{index}/{prime}"))
                .collect::<Vec<_>>();
            vk_parse!(&terms.join("+")).unwrap()
        };
        assert!(fraction_size(sum(primes.len()).as_view()).is_none());
        assert!(fraction_size(sum(20).as_view()).is_some());
        assert!(fraction_size(vk_parse!("x/2^5000").unwrap().as_view()).is_none());
        assert!(fraction_size(vk_parse!("x/2^4000").unwrap().as_view()).is_some());
    }

    /// The regulated route accumulates regulator values within
    /// [`MAX_EVALUATED_BITS`]: two terms of one class and part whose values
    /// are each within the bound but whose sum is not, and the same after a
    /// dependent class is folded onto one of them, are refused; the numerator
    /// then takes the grouped route. Small numbers take the regulated route.
    #[test]
    fn regulated_value_accumulation_is_bounded() {
        Vakint::initialize_vakint_symbols();
        let regulator = variable("ε");
        let numerators = |a: &str, b: &str| {
            [
                format!(
                    "{a}*ε*g(hedge(1,1),hedge(2,1))*dot(k(1),k(1))+{b}*ε^-1*g(hedge(1,1),hedge(2,1))*dot(k(1),k(1))"
                ),
                // (x+1)^2-x^2-1 = 2x: either class folds onto the other.
                format!(
                    "{a}*ε*x*g(hedge(1,1),hedge(2,1))*dot(k(1),k(1))
                    +{b}*ε^-1*((x+1)^2-x^2-1)*g(hedge(1,1),hedge(2,1))*dot(k(1),k(1))"
                ),
            ]
            .map(|numerator| vk_parse!(&numerator).unwrap())
        };
        let wide = numerators(&wide_reciprocal(1), &wide_reciprocal(3));
        for (numerator, reason) in wide
            .iter()
            .zip(["regulator value sum", "folded regulator value"])
        {
            let distributed = numerator.expand_in(Atom::var(S.dot));
            assert_eq!(
                NumeratorGroups::regulated(distributed.as_view(), regulator).err(),
                Some(Refusal::Coefficient(reason.into()))
            );
            let groups =
                NumeratorGroups::try_new_regulated(numerator.as_view(), true, Some(regulator))
                    .unwrap();
            assert!(groups.regulator_points().is_none());
        }
        for numerator in numerators("1/3", "1/5") {
            let groups =
                NumeratorGroups::try_new_regulated(numerator.as_view(), true, Some(regulator))
                    .unwrap();
            assert!(groups.regulator_points().is_some());
        }
    }

    /// The regulated screen accumulates each key's slot values within
    /// [`MAX_EVALUATED_BITS`]: two parts of one slot whose entries are each
    /// within the bound but whose lowered sum on a common key is not make the
    /// screen refuse the witness (`None`: the full lowering decides it). With
    /// small numbers, the same numerator is screened on every witness.
    #[test]
    fn regulated_screen_accumulation_is_bounded() {
        Vakint::initialize_vakint_symbols();
        let settings = VakintSettings::default();
        let screened = |a: &str, b: &str| {
            let numerator = vk_parse!(&format!(
                "{a}*ε*g(hedge(1,1),hedge(2,1))*dot(k(1),k(1))+{b}*ε^-1*g(hedge(1,1),hedge(2,1))*dot(k(2),k(2))"
            ))
            .unwrap();
            let groups = NumeratorGroups::try_new_regulated(
                numerator.as_view(),
                true,
                regulator_symbol(&settings),
            )
            .unwrap();
            assert_eq!(groups.shape(), (1, 2));
            let mut screened = Vec::new();
            visit_ladder_witnesses(|witness, scalar| {
                screened.push(groups.support(&settings, witness, scalar).is_some());
            });
            screened
        };
        let small = screened("1/3", "1/5");
        assert!(small.len() > 1 && small.iter().all(|screened| *screened));
        let wide = screened(&wide_reciprocal(1), &wide_reciprocal(3));
        assert_eq!(wide.len(), small.len());
        assert!(wide.iter().all(|screened| !screened));
    }

    /// A cancelled request stops the screen with its typed error instead of
    /// refusing the numerator (which would run the full lowering).
    #[test]
    fn a_cancelled_screen_stops_instead_of_refusing() {
        Vakint::initialize_vakint_symbols();
        let plain = vk_parse!("x*dot(k(1),k(1)) + x^2*dot(k(2),k(2))").unwrap();
        let tensor = vk_parse!(
            "g(hedge(1,1),hedge(2,1))*dot(k(1),k(1)) + dot(p(1),p(1))*g(hedge(1,1),hedge(2,1))*dot(k(2),k(2))"
        )
        .unwrap();
        assert!(NumeratorGroups::try_new_with(plain.as_view(), false).is_ok());
        let cancellation = Cancellation::default();
        cancellation.cancel();
        for (numerator, opaque) in [(&plain, false), (&tensor, true)] {
            let refusal = cancellation
                .run(|| NumeratorGroups::try_new_with(numerator.as_view(), opaque))
                .err()
                .unwrap();
            assert!(matches!(refusal, Refusal::Stopped(_)), "{refusal}");
        }
        let regulated = cancellation
            .run(|| NumeratorGroups::try_new_regulated(tensor.as_view(), true, Some(variable("ε"))))
            .err()
            .unwrap();
        assert!(matches!(regulated, Refusal::Stopped(_)), "{regulated}");
    }

    #[test]
    fn groups_split_coefficients_and_scalar_product_degrees() {
        Vakint::initialize_vakint_symbols();
        let numerator = vk_parse!(
            "2/3*gs^10*(4-2*ε)*dot(k(1),k(2))^2 + gs^10*(4-2*ε)*(dot(k(1),k(1))-3*dot(k(2),k(3)))*dot(k(4),k(4)) + 5*gs^10*dot(k(5),k(5))/(3-2*ε) - dot(k(1),k(1))"
        )
        .unwrap();
        let groups = NumeratorGroups::new(numerator.as_view()).unwrap();
        // gs^10*(4-2ε), gs^10/(3-2ε) and 1; degrees 2, 1 and 1.
        assert_eq!(groups.shape(), (3, 3));
        let rebuilt = groups.groups.iter().fold(Atom::Zero, |sum, group| {
            sum + &groups.coefficients[group.coefficient] * &group.part
        });
        assert!((rebuilt - numerator).expand().is_zero());
    }

    #[test]
    fn refuses_inhomogeneous_function_and_dependent_coefficients() {
        Vakint::initialize_vakint_symbols();
        for refused in [
            // Mixed scalar-product degree inside one factor.
            "(dot(k(1),k(1))+1)*dot(k(2),k(2))",
            // Function coefficient: no exact independence proof by evaluation.
            "log(x)*dot(k(1),k(1))",
            // x*(1+x) = x + x^2 is a rational combination of x and x^2.
            "x*dot(k(1),k(1)) + x^2*dot(k(2),k(2)) + x*(1+x)*dot(k(3),k(3))",
            // Non-rational number.
            "1.5*dot(k(1),k(1))",
        ] {
            let numerator = vk_parse!(refused).unwrap();
            assert!(
                NumeratorGroups::new(numerator.as_view()).is_none(),
                "{refused} must use the full lowering"
            );
        }
        let independent =
            vk_parse!("x*dot(k(1),k(1)) + x^2*dot(k(2),k(2)) + (1+x)^-1*dot(k(3),k(3))").unwrap();
        assert_eq!(
            NumeratorGroups::new(independent.as_view()).unwrap().shape(),
            (3, 3)
        );
    }

    /// Tensor-reduced coefficients: external vectors with open indices,
    /// metrics and external scalar products are opaque coefficient atoms;
    /// without them (the debug switch off) the numerator is refused as before.
    #[test]
    fn opaque_tensor_coefficients_group_and_rebuild() {
        Vakint::initialize_vakint_symbols();
        let numerator = vk_parse!(
            "gs^9*(4-2*ε)^-1*g(hedge(10,1),hedge(23,1))*dot(k(1),k(3))^2
            + 2*gs^9*p(6,hedge(10,1))*p(6,hedge(23,1))*dot(k(1),k(1))*dot(k(3),k(3))
            - 3*gs^9*dot(p(6),p(6))*g(hedge(10,1),hedge(23,1))*dot(k(2),k(4))
            + gs^9*(5-2*ε)*dot(p(6),p(6))*g(hedge(10,1),hedge(23,1))*dot(k(2),k(2))"
        )
        .unwrap();
        let groups = NumeratorGroups::try_new_with(numerator.as_view(), true).unwrap();
        // gs^9*g/(4-2ε), gs^9*p*p, gs^9*dot(p,p)*g and gs^9*(5-2ε)*dot(p,p)*g;
        // opaque atoms g(..), p(6,hedge(10,1)), p(6,hedge(23,1)), dot(p(6),p(6)).
        assert_eq!(groups.shape(), (4, 4));
        assert_eq!(groups.opaque_atoms(), 4);
        let rebuilt = groups.groups.iter().fold(Atom::Zero, |sum, group| {
            sum + &groups.coefficients[group.coefficient] * &group.part
        });
        assert!((rebuilt - &numerator).expand().is_zero());
        assert!(matches!(
            NumeratorGroups::try_new_with(numerator.as_view(), false),
            Err(Refusal::Coefficient(_) | Refusal::LoopFactor(_))
        ));
    }

    /// Opaque atoms are only loop-free p, g and dot atoms; the grammar's
    /// other refusals are unchanged.
    #[test]
    fn opaque_coefficients_keep_loop_momenta_and_other_functions_out() {
        Vakint::initialize_vakint_symbols();
        for (refused, why) in [
            (
                "log(x)*g(hedge(1,1),hedge(2,1))*dot(k(1),k(1))",
                "a function coefficient other than p, g and dot",
            ),
            (
                "p(6,k(1))*dot(k(2),k(2))",
                "a loop momentum in an external slot",
            ),
            ("dot(p(6),k(1))*dot(k(2),k(2))", "a mixed scalar product"),
            (
                "g(hedge(1,1),hedge(2,1))*(dot(k(1),k(1))+log(x))",
                "a function coefficient other than p, g and dot after distribution",
            ),
        ] {
            let numerator = vk_parse!(refused).unwrap();
            assert!(
                NumeratorGroups::try_new_with(numerator.as_view(), true).is_err(),
                "{refused} ({why}) must use the full lowering"
            );
        }
        for refused in [
            "(dot(k(1),k(1))+1)*dot(k(2),k(2))",
            "log(x)*dot(k(1),k(1))",
            "x*dot(k(1),k(1)) + x^2*dot(k(2),k(2)) + x*(1+x)*dot(k(3),k(3))",
            "1.5*dot(k(1),k(1))",
        ] {
            let numerator = vk_parse!(refused).unwrap();
            assert!(NumeratorGroups::try_new_with(numerator.as_view(), true).is_err());
        }
        // Distinct opaque monomials are independent; equal ones share a slot.
        let accepted = vk_parse!(
            "g(hedge(1,1),hedge(2,1))*dot(k(1),k(1)) + p(6,hedge(1,1))*p(6,hedge(2,1))*dot(k(2),k(2)) + dot(p(6),p(6))*g(hedge(1,1),hedge(2,1))*dot(k(3),k(3)) + 3*g(hedge(2,1),hedge(1,1))*dot(k(4),k(4))"
        )
        .unwrap();
        let groups = NumeratorGroups::try_new_with(accepted.as_view(), true).unwrap();
        assert_eq!(groups.shape(), (3, 3));
    }

    /// Tensor grammar: dependent coefficients are folded onto an exactly
    /// verified basis (the plain grammar still refuses them, see
    /// `refuses_inhomogeneous_function_and_dependent_coefficients`).
    #[test]
    fn tensor_dependent_coefficients_fold_onto_a_basis() {
        Vakint::initialize_vakint_symbols();
        for (numerator, shape) in [
            // x*(1+x) = x + x^2.
            (
                "x*g(hedge(1,1),hedge(2,1))*dot(k(1),k(1)) + x^2*g(hedge(1,1),hedge(2,1))*dot(k(2),k(2)) + x*(1+x)*g(hedge(1,1),hedge(2,1))*dot(k(3),k(3))",
                (2, 2),
            ),
            // 1 = 4/(4-2ε) - 2ε/(4-2ε): the pattern of a tensor-reduced term.
            (
                "g(hedge(1,1),hedge(2,1))*dot(k(1),k(1)) + (4-2*ε)^-1*g(hedge(1,1),hedge(2,1))*dot(k(2),k(2)) + ε*(4-2*ε)^-1*g(hedge(1,1),hedge(2,1))*dot(k(3),k(3)) + ε^2*(4-2*ε)^-1*g(hedge(1,1),hedge(2,1))*dot(k(3),k(4))",
                (3, 3),
            ),
            // A relation with cancellations (the value is p*p*dot(k(2),k(2))):
            // in Symbolica's term order x*p*p and (1+2x)*p*p form the basis and
            // p*p = (1+2x)*p*p - 2*x*p*p is folded onto both (dot(k(1),k(1))
            // cancels on each).
            (
                "p(6,hedge(1,1))*p(6,hedge(2,1))*(dot(k(1),k(1))+dot(k(2),k(2))) + 2*x*p(6,hedge(1,1))*p(6,hedge(2,1))*dot(k(1),k(1)) - (1+2*x)*p(6,hedge(1,1))*p(6,hedge(2,1))*dot(k(1),k(1))",
                (2, 2),
            ),
        ] {
            let numerator = vk_parse!(numerator).unwrap();
            let groups = NumeratorGroups::try_new_with(numerator.as_view(), true).unwrap();
            assert_eq!(groups.shape(), shape, "{numerator}");
            assert!(groups.coefficients_are_independent().unwrap());
            let rebuilt = groups.groups.iter().fold(Atom::Zero, |sum, group| {
                sum + &groups.coefficients[group.coefficient] * &group.part
            });
            assert!((rebuilt - &numerator).together().is_zero(), "{numerator}");
        }
    }

    /// A tensor-reduced product of sums is distributed over the scalar
    /// products; the same product without tensor atoms keeps the plain
    /// grammar's refusal.
    #[test]
    fn tensor_products_of_sums_are_distributed() {
        Vakint::initialize_vakint_symbols();
        let tensor = vk_parse!(
            "(gs*ε*dot(k(1),k(1)) + 3*gs*dot(k(2),k(2)) + gs*ε*dot(k(2),k(4)))*(4-2*ε)^-1*dot(k(1),k(3))*g(hedge(10,1),hedge(23,1))"
        )
        .unwrap();
        let groups = NumeratorGroups::try_new_with(tensor.as_view(), true).unwrap();
        // gs*ε*g/(4-2ε) and gs*g/(4-2ε), both of degree 2.
        assert_eq!(groups.shape(), (2, 2));
        let rebuilt = groups.groups.iter().fold(Atom::Zero, |sum, group| {
            sum + &groups.coefficients[group.coefficient] * &group.part
        });
        assert!((rebuilt - &tensor).expand().is_zero());
        let plain = vk_parse!(
            "(gs*ε*dot(k(1),k(1)) + 3*gs*dot(k(2),k(2)) + gs*ε*dot(k(2),k(4)))*(4-2*ε)^-1*dot(k(1),k(3))"
        )
        .unwrap();
        assert!(matches!(
            NumeratorGroups::try_new_with(plain.as_view(), true),
            Err(Refusal::LoopFactor(_))
        ));
        // Mixed degrees and an external scalar product inside one loop factor
        // become separate homogeneous groups.
        let mixed =
            vk_parse!("g(hedge(1,1),hedge(2,1))*(dot(k(1),k(1))+dot(p(6),p(6)))*dot(k(2),k(2))")
                .unwrap();
        assert_eq!(
            NumeratorGroups::try_new_with(mixed.as_view(), true)
                .unwrap()
                .shape(),
            (2, 2)
        );
    }

    /// The grouped support of every verified witness of the ladder equals the
    /// key set of the full weighted lowering, for coefficients with tensor
    /// structures (and cancellations inside each coefficient class).
    #[test]
    fn grouped_support_equals_full_weighted_lowering_support_with_tensor_coefficients() {
        Vakint::initialize_vakint_symbols();
        assert_grouped_support_equals_full_weighted_lowering_support(
            "256/81*gs^10*g(hedge(1,1),hedge(2,1))*(4-2*ε)*(dot(k(2),k(3))-dot(k(1),k(2)))*(dot(k(3),k(4))-dot(k(1),k(4)))*dot(k(4),k(4))*dot(k(5),k(5))
            -32/81*gs^10*p(6,hedge(1,1))*p(6,hedge(2,1))*(4-2*ε)^2/((3-2*ε)*(6-2*ε))*(dot(k(1),k(1))-2*dot(k(1),k(4))+dot(k(4),k(4)))^2*dot(k(2),k(5))
            +32/81*gs^10*p(6,hedge(1,1))*p(6,hedge(2,1))*(4-2*ε)^2/((3-2*ε)*(6-2*ε))*dot(k(1),k(1))^2*dot(k(2),k(5))
            +5*gs^10*dot(p(6),p(6))*g(hedge(1,1),hedge(2,1))*(dot(k(1),k(5))-dot(k(3),k(5)))*dot(k(2),k(4))*dot(k(4),k(4))*dot(k(1),k(2))
            -5*gs^10*dot(p(6),p(6))*g(hedge(1,1),hedge(2,1))*dot(k(1),k(5))*dot(k(2),k(4))*dot(k(4),k(4))*dot(k(1),k(2))
            +7/3*gs^10*g(hedge(1,1),hedge(2,1))*(4-2*ε)*dot(k(1),k(2))^2*dot(k(3),k(5))^2",
            Some((3, 3)),
        );
        // A product of sums, as tensor reduction writes it (distributed), with
        // a cancellation that appears only after the distribution.
        assert_grouped_support_equals_full_weighted_lowering_support(
            "(gs^10*ε*dot(k(1),k(1))*dot(k(4),k(4)) - 3*gs^10*(5-2*ε)*dot(k(2),k(5))*dot(k(3),k(3)) + 2*gs^10*dot(k(1),k(2))^2 + gs^10*ε^2*dot(k(3),k(5))*dot(k(1),k(4)))*(4-2*ε)^-1*dot(k(1),k(3))*g(hedge(10,1),hedge(23,1))
            + (7*dot(k(2),k(2))*dot(k(4),k(5)) + ε*dot(k(1),k(5))^2)*gs^10*dot(p(6),p(6))*p(6,hedge(10,1))*p(6,hedge(23,1))*dot(k(2),k(3))
            - 2*gs^10*dot(k(1),k(2))^2*(4-2*ε)^-1*dot(k(1),k(3))*g(hedge(10,1),hedge(23,1))",
            None,
        );
    }

    /// The regulated route on the ladder: the screened support equals the
    /// full weighted lowering's on every verified witness, also when keys
    /// cancel only through an identity of rational functions of ε
    /// (4/(4-2ε) - 2ε/(4-2ε) - 1 = 0) or between classes after folding.
    #[test]
    fn regulated_support_equals_full_weighted_lowering_support() {
        Vakint::initialize_vakint_symbols();
        for numerator in [
            // 213-like: a rational regulator sum times coupling * tensor terms.
            "((5-2*ε)/(-2*(4-2*ε)+(4-2*ε)^2+(4-2*ε)^3)-2/(-2*(4-2*ε)+(4-2*ε)^2+(4-2*ε)^3))*(1024/27*ε*gs^10*dot(k(3),k(3))^2*dot(k(1),k(4))+1024/81*ε^2*gs^10*dot(k(3),k(3))^2*dot(k(1),k(4))+7*gs^10*dot(k(1),k(2))*dot(k(3),k(3))*dot(k(2),k(5)))*p(6,hedge(10,1))*p(6,hedge(23,1))
            +(4-2*ε)^-1*ε^3*gs^10*g(hedge(10,1),hedge(23,1))*dot(k(1),k(3))*dot(k(2),k(2))*dot(k(4),k(5))",
            // Cancellation through 4/(4-2ε) - 2ε/(4-2ε) - 1 = 0 on the
            // dot(k(1),k(1))*dot(k(2),k(5))^2 part, keys of the rest survive.
            "g(hedge(1,1),hedge(2,1))*gs^10*(4*(4-2*ε)^-1*dot(k(1),k(1))*dot(k(2),k(5))^2-2*ε*(4-2*ε)^-1*dot(k(1),k(1))*dot(k(2),k(5))^2-dot(k(1),k(1))*dot(k(2),k(5))^2+ε^2*dot(k(3),k(4))*dot(k(1),k(2))^2)",
            // Dependent classes (x*(1+x) = x + x^2) folded, regulator powers.
            "x*g(hedge(1,1),hedge(2,1))*ε*dot(k(1),k(1))*dot(k(2),k(4))+x^2*g(hedge(1,1),hedge(2,1))*ε^2*dot(k(2),k(2))*dot(k(3),k(5))-x*(1+x)*g(hedge(1,1),hedge(2,1))*ε^3*(3-2*ε)^-2*dot(k(4),k(4))*dot(k(1),k(5))",
        ] {
            assert_screened_support_equals_full_weighted_lowering_support(
                numerator, None, true, false,
            );
        }
    }

    /// A single coefficient (or class) that is an
    /// unexpanded identical zero is never certified nonzero. In the tensor
    /// grammar it is folded away (empty support, as the full lowering's on
    /// every ladder witness); the plain grammar refuses it (full lowering).
    #[test]
    fn identically_zero_single_coefficient_is_not_certified_nonzero() {
        Vakint::initialize_vakint_symbols();
        let settings = VakintSettings::default();
        let regulator = regulator_symbol(&settings);
        // (numerator, regulator given, takes the regulated route)
        for (numerator, given, regulated) in [
            // tensor grammar, grouped route
            (
                "((x+1)^2-x^2-2*x-1)*g(hedge(1,1),hedge(2,1))*dot(k(1),k(2))*dot(k(3),k(4))",
                false,
                false,
            ),
            // regulated route: an identically zero class times a regulator
            (
                "((x+1)^2-x^2-2*x-1)*ε*g(hedge(1,1),hedge(2,1))*dot(k(1),k(2))*dot(k(3),k(4))",
                true,
                true,
            ),
            // a vanishing regulator part: no regulator point, grouped fallback
            (
                "((ε+1)^2-ε^2-2*ε-1)*g(hedge(1,1),hedge(2,1))*dot(k(1),k(2))*dot(k(3),k(4))",
                true,
                false,
            ),
        ] {
            let parsed = vk_parse!(numerator).unwrap();
            let groups = NumeratorGroups::try_new_regulated(
                parsed.as_view(),
                true,
                if given { regulator } else { None },
            )
            .unwrap();
            assert_eq!(groups.shape().0, 0, "{numerator}: no coefficient survives");
            assert_eq!(
                groups.regulator_points().is_some(),
                regulated,
                "{numerator}"
            );
            assert_screened_support_equals_full_weighted_lowering_support(
                numerator, None, regulated, true,
            );
        }
        let plain = vk_parse!("((x+1)^2-x^2-2*x-1)*dot(k(1),k(2))").unwrap();
        assert!(matches!(
            NumeratorGroups::try_new_with(plain.as_view(), true),
            Err(Refusal::DependentCoefficients(1))
        ));
    }

    /// The regulated route's shape on a 213-like term, its refusal of a
    /// coefficient mixing the regulator with another variable outside a
    /// function, and the plain grammar's numerators never take it.
    #[test]
    fn regulated_route_shape_and_refusals() {
        Vakint::initialize_vakint_symbols();
        let settings = VakintSettings::default();
        let regulator = regulator_symbol(&settings);
        assert!(regulator.is_some());
        let term = vk_parse!(
            "((5-2*ε)/(-2*(4-2*ε)+(4-2*ε)^2+(4-2*ε)^3)-2/(-2*(4-2*ε)+(4-2*ε)^2+(4-2*ε)^3))*(1024/27*ε*gs_i^9*dot(k(3),k(3))^2+1024/81*ε^2*gs_i^9*dot(k(3),k(3))^2+7*gs_i^9*dot(k(1),k(2))*dot(k(3),k(3)))*p(6,hedge(10,1))*p(6,hedge(23,1))+(4-2*ε)^-1*ε^3*gs_i^9*g(hedge(10,1),hedge(23,1))*dot(k(1),k(3))*dot(k(2),k(2))"
        )
        .unwrap();
        let groups = NumeratorGroups::try_new_regulated(term.as_view(), true, regulator).unwrap();
        // Classes gs_i^9*p*p and gs_i^9*g; parts dot(k3,k3)^2,
        // dot(k1,k2)*dot(k3,k3), dot(k1,k3)*dot(k2,k2).
        assert_eq!(groups.shape(), (2, 3));
        assert!(groups.regulator_points().unwrap() >= 4);
        // (ε + gs) mixes the regulator with a coupling outside a function: not
        // regulated (the other routes may still group it).
        let mixed = vk_parse!("(ε+gs)*g(hedge(1,1),hedge(2,1))*dot(k(1),k(1))").unwrap();
        assert!(
            NumeratorGroups::try_new_regulated(mixed.as_view(), true, regulator)
                .unwrap()
                .regulator_points()
                .is_none()
        );
        // No opaque atom: the plain grammar, never the regulated route.
        let plain = vk_parse!("ε*dot(k(1),k(1))+ε^2*dot(k(2),k(2))").unwrap();
        assert!(
            NumeratorGroups::try_new_regulated(plain.as_view(), true, regulator)
                .unwrap()
                .regulator_points()
                .is_none()
        );
        // The switch off: the plain grammar for every numerator.
        assert!(NumeratorGroups::try_new_regulated(term.as_view(), false, regulator).is_err());
    }

    /// The ladder of [`grouped_support_equals_full_weighted_lowering_support`]
    /// with `numerator`: grouped (opaque atoms on, expected `shape` if given) and full
    /// supports agree on every verified witness.
    fn assert_grouped_support_equals_full_weighted_lowering_support(
        numerator: &str,
        shape: Option<(usize, usize)>,
    ) {
        assert_screened_support_equals_full_weighted_lowering_support(
            numerator, shape, false, false,
        );
    }

    /// Run `visit` on every verified witness of the five-loop ladder with the
    /// scalar-numerator service of its common basis family (default
    /// settings); returns the number of witnesses visited.
    fn visit_ladder_witnesses(
        mut visit: impl FnMut(&ReplacementRules, &FamilyScalarNumeratorService<'_>),
    ) -> usize {
        let settings = VakintSettings::default();
        let topologies = crate::Topologies::generate_topologies().unwrap();
        topologies
            .install_five_loop_catalogue(crate::topologies::FiveLoopCatalogue::prepare().unwrap());
        let family = super::super::common_basis_family("tide_five_loop_common_basis").unwrap();
        let scalar = FamilyScalarNumeratorService::try_new(
            &family,
            S.dot,
            (1..=5).map(|axis| S.k.call(axis)).collect(),
            settings.rustred_scalar_numerator_limits,
        )
        .unwrap();
        let input = vk_parse!(
            "topo(prop(0,edge(1,7),k(1),mUV^2,2)*prop(1,edge(3,5),k(2),mUV^2,2)*prop(10,edge(3,5),-k(2)-k(3)+k(4)+k(5),mUV^2,1)*prop(11,edge(1,7),-k(1)+k(4),mUV^2,1)*prop(2,edge(0,1),k(3),mUV^2,1)*prop(3,edge(0,3),-k(3)+k(4),mUV^2,2)*prop(4,edge(7,0),k(4),mUV^2,2)*prop(7,edge(1,3),k(5),mUV^2,1)*prop(8,edge(5,1),-k(3)+k(4)+k(5),mUV^2,2))"
        )
        .unwrap();
        let mut visited = 0;
        topologies
            .match_topologies_to_user_input_with_selection(
                input.as_view(),
                false,
                Default::default(),
                |witnesses| {
                    for witness in witnesses {
                        visit(witness, &scalar);
                        visited += 1;
                    }
                    Ok(None)
                },
            )
            .unwrap()
            .unwrap();
        visited
    }

    /// [`assert_grouped_support_equals_full_weighted_lowering_support`]; with
    /// `regulated`, the numerator must take the regulated route.
    fn assert_screened_support_equals_full_weighted_lowering_support(
        numerator: &str,
        shape: Option<(usize, usize)>,
        regulated: bool,
        vanishing: bool,
    ) {
        let settings = VakintSettings::default();
        let numerator = vk_parse!(numerator).unwrap();
        let scalar_form = VakintTerm::scalar_product_form(&settings, numerator.as_view()).unwrap();
        let groups = if regulated {
            NumeratorGroups::try_new_regulated(
                scalar_form.as_view(),
                true,
                regulator_symbol(&settings),
            )
            .unwrap()
        } else {
            NumeratorGroups::try_new_with(scalar_form.as_view(), true).unwrap()
        };
        assert_eq!(groups.regulator_points().is_some(), regulated);
        if let Some(shape) = shape {
            assert_eq!(groups.shape(), shape);
        }
        let compared = visit_ladder_witnesses(|witness, scalar| {
            let grouped = groups.support(&settings, witness, scalar).unwrap();
            let mut matched = witness.clone();
            matched.apply_replacement_rules().unwrap();
            let mut term = VakintTerm {
                integral: Atom::one(),
                numerator: numerator.clone(),
                vectors: Vec::new(),
            };
            term.apply_scalar_numerator_replacement_rules(&matched, &settings)
                .unwrap();
            let descriptor = super::super::select(&matched.canonical_topology).unwrap();
            let full = MatchedScalarInput::prepare(
                term.numerator.as_view(),
                &matched,
                &descriptor.momenta,
                descriptor.physical_slots,
                15,
                &settings,
                ScalarNumeratorForm::PreserveProducts,
            )
            .unwrap();
            let lowered = scalar
                .lower_weighted(&full.numerator, &full.target, &full.mass_squared)
                .unwrap();
            let expected = lowered
                .terms()
                .iter()
                .map(|term| term.integral().clone())
                .collect::<Vec<_>>();
            assert_eq!(expected.is_empty(), vanishing);
            assert_eq!(grouped, expected);
        });
        assert!(compared > 1, "the ladder has several verified witnesses");
    }

    /// Beta's property on synthetic tensor-reduced numerators with the
    /// official package: the screened selection equals the first minimal full
    /// key (terminal-only first), also for a master input with a tensor
    /// coefficient (its support must stay that master).
    #[test]
    #[ignore = "loads the official five-loop saved application (minutes)"]
    fn screened_selection_matches_first_minimal_full_key_with_tensor_coefficients() {
        let directory = super::super::super::test_data::external_path_through(5).join("5L/ibps");
        let mut settings = VakintSettings::default();
        let engine = super::super::super::test_data::external_engine()
            .with_rustred_application(&mut settings, &directory)
            .unwrap();
        let input = vk_parse!(
            "topo(prop(0,edge(1,7),k(1),mUV^2,2)*prop(1,edge(3,5),k(2),mUV^2,2)*prop(10,edge(3,5),-k(2)-k(3)+k(4)+k(5),mUV^2,1)*prop(11,edge(1,7),-k(1)+k(4),mUV^2,1)*prop(2,edge(0,1),k(3),mUV^2,1)*prop(3,edge(0,3),-k(3)+k(4),mUV^2,2)*prop(4,edge(7,0),k(4),mUV^2,2)*prop(7,edge(1,3),k(5),mUV^2,1)*prop(8,edge(5,1),-k(3)+k(4)+k(5),mUV^2,2))"
        )
        .unwrap();
        for numerator in [
            "((5-2*ε)/(-2*(4-2*ε)+(4-2*ε)^2+(4-2*ε)^3)-2/(-2*(4-2*ε)+(4-2*ε)^2+(4-2*ε)^3))*(1024/27*ε*gs^10*dot(k(3),k(3))^2+7*gs^10*dot(k(1),k(2))*dot(k(3),k(3)))*p(6,hedge(10,1))*p(6,hedge(23,1))+(4-2*ε)^-1*ε^3*gs^10*g(hedge(10,1),hedge(23,1))*dot(k(1),k(3))*dot(k(2),k(2))",
            "g(hedge(1,1),hedge(2,1))*gs^10*(4-2*ε)*dot(k(1),k(1))",
            "p(6,hedge(1,1))*p(6,hedge(2,1))*gs^10*dot(k(2),k(2))-dot(p(6),p(6))*g(hedge(1,1),hedge(2,1))*gs^10/(3-2*ε)*dot(k(1),k(2))",
            "256/81*gs^10*g(hedge(1,1),hedge(2,1))*(4-2*ε)*(dot(k(2),k(3))-dot(k(1),k(2)))*(dot(k(3),k(4))-dot(k(1),k(4)))*dot(k(4),k(4))*dot(k(5),k(5))+7/3*gs^10*p(6,hedge(1,1))*p(6,hedge(2,1))/(3-2*ε)*dot(k(1),k(2))^2*dot(k(3),k(5))^2",
        ] {
            let numerator = vk_parse!(numerator).unwrap();
            let scalar_form =
                VakintTerm::scalar_product_form(&settings, numerator.as_view()).unwrap();
            assert!(
                NumeratorGroups::try_new(scalar_form.as_view(), regulator_symbol(&settings))
                    .is_ok()
            );
            assert!(screened_selection_matches_reference(
                &engine,
                &settings,
                input.as_view(),
                numerator.as_view(),
                None,
            ));
        }
        let powers = [1, 1, 0, 1, 2, -1, 1, 1, 1, 1, 0, 1, 0, 0, 1];
        let key = IntegralKey::try_new(powers.to_vec()).unwrap();
        let master = super::super::admission_census_tests::input_for_key(&key).unwrap();
        let numerator =
            &master.numerator * &vk_parse!("g(hedge(1,1),hedge(2,1))*p(6,hedge(3,1))").unwrap();
        assert!(screened_selection_matches_reference(
            &engine,
            &settings,
            master.integral.as_view(),
            numerator.as_view(),
            Some(&key),
        ));
    }

    /// Every verified witness of a five-loop ladder input: the grouped
    /// support equals the key set of the unchanged full weighted lowering.
    #[test]
    fn grouped_support_equals_full_weighted_lowering_support() {
        Vakint::initialize_vakint_symbols();
        let settings = VakintSettings::default();
        let topologies = crate::Topologies::generate_topologies().unwrap();
        topologies
            .install_five_loop_catalogue(crate::topologies::FiveLoopCatalogue::prepare().unwrap());
        let family = super::super::common_basis_family("tide_five_loop_common_basis").unwrap();
        let scalar = FamilyScalarNumeratorService::try_new(
            &family,
            S.dot,
            (1..=5).map(|axis| S.k.call(axis)).collect(),
            settings.rustred_scalar_numerator_limits,
        )
        .unwrap();
        let input = vk_parse!(
            "topo(prop(0,edge(1,7),k(1),mUV^2,2)*prop(1,edge(3,5),k(2),mUV^2,2)*prop(10,edge(3,5),-k(2)-k(3)+k(4)+k(5),mUV^2,1)*prop(11,edge(1,7),-k(1)+k(4),mUV^2,1)*prop(2,edge(0,1),k(3),mUV^2,1)*prop(3,edge(0,3),-k(3)+k(4),mUV^2,2)*prop(4,edge(7,0),k(4),mUV^2,2)*prop(7,edge(1,3),k(5),mUV^2,1)*prop(8,edge(5,1),-k(3)+k(4)+k(5),mUV^2,2))"
        )
        .unwrap();
        // Coefficients and degrees as in the projected ladder numerators,
        // with deliberate cancellations between coefficient classes.
        let numerator = vk_parse!(
            "256/81*gs^10*(4-2*ε)*(dot(k(2),k(3))-dot(k(1),k(2)))*(dot(k(3),k(4))-dot(k(1),k(4)))*dot(k(4),k(4))*dot(k(5),k(5))
            -32/81*gs^10*(4-2*ε)^2/((3-2*ε)*(6-2*ε))*(dot(k(1),k(1))-2*dot(k(1),k(4))+dot(k(4),k(4)))^2*dot(k(2),k(5))
            +32/81*gs^10*(4-2*ε)^2/((3-2*ε)*(6-2*ε))*dot(k(1),k(1))^2*dot(k(2),k(5))
            +5*gs^10*(dot(k(1),k(5))-dot(k(3),k(5)))*dot(k(2),k(4))*dot(k(4),k(4))*dot(k(1),k(2))
            -5*gs^10*dot(k(1),k(5))*dot(k(2),k(4))*dot(k(4),k(4))*dot(k(1),k(2))
            +7/3*gs^10*(4-2*ε)*dot(k(1),k(2))^2*dot(k(3),k(5))^2"
        )
        .unwrap();
        let scalar_form = VakintTerm::scalar_product_form(&settings, numerator.as_view()).unwrap();
        let groups = NumeratorGroups::new(scalar_form.as_view()).unwrap();
        assert_eq!(groups.shape(), (3, 3));
        let mut compared = 0;
        topologies
            .match_topologies_to_user_input_with_selection(
                input.as_view(),
                false,
                Default::default(),
                |witnesses| {
                    for witness in witnesses {
                        let grouped = groups.support(&settings, witness, &scalar).unwrap();
                        let mut matched = witness.clone();
                        matched.apply_replacement_rules().unwrap();
                        let mut term = VakintTerm {
                            integral: Atom::one(),
                            numerator: numerator.clone(),
                            vectors: Vec::new(),
                        };
                        term.apply_scalar_numerator_replacement_rules(&matched, &settings)
                            .unwrap();
                        let descriptor = super::super::select(&matched.canonical_topology).unwrap();
                        let full = MatchedScalarInput::prepare(
                            term.numerator.as_view(),
                            &matched,
                            &descriptor.momenta,
                            descriptor.physical_slots,
                            15,
                            &settings,
                            ScalarNumeratorForm::PreserveProducts,
                        )
                        .unwrap();
                        let lowered = scalar
                            .lower_weighted(&full.numerator, &full.target, &full.mass_squared)
                            .unwrap();
                        let expected = lowered
                            .terms()
                            .iter()
                            .map(|term| term.integral().clone())
                            .collect::<Vec<_>>();
                        assert!(!expected.is_empty());
                        assert_eq!(grouped, expected);
                        compared += 1;
                    }
                    Ok(None)
                },
            )
            .unwrap()
            .unwrap();
        assert!(compared > 1, "the ladder has several verified witnesses");
    }

    /// The exact selection equals the first minimal full key over all verified
    /// witnesses, with the official five-loop package's real admission, among
    /// the witnesses whose whole support is remaining terminals when there are
    /// any (terminal-first preference), otherwise among all of them.
    #[test]
    #[ignore = "loads the official five-loop saved application (minutes)"]
    fn screened_selection_matches_first_minimal_full_key_with_the_official_package() {
        let directory = super::super::super::test_data::external_path_through(5).join("5L/ibps");
        let mut settings = VakintSettings::default();
        let engine = super::super::super::test_data::external_engine()
            .with_rustred_application(&mut settings, &directory)
            .unwrap();
        let input = vk_parse!(
            "topo(prop(0,edge(1,7),k(1),mUV^2,2)*prop(1,edge(3,5),k(2),mUV^2,2)*prop(10,edge(3,5),-k(2)-k(3)+k(4)+k(5),mUV^2,1)*prop(11,edge(1,7),-k(1)+k(4),mUV^2,1)*prop(2,edge(0,1),k(3),mUV^2,1)*prop(3,edge(0,3),-k(3)+k(4),mUV^2,2)*prop(4,edge(7,0),k(4),mUV^2,2)*prop(7,edge(1,3),k(5),mUV^2,1)*prop(8,edge(5,1),-k(3)+k(4)+k(5),mUV^2,2))"
        )
        .unwrap();
        for numerator in [
            "1",
            "gs^10*(4-2*ε)*dot(k(1),k(1))",
            "256/81*gs^10*(4-2*ε)*(dot(k(2),k(3))-dot(k(1),k(2)))*(dot(k(3),k(4))-dot(k(1),k(4)))*dot(k(4),k(4))*dot(k(5),k(5))+7/3*gs^10/(3-2*ε)*dot(k(1),k(2))^2*dot(k(3),k(5))^2",
        ] {
            let numerator = vk_parse!(numerator).unwrap();
            assert!(screened_selection_matches_reference(
                &engine,
                &settings,
                input.as_view(),
                numerator.as_view(),
                None,
            ));
        }
        // Master inputs: the integrand of a remaining terminal must be sent as
        // that terminal itself, also when a symmetric image has a smaller key
        // (the five-loop master P387, [1,1,0,1,2,-1,1,1,1,1,0,1,0,0,1]; its
        // image [-1,1,0,1,1,1,1,1,1,1,0,2,0,0,1] costs a 1.57 M-key walk).
        for powers in [
            [1, 1, 0, 1, 2, -1, 1, 1, 1, 1, 0, 1, 0, 0, 1],
            [1, 1, 0, 1, 1, -1, 1, 1, 1, 1, 0, 1, 0, 0, 1],
        ] {
            let key = IntegralKey::try_new(powers.to_vec()).unwrap();
            let master = super::super::admission_census_tests::input_for_key(&key).unwrap();
            assert!(
                screened_selection_matches_reference(
                    &engine,
                    &settings,
                    master.integral.as_view(),
                    master.numerator.as_view(),
                    Some(&key),
                ),
                "master {powers:?}"
            );
        }
    }

    /// Compares the screened selection with the brute-force reference (full
    /// keys of every witness, terminal-only witnesses first). With `master`,
    /// the input is that remaining terminal's own integrand and the selected
    /// support must be exactly that key. Returns whether a comparison ran.
    fn screened_selection_matches_reference(
        engine: &Vakint,
        settings: &VakintSettings,
        input: AtomView,
        numerator: AtomView,
        master: Option<&IntegralKey>,
    ) -> bool {
        // The same terminal set as the implementation: remaining terminals of
        // the package's own family (family fingerprint filter).
        let terminals = {
            let application = engine.saved_application(settings).unwrap();
            let prepared = application.prepared.lock().unwrap();
            let family = prepared.family().fingerprint();
            prepared
                .remaining_terminals()
                .iter()
                .filter(|terminal| terminal.family_fingerprint() == family)
                .map(|terminal| terminal.integral().clone())
                .collect::<BTreeSet<IntegralKey>>()
        };
        if let Some(master) = master {
            assert!(
                terminals.contains(master),
                "{master:?} is not a remaining terminal"
            );
        }
        let mut compared = false;
        {
            engine
                .topologies
                .match_topologies_to_user_input_with_selection(
                    input,
                    false,
                    Default::default(),
                    |witnesses| {
                        // Terminal-only witnesses sort first (false < true).
                        let expected =
                            crate::topologies::first_minimal_acceptance(witnesses, |witness| {
                                Ok(engine
                                    .rustred_matched_input_key(settings, numerator, witness)?
                                    .map(|key| {
                                        let outside =
                                            !key.iter().all(|(key, _)| terminals.contains(key));
                                        (outside, key)
                                    }))
                            })?;
                        let (selected, support) =
                            engine.select_rustred_witness(settings, numerator, witnesses)?;
                        assert_eq!(selected, expected, "numerator {numerator}");
                        if let Some(index) = selected {
                            let key = engine
                                .rustred_matched_input_key(settings, numerator, &witnesses[index])?
                                .unwrap();
                            let support = support.unwrap();
                            assert!(key.iter().map(|(key, _)| key).eq(support.iter()));
                            if let Some(master) = master {
                                assert_eq!(support.iter().collect::<Vec<_>>(), vec![master]);
                            }
                        } else {
                            assert!(support.is_none());
                            assert!(master.is_none(), "a master input must be admitted");
                        }
                        compared = true;
                        Ok(selected)
                    },
                )
                .unwrap();
        }
        compared
    }

    #[test]
    fn symbolic_masses_must_be_independent_of_the_coefficients() {
        Vakint::initialize_vakint_symbols();
        let numerator = vk_parse!("x*dot(k(1),k(1)) + dot(k(2),k(2))").unwrap();
        let groups = NumeratorGroups::new(numerator.as_view()).unwrap();
        assert_eq!(
            groups.mass_mode(&vk_parse!("2").unwrap()),
            Some(Some(Rational::new(2, 1)))
        );
        assert_eq!(groups.mass_mode(&vk_parse!("mUV^2").unwrap()), Some(None));
        assert_eq!(groups.mass_mode(&vk_parse!("x*mUV").unwrap()), None);
        assert_eq!(groups.mass_mode(&vk_parse!("0").unwrap()), None);
        assert_eq!(groups.mass_mode(&vk_parse!("2^(1/2)").unwrap()), None);
    }

    /// Recorded selection inputs: the `event: "input"` lines of a
    /// `VAKINT_WITNESS_LOG` (integral and numerator as the selector saw them,
    /// e.g. from the six-loop computations 640, 642, 213 and 216), read from
    /// the file `VAKINT_WS_RECORDED_INPUTS`; only the input ordinals listed in
    /// `VAKINT_WS_RECORDED_LINES` (comma separated) when that is set.
    fn recorded_inputs() -> Vec<(usize, serde_json::Value)> {
        let path = std::env::var_os("VAKINT_WS_RECORDED_INPUTS")
            .expect("VAKINT_WS_RECORDED_INPUTS names a witness-selection record");
        let wanted = std::env::var("VAKINT_WS_RECORDED_LINES").ok().map(|lines| {
            lines
                .split(',')
                .map(|line| line.trim().parse::<usize>().unwrap())
                .collect::<BTreeSet<_>>()
        });
        std::fs::read_to_string(path)
            .unwrap()
            .lines()
            .filter(|line| !line.trim().is_empty())
            .map(|line| serde_json::from_str::<serde_json::Value>(line).unwrap())
            .filter(|record| record["event"] == "input")
            .enumerate()
            .filter(|(ordinal, _)| {
                wanted
                    .as_ref()
                    .is_none_or(|wanted| wanted.contains(ordinal))
            })
            .collect()
    }

    /// The official five-loop saved application with the recorded regulator
    /// symbol and `VAKINT_WS_THREADS` frontend threads (default 1).
    fn recorded_engine(epsilon: &str) -> (Vakint, VakintSettings) {
        let directory = super::super::super::test_data::external_path_through(5).join("5L/ibps");
        let threads = std::env::var("VAKINT_WS_THREADS")
            .ok()
            .map_or(1, |threads| threads.parse().unwrap());
        let mut settings = VakintSettings {
            epsilon_symbol: epsilon.into(),
            n_cores: threads,
            ..Default::default()
        };
        let engine = super::super::super::test_data::external_engine()
            .with_rustred_application(&mut settings, &directory)
            .unwrap();
        (engine, settings)
    }

    fn recorded_atom(record: &serde_json::Value, field: &str) -> Atom {
        symbolica::try_parse!(record[field].as_str().unwrap()).unwrap()
    }

    /// Beta's property on real inputs: on every recorded input the screened
    /// selection is the first minimal full key over all verified witnesses
    /// (terminal-only witnesses first), with the same exact support.
    #[test]
    #[ignore = "needs VAKINT_WS_RECORDED_INPUTS and the official five-loop package (minutes per input)"]
    fn screened_selection_matches_first_minimal_full_key_on_recorded_inputs() {
        Vakint::initialize_vakint_symbols();
        let inputs = recorded_inputs();
        assert!(!inputs.is_empty(), "no recorded input selected");
        let epsilon = inputs[0].1["epsilon_symbol"].as_str().unwrap().to_owned();
        let (engine, settings) = recorded_engine(&epsilon);
        for (ordinal, record) in &inputs {
            assert_eq!(record["epsilon_symbol"].as_str(), Some(epsilon.as_str()));
            let integral = recorded_atom(record, "integral");
            let numerator = recorded_atom(record, "numerator");
            let scalar_form =
                VakintTerm::scalar_product_form(&settings, numerator.as_view()).unwrap();
            let grouping =
                NumeratorGroups::try_new(scalar_form.as_view(), regulator_symbol(&settings));
            let started = std::time::Instant::now();
            assert!(
                screened_selection_matches_reference(
                    &engine,
                    &settings,
                    integral.as_view(),
                    numerator.as_view(),
                    None,
                ),
                "input {ordinal}: no witness selection ran"
            );
            println!(
                "{}",
                serde_json::json!({
                    "input": ordinal,
                    "numerator_digest": record["numerator_digest"],
                    "groups": grouping.as_ref().ok().map(NumeratorGroups::shape),
                    "refusal": grouping.as_ref().err().map(ToString::to_string),
                    "equal_to_reference": true,
                    "seconds": started.elapsed().as_secs_f64(),
                })
            );
        }
    }

    /// The production selection call on recorded inputs, timed (one JSON
    /// line per input; with `VAKINT_WITNESS_LOG` also the selection record).
    #[test]
    #[ignore = "timing driver: needs VAKINT_WS_RECORDED_INPUTS and the official five-loop package"]
    fn witness_selection_timing_on_recorded_inputs() {
        Vakint::initialize_vakint_symbols();
        let inputs = recorded_inputs();
        assert!(!inputs.is_empty(), "no recorded input selected");
        let epsilon = inputs[0].1["epsilon_symbol"].as_str().unwrap().to_owned();
        let (engine, settings) = recorded_engine(&epsilon);
        for (ordinal, record) in &inputs {
            let integral = recorded_atom(record, "integral");
            let numerator = recorded_atom(record, "numerator");
            let started = std::time::Instant::now();
            let selected = engine
                .match_rustred_input_selected(&settings, integral.as_view(), numerator.as_view())
                .unwrap();
            let seconds = started.elapsed().as_secs_f64();
            let (witness, support) = match &selected {
                Some((witness, support)) => (
                    Some(super::super::selection_record::witness_text(witness)),
                    support.clone().flatten().map(|support| {
                        support
                            .iter()
                            .map(|key| key.powers().to_vec())
                            .collect::<Vec<_>>()
                    }),
                ),
                None => (None, None),
            };
            println!(
                "{}",
                serde_json::json!({
                    "input": ordinal,
                    "numerator_digest": record["numerator_digest"],
                    "threads": settings.n_cores,
                    "seconds": seconds,
                    "selected_witness_digest": witness.as_deref().map(super::super::selection_record::digest),
                    "selected_witness": witness,
                    "support": support,
                })
            );
        }
    }

    /// Diagnostics of the grouping on recorded inputs (one JSON line each):
    /// the scalar form's top level, the refusal or shape without and with the
    /// opaque atoms, and the same after expansion in the scalar products.
    #[test]
    #[ignore = "diagnostics: needs VAKINT_WS_RECORDED_INPUTS"]
    fn grouping_shape_of_recorded_inputs() {
        Vakint::initialize_vakint_symbols();
        let describe = |grouping: Result<NumeratorGroups, Refusal>| match grouping {
            Ok(groups) => serde_json::json!({
                "shape": groups.shape(),
                "opaque_atoms": groups.opaque_atoms(),
            }),
            Err(refusal) => serde_json::json!({ "refusal": refusal.to_string() }),
        };
        let top = |view: AtomView| match view {
            AtomView::Add(sum) => format!("add({})", sum.iter().count()),
            AtomView::Mul(product) => format!("mul({})", product.iter().count()),
            _ => "other".to_owned(),
        };
        for (ordinal, record) in recorded_inputs() {
            let settings = VakintSettings {
                epsilon_symbol: record["epsilon_symbol"].as_str().unwrap().into(),
                ..Default::default()
            };
            let numerator = recorded_atom(&record, "numerator");
            let started = std::time::Instant::now();
            let scalar_form =
                VakintTerm::scalar_product_form(&settings, numerator.as_view()).unwrap();
            let scalar_seconds = started.elapsed().as_secs_f64();
            let started = std::time::Instant::now();
            let expanded = scalar_form.expand_in(Atom::var(S.dot));
            let expand_seconds = started.elapsed().as_secs_f64();
            let started = std::time::Instant::now();
            let expanded_opaque = describe(NumeratorGroups::try_new_with(expanded.as_view(), true));
            let group_seconds = started.elapsed().as_secs_f64();
            let started = std::time::Instant::now();
            let production =
                NumeratorGroups::try_new(scalar_form.as_view(), regulator_symbol(&settings));
            let production_points = production
                .as_ref()
                .ok()
                .and_then(NumeratorGroups::regulator_points);
            let production = describe(production);
            let production_seconds = started.elapsed().as_secs_f64();
            println!(
                "{}",
                serde_json::json!({
                    "input": ordinal,
                    "numerator_digest": record["numerator_digest"],
                    "scalar_form_top": top(scalar_form.as_view()),
                    "scalar_form_chars": scalar_form.to_string().len(),
                    "plain": describe(NumeratorGroups::try_new_with(scalar_form.as_view(), false)),
                    "opaque": describe(NumeratorGroups::try_new_with(scalar_form.as_view(), true)),
                    "expanded_top": top(expanded.as_view()),
                    "expanded_opaque": expanded_opaque,
                    "production": production,
                    "production_regulator_points": production_points,
                    "production_seconds": production_seconds,
                    "scalar_seconds": scalar_seconds,
                    "expand_seconds": expand_seconds,
                    "group_seconds": group_seconds,
                })
            );
        }
    }
}
