//! The canonical written form of the exact scalars that grouping compares and records.
//!
//! A sample of a numerator, a color coefficient of one, and the ratio of two of them are
//! scalars: rational functions of model parameters (and of momentum components, which samples
//! keep as symbols) with complex rational coefficients and square roots of rationals. As
//! computed, such a scalar is written the way it was computed, and Symbolica orders its terms
//! and picks its factor signs by symbol registration. [`canonical_scalar`] writes it as a
//! function of its value alone:
//!
//! - rational radicals are powers of primes, as [`combine_rational_radicals`] writes them, and
//!   with the imaginary unit they are coefficients in a [`MultiquadraticField`]: every generator
//!   that the field adjoins is a proven prime (a radicand that is not one is outside the
//!   domain), so the products of these roots are a basis of the field, independent of the order
//!   in which they are adjoined, and each coefficient is written once, as a sum of rational
//!   multiples of `i` and products of `p^(1/2)` ([`MultiquadraticNumber::to_atom`]);
//! - the variables (symbols and functions) are ordered by their canonical strings, which do not
//!   depend on the order in which symbols were registered;
//! - a function atom, such as a conjugate or a momentum component, is one opaque variable,
//!   identified by how Symbolica writes it once the radicals are combined: the writer never
//!   rewrites its arguments, so two arguments of equal value written differently are different
//!   variables. Functions whose powers or argument order do not stay opaque under Symbolica's
//!   normalization (`abs`, antisymmetric functions, and quadratic algebraic `root`s) are
//!   outside the domain;
//! - the scalar is `N / D` with `N` and `D` polynomials over that field without a common factor
//!   and `D` monic in the lexicographic order of those variables;
//! - it is written `c * m * P / Q`: `c` the leading coefficient of `N`, `m` the Laurent
//!   monomial of the variable powers common to all terms of `N` over those common to all terms
//!   of `D`, and `P`, `Q` the remaining expanded polynomials, each with leading coefficient one.
//!
//! Each of these steps is determined by the value, so two scalars of equal value are equal
//! atoms, and the canonically ordered printers write them identically in every process.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::mem;
use std::sync::Arc;

use spenso::network::library::function_lib::INBUILTS;
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::coefficient::{Coefficient, CoefficientView, ConvertToRing};
use symbolica::domains::integer::Integer;
use symbolica::domains::multiquadratic::{MultiquadraticField, MultiquadraticNumber};
use symbolica::domains::rational_polynomial::RationalPolynomial;
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::poly::PolyVariable;
use symbolica::poly::polynomial::MultivariatePolynomial;

/// A polynomial over the multiquadratic field with 32-bit exponents.
type Polynomial = MultivariatePolynomial<MultiquadraticField, u32>;

/// The largest degree that a product of [`Polynomial`]s may reach: Symbolica adds two `u32`
/// exponents as `i32` and panics when the sum overflows, so half of the `u32` range is usable.
const MAX_DEGREE: u32 = i32::MAX.unsigned_abs();

/// The most distinct prime radicands of a scalar. Making a denominator monic, and cancelling a
/// common factor, divides by field elements; the inverse of an element over `k` roots has up
/// to `2^k` terms whose rationals share a denominator of degree `2^k` in the element's
/// coefficients, so the cost grows like `4^k`. The inverse of a sum of eight roots of primes
/// is written in milliseconds; one of sixteen would take gigabytes.
const MAX_RADICANDS: usize = 8;

/// Maximum estimated bit width for numerical coefficients formed during conversion, matching
/// Symbolica's 4096-bit intermediate-radicand safeguard.
const MAX_COEFF_BITS: u64 = 4096;

/// Maximum estimated expanded term count for numerator or denominator polynomials during
/// conversion or fallback expansion.
const MAX_EXPANDED_TERMS: u64 = 1_000_000;

/// Maximum estimated expanded byte size (`terms * term_bytes`) admitted to exact conversion,
/// exact division, `.together()`, and `.expand()` fallbacks (≈ 64 MiB), preventing large opaque
/// function atoms from being replicated across hundreds of thousands of monomials or terms.
const MAX_EXPANDED_BYTES: u64 = 64_000_000;

/// Maximum dense exponent table entries (`terms * variables`) admitted to Symbolica's
/// `MultivariatePolynomial<_, u32>` (16M `u32` entries ≈ 64 MiB).
const MAX_EXPONENT_ENTRIES: u64 = 16_000_000;

/// Maximum polynomial degree admitted to Symbolica's `.together()` / exact zero-test fallback,
/// whose `FactorizedRationalPolynomial::pow` runs a linear loop over the exponent.
const MAX_TOGETHER_DEGREE: u64 = 16_384;

/// Maximum number of distinct variables tracked in [`SupportBounds`]; expressions with more
/// variables fall back to the uncapped tree-product term bound so time and memory stay O(AST).
const MAX_SUPPORT_VARS: usize = 32;

/// The canonical form of `scalar` (see the module documentation), or `None` when `scalar` is
/// outside the domain written canonically: a numerical coefficient that is not a complex
/// rational, a power with a non-integer exponent other than a square root of a positive
/// rational whose base factors into primes, more than [`MAX_RADICANDS`] of those primes,
/// estimated coefficient bit width beyond [`MAX_COEFF_BITS`], estimated expanded term count
/// beyond [`MAX_EXPANDED_TERMS`], products whose degrees could exceed [`MAX_DEGREE`], or a
/// function that does not stay opaque (`abs`, antisymmetric functions, or a function that
/// Symbolica converts to a coefficient). Such a scalar is kept as it is written.
pub(super) fn canonical_scalar(scalar: &Atom) -> Option<Atom> {
    SampleDomain::default()
        .try_from_atom(scalar)
        .map(|value| SampleDomain::to_canonical_atom(&value))
}

/// Whether `scalar` is written canonically: it is its own canonical form.
pub(super) fn is_canonical_scalar(scalar: &Atom) -> bool {
    canonical_scalar(scalar).is_some_and(|canonical| canonical == *scalar)
}

/// An exact scalar of a sample: a rational function, over the [`MultiquadraticField`] of a
/// [`SampleDomain`], of the variables of that domain.
pub(super) type ExactScalar = RationalPolynomial<MultiquadraticField, u32>;

/// The field and the variables that the exact scalars of one grouping run share.
///
/// Every scalar of the run is written over one [`MultiquadraticField`], so that scalars of
/// different samples are elements of one ring and compare and divide directly. The field only
/// ever adjoins proven primes ([`Self::try_from_atom`]), so its basis is a set of primes and
/// every element is written alike whatever order the workers adjoined them in.
///
/// The shared variables are those that the samples of the run are expected to contain, in the
/// order of their canonical strings. A scalar whose variables are all shared is converted with
/// that list as it is, without sorting its variables again; one with others is converted with
/// the shared list extended by them, still in canonical order. Unused variables only carry
/// exponent zero: they change neither the value, nor the lexicographic order of the terms, nor
/// the written form ([`Self::to_canonical_atom`]).
#[derive(Clone, Default)]
pub(super) struct SampleDomain {
    field: MultiquadraticField,
    variables: Arc<Vec<PolyVariable>>,
    known: Arc<KnownVariables>,
}

/// The shared variables of a [`SampleDomain`], indexed for membership tests.
#[derive(Default)]
struct KnownVariables {
    symbols: HashSet<Symbol>,
    /// Canonical byte representations (`AtomView::get_data`) of shared function variables,
    /// avoiding `Atom` allocations during membership checks.
    functions: HashSet<Vec<u8>>,
    /// The canonical string of each shared variable, in the order of the shared list.
    keys: Vec<String>,
}

impl SampleDomain {
    /// A domain over a new field that shares `variables`. Only symbols and functions are
    /// variables of the canonical domain; other kinds are left out.
    pub(super) fn new(variables: impl IntoIterator<Item = PolyVariable>) -> Self {
        let ordered = variables
            .into_iter()
            .filter(|variable| {
                matches!(
                    variable,
                    PolyVariable::Symbol(_) | PolyVariable::Function(..)
                )
            })
            .map(|variable| (Atom::from(variable.clone()).to_canonical_string(), variable))
            .collect::<BTreeMap<_, _>>();
        let mut known = KnownVariables::default();
        let mut shared = Vec::with_capacity(ordered.len());
        for (key, variable) in ordered {
            match &variable {
                PolyVariable::Symbol(symbol) => {
                    known.symbols.insert(*symbol);
                }
                PolyVariable::Function(_, function) => {
                    known
                        .functions
                        .insert(function.as_view().get_data().to_vec());
                }
                PolyVariable::Power(_) | PolyVariable::Temporary(_) => {
                    unreachable!("only symbols and functions are shared")
                }
            }
            known.keys.push(key);
            shared.push(variable);
        }
        Self {
            field: MultiquadraticField::new(),
            variables: Arc::new(shared),
            known: Arc::new(known),
        }
    }

    /// `scalar` as an exact scalar of this domain, or `None` when it is outside the domain that
    /// [`canonical_scalar`] writes canonically. The primes of its radicals are adjoined to the
    /// shared field.
    pub(super) fn try_from_atom(&self, scalar: &Atom) -> Option<ExactScalar> {
        self.try_from_atom_with_hook(scalar, || {})
    }

    /// Converts `scalar` into this domain, running `before_adjoin` between the pre-adjoin budget
    /// check and `self.field.sqrt(...)` insertion (a no-op in production; used by tests to
    /// deterministically simulate concurrent basis growth across a 64-bit mask-word boundary).
    fn try_from_atom_with_hook(
        &self,
        scalar: &Atom,
        before_adjoin: impl FnOnce(),
    ) -> Option<ExactScalar> {
        let scalar = super::combine_rational_radicals(scalar);
        let mut found = Variables::default();
        found.collect(scalar.as_view())?;
        if found.radicands.len() > MAX_RADICANDS {
            return None;
        }
        let variables = if self.knows(&found) {
            self.variables.clone()
        } else {
            self.extended(&found)
        };
        let mask_words = if found.radicands.is_empty() {
            1
        } else {
            self.field
                .generator_radicands()
                .len()
                .saturating_add(found.radicands.len())
                .div_ceil(64)
                .max(1) as u64
        };
        if !conversion_fits(
            scalar.as_view(),
            found.radicands.len(),
            found.has_imag,
            mask_words,
            variables.len() as u64,
        ) {
            return None;
        }
        before_adjoin();
        // Adjoin every collected prime before the conversion, so the basis of the field stays
        // strictly prime-only whatever the order in which radicals appear in `scalar`. Track the
        // actual permanent mask word count returned by the field: if a concurrent worker grew the
        // shared basis across a 64-bit word boundary between the pre-check and insertion, recheck
        // the byte budget with the exact post-insertion mask width before converting.
        let mut actual_mask_words = 1u64;
        for &radicand in &found.radicands {
            let root = self.field.sqrt(radicand);
            for (words, _) in root.masked_terms() {
                actual_mask_words = actual_mask_words.max(words.len() as u64);
            }
        }
        if actual_mask_words > mask_words
            && !conversion_fits(
                scalar.as_view(),
                found.radicands.len(),
                found.has_imag,
                actual_mask_words,
                variables.len() as u64,
            )
        {
            return None;
        }
        let rational: ExactScalar = scalar
            .try_to_rational_polynomial(&self.field, &self.field, &variables)
            .ok()?;
        // Every variable was supplied in canonical order; a conversion that added or reordered
        // variables would not be canonical.
        if *rational.numerator.variables() != variables
            || *rational.denominator.variables() != variables
        {
            return None;
        }
        Some(rational)
    }

    /// Whether every variable that `found` collected is shared.
    fn knows(&self, found: &Variables<'_>) -> bool {
        found
            .symbols
            .iter()
            .all(|symbol| self.known.symbols.contains(symbol))
            && found
                .functions
                .iter()
                .all(|function| self.known.functions.contains(function.get_data()))
    }

    /// The shared variables extended by the others that `found` collected, in the order of
    /// their canonical strings.
    fn extended(&self, found: &Variables<'_>) -> Arc<Vec<PolyVariable>> {
        let unknown = found.keyed(|variable| match variable {
            PolyVariable::Symbol(symbol) => !self.known.symbols.contains(symbol),
            PolyVariable::Function(_, function) => {
                !self.known.functions.contains(function.as_view().get_data())
            }
            PolyVariable::Power(_) | PolyVariable::Temporary(_) => true,
        });
        let mut ordered = self
            .known
            .keys
            .iter()
            .map(String::as_str)
            .zip(self.variables.iter())
            .collect::<BTreeMap<_, _>>();
        ordered.extend(
            unknown
                .iter()
                .map(|(key, variable)| (key.as_str(), variable)),
        );
        Arc::new(ordered.into_values().cloned().collect())
    }

    /// Whether `left` and `right`, two scalars of one domain, are equal. Compares active
    /// variables and coefficients directly without cloning or remapping exponent tables, even
    /// when the two scalars carry different variable lists or variable orders.
    pub(super) fn exact_equal(left: &ExactScalar, right: &ExactScalar) -> bool {
        exact_scalars_equal(left, right, false)
    }

    /// Whether `left` equals `-right`, for two scalars of one domain, without cloning or
    /// remapping exponent tables.
    pub(super) fn exact_neg_equal(left: &ExactScalar, right: &ExactScalar) -> bool {
        exact_scalars_equal(left, right, true)
    }

    /// `left / right`, or `None` if `right` vanishes, the two scalars lie in different fields,
    /// or the quotient could leave the bounds of the canonical domain ([`product_fits`]).
    pub(super) fn exact_div(left: &ExactScalar, right: &ExactScalar) -> Option<ExactScalar> {
        (!right.is_zero() && product_fits(left, &right.denominator, &right.numerator))
            .then(|| left / right)
    }

    /// The variables on which `value` depends: those with a positive power in its numerator or
    /// its denominator.
    pub(super) fn active_variables(value: &ExactScalar) -> impl Iterator<Item = &PolyVariable> {
        let variables = value.numerator.variables();
        active_positions(value)
            .into_iter()
            .map(move |position| &variables[position])
    }

    /// The canonical form of `value`: the atom that [`canonical_scalar`] writes for a scalar of
    /// that value. It depends on the order of the variables only through those on which
    /// `value` depends, which are put in the order of their canonical strings if they are not.
    pub(super) fn to_canonical_atom(value: &ExactScalar) -> Atom {
        let mut keyed = Self::active_variables(value)
            .map(|variable| (Atom::from(variable.clone()).to_canonical_string(), variable))
            .collect::<Vec<_>>();
        if keyed.is_sorted_by(|left, right| left.0 < right.0) {
            return written(&value.numerator, &value.denominator);
        }
        keyed.sort_by(|left, right| left.0.cmp(&right.0));
        let order = keyed
            .into_iter()
            .map(|(_, variable)| variable.clone())
            .collect::<Vec<_>>();
        let rearranged = |polynomial: &Polynomial| {
            polynomial
                .rearrange_with_growth(&order)
                .expect("the order contains every variable on which the polynomial depends")
        };
        written(
            &rearranged(&value.numerator),
            &rearranged(&value.denominator),
        )
    }
}

/// Whether `left == right` (or `left == -right` when `negated`), comparing active variables
/// without cloning or remapping onto unused variables. Handles both differing variable lists and
/// differing variable orders (including the monic-denominator scalar factor difference when
/// Symbolica's `unify_variables` in `exact_div` produces registration order instead of canonical
/// order), without performing any field inversion.
fn exact_scalars_equal(left: &ExactScalar, right: &ExactScalar, negated: bool) -> bool {
    let field = left.numerator.ring();
    if field != right.numerator.ring()
        || left.numerator.nterms() != right.numerator.nterms()
        || left.denominator.nterms() != right.denominator.nterms()
    {
        return false;
    }
    if left.numerator.is_zero() {
        return true;
    }
    let coeffs_match = |left_poly: &Polynomial, right_poly: &Polynomial, neg: bool| {
        if neg {
            left_poly
                .coefficients
                .iter()
                .zip(&right_poly.coefficients)
                .all(|(l, r)| field.is_zero(&field.add(l, r)))
        } else {
            left_poly.coefficients == right_poly.coefficients
        }
    };
    if left.numerator.variables() == right.numerator.variables() {
        return left.denominator == right.denominator
            && left.numerator.exponents == right.numerator.exponents
            && coeffs_match(&left.numerator, &right.numerator, negated);
    }
    let left_pos = active_positions(left);
    let right_pos = active_positions(right);
    if left_pos.len() != right_pos.len() {
        return false;
    }
    if left_pos.is_empty() {
        return left.denominator.coefficients == right.denominator.coefficients
            && coeffs_match(&left.numerator, &right.numerator, negated);
    }
    let left_vars = left.numerator.variables();
    let right_vars = right.numerator.variables();
    // Fast path: active variables appear in the exact same order, so both monic normalization and
    // term ordering agree directly.
    if left_pos
        .iter()
        .zip(&right_pos)
        .all(|(&lp, &rp)| left_vars[lp] == right_vars[rp])
    {
        let exps_match = |left_poly: &Polynomial, right_poly: &Polynomial| {
            left_poly
                .exponents
                .chunks_exact(left_poly.nvars())
                .zip(right_poly.exponents.chunks_exact(right_poly.nvars()))
                .all(|(le, re)| {
                    left_pos
                        .iter()
                        .zip(&right_pos)
                        .all(|(&lp, &rp)| le[lp] == re[rp])
                })
        };
        return coeffs_match(&left.denominator, &right.denominator, false)
            && coeffs_match(&left.numerator, &right.numerator, negated)
            && exps_match(&left.denominator, &right.denominator)
            && exps_match(&left.numerator, &right.numerator);
    }
    // Slow path: same active variable set in a different order (e.g. registration-order merge from
    // `exact_div`). Reorder projected active-only tuples and compare up to the monic-denominator
    // scale factor (`right.denominator` is monic, so its leading term has coefficient 1 and yields
    // the exact scale factor without field division).
    let Some(right_for_left) = left_pos
        .iter()
        .map(|&lp| {
            let var = &left_vars[lp];
            right_pos.iter().copied().find(|&rp| right_vars[rp] == *var)
        })
        .collect::<Option<Vec<_>>>()
    else {
        return false;
    };
    fn project<'a>(
        poly: &'a Polynomial,
        cols: &[usize],
    ) -> Vec<(Vec<u32>, &'a MultiquadraticNumber)> {
        let mut terms = poly
            .exponents
            .chunks_exact(poly.nvars())
            .zip(&poly.coefficients)
            .map(|(exponents, coeff)| {
                (
                    cols.iter().map(|&col| exponents[col]).collect::<Vec<_>>(),
                    coeff,
                )
            })
            .collect::<Vec<_>>();
        terms.sort_by(|a, b| a.0.cmp(&b.0));
        terms
    }
    let left_den = project(&left.denominator, &left_pos);
    let right_den = project(&right.denominator, &right_for_left);
    let one = field.one();
    let Some(unit_index) = right_den.iter().position(|(_, coeff)| **coeff == one) else {
        return false;
    };
    if left_den[unit_index].0 != right_den[unit_index].0 {
        return false;
    }
    let scale = left_den[unit_index].1.clone();
    if !left_den
        .into_iter()
        .zip(right_den)
        .all(|((le, lc), (re, rc))| le == re && *lc == field.mul(&scale, rc))
    {
        return false;
    }
    let num_scale = if negated { field.neg(&scale) } else { scale };
    let left_num = project(&left.numerator, &left_pos);
    let right_num = project(&right.numerator, &right_for_left);
    left_num
        .into_iter()
        .zip(right_num)
        .all(|((le, lc), (re, rc))| le == re && *lc == field.mul(&num_scale, rc))
}

/// The positions of the variables on which `value` depends.
fn active_positions(value: &ExactScalar) -> Vec<usize> {
    let count = value.numerator.nvars();
    let mut active = vec![false; count];
    if count > 0 {
        for polynomial in [&value.numerator, &value.denominator] {
            for exponents in polynomial.exponents.chunks(count) {
                for (active, exponent) in active.iter_mut().zip(exponents) {
                    *active |= *exponent > 0;
                }
            }
        }
    }
    (0..count).filter(|&position| active[position]).collect()
}

/// Whether multiplying `left` by `numerator / denominator` stays within the bounds of the
/// canonical domain: all lie in one field, degrees stay within [`MAX_DEGREE`], the numerators
/// and denominators (including any dense quotients produced by cancelling multi-term
/// cross-factors such as `(M^10^9 - 1) / (M - 1)`) have at most [`MAX_EXPANDED_TERMS`] terms,
/// estimated coefficient bit widths stay within [`MAX_COEFF_BITS`], and the operands have at
/// most [`MAX_RADICANDS`] distinct prime radicands.
fn product_fits(left: &ExactScalar, numerator: &Polynomial, denominator: &Polynomial) -> bool {
    let poly_degree = |polynomial: &Polynomial| {
        polynomial
            .exponents
            .iter()
            .map(|exponent| u64::from(*exponent))
            .max()
            .unwrap_or(0)
    };
    let left_num_deg = poly_degree(&left.numerator);
    let left_den_deg = poly_degree(&left.denominator);
    let right_num_deg = poly_degree(numerator);
    let right_den_deg = poly_degree(denominator);
    let (radicands, has_imag, mask_words) =
        field_generators([&left.numerator, &left.denominator, numerator, denominator]);
    if left.numerator.ring() != numerator.ring()
        || left_num_deg.max(left_den_deg) + right_num_deg.max(right_den_deg) > u64::from(MAX_DEGREE)
        || radicands > MAX_RADICANDS
    {
        return false;
    }
    let field_degree = 1u64 << (radicands + usize::from(has_imag));
    let inv_factor = field_degree.saturating_add(1);
    let generator_half_bits = if radicands > 0 {
        left.numerator
            .ring()
            .generator_radicands()
            .into_iter()
            .enumerate()
            .map(|(index, radicand)| {
                if index == 0 {
                    0
                } else {
                    radicand.significant_bits().div_ceil(2)
                }
            })
            .collect::<Vec<_>>()
    } else {
        Vec::new()
    };
    let (Some(left_num_bits), Some(right_num_bits), Some(left_den_bits), Some(right_den_bits)) = (
        poly_cleared_coeff_bits(&left.numerator, &generator_half_bits),
        poly_cleared_coeff_bits(numerator, &generator_half_bits),
        poly_cleared_coeff_bits(&left.denominator, &generator_half_bits),
        poly_cleared_coeff_bits(denominator, &generator_half_bits),
    ) else {
        return false;
    };
    let num_bits = left_num_bits.saturating_add(right_num_bits);
    let den_bits = left_den_bits.saturating_add(right_den_bits);
    let monic_num_bits = if left.numerator.nterms() > 1 || numerator.nterms() > 1 {
        num_bits.saturating_mul(inv_factor)
    } else {
        num_bits
    };
    let monic_den_bits = if left.denominator.nterms() > 1 || denominator.nterms() > 1 {
        den_bits.saturating_mul(inv_factor)
    } else {
        den_bits
    };
    let scaled_num_bits = num_bits.saturating_add(den_bits.saturating_mul(field_degree));
    if scaled_num_bits > MAX_COEFF_BITS
        || monic_num_bits > MAX_COEFF_BITS
        || monic_den_bits > MAX_COEFF_BITS
    {
        return false;
    }
    let Some(left_num_terms) = quotient_term_bound(&left.numerator, denominator) else {
        return false;
    };
    let Some(right_num_terms) = quotient_term_bound(numerator, &left.denominator) else {
        return false;
    };
    let Some(left_den_terms) = quotient_term_bound(&left.denominator, numerator) else {
        return false;
    };
    let Some(right_den_terms) = quotient_term_bound(denominator, &left.numerator) else {
        return false;
    };
    let num_terms = left_num_terms.saturating_mul(right_num_terms);
    let den_terms = left_den_terms.saturating_mul(right_den_terms);
    let poly_total_degree = |polynomial: &Polynomial| {
        let nvars = polynomial.nvars();
        if nvars == 0 {
            return 0u64;
        }
        polynomial
            .exponents
            .chunks(nvars)
            .map(|exponents| {
                exponents
                    .iter()
                    .fold(0u64, |acc, &exp| acc.saturating_add(u64::from(exp)))
            })
            .max()
            .unwrap_or(0)
    };
    let left_num_cancel_bits = if denominator.nterms() > 1 && left_num_terms > 1 {
        (denominator.nterms() as u64)
            .saturating_sub(1)
            .min(poly_total_degree(denominator))
            .saturating_mul(log2_ceil(left_num_terms))
    } else {
        0
    };
    let right_num_cancel_bits = if left.denominator.nterms() > 1 && right_num_terms > 1 {
        (left.denominator.nterms() as u64)
            .saturating_sub(1)
            .min(poly_total_degree(&left.denominator))
            .saturating_mul(log2_ceil(right_num_terms))
    } else {
        0
    };
    let left_den_cancel_bits = if numerator.nterms() > 1 && left_den_terms > 1 {
        (numerator.nterms() as u64)
            .saturating_sub(1)
            .min(poly_total_degree(numerator))
            .saturating_mul(log2_ceil(left_den_terms))
    } else {
        0
    };
    let right_den_cancel_bits = if left.numerator.nterms() > 1 && right_den_terms > 1 {
        (left.numerator.nterms() as u64)
            .saturating_sub(1)
            .min(poly_total_degree(&left.numerator))
            .saturating_mul(log2_ceil(right_den_terms))
    } else {
        0
    };
    let post_num_bits = monic_num_bits.max(scaled_num_bits).saturating_add(
        left_num_cancel_bits
            .saturating_add(right_num_cancel_bits)
            .saturating_mul(inv_factor),
    );
    let post_den_bits = monic_den_bits.saturating_add(
        left_den_cancel_bits
            .saturating_add(right_den_cancel_bits)
            .saturating_mul(inv_factor),
    );
    if post_num_bits > MAX_COEFF_BITS || post_den_bits > MAX_COEFF_BITS {
        return false;
    }
    let result_nvars = if left.numerator.variables() == numerator.variables() {
        left.numerator.nvars() as u64
    } else {
        (left.numerator.nvars() + numerator.nvars()) as u64
    };
    let num_coeff_bytes = multiquadratic_coeff_bytes(field_degree, post_num_bits, mask_words);
    let den_coeff_bytes = multiquadratic_coeff_bytes(field_degree, post_den_bits, mask_words);
    let num_term_bytes = poly_active_bytes(&left.numerator)
        .saturating_add(poly_active_bytes(numerator))
        .saturating_add(num_coeff_bytes)
        .min(MAX_EXPANDED_BYTES + 1);
    let den_term_bytes = poly_active_bytes(&left.denominator)
        .saturating_add(poly_active_bytes(denominator))
        .saturating_add(den_coeff_bytes)
        .min(MAX_EXPANDED_BYTES + 1);
    let live_peak = (left.numerator.nterms()
        + left.denominator.nterms()
        + numerator.nterms()
        + denominator.nterms()) as u64
        + left_num_terms
            .saturating_add(right_num_terms)
            .saturating_add(left_den_terms)
            .saturating_add(right_den_terms)
            .saturating_add(num_terms)
            .saturating_add(den_terms);
    num_terms <= MAX_EXPANDED_TERMS
        && den_terms <= MAX_EXPANDED_TERMS
        && live_peak.saturating_mul(result_nvars) <= MAX_EXPONENT_ENTRIES
        && num_terms.saturating_mul(num_term_bytes) <= MAX_EXPANDED_BYTES
        && den_terms.saturating_mul(den_term_bytes) <= MAX_EXPANDED_BYTES
}

/// Per-monomial storage byte estimate for a [`MultiquadraticNumber`] coefficient over an
/// extension of degree `field_degree` (`2^(radicands + has_imag)`) with generator masks spanning
/// `mask_words` 64-bit words. Accounts for the 32-byte [`MultiquadraticNumber`] container,
/// `Term::Small` (24-byte slot in `Box<[Term]>`), and heap-backed `Term::Large(Arc<(Mask, Rational)>)`
/// (triggered when `mask_words > 1` or numerator/denominator exceeds `i64`, adding
/// `Arc`/mask/`Rational` heap overhead, spilled mask words, and numerator/denominator integer limbs).
fn multiquadratic_coeff_bytes(field_degree: u64, coeff_bits: u64, mask_words: u64) -> u64 {
    let container_bytes = mem::size_of::<MultiquadraticNumber>() as u64;
    let limb_bytes = coeff_bits.div_ceil(8).saturating_mul(2);
    let needs_large = mask_words > 1 || coeff_bits >= 63;
    let mask_spill_bytes = if mask_words > 1 {
        mask_words.saturating_mul(8)
    } else {
        0
    };
    let per_component = if needs_large {
        120u64
            .saturating_add(mask_spill_bytes)
            .saturating_add(limb_bytes)
    } else {
        24u64.saturating_add(limb_bytes)
    };
    container_bytes
        .saturating_add(field_degree.saturating_mul(per_component))
        .min(MAX_EXPANDED_BYTES + 1)
}

/// Serialized atom byte size of a polynomial variable, bounding how many bytes Symbolica copies
/// into each monomial containing `variable` during polynomial-to-atom reconstruction.
fn poly_var_bytes(variable: &PolyVariable) -> u64 {
    match variable {
        PolyVariable::Function(_, atom) | PolyVariable::Power(atom) => {
            (atom.as_view().get_data().len() as u64).max(8)
        }
        PolyVariable::Symbol(_) | PolyVariable::Temporary(_) => 8,
    }
}

/// Sum of serialized variable byte sizes across all variables active in `polynomial` (with at
/// least one positive exponent), bounding the per-monomial atom size when `polynomial` is
/// converted back to an `Atom` or multiplied/divided by another polynomial.
fn poly_active_bytes(polynomial: &Polynomial) -> u64 {
    let nvars = polynomial.nvars();
    if nvars == 0 {
        return 8;
    }
    let mut active = vec![false; nvars];
    for exponents in polynomial.exponents.chunks(nvars) {
        for (seen, &exponent) in active.iter_mut().zip(exponents) {
            *seen |= exponent > 0;
        }
    }
    let mut bytes = 0u64;
    for (variable, seen) in polynomial.variables().iter().zip(active) {
        if seen {
            bytes = bytes
                .saturating_add(poly_var_bytes(variable))
                .min(MAX_EXPANDED_BYTES + 1);
        }
    }
    bytes.max(8)
}

/// Upper bound on the number of terms in `dividend / gcd(dividend, divisor)`, bounded by
/// [`MAX_EXPANDED_TERMS`]. Dividing by a monomial never adds terms; dividing by a multi-term
/// divisor can expand terms only in the variables appearing in `divisor`, bounded by both the
/// partial-degree box and the total-degree simplex in those variables.
fn quotient_term_bound(dividend: &Polynomial, divisor: &Polynomial) -> Option<u64> {
    let dividend_terms = dividend.nterms() as u64;
    if divisor.nterms() <= 1 || dividend_terms == 0 {
        return (dividend_terms <= MAX_EXPANDED_TERMS).then_some(dividend_terms);
    }
    let nvars = dividend.nvars();
    if nvars == 0 {
        return (dividend_terms <= MAX_EXPANDED_TERMS).then_some(dividend_terms);
    }
    let mut in_divisor = vec![false; nvars];
    if dividend.variables() == divisor.variables() {
        for exponents in divisor.exponents.chunks(nvars) {
            for (active, exponent) in in_divisor.iter_mut().zip(exponents) {
                *active |= *exponent > 0;
            }
        }
    } else {
        let divisor_nvars = divisor.nvars();
        if divisor_nvars > 0 {
            let mut divisor_active = vec![false; divisor_nvars];
            for exponents in divisor.exponents.chunks(divisor_nvars) {
                for (active, exponent) in divisor_active.iter_mut().zip(exponents) {
                    *active |= *exponent > 0;
                }
            }
            let active_vars = divisor
                .variables()
                .iter()
                .zip(divisor_active)
                .filter_map(|(variable, active)| active.then_some(variable))
                .collect::<Vec<_>>();
            for (active, variable) in in_divisor.iter_mut().zip(dividend.variables().iter()) {
                *active = active_vars.contains(&variable);
            }
        }
    }
    let mut max_partial = vec![0u32; nvars];
    let mut max_total_in_divisor = 0u64;
    let mut has_outer = false;
    for exponents in dividend.exponents.chunks(nvars) {
        let mut total_in_divisor = 0u64;
        for (position, &exponent) in exponents.iter().enumerate() {
            if exponent == 0 {
                continue;
            }
            if in_divisor[position] {
                max_partial[position] = max_partial[position].max(exponent);
                total_in_divisor = total_in_divisor.saturating_add(u64::from(exponent));
            } else {
                has_outer = true;
            }
        }
        max_total_in_divisor = max_total_in_divisor.max(total_in_divisor);
    }
    let shared_vars = max_partial.iter().filter(|&&degree| degree > 0).count() as u64;
    if shared_vars == 0 {
        return (dividend_terms <= MAX_EXPANDED_TERMS).then_some(dividend_terms);
    }
    let cap = MAX_EXPANDED_TERMS + 1;
    let mut box_bound = 1u64;
    for &degree in &max_partial {
        if degree > 0 {
            box_bound = box_bound.saturating_mul(u64::from(degree) + 1).min(cap);
        }
    }
    let simplex_bound =
        pow_terms(shared_vars.saturating_add(1), max_total_in_divisor).unwrap_or(cap);
    let inner_bound = box_bound.min(simplex_bound);
    if inner_bound > MAX_EXPANDED_TERMS {
        return None;
    }
    let bound = if has_outer {
        dividend_terms.saturating_mul(inner_bound)
    } else {
        inner_bound
    };
    (bound <= MAX_EXPANDED_TERMS).then_some(bound)
}

/// The largest cleared integer coefficient magnitude bit width appearing in `polynomial`'s
/// coefficients, accounting for both the common denominator across each multiquadratic
/// coefficient's rational coordinates (e.g. `2^1200 + sqrt(2)/2^1200`) and generator radicand
/// magnitudes (`sqrt(p)` contributes `ceil(bits(p)/2)` bits per factor of the norm), or `None`
/// if a coefficient's common denominator or cleared magnitude alone exceeds [`MAX_COEFF_BITS`].
fn poly_cleared_coeff_bits(polynomial: &Polynomial, generator_half_bits: &[u64]) -> Option<u64> {
    let mut max_bits = 0u64;
    for coefficient in &polynomial.coefficients {
        let mut common_den = Integer::one();
        let term_count = coefficient.masked_terms().len() as u64;
        for (_, rational) in coefficient.masked_terms() {
            let den = rational.denominator_ref();
            if !den.is_one() && *den != common_den {
                common_den = common_den.lcm(den);
                if common_den.significant_bits() > MAX_COEFF_BITS {
                    return None;
                }
            }
        }
        let common_bits = integer_bits(&common_den);
        max_bits = max_bits.max(common_bits);
        let sum_overhead = log2_ceil(term_count);
        for (words, rational) in coefficient.masked_terms() {
            let num_bits = rational.numerator_ref().significant_bits();
            let den_bits = integer_bits(rational.denominator_ref());
            let mut radicand_bits = 0u64;
            if !generator_half_bits.is_empty() {
                for (word_index, &word) in words.iter().enumerate() {
                    let mut remaining = word;
                    while remaining != 0 {
                        let bit = remaining.trailing_zeros() as usize;
                        let generator_index = word_index * 64 + bit;
                        if let Some(&half_bits) = generator_half_bits.get(generator_index) {
                            radicand_bits = radicand_bits.saturating_add(half_bits);
                        }
                        remaining &= remaining - 1;
                    }
                }
            }
            let cleared = num_bits
                .saturating_add(common_bits.saturating_sub(den_bits))
                .saturating_add(radicand_bits)
                .saturating_add(sum_overhead);
            max_bits = max_bits.max(cleared);
            if max_bits > MAX_COEFF_BITS {
                return None;
            }
        }
    }
    Some(max_bits)
}

/// The number of distinct prime radicands, whether `i` appears, and the maximum generator-mask
/// word count across the coefficients of `polynomials`.
fn field_generators(polynomials: [&Polynomial; 4]) -> (usize, bool, u64) {
    let mut generators = Vec::<u64>::new();
    for polynomial in polynomials {
        for coefficient in &polynomial.coefficients {
            for (words, _) in coefficient.masked_terms() {
                if generators.len() < words.len() {
                    generators.resize(words.len(), 0);
                }
                for (used, word) in generators.iter_mut().zip(words) {
                    *used |= word;
                }
            }
        }
    }
    let mask_words = generators
        .iter()
        .rposition(|&word| word != 0)
        .map_or(1, |last| (last + 1) as u64);
    // Bit zero of the first word denotes `i`.
    let has_imag = generators.first().is_some_and(|first| first & 1 != 0);
    if let Some(first) = generators.first_mut() {
        *first &= !1;
    }
    let radicands = generators
        .iter()
        .map(|word| word.count_ones() as usize)
        .sum();
    (radicands, has_imag, mask_words)
}

/// Whether expanding `view` stays within [`MAX_EXPANDED_TERMS`], [`MAX_EXPANDED_BYTES`], and
/// [`MAX_COEFF_BITS`].
///
/// Allows floating-point coefficients so decimal-coupling fallbacks still expand when small,
/// while refusing expressions whose expansion (including `num_terms * den_terms` copies of an
/// expanded reciprocal or large opaque function atoms distributed across numerator terms) would
/// blow up memory or coefficient bit width.
pub(super) fn within_expansion_budget(view: AtomView<'_>) -> bool {
    let mut fun_bytes = HashMap::new();
    let Some(bounds) = expansion_bounds(view, ExpansionMode::Expand, &mut fun_bytes) else {
        return false;
    };
    let den_var_bytes = distinct_denominator_var_bytes(view, ExpansionMode::Expand, &fun_bytes);
    let copies = bounds.num_terms.saturating_mul(bounds.den_terms);
    let term_bytes = bounds
        .term_bytes
        .saturating_add(den_var_bytes)
        .saturating_add(bounds.num_bits.max(bounds.den_bits).div_ceil(8))
        .min(MAX_EXPANDED_BYTES + 1);
    copies <= MAX_EXPANDED_TERMS && copies.saturating_mul(term_bytes) <= MAX_EXPANDED_BYTES
}

/// Whether calling Symbolica's `.together()` or exact zero-test fallback on `view` stays within
/// [`MAX_TOGETHER_DEGREE`], [`MAX_EXPANDED_TERMS`], [`MAX_COEFF_BITS`], an aggregate radical
/// rank of [`MAX_RADICANDS`] across the entire tree (including function arguments), and
/// multivariate dense-cancellation bounds. Only exact integer powers and numerical square roots
/// are admitted, and symbols/functions rewritten by Symbolica's exact zero test (`e`, `root`,
/// and circular/hyperbolic functions) are excluded.
pub(super) fn within_together_budget(view: AtomView<'_>) -> bool {
    let Some((num_degree, den_degree)) = degree_bounds(view) else {
        return false;
    };
    if num_degree.max(den_degree) > MAX_TOGETHER_DEGREE {
        return false;
    }
    let mut fun_bytes = HashMap::new();
    let Some(mut bounds) = expansion_bounds(view, ExpansionMode::Together, &mut fun_bytes) else {
        return false;
    };
    let den_var_bytes = distinct_denominator_var_bytes(view, ExpansionMode::Together, &fun_bytes);
    bounds.term_bytes = bounds
        .term_bytes
        .saturating_add(den_var_bytes)
        .min(MAX_EXPANDED_BYTES + 1);
    let Some(rank) = field_rank_within_budget(view) else {
        return false;
    };
    let Some(post_bits) = coeff_bits_fit(&bounds, rank) else {
        return false;
    };
    let var_count = distinct_variable_count(view) as u64;
    let peak_terms = bounds.num_terms.max(bounds.den_terms);
    let field_degree = 1u64 << rank;
    let coeff_bytes = multiquadratic_coeff_bytes(field_degree, post_bits, 1);
    let pre_coeff_bytes =
        multiquadratic_coeff_bytes(field_degree, bounds.num_bits.max(bounds.den_bits), 1);
    let term_bytes = bounds
        .term_bytes
        .saturating_add(coeff_bytes)
        .min(MAX_EXPANDED_BYTES + 1);
    let pre_term_bytes = bounds
        .term_bytes
        .saturating_add(pre_coeff_bytes)
        .min(MAX_EXPANDED_BYTES + 1);
    if bounds.peak_intermediate_terms.saturating_mul(var_count) > MAX_EXPONENT_ENTRIES
        || peak_terms.saturating_mul(term_bytes) > MAX_EXPANDED_BYTES
        || bounds
            .peak_intermediate_terms
            .saturating_mul(pre_term_bytes)
            > MAX_EXPANDED_BYTES
    {
        return false;
    }
    if bounds.den_terms > 1
        && !cancellation_fits(view, &bounds, var_count, 1u64 << rank, post_bits, 1)
    {
        return false;
    }
    function_arguments_within_together_budget(view)
}

/// Counts distinct top-level polynomial variables (`Var` and `Fun`) in `view` to bound
/// Symbolica's dense `terms * variables` exponent table.
fn distinct_variable_count(view: AtomView<'_>) -> usize {
    let mut vars = HashSet::new();
    fn walk<'a>(view: AtomView<'a>, vars: &mut HashSet<AtomView<'a>>) {
        match view {
            AtomView::Num(_) => {}
            AtomView::Var(_) | AtomView::Fun(_) => {
                vars.insert(view);
            }
            AtomView::Pow(power) => {
                let (base, _) = power.get_base_exp();
                walk(base, vars);
            }
            AtomView::Mul(product) => {
                for factor in product.iter() {
                    walk(factor, vars);
                }
            }
            AtomView::Add(sum) => {
                for term in sum.iter() {
                    walk(term, vars);
                }
            }
        }
    }
    walk(view, &mut vars);
    vars.len()
}

/// Whether `function` is a simple unary conjugation of an atomic variable or number (`conj(x)`),
/// which cannot unwrap nested conjugation, expose sums, or hide reciprocals during normalization.
fn is_atomic_conj(function: FunView<'_>) -> bool {
    let symbol = function.get_symbol();
    (symbol == Symbol::CONJ || symbol == INBUILTS.conj)
        && function.get_nargs() == 1
        && matches!(
            function.iter().next(),
            Some(AtomView::Var(_) | AtomView::Num(_))
        )
}

/// Whether `function` is rewritten non-opaquely by Symbolica during normalization, expansion, or
/// exact zero testing (all builtins, linear symbols, and symbols with normalization callbacks,
/// except unary conjugation of a bare symbol or number).
fn is_non_opaque_function(function: FunView<'_>) -> bool {
    if is_atomic_conj(function) {
        return false;
    }
    let symbol = function.get_symbol();
    symbol.is_builtin() || symbol.is_linear() || symbol.get_normalization_function().is_some()
}

/// Recursively verifies [`within_together_budget`] on every argument of every function inside
/// `view` (matching Symbolica's exact zero test, which normalizes function arguments), while
/// excluding `e` and any non-opaque normalizing function call (`if`, `root`, trig/hyperbolic,
/// compound/nested `conj`, linear, or custom normalizing callbacks).
fn function_arguments_within_together_budget(view: AtomView<'_>) -> bool {
    match view {
        AtomView::Num(_) => true,
        AtomView::Var(variable) => variable.get_symbol() != Symbol::E,
        AtomView::Fun(function) => {
            !is_non_opaque_function(function) && function.iter().all(within_together_budget)
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            function_arguments_within_together_budget(base)
                && function_arguments_within_together_budget(exponent)
        }
        AtomView::Mul(product) => product
            .iter()
            .all(function_arguments_within_together_budget),
        AtomView::Add(sum) => sum.iter().all(function_arguments_within_together_budget),
    }
}

/// Whether the numerator and denominator coefficient bit widths in `bounds` stay within
/// [`MAX_COEFF_BITS`] after inverting denominator field elements (of extension rank `rank`,
/// degree `2^rank` over Q) and making multi-term numerators or denominators monic.
/// Checks cleared numerator/denominator coefficient bit widths and monic-normalization inversion
/// growth against [`MAX_COEFF_BITS`], returning the worst-case post-inversion coefficient bit
/// width when within budget.
fn coeff_bits_fit(bounds: &ExpansionBounds, rank: u32) -> Option<u64> {
    let field_degree = 1u64 << rank;
    let inv_factor = field_degree.saturating_add(1);
    let rat_den_bits = integer_bits(&bounds.rat_den);
    if rat_den_bits > MAX_COEFF_BITS {
        return None;
    }
    let effective_num_bits = bounds.num_bits.max(rat_den_bits);
    let scaled_num_bits =
        effective_num_bits.saturating_add(bounds.den_bits.saturating_mul(field_degree));
    if scaled_num_bits > MAX_COEFF_BITS {
        return None;
    }
    let monic_den_bits = if bounds.den_terms > 1 {
        bounds.den_bits.saturating_mul(inv_factor)
    } else {
        bounds.den_bits
    };
    if monic_den_bits > MAX_COEFF_BITS {
        return None;
    }
    let monic_num_bits = if bounds.has_multi_term_num {
        effective_num_bits.saturating_mul(inv_factor)
    } else {
        effective_num_bits
    };
    if monic_num_bits > MAX_COEFF_BITS {
        return None;
    }
    Some(scaled_num_bits.max(monic_den_bits).max(monic_num_bits))
}

/// Bit width of a positive integer (`0` for `1`).
fn integer_bits(value: &Integer) -> u64 {
    if value.is_one() {
        0
    } else {
        value.significant_bits()
    }
}

/// Cleared numerator bit width and common positive integer denominator of an exact complex
/// rational coefficient (`(0, 1)` for units `0`, `±1`, `±i`, or floats when `allow_float`), or
/// `None` when outside [`MAX_COEFF_BITS`] or unsupported.
fn coeff_cleared_bits(coeff: CoefficientView<'_>, allow_float: bool) -> Option<(u64, Integer)> {
    let (num_bits, rat_den) = match coeff {
        CoefficientView::Natural(re, re_den, im, im_den) => {
            if re.unsigned_abs() <= 1 && re_den == 1 && im.unsigned_abs() <= 1 && im_den == 1 {
                (0, Integer::one())
            } else {
                let re_d = Integer::from(re_den.unsigned_abs());
                let im_d = Integer::from(im_den.unsigned_abs());
                let common = if re_d == im_d {
                    re_d.clone()
                } else {
                    re_d.lcm(&im_d)
                };
                let common_bits = integer_bits(&common);
                let re_scale = common_bits.saturating_sub(integer_bits(&re_d));
                let im_scale = common_bits.saturating_sub(integer_bits(&im_d));
                let bits_u64 = |v: u64| {
                    if v <= 1 {
                        0
                    } else {
                        u64::from(u64::BITS - v.leading_zeros())
                    }
                };
                let re_bits = if re == 0 {
                    0
                } else {
                    bits_u64(re.unsigned_abs()).saturating_add(re_scale)
                };
                let im_bits = if im == 0 {
                    0
                } else {
                    bits_u64(im.unsigned_abs()).saturating_add(im_scale)
                };
                (re_bits.max(im_bits), common)
            }
        }
        CoefficientView::Large(..) => {
            let Coefficient::Complex(number) = coeff.to_owned() else {
                return None;
            };
            let re_d = number.re.denominator_ref();
            let im_d = number.im.denominator_ref();
            let common = if re_d == im_d {
                re_d.clone()
            } else {
                re_d.lcm(im_d)
            };
            let common_bits = integer_bits(&common);
            if common_bits > MAX_COEFF_BITS {
                return None;
            }
            let re_bits = if number.re.is_zero() {
                0
            } else {
                number
                    .re
                    .numerator_ref()
                    .significant_bits()
                    .saturating_add(common_bits.saturating_sub(integer_bits(re_d)))
            };
            let im_bits = if number.im.is_zero() {
                0
            } else {
                number
                    .im
                    .numerator_ref()
                    .significant_bits()
                    .saturating_add(common_bits.saturating_sub(integer_bits(im_d)))
            };
            (re_bits.max(im_bits), common)
        }
        CoefficientView::Float(..) if allow_float => (0, Integer::one()),
        _ => return None,
    };
    (num_bits <= MAX_COEFF_BITS && integer_bits(&rat_den) <= MAX_COEFF_BITS)
        .then_some((num_bits, rat_den))
}

/// Counts distinct radical bases and whether `i` appears anywhere in `view` (including inside
/// function arguments, matching `zero_test_collect_algebraics`), returning the aggregate
/// extension rank `radicands + has_imag` or `None` if distinct radicands exceed
/// [`MAX_RADICANDS`].
fn field_rank_within_budget(view: AtomView<'_>) -> Option<u32> {
    let mut radicands = BTreeSet::new();
    let mut has_imag = false;
    fn walk<'a>(view: AtomView<'a>, radicands: &mut BTreeSet<&'a [u8]>, has_imag: &mut bool) {
        match view {
            AtomView::Num(number) => {
                *has_imag |= coeff_has_imag(number.get_coeff_view());
            }
            AtomView::Var(_) => {}
            AtomView::Fun(function) => {
                for argument in function.iter() {
                    walk(argument, radicands, has_imag);
                }
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                if let AtomView::Num(exp) = exponent
                    && let CoefficientView::Natural(_, 2, 0, _) = exp.get_coeff_view()
                    && matches!(base, AtomView::Num(_))
                {
                    radicands.insert(base.get_data());
                    return;
                }
                walk(base, radicands, has_imag);
                walk(exponent, radicands, has_imag);
            }
            AtomView::Mul(product) => {
                for factor in product.iter() {
                    walk(factor, radicands, has_imag);
                }
            }
            AtomView::Add(sum) => {
                for term in sum.iter() {
                    walk(term, radicands, has_imag);
                }
            }
        }
    }
    walk(view, &mut radicands, &mut has_imag);
    (radicands.len() <= MAX_RADICANDS).then_some((radicands.len() + usize::from(has_imag)) as u32)
}

/// Whether `coeff` has a nonzero imaginary part.
fn coeff_has_imag(coeff: CoefficientView<'_>) -> bool {
    match coeff {
        CoefficientView::Natural(_, _, im, _) => im != 0,
        CoefficientView::Large(..) => matches!(
            coeff.to_owned(),
            Coefficient::Complex(number) if !number.im.is_zero()
        ),
        CoefficientView::Float(_, im) => !im.is_zero(),
        _ => false,
    }
}

/// The distinct variables and prime radicands of a scalar; each variable is written as a
/// canonical string only once.
#[derive(Default)]
struct Variables<'a> {
    symbols: BTreeSet<Symbol>,
    functions: HashSet<AtomView<'a>>,
    radicands: BTreeSet<i64>,
    has_imag: bool,
}

impl<'a> Variables<'a> {
    /// Collects the variables of `view`; `None` for a part outside the canonical domain.
    fn collect(&mut self, view: AtomView<'a>) -> Option<()> {
        match view {
            AtomView::Num(number) => {
                let coeff = number.get_coeff_view();
                if !is_exact_complex_rational(coeff) {
                    return None;
                }
                self.has_imag |= coeff_has_imag(coeff);
                Some(())
            }
            AtomView::Var(variable) => {
                self.symbols.insert(variable.get_symbol());
                Some(())
            }
            AtomView::Fun(function) => {
                let symbol = function.get_symbol();
                // Reject functions that Symbolica normalizes non-opaquely:
                // - quadratic algebraic `root(...)` is converted to a field coefficient with
                //   radicands that need not be prime (probe with an isolated field so we never
                //   mutate the shared field);
                // - `abs(r)^(2k)` simplifies to `r^(2k)` for real `r` on reconstruction;
                // - antisymmetric functions extract a registration-order-dependent sign.
                if symbol == Symbol::ABS
                    || symbol.is_antisymmetric()
                    || (symbol.get_stripped_name() == "root"
                        && MultiquadraticField::new()
                            .try_element_from_root(view)
                            .is_some())
                {
                    return None;
                }
                for argument in function.iter() {
                    if !has_exact_opaque_arguments(argument) {
                        return None;
                    }
                }
                self.functions.insert(view);
                Some(())
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let AtomView::Num(exponent) = exponent else {
                    return None;
                };
                match exponent.get_coeff_view() {
                    CoefficientView::Natural(_, 1, 0, _) => self.collect(base),
                    CoefficientView::Natural(_, 2, 0, _) => {
                        let (numerator, denominator) = square_root_base(base)?;
                        for radicand in [numerator, denominator].into_iter().filter(|n| *n > 1) {
                            if !is_small_prime(radicand) {
                                return None;
                            }
                            self.radicands.insert(radicand);
                        }
                        Some(())
                    }
                    _ => None,
                }
            }
            AtomView::Add(sum) => sum.iter().try_for_each(|term| self.collect(term)),
            AtomView::Mul(product) => product.iter().try_for_each(|factor| self.collect(factor)),
        }
    }

    /// The variables that `include` selects, each with its canonical string.
    fn keyed(&self, include: impl Fn(&PolyVariable) -> bool) -> Vec<(String, PolyVariable)> {
        let symbols = self
            .symbols
            .iter()
            .map(|symbol| PolyVariable::Symbol(*symbol));
        let functions = self.functions.iter().map(|function| {
            let AtomView::Fun(view) = function else {
                unreachable!("only functions are collected as functions");
            };
            PolyVariable::Function(view.get_symbol(), function.to_owned())
        });
        symbols
            .chain(functions)
            .filter(include)
            .map(|variable| (Atom::from(variable.clone()).to_canonical_string(), variable))
            .collect()
    }
}

/// Whether trial division proves `radicand` prime. Square roots of distinct primes and `i` are
/// independent over the rationals (their products form a basis of the field they generate), so
/// the field writes each in its own coordinate. [`combine_rational_radicals`] writes every
/// radical whose base it can factor as powers of primes; a radicand it could not factor, which
/// might share a prime with another one, is refused.
fn is_small_prime(radicand: i64) -> bool {
    if !(2..=1_000_000_000_000).contains(&radicand) {
        return false;
    }
    (2..)
        .take_while(|divisor| divisor * divisor <= radicand)
        .all(|divisor| radicand % divisor != 0)
}

/// Whether `coeff` is an exact complex rational (rejecting floats, infinities, finite fields,
/// and rational-polynomial coefficients).
fn is_exact_complex_rational(coeff: CoefficientView<'_>) -> bool {
    matches!(
        coeff,
        CoefficientView::Natural(..) | CoefficientView::Large(..)
    )
}

/// Whether the arguments of an opaque function contain only exact complex rational numbers and
/// no nested antisymmetric functions (whose sign depends on symbol registration order).
fn has_exact_opaque_arguments(view: AtomView<'_>) -> bool {
    match view {
        AtomView::Num(number) => is_exact_complex_rational(number.get_coeff_view()),
        AtomView::Var(_) => true,
        AtomView::Fun(function) => {
            !function.get_symbol().is_antisymmetric()
                && function.iter().all(has_exact_opaque_arguments)
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            has_exact_opaque_arguments(base) && has_exact_opaque_arguments(exponent)
        }
        AtomView::Add(sum) => sum.iter().all(has_exact_opaque_arguments),
        AtomView::Mul(product) => product.iter().all(has_exact_opaque_arguments),
    }
}

/// Ceiling of `log2(count)` for `count >= 1`.
fn log2_ceil(count: u64) -> u64 {
    if count <= 1 {
        0
    } else {
        u64::from(u64::BITS - (count - 1).leading_zeros())
    }
}

/// Upper bound on distinct monomials in a `terms`-term sum raised to `exponent`:
/// `C(exponent + terms - 1, terms - 1)`, bounded by [`MAX_EXPANDED_TERMS`].
fn pow_terms(terms: u64, exponent: u64) -> Option<u64> {
    if terms <= 1 || exponent == 0 {
        return Some(1);
    }
    let r = (terms - 1).min(exponent);
    let n = exponent.checked_add(terms - 1)?;
    let mut acc = 1u128;
    let limit = u128::from(MAX_EXPANDED_TERMS);
    for i in 1..=r {
        acc = acc.checked_mul(u128::from(n - r + i))? / u128::from(i);
        if acc > limit {
            return None;
        }
    }
    u64::try_from(acc).ok()
}

/// Per-variable `(min_deg, max_deg)` exponent ranges and maximum total degree for a polynomial's
/// monomial support, or `None` once more than [`MAX_SUPPORT_VARS`] distinct variables appear.
#[derive(Clone)]
struct SupportBounds<'a> {
    ranges: Option<HashMap<AtomView<'a>, (u64, u64)>>,
    max_total: u64,
}

impl<'a> SupportBounds<'a> {
    fn constant() -> Self {
        Self {
            ranges: Some(HashMap::new()),
            max_total: 0,
        }
    }

    fn var(view: AtomView<'a>) -> Self {
        let mut ranges = HashMap::with_capacity(1);
        ranges.insert(view, (1, 1));
        Self {
            ranges: Some(ranges),
            max_total: 1,
        }
    }

    fn pow(&self, exponent: u64) -> Option<Self> {
        let max_total = self.max_total.checked_mul(exponent)?;
        let ranges = match &self.ranges {
            Some(map) => {
                let mut scaled = HashMap::with_capacity(map.len());
                for (&var, &(min_d, max_d)) in map {
                    scaled.insert(
                        var,
                        (min_d.checked_mul(exponent)?, max_d.checked_mul(exponent)?),
                    );
                }
                Some(scaled)
            }
            None => None,
        };
        Some(Self { ranges, max_total })
    }

    fn mul(&self, other: &Self) -> Option<Self> {
        let max_total = self.max_total.checked_add(other.max_total)?;
        let ranges = match (&self.ranges, &other.ranges) {
            (Some(left), Some(right)) => {
                let mut merged = left.clone();
                for (&var, &(r_min, r_max)) in right {
                    match merged.get_mut(&var) {
                        Some((l_min, l_max)) => {
                            *l_min = l_min.checked_add(r_min)?;
                            *l_max = l_max.checked_add(r_max)?;
                        }
                        None => {
                            if merged.len() >= MAX_SUPPORT_VARS {
                                return Some(Self {
                                    ranges: None,
                                    max_total,
                                });
                            }
                            merged.insert(var, (r_min, r_max));
                        }
                    }
                }
                Some(merged)
            }
            _ => None,
        };
        Some(Self { ranges, max_total })
    }

    /// Multiplies `self` by `common_den / term_den` (the complementary denominator factors of a
    /// term inside a sum).
    fn mul_quotient(&self, common_den: &Self, term_den: &Self) -> Option<Self> {
        let max_total = self
            .max_total
            .checked_add(common_den.max_total.saturating_sub(term_den.max_total))?;
        let ranges = match (&self.ranges, &common_den.ranges, &term_den.ranges) {
            (Some(base), Some(common), Some(term)) => {
                let mut merged = base.clone();
                for (&var, &(c_min, c_max)) in common {
                    let (t_min, t_max) = term.get(&var).copied().unwrap_or((0, 0));
                    let add_min = c_min.saturating_sub(t_min);
                    let add_max = c_max.saturating_sub(t_max);
                    if add_min == 0 && add_max == 0 {
                        continue;
                    }
                    match merged.get_mut(&var) {
                        Some((b_min, b_max)) => {
                            *b_min = b_min.checked_add(add_min)?;
                            *b_max = b_max.checked_add(add_max)?;
                        }
                        None => {
                            if merged.len() >= MAX_SUPPORT_VARS {
                                return Some(Self {
                                    ranges: None,
                                    max_total,
                                });
                            }
                            merged.insert(var, (add_min, add_max));
                        }
                    }
                }
                Some(merged)
            }
            _ => None,
        };
        Some(Self { ranges, max_total })
    }

    fn add(&self, other: &Self) -> Self {
        let max_total = self.max_total.max(other.max_total);
        let ranges = match (&self.ranges, &other.ranges) {
            (Some(left), Some(right)) => {
                let mut merged = HashMap::with_capacity(left.len().max(right.len()));
                for (&var, &(l_min, l_max)) in left {
                    let (r_min, r_max) = right.get(&var).copied().unwrap_or((0, 0));
                    merged.insert(var, (l_min.min(r_min), l_max.max(r_max)));
                }
                for (&var, &(_, r_max)) in right {
                    if !merged.contains_key(&var) {
                        if merged.len() >= MAX_SUPPORT_VARS {
                            return Self {
                                ranges: None,
                                max_total,
                            };
                        }
                        merged.insert(var, (0, r_max));
                    }
                }
                Some(merged)
            }
            _ => None,
        };
        Self { ranges, max_total }
    }

    fn is_constant(&self) -> bool {
        self.ranges.as_ref().is_some_and(HashMap::is_empty) && self.max_total == 0
    }

    /// Exact upper bound on the number of distinct monomials in this polynomial's support,
    /// combining the exponent-spread box `prod (max_i - min_i + 1)` and total-degree simplex
    /// `binom(spread_total + spread_vars, spread_vars)`.
    fn cap(&self) -> Option<u64> {
        let map = self.ranges.as_ref()?;
        let cap = MAX_EXPANDED_TERMS + 1;
        let mut min_sum = 0u64;
        let mut spread_vars = 0u64;
        let mut box_bound = 1u64;
        for &(min_d, max_d) in map.values() {
            min_sum = min_sum.saturating_add(min_d);
            let spread = max_d.saturating_sub(min_d);
            if spread > 0 {
                spread_vars += 1;
                box_bound = box_bound.saturating_mul(spread.saturating_add(1)).min(cap);
            }
        }
        if spread_vars == 0 {
            return Some(1);
        }
        let spread_total = self.max_total.saturating_sub(min_sum);
        let simplex_bound = pow_terms(spread_vars.saturating_add(1), spread_total).unwrap_or(cap);
        Some(box_bound.min(simplex_bound))
    }
}

/// Bounds on expanded numerator/denominator term counts, monomial supports, per-term byte size,
/// cleared coefficient bit widths, and common rational integer denominator.
#[derive(Clone)]
struct ExpansionBounds<'a> {
    num_terms: u64,
    den_terms: u64,
    /// Unnormalized term count handed back to an enclosing `Add` by Symbolica's `.expand()`
    /// (the final `Mul` pair product or raw `Pow` multinomial count).
    unfused_num_terms: u64,
    /// Largest intermediate term count materialized anywhere inside this subtree before fusion
    /// (for dense exponent-table and intermediate-coefficient storage checks).
    peak_intermediate_terms: u64,
    num_support: SupportBounds<'a>,
    den_support: SupportBounds<'a>,
    term_bytes: u64,
    num_bits: u64,
    den_bits: u64,
    rat_den: Integer,
    has_var: bool,
    has_multi_term_num: bool,
}

/// Representation semantics of the target Symbolica operation guarded by [`expansion_bounds`].
#[derive(Clone, Copy, PartialEq, Eq)]
enum ExpansionMode {
    /// `RationalPolynomial<MultiquadraticField, u32>`: rational fractions combine over common
    /// denominators, floats are rejected, and rational square roots live in the coefficient field.
    ExactConversion,
    /// Symbolica `.together()` / exact zero test: rational fractions combine over common
    /// denominators, floats are allowed, and numerical square roots are independent
    /// `PolyVariable::Power` polynomial variables (`poly.rs:2206`).
    Together,
    /// Symbolica `.expand()`: floats are allowed, negative powers stay distinct opaque reciprocal
    /// factors rather than combining over a common denominator, and numerical square roots are
    /// independent variables.
    Expand,
}

impl ExpansionMode {
    fn allow_float(self) -> bool {
        self != Self::ExactConversion
    }
}

/// Sum of per-variable byte sizes over all distinct variables (`Var` or `Fun`) occurring inside
/// negative integer powers of `view`, bounding the byte size of the common denominator without
/// double-counting shared denominators like `cw^(-2) * sw^(-2)` across thousands of additive terms.
/// Uses the memoized `fun_bytes` table populated by [`expansion_bounds`] so nested function calls
/// stay strictly linear in the AST size.
fn distinct_denominator_var_bytes<'a>(
    view: AtomView<'a>,
    mode: ExpansionMode,
    fun_bytes: &HashMap<AtomView<'a>, u64>,
) -> u64 {
    let mut seen = HashSet::new();
    let mut total = 0u64;
    let allow_float = mode.allow_float();
    fn walk<'a>(
        view: AtomView<'a>,
        in_denominator: bool,
        allow_float: bool,
        fun_bytes: &HashMap<AtomView<'a>, u64>,
        seen: &mut HashSet<AtomView<'a>>,
        total: &mut u64,
    ) {
        match view {
            AtomView::Num(_) => {}
            AtomView::Var(_) => {
                if in_denominator && seen.insert(view) {
                    let bytes = (view.get_data().len() as u64).max(8);
                    *total = total.saturating_add(bytes).min(MAX_EXPANDED_BYTES + 1);
                }
            }
            AtomView::Fun(_) => {
                if in_denominator && seen.insert(view) {
                    let leaf = (view.get_data().len() as u64).max(8);
                    let bytes = if allow_float {
                        fun_bytes.get(&view).copied().unwrap_or(leaf).max(leaf)
                    } else {
                        leaf
                    };
                    *total = total.saturating_add(bytes).min(MAX_EXPANDED_BYTES + 1);
                }
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let negative = matches!(
                    exponent,
                    AtomView::Num(exp)
                        if matches!(exp.get_coeff_view(), CoefficientView::Natural(e, 1, 0, _) if e < 0)
                );
                walk(
                    base,
                    in_denominator || negative,
                    allow_float,
                    fun_bytes,
                    seen,
                    total,
                );
            }
            AtomView::Mul(product) => {
                for factor in product.iter() {
                    walk(factor, in_denominator, allow_float, fun_bytes, seen, total);
                }
            }
            AtomView::Add(sum) => {
                for term in sum.iter() {
                    walk(term, in_denominator, allow_float, fun_bytes, seen, total);
                }
            }
        }
    }
    walk(view, false, allow_float, fun_bytes, &mut seen, &mut total);
    total
}

/// Recursively bounds expanded term counts and coefficient bit growth of `view` under `mode`,
/// checking materialized intermediate allocations (`Pow` multinomial enumeration, `Mul` un-fused
/// pair products with coefficient payloads, and `Add` pre-combination summand sums) before
/// capping the fused output by [`SupportBounds`]. Memoizes per-function expanded byte sizes into
/// `fun_bytes`.
fn expansion_bounds<'a>(
    view: AtomView<'a>,
    mode: ExpansionMode,
    fun_bytes: &mut HashMap<AtomView<'a>, u64>,
) -> Option<ExpansionBounds<'a>> {
    let allow_float = mode.allow_float();
    let leaf_bytes = (view.get_data().len() as u64).max(8);
    match view {
        AtomView::Num(number) => {
            let (num_bits, rat_den) = coeff_cleared_bits(number.get_coeff_view(), allow_float)?;
            Some(ExpansionBounds {
                num_terms: 1,
                den_terms: 1,
                unfused_num_terms: 1,
                peak_intermediate_terms: 1,
                num_support: SupportBounds::constant(),
                den_support: SupportBounds::constant(),
                term_bytes: leaf_bytes,
                num_bits,
                den_bits: 0,
                rat_den,
                has_var: false,
                has_multi_term_num: false,
            })
        }
        AtomView::Var(_) => Some(ExpansionBounds {
            num_terms: 1,
            den_terms: 1,
            unfused_num_terms: 1,
            peak_intermediate_terms: 1,
            num_support: SupportBounds::var(view),
            den_support: SupportBounds::constant(),
            term_bytes: leaf_bytes,
            num_bits: 0,
            den_bits: 0,
            rat_den: Integer::one(),
            has_var: true,
            has_multi_term_num: false,
        }),
        AtomView::Fun(function) => {
            let mut arg_bytes = 0u64;
            if allow_float {
                if is_non_opaque_function(function) {
                    return None;
                }
                for argument in function.iter() {
                    let mut arg = expansion_bounds(argument, mode, fun_bytes)?;
                    let arg_den_bytes = distinct_denominator_var_bytes(argument, mode, fun_bytes);
                    arg.term_bytes = arg
                        .term_bytes
                        .saturating_add(arg_den_bytes)
                        .min(MAX_EXPANDED_BYTES + 1);
                    let mut arg_num_terms = arg.num_terms;
                    let mut arg_den_terms = arg.den_terms;
                    if arg.den_terms > 1 {
                        let arg_vars = distinct_variable_count(argument) as u64;
                        let (cancel_num, cancel_den) = cancellation_term_bounds(
                            argument,
                            &arg,
                            arg_vars,
                            1,
                            arg.num_bits.max(arg.den_bits),
                            1,
                        )?;
                        arg_num_terms = arg_num_terms.max(cancel_num);
                        arg_den_terms = arg_den_terms.max(cancel_den);
                    }
                    let expanded = arg_num_terms
                        .saturating_mul(arg_den_terms)
                        .saturating_mul(arg.term_bytes);
                    arg_bytes = arg_bytes.saturating_add(expanded);
                    if arg_bytes > MAX_EXPANDED_BYTES {
                        return None;
                    }
                }
            }
            let term_bytes = leaf_bytes.max(arg_bytes);
            if allow_float {
                fun_bytes.insert(view, term_bytes);
            }
            Some(ExpansionBounds {
                num_terms: 1,
                den_terms: 1,
                unfused_num_terms: 1,
                peak_intermediate_terms: 1,
                num_support: SupportBounds::var(view),
                den_support: SupportBounds::constant(),
                term_bytes,
                num_bits: 0,
                den_bits: 0,
                rat_den: Integer::one(),
                has_var: true,
                has_multi_term_num: false,
            })
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let AtomView::Num(exponent_num) = exponent else {
                // Reject symbolic exponents for both conversion and `.expand()` fallbacks so an
                // exponent like `999999999 + (N+1)^2 - N^2 - 2*N` cannot simplify to a huge
                // integer during `.expand()`.
                return None;
            };
            match exponent_num.get_coeff_view() {
                CoefficientView::Natural(exp, 1, 0, _) => {
                    let magnitude = exp.unsigned_abs();
                    if magnitude == 0 {
                        return Some(ExpansionBounds {
                            num_terms: 1,
                            den_terms: 1,
                            unfused_num_terms: 1,
                            peak_intermediate_terms: 1,
                            num_support: SupportBounds::constant(),
                            den_support: SupportBounds::constant(),
                            term_bytes: 8,
                            num_bits: 0,
                            den_bits: 0,
                            rat_den: Integer::one(),
                            has_var: false,
                            has_multi_term_num: false,
                        });
                    }
                    let base_view = base;
                    let base = expansion_bounds(base_view, mode, fun_bytes)?;
                    let (base_num_terms, base_den_terms) = if mode != ExpansionMode::Expand
                        && base.num_terms > 1
                        && base.den_terms > 1
                    {
                        let base_vars = distinct_variable_count(base_view) as u64;
                        let (cancel_num, cancel_den) = cancellation_term_bounds(
                            base_view,
                            &base,
                            base_vars,
                            1,
                            base.num_bits.max(base.den_bits),
                            1,
                        )?;
                        (
                            base.num_terms.max(cancel_num),
                            base.den_terms.max(cancel_den),
                        )
                    } else {
                        (base.num_terms, base.den_terms)
                    };
                    // Always require raw multinomial expansion count and raw multinomial byte size
                    // to stay within budget before capping the fused output by `SupportBounds`,
                    // because Symbolica's `.expand()` enumerates all multinomial terms before
                    // normalizing (`expand.rs:291–362`). For negative powers in `.expand()`, any
                    // nested reciprocal terms inside `base` also expand under `magnitude`.
                    let (raw_num_terms, raw_den_terms) = if mode == ExpansionMode::Expand && exp < 0
                    {
                        let base_total = base.num_terms.checked_mul(base.den_terms)?;
                        (1, pow_terms(base_total, magnitude)?)
                    } else {
                        (
                            pow_terms(base.num_terms, magnitude)?,
                            pow_terms(base.den_terms, magnitude)?,
                        )
                    };
                    let num_support = base.num_support.pow(magnitude)?;
                    let den_support = base.den_support.pow(magnitude)?;
                    let mut num_terms = match num_support.cap() {
                        Some(cap) => raw_num_terms.min(cap),
                        None => raw_num_terms,
                    };
                    let mut den_terms = if mode == ExpansionMode::Expand {
                        raw_den_terms
                    } else {
                        match den_support.cap() {
                            Some(cap) => raw_den_terms.min(cap),
                            None => raw_den_terms,
                        }
                    };
                    let term_bytes = base
                        .term_bytes
                        .saturating_mul(magnitude.min(base_num_terms.max(base_den_terms)))
                        .min(MAX_EXPANDED_BYTES + 1);
                    let num_bits = base
                        .num_bits
                        .checked_add(log2_ceil(base_num_terms))?
                        .checked_mul(magnitude)?;
                    let base_den_total = base.den_bits.checked_add(integer_bits(&base.rat_den))?;
                    let den_bits = base_den_total
                        .checked_add(log2_ceil(base_den_terms))?
                        .checked_mul(magnitude)?;
                    if num_bits > MAX_COEFF_BITS || den_bits > MAX_COEFF_BITS {
                        return None;
                    }
                    let raw_coeff_bytes = num_bits.max(den_bits).div_ceil(8).saturating_mul(2);
                    let raw_term_bytes = term_bytes
                        .saturating_add(raw_coeff_bytes)
                        .min(MAX_EXPANDED_BYTES + 1);
                    let raw_byte_count = if mode == ExpansionMode::Expand {
                        raw_num_terms.saturating_mul(raw_den_terms)
                    } else {
                        raw_num_terms.max(raw_den_terms)
                    };
                    if raw_byte_count.saturating_mul(raw_term_bytes) > MAX_EXPANDED_BYTES {
                        return None;
                    }
                    let pow_peak = if mode == ExpansionMode::Expand {
                        raw_num_terms.max(raw_den_terms)
                    } else {
                        // Mirror `RationalPolynomial::pow` (`rational_polynomial.rs:557–582`),
                        // starting from post-cancellation base bounds (`base_num_terms`,
                        // `base_den_terms`), since Symbolica reduces `base` before exponentiating.
                        let step_mul = |a_num: u64,
                                        a_den: u64,
                                        b_num: u64,
                                        b_den: u64,
                                        exp_k: u64|
                         -> Option<(u64, u64)> {
                            let mut n = a_num.saturating_mul(b_num);
                            if let Some(multinomial) = pow_terms(base_num_terms, exp_k) {
                                n = n.min(multinomial);
                            }
                            if let Some(cap) = base.num_support.pow(exp_k)?.cap() {
                                n = n.min(cap);
                            }
                            let mut d = a_den.saturating_mul(b_den);
                            if let Some(multinomial) = pow_terms(base_den_terms, exp_k) {
                                d = d.min(multinomial);
                            }
                            if let Some(cap) = base.den_support.pow(exp_k)?.cap() {
                                d = d.min(cap);
                            }
                            (n <= MAX_EXPANDED_TERMS && d <= MAX_EXPANDED_TERMS).then_some((n, d))
                        };
                        let base_live = base_num_terms.saturating_add(base_den_terms);
                        let mut res_exp = 0u64;
                        let mut res_num = 1u64;
                        let mut res_den = 1u64;
                        let mut cur_exp = 1u64;
                        let mut cur_num = base_num_terms;
                        let mut cur_den = base_den_terms;
                        let mut remaining = magnitude;
                        let mut loop_peak = base_live.saturating_mul(2);
                        while remaining > 0 {
                            if remaining & 1 == 1 {
                                let next_res_exp = res_exp.checked_add(cur_exp)?;
                                let (next_res_num, next_res_den) =
                                    step_mul(res_num, res_den, cur_num, cur_den, next_res_exp)?;
                                let res_live = res_num.saturating_add(res_den);
                                let cur_live = cur_num.saturating_add(cur_den);
                                let next_res_live = next_res_num.saturating_add(next_res_den);
                                loop_peak = loop_peak.max(
                                    base_live
                                        .saturating_add(res_live)
                                        .saturating_add(cur_live)
                                        .saturating_add(next_res_live),
                                );
                                res_exp = next_res_exp;
                                res_num = next_res_num;
                                res_den = next_res_den;
                            }
                            remaining >>= 1;
                            if remaining > 0 {
                                let next_cur_exp = cur_exp.checked_mul(2)?;
                                let (next_cur_num, next_cur_den) =
                                    step_mul(cur_num, cur_den, cur_num, cur_den, next_cur_exp)?;
                                let res_live = res_num.saturating_add(res_den);
                                let cur_live = cur_num.saturating_add(cur_den);
                                let next_cur_live = next_cur_num.saturating_add(next_cur_den);
                                loop_peak = loop_peak.max(
                                    base_live
                                        .saturating_add(res_live)
                                        .saturating_add(cur_live)
                                        .saturating_add(next_cur_live),
                                );
                                cur_exp = next_cur_exp;
                                cur_num = next_cur_num;
                                cur_den = next_cur_den;
                            }
                        }
                        num_terms = num_terms.max(res_num);
                        den_terms = den_terms.max(res_den);
                        loop_peak.max(raw_num_terms.saturating_add(raw_den_terms))
                    };
                    let peak_intermediate_terms = base
                        .peak_intermediate_terms
                        .max(raw_num_terms)
                        .max(raw_den_terms)
                        .max(pow_peak);
                    Some(if exp < 0 {
                        // In `.expand()`, negative powers stay 1 opaque reciprocal factor carrying
                        // `raw_den_terms` expanded denominator terms rather than combining over a
                        // common denominator, so products like `prod_{k=1}^{24} (1 + 1/(x+k))`
                        // distribute across `2^24` subsets and nested reciprocals like
                        // `(1 + (1 + (1+y)^(-100))^(-1))^5` preserve inner denominator growth.
                        if mode == ExpansionMode::Expand {
                            ExpansionBounds {
                                num_terms: 1,
                                den_terms: raw_den_terms,
                                unfused_num_terms: 1,
                                peak_intermediate_terms,
                                num_support: SupportBounds::var(view),
                                den_support: SupportBounds::constant(),
                                term_bytes,
                                num_bits: den_bits,
                                den_bits: num_bits,
                                rat_den: Integer::one(),
                                has_var: base.has_var,
                                has_multi_term_num: false,
                            }
                        } else {
                            ExpansionBounds {
                                num_terms: den_terms,
                                den_terms: num_terms,
                                unfused_num_terms: raw_den_terms,
                                peak_intermediate_terms,
                                num_support: den_support,
                                den_support: num_support,
                                term_bytes,
                                num_bits: den_bits,
                                den_bits: num_bits,
                                rat_den: Integer::one(),
                                has_var: base.has_var,
                                has_multi_term_num: base.has_var && den_terms > 1,
                            }
                        }
                    } else {
                        let (rat_den, poly_den_bits) =
                            if base.den_bits == 0 && base.rat_den.is_one() {
                                (Integer::one(), 0)
                            } else if base.den_bits == 0 && magnitude == 1 {
                                (base.rat_den, 0)
                            } else {
                                (Integer::one(), den_bits)
                            };
                        ExpansionBounds {
                            num_terms,
                            den_terms,
                            unfused_num_terms: raw_num_terms,
                            peak_intermediate_terms,
                            num_support,
                            den_support,
                            term_bytes,
                            num_bits,
                            den_bits: poly_den_bits,
                            rat_den,
                            has_var: base.has_var,
                            has_multi_term_num: base.has_multi_term_num
                                || (base.has_var && num_terms > 1),
                        }
                    })
                }
                CoefficientView::Natural(exp, 2, 0, _) => {
                    let AtomView::Num(base_num) = base else {
                        return None;
                    };
                    // Rationalizing `(p/q)^(±(2k+1)/2)` puts `q^(k+1)` (or `p^(k+1)` when
                    // `exp < 0`) in the rational denominator (e.g. `sqrt(1/257) -> sqrt(257)/257`).
                    let (base_num_int, base_den_int) =
                        positive_rational_parts(base_num.get_coeff_view())?;
                    let steps = exp.unsigned_abs().div_ceil(2);
                    let den_base = if exp < 0 {
                        &base_num_int
                    } else {
                        &base_den_int
                    };
                    let den_base_bits = integer_bits(den_base);
                    if den_base_bits.checked_mul(steps)? > MAX_COEFF_BITS {
                        return None;
                    }
                    let rat_den = if den_base.is_one() || steps == 0 {
                        Integer::one()
                    } else {
                        den_base.pow(steps)
                    };
                    let base_bits = integer_bits(&base_num_int)
                        .saturating_add(integer_bits(&base_den_int))
                        .max(1);
                    let num_bits = base_bits.checked_mul(steps)?;
                    if num_bits > MAX_COEFF_BITS || integer_bits(&rat_den) > MAX_COEFF_BITS {
                        return None;
                    }
                    // In `MultiquadraticField` (`ExactConversion`), square roots live in the
                    // coefficient field; in `.together()` and `.expand()`, Symbolica represents
                    // each radical as an independent `PolyVariable::Power` variable (`poly.rs:2206`).
                    let num_support = if mode == ExpansionMode::ExactConversion {
                        SupportBounds::constant()
                    } else {
                        SupportBounds::var(view)
                    };
                    Some(ExpansionBounds {
                        num_terms: 1,
                        den_terms: 1,
                        unfused_num_terms: 1,
                        peak_intermediate_terms: 1,
                        num_support,
                        den_support: SupportBounds::constant(),
                        term_bytes: leaf_bytes,
                        num_bits,
                        den_bits: 0,
                        rat_den,
                        has_var: false,
                        has_multi_term_num: false,
                    })
                }
                _ => None,
            }
        }
        AtomView::Mul(product) => {
            let mut total = ExpansionBounds {
                num_terms: 1,
                den_terms: 1,
                unfused_num_terms: 1,
                peak_intermediate_terms: 1,
                num_support: SupportBounds::constant(),
                den_support: SupportBounds::constant(),
                term_bytes: 0,
                num_bits: 0,
                den_bits: 0,
                rat_den: Integer::one(),
                has_var: false,
                has_multi_term_num: false,
            };
            let mut expand_sum_terms = 1u64;
            for (factor_index, factor_view) in product.iter().enumerate() {
                let factor = expansion_bounds(factor_view, mode, fun_bytes)?;
                let (factor_num_terms, factor_den_terms) = if mode != ExpansionMode::Expand
                    && factor.num_terms > 1
                    && factor.den_terms > 1
                {
                    let factor_vars = distinct_variable_count(factor_view) as u64;
                    let (cancel_num, cancel_den) = cancellation_term_bounds(
                        factor_view,
                        &factor,
                        factor_vars,
                        1,
                        factor.num_bits.max(factor.den_bits),
                        1,
                    )?;
                    (
                        factor.num_terms.max(cancel_num),
                        factor.den_terms.max(cancel_den),
                    )
                } else {
                    (factor.num_terms, factor.den_terms)
                };
                // Check the un-fused intermediate pair product (including intermediate coefficient
                // payload bytes) before Symbolica normalizes / combines like monomials, then cap
                // the fused result by the polynomial support. In `.expand()`, factor 0 starts
                // unnormalized, subsequent factors with `unfused_num_terms > 1` normalize `sum`
                // before the next factor, and the final product step is left unnormalized for any
                // enclosing `Add` (`expand.rs:411–455`).
                let pair_num = if mode == ExpansionMode::Expand {
                    if factor_index == 0 {
                        factor.unfused_num_terms
                    } else {
                        expand_sum_terms.checked_mul(factor.unfused_num_terms)?
                    }
                } else {
                    total.num_terms.checked_mul(factor_num_terms)?
                };
                let pair_den = total.den_terms.checked_mul(factor_den_terms)?;
                let next_num_bits = total.num_bits.checked_add(factor.num_bits)?;
                let next_den_bits = total.den_bits.checked_add(factor.den_bits)?;
                let next_term_bytes = total
                    .term_bytes
                    .saturating_add(factor.term_bytes)
                    .min(MAX_EXPANDED_BYTES + 1);
                let intermediate_coeff_bytes = next_num_bits
                    .max(next_den_bits)
                    .div_ceil(8)
                    .saturating_mul(2);
                let intermediate_bytes = next_term_bytes
                    .max(8)
                    .saturating_add(intermediate_coeff_bytes)
                    .min(MAX_EXPANDED_BYTES + 1);
                if pair_num > MAX_EXPANDED_TERMS
                    || pair_den > MAX_EXPANDED_TERMS
                    || next_num_bits > MAX_COEFF_BITS
                    || next_den_bits > MAX_COEFF_BITS
                {
                    return None;
                }
                if allow_float
                    && pair_num
                        .saturating_mul(pair_den)
                        .saturating_mul(intermediate_bytes)
                        > MAX_EXPANDED_BYTES
                {
                    return None;
                }
                let live_mul_terms = total.num_terms.saturating_add(total.den_terms);
                let factor_live_terms = factor_num_terms.saturating_add(factor_den_terms);
                let step_peak = live_mul_terms
                    .saturating_add(factor_live_terms)
                    .saturating_add(pair_num.saturating_add(pair_den));
                total.peak_intermediate_terms = total
                    .peak_intermediate_terms
                    .max(live_mul_terms.saturating_add(factor.peak_intermediate_terms))
                    .max(step_peak);
                total.unfused_num_terms = pair_num;
                total.num_support = total.num_support.mul(&factor.num_support)?;
                total.den_support = total.den_support.mul(&factor.den_support)?;
                total.num_terms = match total.num_support.cap() {
                    Some(cap) => pair_num.min(cap),
                    None => pair_num,
                };
                expand_sum_terms = if factor_index > 0 && factor.unfused_num_terms > 1 {
                    total.num_terms
                } else {
                    pair_num
                };
                total.den_terms = if mode == ExpansionMode::Expand {
                    pair_den
                } else {
                    match total.den_support.cap() {
                        Some(cap) => pair_den.min(cap),
                        None => pair_den,
                    }
                };
                total.term_bytes = next_term_bytes;
                total.num_bits = next_num_bits;
                total.den_bits = next_den_bits;
                if !factor.rat_den.is_one() {
                    if integer_bits(&total.rat_den).saturating_add(integer_bits(&factor.rat_den))
                        > MAX_COEFF_BITS
                    {
                        return None;
                    }
                    total.rat_den = &total.rat_den * &factor.rat_den;
                }
                total.has_var |= factor.has_var;
                total.has_multi_term_num |= factor.has_multi_term_num;
                if total.num_terms > MAX_EXPANDED_TERMS
                    || total.den_terms > MAX_EXPANDED_TERMS
                    || integer_bits(&total.rat_den) > MAX_COEFF_BITS
                {
                    return None;
                }
            }
            if mode != ExpansionMode::Expand && total.num_terms > 1 && total.den_terms > 1 {
                let mul_vars = distinct_variable_count(view) as u64;
                let (cancel_num, cancel_den) = cancellation_term_bounds(
                    view,
                    &total,
                    mul_vars,
                    1,
                    total.num_bits.max(total.den_bits),
                    1,
                )?;
                // `RationalPolynomial::mul` (`rational_polynomial.rs:1316–1322`) allocates owned
                // cofactors from `gcd_with_cofactors_cow` and keeps them live while constructing
                // `num1 * num2` and `den1 * den2`.
                let cancel_peak = total
                    .num_terms
                    .saturating_add(total.den_terms)
                    .saturating_add(cancel_num.saturating_add(cancel_den).saturating_mul(2));
                total.peak_intermediate_terms = total.peak_intermediate_terms.max(cancel_peak);
            }
            total.term_bytes = total.term_bytes.max(8);
            Some(total)
        }
        AtomView::Add(sum) => {
            let term_views = sum.iter().collect::<Vec<_>>();
            let mut terms = term_views
                .iter()
                .map(|&term| expansion_bounds(term, mode, fun_bytes))
                .collect::<Option<Vec<_>>>()?;
            if mode != ExpansionMode::Expand {
                for (&term_view, term) in term_views.iter().zip(&mut terms) {
                    if term.num_terms > 1 && term.den_terms > 1 {
                        let term_vars = distinct_variable_count(term_view) as u64;
                        let (cancel_num, cancel_den) = cancellation_term_bounds(
                            term_view,
                            term,
                            term_vars,
                            1,
                            term.num_bits.max(term.den_bits),
                            1,
                        )?;
                        term.num_terms = term.num_terms.max(cancel_num);
                        term.den_terms = term.den_terms.max(cancel_den);
                        term.peak_intermediate_terms = term.peak_intermediate_terms.max(
                            term.num_terms
                                .saturating_add(term.den_terms)
                                .saturating_mul(2),
                        );
                    }
                }
            }
            let mut den_terms = 1u64;
            let mut den_was_capped = false;
            let mut common_den_support = SupportBounds::constant();
            let mut den_bits = 0u64;
            let mut common_rat_den = Integer::one();
            let mut term_bytes = 8u64;
            let mut has_var = false;
            let mut has_multi_term_num = false;
            let mut peak_intermediate_terms = 1u64;
            let mut retained_summand_terms = 0u64;
            for term in &terms {
                // Symbolica retains previously converted summands while converting each
                // subsequent summand (`poly.rs:2075–2082`), so their lifetimes overlap.
                peak_intermediate_terms = peak_intermediate_terms
                    .max(retained_summand_terms.saturating_add(term.peak_intermediate_terms));
                retained_summand_terms = retained_summand_terms
                    .saturating_add(term.num_terms.saturating_add(term.den_terms));
                if mode == ExpansionMode::Expand {
                    // `.expand()` does not combine additive terms over a common denominator.
                    den_terms = den_terms.max(term.den_terms);
                    den_bits = den_bits.max(term.den_bits);
                } else {
                    let pair_den = den_terms.checked_mul(term.den_terms)?;
                    if pair_den > MAX_EXPANDED_TERMS {
                        return None;
                    }
                    peak_intermediate_terms = peak_intermediate_terms.max(pair_den);
                    common_den_support = common_den_support.mul(&term.den_support)?;
                    den_terms = match common_den_support.cap() {
                        Some(cap) if cap < pair_den => {
                            den_was_capped = true;
                            cap
                        }
                        _ => pair_den,
                    };
                    den_bits = den_bits.checked_add(term.den_bits)?;
                }
                term_bytes = term_bytes.max(term.term_bytes);
                if !term.rat_den.is_one() && term.rat_den != common_rat_den {
                    common_rat_den = common_rat_den.lcm(&term.rat_den);
                    if integer_bits(&common_rat_den) > MAX_COEFF_BITS {
                        return None;
                    }
                }
                has_var |= term.has_var;
                has_multi_term_num |= term.has_multi_term_num;
                if den_terms > MAX_EXPANDED_TERMS || den_bits > MAX_COEFF_BITS {
                    return None;
                }
            }
            let common_rat_bits = integer_bits(&common_rat_den);
            // Symbolica retains all expanded summands before combining like terms (`poly.rs:2072`,
            // `poly.rs:2284`, `expand.rs:471`), and `.expand()` appends each child's final unfused
            // product (with its expanded reciprocal copies) directly (`expand.rs:445–486`), so
            // bound the uncapped sum `raw_num_terms` (and `raw_expand_copies` in `Expand` mode)
            // first and only apply `SupportBounds::cap` to the fused output.
            let mut raw_num_terms = 0u64;
            let mut raw_expand_copies = 0u64;
            let mut num_support: Option<SupportBounds<'a>> = None;
            let mut num_bits = 0u64;
            for term in &terms {
                let (scaled_support, scaled) = if mode == ExpansionMode::Expand {
                    let term_copies = term.unfused_num_terms.checked_mul(term.den_terms)?;
                    raw_expand_copies = raw_expand_copies.checked_add(term_copies)?;
                    if raw_expand_copies > MAX_EXPANDED_TERMS {
                        return None;
                    }
                    (term.num_support.clone(), term.unfused_num_terms)
                } else {
                    let scaled_support = term
                        .num_support
                        .mul_quotient(&common_den_support, &term.den_support)?;
                    let other_den_terms = if den_was_capped {
                        den_terms
                    } else {
                        den_terms / term.den_terms.max(1)
                    };
                    let scaled = term.num_terms.checked_mul(other_den_terms)?;
                    let scaled = match scaled_support.cap() {
                        Some(cap) => scaled.min(cap),
                        None => scaled,
                    };
                    (scaled_support, scaled)
                };
                num_support = Some(match num_support {
                    Some(prev) => prev.add(&scaled_support),
                    None => scaled_support,
                });
                raw_num_terms = raw_num_terms.checked_add(scaled)?;
                let rat_scale = common_rat_bits.saturating_sub(integer_bits(&term.rat_den));
                let scaled_bits = term
                    .num_bits
                    .checked_add(den_bits - term.den_bits)?
                    .checked_add(rat_scale)?;
                num_bits = num_bits.max(scaled_bits);
                if raw_num_terms > MAX_EXPANDED_TERMS {
                    return None;
                }
            }
            let num_bits = num_bits.checked_add(log2_ceil(terms.len() as u64))?;
            if num_bits > MAX_COEFF_BITS {
                return None;
            }
            let intermediate_bytes = term_bytes
                .saturating_add(num_bits.max(den_bits).div_ceil(8).saturating_mul(2))
                .min(MAX_EXPANDED_BYTES + 1);
            let intermediate_count = if mode == ExpansionMode::Expand {
                raw_expand_copies
            } else {
                raw_num_terms
            };
            if intermediate_count.saturating_mul(intermediate_bytes) > MAX_EXPANDED_BYTES {
                return None;
            }
            // Final addition borrows the retained input summands while allocating the combined
            // output (`rational_polynomial.rs:1171`, `polynomial.rs:2123`). When summands have
            // non-trivial denominators, unequal-denominator addition (`rational_polynomial.rs:1125`,
            // `polynomial.rs:2019`) also allocates both scaled numerators (`num1`, `num2`) while
            // holding the inputs and building `num1 + num2`.
            let has_nontrivial_den = !common_den_support.is_constant() || den_terms > 1;
            let add_output_peak = if mode != ExpansionMode::Expand && has_nontrivial_den {
                retained_summand_terms
                    .max(raw_num_terms)
                    .saturating_add(raw_num_terms.saturating_mul(2))
                    .saturating_add(den_terms)
            } else {
                retained_summand_terms
                    .saturating_add(raw_num_terms)
                    .saturating_add(den_terms)
            };
            peak_intermediate_terms = peak_intermediate_terms.max(add_output_peak);
            let num_support = num_support.unwrap_or_else(SupportBounds::constant);
            let num_terms = match num_support.cap() {
                Some(cap) => raw_num_terms.min(cap),
                None => raw_num_terms,
            };
            let mut result = ExpansionBounds {
                num_terms,
                den_terms,
                unfused_num_terms: raw_num_terms,
                peak_intermediate_terms,
                num_support,
                den_support: common_den_support,
                term_bytes,
                num_bits,
                den_bits,
                rat_den: common_rat_den,
                has_var,
                has_multi_term_num: has_multi_term_num || (has_var && terms.len() > 1),
            };
            // Symbolica groups summands sharing an identical multi-term denominator and cancels
            // each group independently before summing across groups (`rational_polynomial.rs:1198`),
            // so `multi_den_summands / 2` independent denominator groups can coexist in memory.
            if mode != ExpansionMode::Expand {
                let multi_den_summands =
                    terms.iter().filter(|term| term.den_terms > 1).count() as u64;
                let group_count = multi_den_summands / 2;
                if group_count > 0 && result.num_terms > 1 && result.den_terms > 1 {
                    let add_vars = distinct_variable_count(view) as u64;
                    let (cancel_num, cancel_den) = cancellation_term_bounds(
                        view,
                        &result,
                        add_vars,
                        1,
                        num_bits.max(den_bits),
                        1,
                    )?;
                    // When `terms.len() > 2`, distinct denominator groups can remain after
                    // per-denominator cancellation, so pairwise `&a + &b`
                    // (`rational_polynomial.rs:1225`, `1125–1127`) retains both the singleton
                    // summands (`add_output_peak`: inputs, scaled copies, output, and denominator)
                    // and each cancelled group with its scaled copy and addition output (3x); a
                    // pure two-term equal-denominator cancellation reduces in place (2x).
                    let (base_terms, group_factor) = if terms.len() > 2 {
                        (add_output_peak, 3)
                    } else {
                        (raw_num_terms, 2)
                    };
                    let combined_terms = base_terms.saturating_add(
                        group_count.saturating_mul(
                            cancel_num
                                .saturating_add(cancel_den)
                                .saturating_mul(group_factor),
                        ),
                    );
                    if combined_terms > MAX_EXPANDED_TERMS
                        || combined_terms.saturating_mul(intermediate_bytes) > MAX_EXPANDED_BYTES
                    {
                        return None;
                    }
                    result.peak_intermediate_terms =
                        result.peak_intermediate_terms.max(combined_terms);
                }
            }
            Some(result)
        }
    }
}

/// Whether converting `view` stays within [`MAX_DEGREE`], [`MAX_EXPANDED_TERMS`],
/// [`MAX_EXPONENT_ENTRIES`], and [`MAX_COEFF_BITS`], including monic-normalization and
/// multiquadratic-inversion coefficient growth and dense quotients produced by cancelling a
/// multi-term denominator.
fn conversion_fits(
    view: AtomView<'_>,
    radicands: usize,
    has_imag: bool,
    mask_words: u64,
    total_vars: u64,
) -> bool {
    let Some((num_degree, den_degree)) = degree_bounds(view) else {
        return false;
    };
    if num_degree.max(den_degree) > u64::from(MAX_DEGREE) {
        return false;
    }
    let mut fun_bytes = HashMap::new();
    let Some(mut bounds) = expansion_bounds(view, ExpansionMode::ExactConversion, &mut fun_bytes)
    else {
        return false;
    };
    let den_var_bytes =
        distinct_denominator_var_bytes(view, ExpansionMode::ExactConversion, &fun_bytes);
    bounds.term_bytes = bounds
        .term_bytes
        .saturating_add(den_var_bytes)
        .min(MAX_EXPANDED_BYTES + 1);
    let field_rank = (radicands + usize::from(has_imag)) as u32;
    let Some(post_bits) = coeff_bits_fit(&bounds, field_rank) else {
        return false;
    };
    let field_degree = 1u64 << field_rank;
    let peak_terms = bounds.num_terms.max(bounds.den_terms);
    let coeff_bytes = multiquadratic_coeff_bytes(field_degree, post_bits, mask_words);
    let pre_coeff_bytes = multiquadratic_coeff_bytes(
        field_degree,
        bounds.num_bits.max(bounds.den_bits),
        mask_words,
    );
    let term_bytes = bounds
        .term_bytes
        .saturating_add(coeff_bytes)
        .min(MAX_EXPANDED_BYTES + 1);
    let pre_term_bytes = bounds
        .term_bytes
        .saturating_add(pre_coeff_bytes)
        .min(MAX_EXPANDED_BYTES + 1);
    if bounds.peak_intermediate_terms.saturating_mul(total_vars) > MAX_EXPONENT_ENTRIES
        || peak_terms.saturating_mul(term_bytes) > MAX_EXPANDED_BYTES
        || bounds
            .peak_intermediate_terms
            .saturating_mul(pre_term_bytes)
            > MAX_EXPANDED_BYTES
    {
        return false;
    }
    bounds.den_terms <= 1
        || cancellation_fits(
            view,
            &bounds,
            total_vars,
            field_degree,
            post_bits,
            mask_words,
        )
}

/// Sparse per-variable and total degree bounds in denominator variables for [`cancellation_fits`],
/// storing only active variables so memory stays linear in the expression size.
struct VarDegreeBounds {
    num_partial: HashMap<usize, u64>,
    den_partial: HashMap<usize, u64>,
    num_total: u64,
    den_total: u64,
    has_outer: bool,
}

/// Whether cancelling multi-term denominators in `view` keeps dense quotient supports within
/// [`MAX_EXPANDED_TERMS`], [`MAX_EXPANDED_BYTES`], [`MAX_COEFF_BITS`], and
/// [`MAX_EXPONENT_ENTRIES`].
fn cancellation_fits(
    view: AtomView<'_>,
    bounds: &ExpansionBounds,
    total_vars: u64,
    field_degree: u64,
    post_bits: u64,
    mask_words: u64,
) -> bool {
    cancellation_term_bounds(
        view,
        bounds,
        total_vars,
        field_degree,
        post_bits,
        mask_words,
    )
    .is_some()
}

/// Post-cancellation numerator and denominator term bounds for `view`, checking both the
/// partial-degree box and total-degree simplex in variables appearing inside denominators against
/// [`MAX_EXPANDED_TERMS`], [`MAX_EXPANDED_BYTES`], [`MAX_COEFF_BITS`], and
/// [`MAX_EXPONENT_ENTRIES`]. Dense cancellation can increase quotient coefficient bit widths by
/// up to `(divisor_terms - 1) * ceil(log2(quotient_terms))` (since a `t`-term polynomial has no
/// nonzero root of multiplicity `>= t`), which is charged before checking [`MAX_COEFF_BITS`] and
/// [`MAX_EXPANDED_BYTES`]. Any function call sharing `(head, nargs)` with a denominator function
/// call receives its own column (which mathematically upper-bounds all possible argument
/// equivalences after recursive normalization, since merging two variables can only shrink both
/// the partial-degree box and the total-degree simplex), and conjugation (`conj` /
/// `spenso::conj`) recurses into its argument so double conjugation or real conjugation cannot
/// conceal denominator variables.
fn cancellation_term_bounds(
    view: AtomView<'_>,
    bounds: &ExpansionBounds,
    total_vars: u64,
    field_degree: u64,
    post_bits: u64,
    mask_words: u64,
) -> Option<(u64, u64)> {
    // A GCD with a monomial numerator or denominator is itself a monomial, and dividing by a
    // monomial never introduces new terms.
    if bounds.num_terms <= 1 || bounds.den_terms <= 1 {
        return Some((bounds.num_terms, bounds.den_terms));
    }
    let mut den_vars = HashMap::new();
    let mut den_fun_heads = HashSet::new();
    collect_denominator_vars(view, false, &mut den_vars, &mut den_fun_heads);
    if !den_fun_heads.is_empty() {
        collect_matching_function_vars(view, &den_fun_heads, &mut den_vars);
    }
    if den_vars.is_empty() {
        return Some((bounds.num_terms, bounds.den_terms));
    }
    let degrees = var_degree_bounds(view, &den_vars)?;
    let base_term_bytes = bounds
        .term_bytes
        .saturating_add(multiquadratic_coeff_bytes(
            field_degree,
            post_bits,
            mask_words,
        ))
        .min(MAX_EXPANDED_BYTES + 1);
    let num_terms = support_term_bound(
        &degrees.num_partial,
        degrees.num_total,
        degrees.has_outer,
        bounds.num_terms,
        total_vars,
        base_term_bytes,
    )?;
    let den_terms = support_term_bound(
        &degrees.den_partial,
        degrees.den_total,
        degrees.has_outer,
        bounds.den_terms,
        total_vars,
        base_term_bytes,
    )?;
    let inv_factor = field_degree.saturating_add(1);
    let gcd_mult = bounds
        .den_terms
        .saturating_sub(1)
        .min(degrees.den_total)
        .min(bounds.num_terms.saturating_sub(1))
        .min(degrees.num_total);
    let num_cancel_bits = if num_terms > 1 {
        gcd_mult.saturating_mul(log2_ceil(num_terms))
    } else {
        0
    };
    let den_cancel_bits = if den_terms > 1 {
        gcd_mult.saturating_mul(log2_ceil(den_terms))
    } else {
        0
    };
    let post_num_bits = post_bits.saturating_add(num_cancel_bits.saturating_mul(inv_factor));
    let post_den_bits = post_bits.saturating_add(den_cancel_bits.saturating_mul(inv_factor));
    if post_num_bits > MAX_COEFF_BITS || post_den_bits > MAX_COEFF_BITS {
        return None;
    }
    let num_term_bytes = bounds
        .term_bytes
        .saturating_add(multiquadratic_coeff_bytes(
            field_degree,
            post_num_bits,
            mask_words,
        ))
        .min(MAX_EXPANDED_BYTES + 1);
    let den_term_bytes = bounds
        .term_bytes
        .saturating_add(multiquadratic_coeff_bytes(
            field_degree,
            post_den_bits,
            mask_words,
        ))
        .min(MAX_EXPANDED_BYTES + 1);
    if num_terms.saturating_mul(num_term_bytes) > MAX_EXPANDED_BYTES
        || den_terms.saturating_mul(den_term_bytes) > MAX_EXPANDED_BYTES
    {
        return None;
    }
    Some((num_terms, den_terms))
}

/// Collects every variable (`Var` or `Fun`) occurring inside a negative-exponent power of `view`,
/// together with the `(head, nargs)` signatures of any functions occurring there. Recurses into
/// conjugation arguments so double conjugation or conjugation of real symbols cannot hide
/// denominator variables.
fn collect_denominator_vars<'a>(
    view: AtomView<'a>,
    in_denominator: bool,
    out: &mut HashMap<AtomView<'a>, usize>,
    fun_heads: &mut HashSet<(Symbol, usize)>,
) {
    match view {
        AtomView::Num(_) => {}
        AtomView::Var(_) => {
            if in_denominator {
                let next = out.len();
                out.entry(view).or_insert(next);
            }
        }
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            if in_denominator {
                let next = out.len();
                out.entry(view).or_insert(next);
                fun_heads.insert((symbol, function.get_nargs()));
            }
            if symbol == Symbol::CONJ || symbol == INBUILTS.conj {
                for argument in function.iter() {
                    collect_denominator_vars(argument, in_denominator, out, fun_heads);
                }
            }
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            if let AtomView::Num(exponent) = exponent
                && let CoefficientView::Natural(exp, 1, 0, _) = exponent.get_coeff_view()
            {
                collect_denominator_vars(base, in_denominator || exp < 0, out, fun_heads);
            }
        }
        AtomView::Mul(product) => {
            for factor in product.iter() {
                collect_denominator_vars(factor, in_denominator, out, fun_heads);
            }
        }
        AtomView::Add(sum) => {
            for term in sum.iter() {
                collect_denominator_vars(term, in_denominator, out, fun_heads);
            }
        }
    }
}

/// Registers every function call in `view` whose `(head, nargs)` matches `fun_heads` as its own
/// column in `out`.
fn collect_matching_function_vars<'a>(
    view: AtomView<'a>,
    fun_heads: &HashSet<(Symbol, usize)>,
    out: &mut HashMap<AtomView<'a>, usize>,
) {
    match view {
        AtomView::Num(_) | AtomView::Var(_) => {}
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            if fun_heads.contains(&(symbol, function.get_nargs())) {
                let next = out.len();
                out.entry(view).or_insert(next);
            }
            if symbol == Symbol::CONJ || symbol == INBUILTS.conj {
                for argument in function.iter() {
                    collect_matching_function_vars(argument, fun_heads, out);
                }
            }
        }
        AtomView::Pow(power) => {
            let (base, _) = power.get_base_exp();
            collect_matching_function_vars(base, fun_heads, out);
        }
        AtomView::Mul(product) => {
            for factor in product.iter() {
                collect_matching_function_vars(factor, fun_heads, out);
            }
        }
        AtomView::Add(sum) => {
            for term in sum.iter() {
                collect_matching_function_vars(term, fun_heads, out);
            }
        }
    }
}

/// Recursively bounds numerator/denominator partial and total degrees in `den_vars` using sparse
/// maps and incremental accumulation so time and memory stay linear in the AST size.
fn var_degree_bounds(
    view: AtomView<'_>,
    den_vars: &HashMap<AtomView<'_>, usize>,
) -> Option<VarDegreeBounds> {
    let zero = || VarDegreeBounds {
        num_partial: HashMap::new(),
        den_partial: HashMap::new(),
        num_total: 0,
        den_total: 0,
        has_outer: false,
    };
    match view {
        AtomView::Num(_) => Some(zero()),
        AtomView::Var(_) => {
            let mut result = zero();
            if let Some(&index) = den_vars.get(&view) {
                result.num_partial.insert(index, 1);
                result.num_total = 1;
            } else {
                result.has_outer = true;
            }
            Some(result)
        }
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            let mut result = if (symbol == Symbol::CONJ || symbol == INBUILTS.conj)
                && function.get_nargs() == 1
            {
                var_degree_bounds(function.iter().next().expect("unary conj"), den_vars)?
            } else {
                zero()
            };
            if let Some(&index) = den_vars.get(&view) {
                let entry = result.num_partial.entry(index).or_insert(0);
                *entry = entry.checked_add(1)?;
                result.num_total = result.num_total.checked_add(1)?;
            } else {
                result.has_outer = true;
            }
            Some(result)
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let AtomView::Num(exponent) = exponent else {
                return None;
            };
            let exp = match exponent.get_coeff_view() {
                CoefficientView::Natural(exp, 1, 0, _) => exp,
                CoefficientView::Natural(_, 2, 0, _) if matches!(base, AtomView::Num(_)) => {
                    return Some(zero());
                }
                _ => return None,
            };
            let mut result = var_degree_bounds(base, den_vars)?;
            let scale = exp.unsigned_abs();
            if scale == 0 {
                return Some(zero());
            }
            for degree in result.num_partial.values_mut() {
                *degree = degree.checked_mul(scale)?;
            }
            for degree in result.den_partial.values_mut() {
                *degree = degree.checked_mul(scale)?;
            }
            result.num_total = result.num_total.checked_mul(scale)?;
            result.den_total = result.den_total.checked_mul(scale)?;
            if exp < 0 {
                mem::swap(&mut result.num_partial, &mut result.den_partial);
                mem::swap(&mut result.num_total, &mut result.den_total);
            }
            Some(result)
        }
        AtomView::Mul(product) => {
            let mut total = zero();
            for factor in product.iter() {
                let factor = var_degree_bounds(factor, den_vars)?;
                for (index, deg) in factor.num_partial {
                    let entry = total.num_partial.entry(index).or_insert(0);
                    *entry = entry.checked_add(deg)?;
                }
                for (index, deg) in factor.den_partial {
                    let entry = total.den_partial.entry(index).or_insert(0);
                    *entry = entry.checked_add(deg)?;
                }
                total.num_total = total.num_total.checked_add(factor.num_total)?;
                total.den_total = total.den_total.checked_add(factor.den_total)?;
                total.has_outer |= factor.has_outer;
            }
            Some(total)
        }
        AtomView::Add(sum) => {
            let mut common_den = HashMap::<usize, u64>::new();
            let mut common_den_total = 0u64;
            let mut best_delta = HashMap::<usize, (i128, usize)>::new();
            let mut max_total_delta: Option<i128> = None;
            let mut has_outer = false;
            let mut term_count = 0usize;
            for term in sum.iter() {
                let term = var_degree_bounds(term, den_vars)?;
                term_count += 1;
                has_outer |= term.has_outer;
                common_den_total = common_den_total.checked_add(term.den_total)?;
                let total_delta = i128::from(term.num_total) - i128::from(term.den_total);
                max_total_delta = Some(match max_total_delta {
                    Some(prev) => prev.max(total_delta),
                    None => total_delta,
                });
                for (&index, &den_deg) in &term.den_partial {
                    let entry = common_den.entry(index).or_insert(0);
                    *entry = entry.checked_add(den_deg)?;
                    let num_deg = term.num_partial.get(&index).copied().unwrap_or(0);
                    let delta = i128::from(num_deg) - i128::from(den_deg);
                    best_delta
                        .entry(index)
                        .and_modify(|(best, count)| {
                            *best = (*best).max(delta);
                            *count += 1;
                        })
                        .or_insert((delta, 1));
                }
                for (&index, &num_deg) in &term.num_partial {
                    if term.den_partial.contains_key(&index) {
                        continue;
                    }
                    let delta = i128::from(num_deg);
                    best_delta
                        .entry(index)
                        .and_modify(|(best, count)| {
                            *best = (*best).max(delta);
                            *count += 1;
                        })
                        .or_insert((delta, 1));
                }
            }
            let mut num_partial = HashMap::with_capacity(best_delta.len());
            for (index, (mut delta, count)) in best_delta {
                if count < term_count {
                    delta = delta.max(0);
                }
                let base = i128::from(common_den.get(&index).copied().unwrap_or(0));
                let scaled = u64::try_from(base.checked_add(delta)?).ok()?;
                if scaled > 0 {
                    num_partial.insert(index, scaled);
                }
            }
            let num_total = match max_total_delta {
                Some(delta) => {
                    u64::try_from(i128::from(common_den_total).checked_add(delta)?).ok()?
                }
                None => 0,
            };
            Some(VarDegreeBounds {
                num_partial,
                den_partial: common_den,
                num_total,
                den_total: common_den_total,
                has_outer,
            })
        }
    }
}

/// Bounded dense monomial support size from sparse `partial` degrees and `total` degree (times
/// `outer_terms` when variables outside denominator variables are present), returning `None` if it
/// exceeds [`MAX_EXPANDED_TERMS`], [`MAX_EXPANDED_BYTES`], or [`MAX_EXPONENT_ENTRIES`].
fn support_term_bound(
    partial: &HashMap<usize, u64>,
    total: u64,
    has_outer: bool,
    outer_terms: u64,
    total_vars: u64,
    term_bytes: u64,
) -> Option<u64> {
    let shared_vars = partial.values().filter(|&&degree| degree > 0).count() as u64;
    if shared_vars == 0 {
        return Some(outer_terms);
    }
    let cap = MAX_EXPANDED_TERMS + 1;
    let mut box_bound = 1u64;
    for &degree in partial.values() {
        if degree > 0 {
            box_bound = box_bound.saturating_mul(degree.saturating_add(1)).min(cap);
        }
    }
    let simplex_bound = pow_terms(shared_vars.saturating_add(1), total).unwrap_or(cap);
    let inner_bound = box_bound.min(simplex_bound);
    if inner_bound > MAX_EXPANDED_TERMS {
        return None;
    }
    let terms = if has_outer {
        outer_terms.saturating_mul(inner_bound)
    } else {
        inner_bound
    };
    (terms <= MAX_EXPANDED_TERMS
        && terms.saturating_mul(total_vars) <= MAX_EXPONENT_ENTRIES
        && terms.saturating_mul(term_bytes) <= MAX_EXPANDED_BYTES)
        .then_some(terms)
}

/// The positive integer numerator and denominator of a positive real rational coefficient.
fn positive_rational_parts(coeff: CoefficientView<'_>) -> Option<(Integer, Integer)> {
    match coeff {
        CoefficientView::Natural(num, den, 0, _) if num > 0 && den > 0 => {
            Some((Integer::from(num), Integer::from(den)))
        }
        CoefficientView::Large(..) => {
            let Coefficient::Complex(number) = coeff.to_owned() else {
                return None;
            };
            (number.im.is_zero() && !number.re.is_negative() && !number.re.is_zero()).then(|| {
                (
                    number.re.numerator_ref().clone(),
                    number.re.denominator_ref().clone(),
                )
            })
        }
        _ => None,
    }
}

/// The numerator and denominator of the positive rational base of a square root.
fn square_root_base(base: AtomView<'_>) -> Option<(i64, i64)> {
    let AtomView::Num(base) = base else {
        return None;
    };
    let CoefficientView::Natural(numerator, denominator, 0, _) = base.get_coeff_view() else {
        return None;
    };
    (numerator > 0 && denominator > 0).then_some((numerator, denominator))
}

/// Whether every product that converting `view` forms keeps its degrees within [`MAX_DEGREE`],
/// by the bounds of [`degree_bounds`].
#[cfg(test)]
fn products_fit(view: AtomView<'_>) -> bool {
    degree_bounds(view)
        .is_some_and(|(numerator, denominator)| numerator.max(denominator) <= u64::from(MAX_DEGREE))
}

/// Bounds on the total degrees of the numerator and the denominator that converting `view`
/// forms, intermediate products included: a coefficient has degree zero, a product adds its
/// factors' bounds, an integer power multiplies its base's (exchanging them for a negative
/// one), and a sum puts its terms over a common denominator, which is at most the product of
/// theirs. `None` for a part that is not a rational function of the variables (including any
/// non-integer or symbolic exponent other than a numerical square root) or a bound beyond 64
/// bits.
fn degree_bounds(view: AtomView<'_>) -> Option<(u64, u64)> {
    match view {
        AtomView::Num(_) => Some((0, 0)),
        AtomView::Var(_) | AtomView::Fun(_) => Some((1, 0)),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let AtomView::Num(exponent) = exponent else {
                return None;
            };
            let exponent = match exponent.get_coeff_view() {
                CoefficientView::Natural(exponent, 1, 0, _) => exponent,
                CoefficientView::Natural(_, 2, 0, _) if matches!(base, AtomView::Num(_)) => {
                    return Some((0, 0));
                }
                _ => return None,
            };
            let (numerator, denominator) = degree_bounds(base)?;
            let scale = exponent.unsigned_abs();
            let (numerator, denominator) = (
                numerator.checked_mul(scale)?,
                denominator.checked_mul(scale)?,
            );
            Some(if exponent < 0 {
                (denominator, numerator)
            } else {
                (numerator, denominator)
            })
        }
        AtomView::Mul(product) => product.iter().try_fold((0u64, 0u64), |bounds, factor| {
            let (numerator, denominator) = degree_bounds(factor)?;
            Some((
                bounds.0.checked_add(numerator)?,
                bounds.1.checked_add(denominator)?,
            ))
        }),
        AtomView::Add(sum) => {
            let terms = sum.iter().map(degree_bounds).collect::<Option<Vec<_>>>()?;
            let denominator = terms.iter().try_fold(0u64, |total, (_, denominator)| {
                total.checked_add(*denominator)
            })?;
            let numerator = terms
                .iter()
                .map(|(numerator, _)| *numerator)
                .max()
                .unwrap_or(0)
                .checked_add(denominator)?;
            Some((numerator, denominator))
        }
    }
}

/// The atom `c * m * P / Q` of the cancelled rational function `numerator / denominator`.
fn written(numerator: &Polynomial, denominator: &Polynomial) -> Atom {
    if numerator.is_zero() {
        return Atom::Zero;
    }
    let field = numerator.ring();
    let coefficient = field.div(&numerator.lcoeff(), &denominator.lcoeff());
    let (numerator, numerator_powers) = monic_without_common_powers(field, numerator);
    let (denominator, denominator_powers) = monic_without_common_powers(field, denominator);
    let monomial = numerator
        .variables()
        .iter()
        .zip(numerator_powers.iter().zip(&denominator_powers))
        .filter(|(_, (up, down))| up != down)
        .fold(Atom::one(), |monomial, (variable, (up, down))| {
            monomial * Atom::from(variable.clone()).pow(i64::from(*up) - i64::from(*down))
        });
    coefficient.to_atom()
        * monomial
        * numerator.to_expression()
        * denominator.to_expression().pow(-1)
}

/// `polynomial` divided by its leading coefficient and by the variable powers common to all
/// its terms, and those powers.
fn monic_without_common_powers(
    field: &MultiquadraticField,
    polynomial: &Polynomial,
) -> (Polynomial, Vec<u32>) {
    let mut common: Option<Vec<u32>> = None;
    for term in polynomial {
        common = Some(match common {
            None => term.exponents.to_vec(),
            Some(common) => common
                .iter()
                .zip(term.exponents)
                .map(|(common, power)| *common.min(power))
                .collect(),
        });
    }
    let common = common.unwrap_or_else(|| vec![0; polynomial.nvars()]);
    let lead: MultiquadraticNumber = polynomial.lcoeff();
    let mut reduced = polynomial.zero_with_capacity(polynomial.nterms());
    if polynomial.nterms() == 1 {
        let zeros = vec![0u32; polynomial.nvars()];
        reduced.append_monomial(field.one(), &zeros);
        return (reduced, common);
    }
    for term in polynomial {
        let exponents = term
            .exponents
            .iter()
            .zip(&common)
            .map(|(power, common)| power - common)
            .collect::<Vec<_>>();
        reduced.append_monomial(field.div(term.coefficient, &lead), &exponents);
    }
    (reduced, common)
}

#[cfg(test)]
mod tests {
    use std::panic;

    use symbolica::atom::{Atom, AtomCore};
    use symbolica::domains::integer::Z;
    use symbolica::poly::polynomial::MultivariatePolynomial;
    use symbolica::symbol;

    #[test]
    fn products_stay_within_the_exponents_that_symbolica_adds() {
        // Symbolica adds two `u32` exponents as `i32`: a product
        // of degree `i32::MAX` is formed, and one of degree `2^31` panics.
        let probe = || Atom::var(symbol!("feynkit_generator::canonical_degree_probe"));
        let product = |left: u32, right: u32| {
            panic::catch_unwind(|| {
                let power = |degree: u32| -> MultivariatePolynomial<_, u32> {
                    probe()
                        .pow(Atom::num(i64::from(degree)))
                        .to_polynomial(&Z, ())
                };
                (&power(left) * &power(right)).degree(0)
            })
            .ok()
        };
        assert_eq!(
            product(1 << 30, (1 << 30) - 1),
            Some(i32::MAX.unsigned_abs())
        );
        assert_eq!(product(1 << 30, 1 << 30), None);
        // The writer forms products up to that degree only: a sum of `k` reciprocals of degree
        // `d` has a common denominator of degree `k d`, which exceeds `i32::MAX` for
        // `d = 2^16 - 1` and `k = 2^15 + 1`.
        let reciprocals = |count: i64| {
            (1..=count)
                .map(|shift| (probe().pow(Atom::num(65_535)) + Atom::num(shift)).pow(-1))
                .sum::<Atom>()
        };
        assert!(super::products_fit(reciprocals(1 << 15).as_view()));
        let overflowing = reciprocals((1 << 15) + 1);
        assert!(!super::products_fit(overflowing.as_view()));
        assert!(super::canonical_scalar(&overflowing).is_none());
    }

    #[test]
    fn multiword_mask_boundary_triggers_recheck_rejection() {
        // Choose an exponent where a 1-word mask fits within `MAX_EXPANDED_BYTES` (~62 MB)
        // while a 2-word mask (spilled `SmallVec<[u64; 1]>` in `Term::Large`) exceeds 64 MB,
        // isolating the mask-width check from cancellation-only rejection.
        let x = Atom::var(symbol!("feynkit_generator::multiword_mask_probe"));
        let x_minus_one = x.clone() - Atom::one();
        let expr = (Atom::one() + Atom::num(311_i64).pow(Atom::num((1, 2))))
            * x.as_view().pow(Atom::num(130_000_i64))
            + (x.as_view().pow(Atom::num(130_000_i64)) - Atom::one()) / x_minus_one;
        assert!(super::conversion_fits(expr.as_view(), 1, false, 1, 1));
        assert!(!super::conversion_fits(expr.as_view(), 1, false, 2, 1));
        // Pre-populate with 62 primes (plus `i` at index 0 -> 63 generators): the pre-adjoin
        // estimate computes `ceil((63 + 1) / 64) == 1` and passes. Simulating a concurrent worker
        // adjoining the 63rd prime (`307`, index 63) before `sqrt(311)` pushes `sqrt(311)` to
        // index 64 (`actual_mask_words == 2`), exercising the post-insertion recheck.
        let domain = super::SampleDomain::default();
        let mut adjoined = 0usize;
        let mut candidate = 2_i64;
        while adjoined < 62 {
            let is_prime = (2_i64..)
                .take_while(|divisor| divisor * divisor <= candidate)
                .all(|divisor| candidate % divisor != 0);
            if is_prime {
                assert!(
                    domain
                        .try_from_atom(&Atom::num(candidate).pow(Atom::num((1, 2))))
                        .is_some()
                );
                adjoined += 1;
            }
            candidate += 1;
        }
        assert_eq!(domain.field.generator_radicands().len(), 63);
        let mut hook_ran = false;
        let result = domain.try_from_atom_with_hook(&expr, || {
            hook_ran = true;
            domain.field.sqrt(307);
        });
        assert!(
            hook_ran,
            "pre-adjoin 1-word estimate must pass before hitting the post-insertion recheck"
        );
        assert!(
            result.is_none(),
            "post-insertion 2-word mask recheck must reject conversion"
        );
    }
}
