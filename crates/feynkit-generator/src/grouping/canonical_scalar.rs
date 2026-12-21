//! The canonical written form of the exact scalars that grouping compares and records.
//!
//! A sample of a numerator, a color coefficient of one, and the ratio of two of them are
//! scalars: rational functions of model parameters (and of momentum components, which samples
//! keep as symbols) with complex rational coefficients and square roots of rationals. As
//! computed, such a scalar is written the way it was computed, and Symbolica orders its terms
//! and picks its factor signs by symbol registration. [`canonical_scalar`] writes it as a
//! function of its value alone:
//!
//! - rational radicals are powers of primes, as [`combine_rational_radicals`] writes them;
//!   the imaginary unit and every `p^(1/2)` of a prime `p` are variables that satisfy `i^2 = -1`
//!   and `(p^(1/2))^2 = p`, so each occurs at most to the first power in a term; the products of
//!   these roots are a basis of the number field they generate, so a reduced polynomial writes
//!   each of its elements once (a radicand that is not a proven prime is outside the domain);
//! - the variables (symbols, functions, those square roots and `i`) are ordered by their
//!   canonical strings, which do not depend on the order in which symbols were registered;
//! - a function atom, such as a conjugate or a momentum component, is one opaque variable,
//!   identified by how Symbolica writes it once the radicals are combined: the writer never
//!   rewrites its arguments, so two arguments of equal value written differently are different
//!   variables;
//! - the scalar is `N / D` with `N` and `D` integer polynomials without a common factor, `D`
//!   free of square roots and of `i` (the denominator is rationalized) and with a positive
//!   leading coefficient in the lexicographic order of those variables;
//! - it is written `c * m * P / Q`: `c` the quotient of the leading coefficients of `N` and
//!   `D`, `m` the Laurent monomial of the variable powers common to all terms of `N` over those
//!   common to all terms of `D`, and `P`, `Q` the remaining expanded polynomials, each with
//!   leading coefficient one.
//!
//! Each of these steps is determined by the value, so two scalars of equal value are equal
//! atoms, and the canonically ordered printers write them identically in every process.

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::sync::Arc;

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::coefficient::{Coefficient, CoefficientView};
use symbolica::domains::integer::{Integer, IntegerRing, Z};
use symbolica::domains::rational::{Q, Rational, RationalField};
use symbolica::domains::rational_polynomial::{FromNumeratorAndDenominator, RationalPolynomial};
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::id::Replacement;
use symbolica::poly::PolyVariable;
use symbolica::poly::polynomial::MultivariatePolynomial;
use symbolica::symbol;

use super::{cancels_polynomially, combine_rational_radicals};

/// An integer polynomial with 32-bit exponents: rationalizing a denominator squares it, so its
/// degrees may exceed the 16 bits that bound the input.
type IntegerPolynomial = MultivariatePolynomial<IntegerRing, u32>;

/// The largest degree that a product of [`IntegerPolynomial`]s may reach: Symbolica adds two
/// `u32` exponents as `i32` and panics when the sum overflows, so half of the `u32` range is
/// usable.
const MAX_DEGREE: u32 = i32::MAX.unsigned_abs();

/// The symbols that stand for the imaginary unit and the square roots while a scalar is a
/// polynomial. Symbolica would merge a number with a numerical radical into another radical, so
/// the roots are symbols until the scalar is written. Each is chosen outside the symbols of the
/// scalar, including those inside its functions, so that no symbol of the input is identified
/// with a root or with the imaginary unit, and is no wildcard, so that writing the roots back
/// replaces only their placeholders.
struct Placeholders {
    imaginary: Symbol,
    roots: BTreeMap<i64, Symbol>,
}

impl Placeholders {
    fn new(scalar: &Atom, radicands: &BTreeSet<i64>) -> Self {
        let mut used = scalar.get_all_symbols(true);
        // `symbol!` resolves an alias to the symbol that declares it, which may be a wildcard
        // or occur in the input under its own name: a name is taken only for its own symbol.
        let mut fresh = |name: String| {
            (0..)
                .map(|serial| match serial {
                    0 => name.clone(),
                    _ => format!("{name}_{serial}"),
                })
                .map(|name| (symbol!(&name), name))
                .find(|(candidate, name)| {
                    candidate.get_name() == name
                        && candidate.get_wildcard_level() == 0
                        && used.insert(*candidate)
                })
                .map(|(candidate, _)| candidate)
                .expect("some serial names an unused symbol")
        };
        let imaginary = fresh("feynkit_generator::canonical_imaginary_unit".to_owned());
        let roots = radicands
            .iter()
            .map(|&radicand| {
                (
                    radicand,
                    fresh(format!("feynkit_generator::canonical_root_{radicand}")),
                )
            })
            .collect();
        Self { imaginary, roots }
    }

    /// The placeholder of `radicand^(1/2)`, or one for the radicand 1.
    fn root(&self, radicand: i64) -> Atom {
        match self.roots.get(&radicand) {
            Some(symbol) => Atom::var(*symbol),
            None => Atom::one(),
        }
    }
}

/// The canonical form of `scalar` (see the module documentation), or `None` when `scalar` is
/// outside the domain written canonically: a numerical coefficient that is not a complex
/// rational, a power with a non-integer exponent other than a square root of a positive
/// rational, an input degree beyond 16 bits, or products whose degrees could exceed
/// [`MAX_DEGREE`]. Such a scalar is kept as it is written.
pub(super) fn canonical_scalar(scalar: &Atom) -> Option<Atom> {
    let scalar = combine_rational_radicals(scalar);
    if !cancels_polynomially(scalar.as_view()) {
        return None;
    }
    let mut found = Variables::default();
    found.collect(scalar.as_view())?;
    let placeholders = Placeholders::new(&scalar, &found.radicands);
    // Each variable with the root it stands for: its canonical string orders it, and a root
    // reduces its powers by its radicand.
    let mut ordered = BTreeMap::<String, (PolyVariable, Option<(Integer, Atom)>)>::new();
    for symbol in &found.symbols {
        ordered.insert(
            Atom::var(*symbol).to_canonical_string(),
            (PolyVariable::Symbol(*symbol), None),
        );
    }
    for function in &found.functions {
        let AtomView::Fun(view) = function else {
            unreachable!("only functions are collected as functions");
        };
        ordered.insert(
            function.to_canonical_string(),
            (
                PolyVariable::Function(view.get_symbol(), function.to_owned()),
                None,
            ),
        );
    }
    for radicand in &found.radicands {
        let root = Atom::num(*radicand).pow(Atom::num((1, 2)));
        ordered.insert(
            root.to_canonical_string(),
            (
                PolyVariable::Symbol(placeholders.roots[radicand]),
                Some((Integer::from(*radicand), root)),
            ),
        );
    }
    if found.imaginary {
        ordered.insert(
            Atom::i().to_canonical_string(),
            (
                PolyVariable::Symbol(placeholders.imaginary),
                Some((Integer::from(-1), Atom::i())),
            ),
        );
    }
    let scalar = with_root_variables(&scalar, &placeholders);
    let (variables, roots): (Vec<_>, Vec<_>) = ordered.into_values().unzip();
    // Every product below is bounded before it is formed.
    let (numerator_degree, denominator_degree) = degree_bounds(scalar.as_view())?;
    if !products_fit(
        numerator_degree,
        denominator_degree,
        roots.iter().flatten().count(),
    ) {
        return None;
    }
    let variables = Arc::new(variables);
    let rational: RationalPolynomial<IntegerRing, u32> =
        scalar.try_to_rational_polynomial(&Q, &Z, &variables).ok()?;
    // Every variable was supplied in canonical order; a conversion that added or reordered
    // variables would not be canonical.
    if *rational.numerator.variables() != variables
        || *rational.denominator.variables() != variables
    {
        return None;
    }
    let (mut numerator, mut denominator) = (rational.numerator, rational.denominator);
    for (index, root) in roots.iter().enumerate() {
        let Some((radicand, _)) = root else {
            continue;
        };
        numerator = reduce_square_root(&numerator, index, radicand);
        denominator = reduce_square_root(&denominator, index, radicand);
        if denominator.degree(index) > 0 {
            // `D = a + b r` with `r^2 = p`: multiplying by `a - b r` leaves `a^2 - p b^2`.
            // Rationalizing one root keeps the earlier ones out of the denominator.
            let (free, linear) = split_linear(&denominator, index);
            let mut exponents = vec![0; variables.len()];
            exponents[index] = 1;
            let conjugate = &free - &(&linear * &denominator.monomial(Z.one(), exponents));
            numerator = reduce_square_root(&(&numerator * &conjugate), index, radicand);
            denominator = &(&free * &free) - &(&linear * &linear).mul_coeff(radicand.clone());
        }
    }
    let written = written(RationalPolynomial::from_num_den(
        numerator,
        denominator,
        &Z,
        true,
    ));
    let replacements = variables
        .iter()
        .zip(&roots)
        .filter_map(|(variable, root)| {
            let (_, value) = root.as_ref()?;
            Some(Replacement::new(
                Atom::from(variable.clone()),
                value.clone(),
            ))
        })
        .collect::<Vec<_>>();
    Some(written.replace_multiple(&replacements))
}

/// Whether `scalar` is written canonically: it is its own canonical form.
pub(super) fn is_canonical_scalar(scalar: &Atom) -> bool {
    canonical_scalar(scalar).is_some_and(|canonical| canonical == *scalar)
}

/// The distinct variables of a scalar; each is written as a canonical string only once.
#[derive(Default)]
struct Variables<'a> {
    symbols: BTreeSet<Symbol>,
    functions: HashSet<AtomView<'a>>,
    radicands: BTreeSet<i64>,
    imaginary: bool,
}

impl<'a> Variables<'a> {
    /// Collects the variables of `view`; `None` for a part outside the canonical domain.
    fn collect(&mut self, view: AtomView<'a>) -> Option<()> {
        match view {
            AtomView::Num(number) => {
                let Coefficient::Complex(number) = number.get_coeff_view().to_owned() else {
                    return None;
                };
                self.imaginary |= !number.im.is_zero();
                Some(())
            }
            AtomView::Var(variable) => {
                self.symbols.insert(variable.get_symbol());
                Some(())
            }
            AtomView::Fun(_) => {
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
}

/// Whether trial division proves `radicand` prime. Square roots of distinct primes and `i` are
/// independent over the rationals (their products form a basis of the field they generate), so
/// each can be a variable of its own. [`combine_rational_radicals`] writes every radical whose
/// base it can factor as powers of primes; a radicand it could not factor, which might share a
/// prime with another one, is refused.
fn is_small_prime(radicand: i64) -> bool {
    if !(2..=1_000_000_000_000).contains(&radicand) {
        return false;
    }
    (2..)
        .take_while(|divisor| divisor * divisor <= radicand)
        .all(|divisor| radicand % divisor != 0)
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

/// `scalar` with every complex number `a + b i` written `a + b I` and every power
/// `(n/d)^(k/2)` written `R_n^k R_d^(-k)`, with `I` and `R` the [`Placeholders`]. A function
/// atom is one variable of the scalar ([`Variables::collect`]), so it is kept whole: a root or a
/// complex number among its arguments belongs to that variable.
fn with_root_variables(scalar: &Atom, placeholders: &Placeholders) -> Atom {
    scalar.replace_map(|view, _, out| match view {
        AtomView::Fun(_) => **out = view.to_owned(),
        AtomView::Num(number) => {
            if let Coefficient::Complex(number) = number.get_coeff_view().to_owned()
                && !number.im.is_zero()
            {
                **out =
                    Atom::num(number.re) + Atom::num(number.im) * Atom::var(placeholders.imaginary);
            }
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            if let AtomView::Num(exponent) = exponent
                && let CoefficientView::Natural(power, 2, 0, _) = exponent.get_coeff_view()
                && let Some((numerator, denominator)) = square_root_base(base)
            {
                **out = placeholders.root(numerator).pow(power)
                    * placeholders.root(denominator).pow(-power);
            }
        }
        _ => {}
    })
}

/// Bounds on the total degrees of the numerator and the denominator that converting `view`
/// forms, intermediate products included: a product adds its factors' bounds, an integer power
/// multiplies its base's (exchanging them for a negative one), and a sum puts its terms over a
/// common denominator, which is at most the product of theirs. `None` for a part that is not a
/// rational function of the variables or a bound beyond 64 bits.
fn degree_bounds(view: AtomView<'_>) -> Option<(u64, u64)> {
    match view {
        AtomView::Num(_) => Some((0, 0)),
        AtomView::Var(_) | AtomView::Fun(_) => Some((1, 0)),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let AtomView::Num(exponent) = exponent else {
                return None;
            };
            let CoefficientView::Natural(exponent, 1, 0, _) = exponent.get_coeff_view() else {
                return None;
            };
            let (numerator, denominator) = degree_bounds(base)?;
            let power = exponent.unsigned_abs();
            let (numerator, denominator) = (
                numerator.checked_mul(power)?,
                denominator.checked_mul(power)?,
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

/// Whether every product that writing a scalar forms keeps its degrees within [`MAX_DEGREE`],
/// given the bounds of [`degree_bounds`] on the degrees of the scalar's numerator and
/// denominator and the number of square roots and `i` among its variables. The conversion forms
/// products within those bounds; rationalizing over `roots` of them at most multiplies the
/// denominator's degree by `2^roots` and adds `2^roots - 1` times it to the numerator's.
fn products_fit(numerator_degree: u64, denominator_degree: u64, roots: usize) -> bool {
    let rationalized = || {
        let growth = 1u64.checked_shl(u32::try_from(roots).ok()?)?;
        let denominator = denominator_degree.checked_mul(growth)?;
        let numerator =
            numerator_degree.checked_add(denominator_degree.checked_mul(growth - 1)?)?;
        Some(denominator.max(numerator))
    };
    rationalized().is_some_and(|degree| degree <= u64::from(MAX_DEGREE))
}

/// `polynomial` with every power `r^k` of the square root `r` (variable `index`) of `radicand`
/// written as `radicand^(k div 2) r^(k mod 2)`.
fn reduce_square_root(
    polynomial: &IntegerPolynomial,
    index: usize,
    radicand: &Integer,
) -> IntegerPolynomial {
    if polynomial.degree(index) < 2 {
        return polynomial.clone();
    }
    let mut reduced = polynomial.zero();
    for term in polynomial {
        let mut exponents = term.exponents.to_vec();
        let power = exponents[index];
        exponents[index] = power % 2;
        let coefficient = Z.mul(term.coefficient, &Z.pow(radicand, u64::from(power / 2)));
        reduced.append_monomial(coefficient, &exponents);
    }
    reduced
}

/// `(a, b)` with `polynomial = a + b r` for the variable `r` of `index`, which `polynomial`
/// has at most to the first power.
fn split_linear(
    polynomial: &IntegerPolynomial,
    index: usize,
) -> (IntegerPolynomial, IntegerPolynomial) {
    let (mut free, mut linear) = (polynomial.zero(), polynomial.zero());
    for term in polynomial {
        let mut exponents = term.exponents.to_vec();
        if exponents[index] == 0 {
            free.append_monomial(term.coefficient.clone(), &exponents);
        } else {
            exponents[index] = 0;
            linear.append_monomial(term.coefficient.clone(), &exponents);
        }
    }
    (free, linear)
}

/// The atom `c * m * P / Q` of a cancelled rational function with a positive leading
/// denominator coefficient.
fn written(rational: RationalPolynomial<IntegerRing, u32>) -> Atom {
    let RationalPolynomial {
        numerator,
        denominator,
    } = rational;
    if numerator.is_zero() {
        return Atom::Zero;
    }
    let coefficient = Q.div(
        &Rational::from(numerator.lcoeff()),
        &Rational::from(denominator.lcoeff()),
    );
    let (numerator, numerator_powers) = monic_without_common_powers(&numerator);
    let (denominator, denominator_powers) = monic_without_common_powers(&denominator);
    let monomial = numerator
        .variables()
        .iter()
        .zip(numerator_powers.iter().zip(&denominator_powers))
        .filter(|(_, (up, down))| up != down)
        .fold(Atom::one(), |monomial, (variable, (up, down))| {
            monomial * Atom::from(variable.clone()).pow(i64::from(*up) - i64::from(*down))
        });
    Atom::num(coefficient)
        * monomial
        * numerator.to_expression()
        * denominator.to_expression().pow(-1)
}

/// `polynomial` divided by its leading coefficient and by the variable powers common to all
/// its terms, and those powers.
fn monic_without_common_powers(
    polynomial: &IntegerPolynomial,
) -> (MultivariatePolynomial<RationalField, u32>, Vec<u32>) {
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
    let lead = Rational::from(polynomial.lcoeff());
    let mut reduced = MultivariatePolynomial::new(
        &Q,
        Some(polynomial.nterms()),
        polynomial.variables().clone(),
    );
    for term in polynomial {
        let exponents = term
            .exponents
            .iter()
            .zip(&common)
            .map(|(power, common)| power - common)
            .collect::<Vec<_>>();
        reduced.append_monomial(Q.div(&Rational::from(term.coefficient), &lead), &exponents);
    }
    (reduced, common)
}

#[cfg(test)]
mod tests {
    use std::panic::catch_unwind;

    use symbolica::atom::{Atom, AtomCore};
    use symbolica::domains::integer::Z;
    use symbolica::symbol;

    use super::{IntegerPolynomial, products_fit};

    #[test]
    fn products_stay_within_the_exponents_that_symbolica_adds() {
        // Symbolica adds two `u32` exponents as `i32`: a product
        // of degree `i32::MAX` is formed, and one of degree `2^31` panics.
        let product = |left: u32, right: u32| {
            catch_unwind(|| {
                let power = |degree: u32| -> IntegerPolynomial {
                    Atom::var(symbol!("feynkit_generator::canonical_degree_probe"))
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
        // The writer forms products up to that degree only.
        assert!(products_fit((1 << 31) - 1, 0, 0));
        assert!(!products_fit(1 << 31, 0, 0));
        assert!(!products_fit(0, 1 << 31, 0));
        // The norm over 16 roots multiplies the denominator's degree by 2^16, and the numerator
        // gains 2^16 - 1 times it: (M^40000*(2^(1/2)+3^(1/2)+...+53^(1/2)))^(-1) is refused.
        assert!(products_fit(0, (1 << 15) - 1, 16));
        assert!(!products_fit(0, 1 << 15, 16));
        assert!(!products_fit(0, 40_001, 16));
        // (2^15 - 1)(2^16 - 1) = 2^31 - 1 - 98_302.
        assert!(products_fit(98_302, (1 << 15) - 1, 16));
        assert!(!products_fit(98_303, (1 << 15) - 1, 16));
    }
}
