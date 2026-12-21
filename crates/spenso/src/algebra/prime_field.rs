//! Exact arithmetic modulo the Mersenne prime `2^61 - 1`.
//!
//! [`Mersenne61`] is a component type for tensors whose values only need to be compared, not
//! read: every identity between rational expressions also holds between their residues, so two
//! unequal residues prove that the expressions differ. The prime is 3 modulo 4, so -1 has no
//! square root and [`Complex<Mersenne61>`] is again a field, in which complex conjugation is
//! the Frobenius automorphism.

use std::fmt::{self, Display, Formatter};
use std::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign};

#[cfg(feature = "symbolica")]
use num_traits::pow;
use num_traits::{One, Zero};
#[cfg(feature = "symbolica")]
use symbolica::atom::representation::FunView;
#[cfg(feature = "symbolica")]
use symbolica::atom::{AtomView, Symbol};
#[cfg(feature = "symbolica")]
use symbolica::coefficient::CoefficientView;
#[cfg(feature = "symbolica")]
use symbolica::domains::finite_field::{FiniteField, FiniteFieldCore, Mersenne64, ToFiniteField};
#[cfg(feature = "symbolica")]
use symbolica::domains::integer::Integer;
#[cfg(feature = "symbolica")]
use symbolica::domains::rational::Rational;

use crate::algebra::algebraic_traits::{RefOne, RefZero};
use crate::algebra::complex::Complex;
#[cfg(feature = "symbolica")]
use crate::network::library::function_lib::INBUILTS;

/// An integer modulo the prime `2^61 - 1`, or the undefined result of a division by zero.
///
/// Undefined values absorb: every operation with an undefined operand is undefined, also a
/// product with zero, so a result is defined exactly when no operation that contributed to it
/// divided by zero.
///
/// ```rust
/// use spenso::algebra::prime_field::Mersenne61;
///
/// let third = Mersenne61::new(1) / Mersenne61::new(3);
/// assert_eq!(third * Mersenne61::new(6), Mersenne61::new(2));
/// assert_eq!(Mersenne61::new(0) - third, Mersenne61::from_i64(-1) / Mersenne61::new(3));
///
/// let pole = third / Mersenne61::new(0);
/// assert!(!(pole * Mersenne61::new(0)).is_defined());
/// ```
// The residue in `0..MODULUS`, or `u64::MAX` for an undefined value.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Mersenne61(u64);

impl Mersenne61 {
    const BITS: u32 = 61;

    /// The prime `2^61 - 1`.
    pub const MODULUS: u64 = (1 << Self::BITS) - 1;

    /// The result of a division by zero. It equals itself, unlike a floating-point NaN.
    pub const UNDEFINED: Self = Self(u64::MAX);

    /// The residue of `value`. Every `u64` is an integer here, so the result is defined.
    pub const fn new(value: u64) -> Self {
        // 2^61 is 1 modulo the prime, so the high bits add to the low ones.
        let folded = (value & Self::MODULUS) + (value >> Self::BITS);
        Self(if folded >= Self::MODULUS {
            folded - Self::MODULUS
        } else {
            folded
        })
    }

    /// The residue of a signed integer.
    pub const fn from_i64(value: i64) -> Self {
        Self(value.rem_euclid(Self::MODULUS as i64) as u64)
    }

    /// Whether no division by zero contributed to this value.
    pub const fn is_defined(self) -> bool {
        self.0 != Self::UNDEFINED.0
    }

    /// The residue in `0..MODULUS`, or `None` if it is undefined.
    pub const fn value(self) -> Option<u64> {
        if self.is_defined() {
            Some(self.0)
        } else {
            None
        }
    }

    /// This value to the power `exponent`, where the zeroth power of every defined value,
    /// also of zero, is one.
    #[must_use]
    pub fn pow(self, mut exponent: u64) -> Self {
        if !self.is_defined() {
            return self;
        }
        let mut power = Self(1);
        let mut square = self;
        while exponent > 0 {
            if exponent & 1 == 1 {
                power *= square;
            }
            square *= square;
            exponent >>= 1;
        }
        power
    }

    /// The multiplicative inverse, which is undefined for zero.
    #[must_use]
    pub fn inverse(self) -> Self {
        if self.0 <= 1 {
            return if self.0 == 1 { self } else { Self::UNDEFINED };
        }
        // The multiplicative group has MODULUS - 1 elements.
        self.pow(Self::MODULUS - 2)
    }

    /// The square root that is itself a square, or `None` if there is no square root.
    ///
    /// The roots of two values are not compatible with the root of their product if the
    /// latter is a product of non-squares, so identities between roots of integers only carry
    /// over if every root is formed from those of primes.
    ///
    /// ```rust
    /// use spenso::algebra::prime_field::Mersenne61;
    ///
    /// assert_eq!(Mersenne61::new(2).sqrt(), Some(Mersenne61::new(1 << 31)));
    /// assert_eq!(Mersenne61::new(3).sqrt(), None);
    /// ```
    pub fn sqrt(self) -> Option<Self> {
        // The prime is 3 modulo 4, so this is a root of every square.
        let root = self.pow(Self::MODULUS.div_ceil(4));
        (self.is_defined() && root * root == self).then_some(root)
    }

    /// Applies `operation` to the residues of two defined values.
    fn combine(self, rhs: Self, operation: impl FnOnce(u64, u64) -> Self) -> Self {
        if self.is_defined() && rhs.is_defined() {
            operation(self.0, rhs.0)
        } else {
            Self::UNDEFINED
        }
    }

    fn sum(self, rhs: Self) -> Self {
        self.combine(rhs, |left, right| Self::new(left + right))
    }

    fn difference(self, rhs: Self) -> Self {
        self.combine(rhs, |left, right| Self::new(left + Self::MODULUS - right))
    }

    fn product(self, rhs: Self) -> Self {
        self.combine(rhs, |left, right| {
            let product = u128::from(left) * u128::from(right);
            // Both parts are residues, so their sum does not overflow.
            let low = product as u64 & Self::MODULUS;
            let high = (product >> Self::BITS) as u64;
            Self::new(low + high)
        })
    }

    fn quotient(self, rhs: Self) -> Self {
        self.product(rhs.inverse())
    }
}

macro_rules! impl_arithmetic {
    ($($operator:ident::$method:ident, $assign:ident::$assign_method:ident => $implementation:ident;)*) => {
        $(
            impl $operator for Mersenne61 {
                type Output = Mersenne61;

                #[inline]
                fn $method(self, rhs: Mersenne61) -> Mersenne61 {
                    self.$implementation(rhs)
                }
            }

            impl $operator<&Mersenne61> for Mersenne61 {
                type Output = Mersenne61;

                #[inline]
                fn $method(self, rhs: &Mersenne61) -> Mersenne61 {
                    self.$implementation(*rhs)
                }
            }

            impl $operator<Mersenne61> for &Mersenne61 {
                type Output = Mersenne61;

                #[inline]
                fn $method(self, rhs: Mersenne61) -> Mersenne61 {
                    self.$implementation(rhs)
                }
            }

            impl $operator<&Mersenne61> for &Mersenne61 {
                type Output = Mersenne61;

                #[inline]
                fn $method(self, rhs: &Mersenne61) -> Mersenne61 {
                    self.$implementation(*rhs)
                }
            }

            impl $assign for Mersenne61 {
                #[inline]
                fn $assign_method(&mut self, rhs: Mersenne61) {
                    *self = self.$implementation(rhs);
                }
            }

            impl $assign<&Mersenne61> for Mersenne61 {
                #[inline]
                fn $assign_method(&mut self, rhs: &Mersenne61) {
                    *self = self.$implementation(*rhs);
                }
            }
        )*
    };
}

impl_arithmetic! {
    Add::add, AddAssign::add_assign => sum;
    Sub::sub, SubAssign::sub_assign => difference;
    Mul::mul, MulAssign::mul_assign => product;
    Div::div, DivAssign::div_assign => quotient;
}

impl Neg for Mersenne61 {
    type Output = Self;

    fn neg(self) -> Self {
        Self(0) - self
    }
}

impl Neg for &Mersenne61 {
    type Output = Mersenne61;

    fn neg(self) -> Mersenne61 {
        -*self
    }
}

impl Zero for Mersenne61 {
    fn zero() -> Self {
        Self(0)
    }

    fn is_zero(&self) -> bool {
        self.0 == 0
    }
}

impl One for Mersenne61 {
    fn one() -> Self {
        Self(1)
    }
}

impl RefZero for Mersenne61 {
    fn ref_zero(&self) -> Self {
        Self(0)
    }
}

impl RefOne for Mersenne61 {
    fn ref_one(&self) -> Self {
        Self(1)
    }
}

impl Display for Mersenne61 {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> fmt::Result {
        match self.value() {
            Some(value) => Display::fmt(&value, formatter),
            None => formatter.pad("undefined"),
        }
    }
}

impl Complex<Mersenne61> {
    /// Whether no division by zero contributed to this value.
    ///
    /// ```rust
    /// use spenso::algebra::complex::Complex;
    /// use spenso::algebra::prime_field::Mersenne61;
    ///
    /// let [zero, one] = [0, 1].map(Mersenne61::new);
    /// let i = Complex::new(zero, one);
    /// assert!((Complex::new(one, zero) / i).is_defined());
    /// assert!(!(i / Complex::new(zero, zero)).is_defined());
    /// ```
    pub fn is_defined(&self) -> bool {
        self.re.is_defined() && self.im.is_defined()
    }
}

#[cfg(feature = "symbolica")]
const _: () = assert!(Mersenne64::PRIME == Mersenne61::MODULUS);

#[cfg(feature = "symbolica")]
impl Mersenne61 {
    fn reduce_integer(value: &Integer) -> Self {
        Self::new(value.to_finite_field(&FiniteField::<Mersenne64>::new(Mersenne64::new())))
    }

    /// The residue of `value`, which is undefined if the prime divides its denominator.
    fn reduce_rational(value: &Rational) -> Self {
        let numerator = Self::reduce_integer(value.numerator_ref());
        if *value.denominator_ref() == 1 {
            return numerator;
        }
        numerator / Self::reduce_integer(value.denominator_ref())
    }

    /// The product of the square roots of the prime factors of a positive `value`, or `None`
    /// if one of them has no root or `value` is too large to factor.
    ///
    /// Choosing one root for every prime extends the residues to a ring homomorphism on the
    /// square roots of all positive rationals. [`Self::sqrt`] of the whole value does not: 3
    /// has no root, so the root it finds for 18 is minus 3 times the one it finds for 2.
    fn reduce_integer_sqrt(value: &Integer) -> Option<Self> {
        // Primality tests are deterministic and factors are found quickly up to 64 bits.
        if value.significant_bits() > u64::from(u64::BITS) {
            return None;
        }
        value
            .factor()
            .into_iter()
            .try_fold(Self(1), |root, (prime, multiplicity)| {
                let prime = u64::try_from(prime).ok()?;
                let multiplicity = u64::try_from(multiplicity).ok()?;
                let root = root * Self::new(prime).pow(multiplicity / 2);
                if multiplicity % 2 == 0 {
                    return Some(root);
                }
                (prime < Self::MODULUS)
                    .then(|| Self::new(prime).sqrt())?
                    .map(|prime_root| root * prime_root)
            })
    }

    /// The square root of a positive rational, or `None` for another one and outside the
    /// domain of [`Self::reduce_integer_sqrt`].
    fn reduce_rational_sqrt(value: &Rational) -> Option<Self> {
        if value.is_zero() || value.is_negative() {
            return None;
        }
        Some(
            Self::reduce_integer_sqrt(value.numerator_ref())?
                / Self::reduce_integer_sqrt(value.denominator_ref())?,
        )
    }
}

#[cfg(feature = "symbolica")]
impl Complex<Mersenne61> {
    /// The residue of `atom` with the values that `variables` gives to its variables, or
    /// `None` if it has none.
    ///
    /// This is a ring homomorphism that commutes with complex conjugation, where variables
    /// are real: equal expressions have equal residues, so unequal residues prove that two
    /// expressions differ. The converse does not hold. Its domain are sums, products and
    /// integer powers (whose exponent magnitude fits in `usize`) of exact complex rationals,
    /// of variables with a value, of the conjugates of such expressions, and of half-integer
    /// powers of positive rationals whose numerator and denominator fit in 64 bits and whose
    /// prime factors of odd multiplicity are below [`Mersenne61::MODULUS`] and are squares
    /// modulo the prime. It gives `None` for everything else, such as a floating-point number
    /// or an unknown function, and if it would divide by zero.
    ///
    /// ```rust
    /// use spenso::algebra::complex::Complex;
    /// use spenso::algebra::prime_field::Mersenne61;
    /// use symbolica::prelude::*;
    ///
    /// let mass = symbol!("M");
    /// let at_five = |expression: Atom| {
    ///     Complex::reduce_atom(expression.as_view(), &|symbol| {
    ///         (symbol == mass).then(|| Mersenne61::new(5))
    ///     })
    /// };
    ///
    /// assert_eq!(at_five(parse!("(M + 1)^2")), at_five(parse!("M^2 + 2*M + 1")));
    /// assert_ne!(at_five(parse!("(M + 1)^2")), at_five(parse!("M^2 + 1")));
    /// assert_eq!(at_five(parse!("1/(M - 5)")), None);
    /// assert_eq!(at_five(parse!("M*N")), None);
    /// ```
    pub fn reduce_atom(
        atom: AtomView<'_>,
        variables: &impl Fn(Symbol) -> Option<Mersenne61>,
    ) -> Option<Self> {
        Self::reduce_atom_with(atom, variables, &|_| None)
    }

    /// Like [`Self::reduce_atom`], also reducing non-conjugation function calls through
    /// `functions`.
    ///
    /// `functions` is called for function atoms other than unary conjugation, allowing callers
    /// to resolve domain-specific symbolic constants directly without normalizing the
    /// expression first. It shares the same bounds as [`Self::reduce_atom`]: integer and
    /// half-integer exponents must have numerator magnitude fitting in `usize`, and radicands
    /// must have positive 64-bit numerator and denominator whose odd-multiplicity prime
    /// factors are below [`Mersenne61::MODULUS`] and quadratic residues.
    pub fn reduce_atom_with(
        atom: AtomView<'_>,
        variables: &impl Fn(Symbol) -> Option<Mersenne61>,
        functions: &impl Fn(FunView<'_>) -> Option<Self>,
    ) -> Option<Self> {
        let value = match atom {
            AtomView::Num(number) => match number.get_coeff_view() {
                CoefficientView::Natural(re, re_denominator, im, im_denominator) => {
                    let reduce_natural = |numerator: i64, denominator: i64| {
                        let numerator = Mersenne61::from_i64(numerator);
                        if denominator == 1 {
                            numerator
                        } else {
                            numerator / Mersenne61::from_i64(denominator)
                        }
                    };
                    Self::new(
                        reduce_natural(re, re_denominator),
                        reduce_natural(im, im_denominator),
                    )
                }
                CoefficientView::Large(re, im) => Self::new(
                    Mersenne61::reduce_rational(&re.to_rat()),
                    Mersenne61::reduce_rational(&im.to_rat()),
                ),
                CoefficientView::Indeterminate
                | CoefficientView::Infinity(_)
                | CoefficientView::Float(..)
                | CoefficientView::FiniteField(..)
                | CoefficientView::RationalPolynomial(_) => return None,
            },
            AtomView::Var(variable) => Self::new_re(variables(variable.get_symbol())?),
            AtomView::Add(sum) => sum.iter().try_fold(Self::zero(), |sum, term| {
                Some(sum + Self::reduce_atom_with(term, variables, functions)?)
            })?,
            AtomView::Mul(product) => product.iter().try_fold(Self::one(), |product, factor| {
                Some(product * Self::reduce_atom_with(factor, variables, functions)?)
            })?,
            AtomView::Pow(power) => {
                let exponent = Rational::try_from(power.get_exp()).ok()?;
                let base = if exponent.is_integer() {
                    Self::reduce_atom_with(power.get_base(), variables, functions)?
                } else if *exponent.denominator_ref() == 2 {
                    let base = Rational::try_from(power.get_base()).ok()?;
                    Self::new_re(Mersenne61::reduce_rational_sqrt(&base)?)
                } else {
                    return None;
                };
                let magnitude = usize::try_from(exponent.numerator_ref().abs()).ok()?;
                let value = pow::pow(base, magnitude);
                if exponent.is_negative() {
                    value.inv()
                } else {
                    value
                }
            }
            AtomView::Fun(function) => {
                if function.get_nargs() == 1
                    && [Symbol::CONJ, INBUILTS.conj].contains(&function.get_symbol())
                {
                    Self::reduce_atom_with(function.get(0), variables, functions)?.conj()
                } else {
                    functions(function)?
                }
            }
        };
        value.is_defined().then_some(value)
    }
}

#[cfg(test)]
mod tests {
    use std::ops::{Add, Div, Mul, Sub};

    use super::*;

    const SAMPLES: [u64; 8] = [
        0,
        1,
        2,
        (1 << 31) + 11,
        0x0123_4567_89ab_cdef,
        Mersenne61::MODULUS / 2,
        Mersenne61::MODULUS - 2,
        Mersenne61::MODULUS - 1,
    ];

    #[test]
    fn residues_of_integers() {
        assert_eq!(Mersenne61::new(Mersenne61::MODULUS), Mersenne61::new(0));
        assert_eq!(Mersenne61::new(2 * Mersenne61::MODULUS), Mersenne61::new(0));
        assert_eq!(Mersenne61::new(1 << 61), Mersenne61::new(1));
        // u64::MAX is an integer here, not the marker of an undefined value.
        assert_eq!(Mersenne61::new(u64::MAX).value(), Some(7));
        assert_eq!(Mersenne61::from_i64(-1), -Mersenne61::new(1));
        assert_eq!(Mersenne61::from_i64(i64::MAX).value(), Some(3));
        // -2^63 is -4 modulo the prime.
        assert_eq!(Mersenne61::from_i64(i64::MIN), Mersenne61::from_i64(-4));
        assert_eq!(Mersenne61::UNDEFINED.value(), None);
        assert_eq!(Mersenne61::default(), Mersenne61::zero());
        assert_eq!(Mersenne61::new(12).to_string(), "12");
        assert_eq!(Mersenne61::UNDEFINED.to_string(), "undefined");
    }

    #[test]
    fn field_laws() {
        let modulus = u128::from(Mersenne61::MODULUS);
        for a in SAMPLES {
            let x = Mersenne61::new(a);
            assert_eq!(x - x, Mersenne61::zero());
            assert_eq!(x + (-x), Mersenne61::zero());
            assert_eq!(-&x, -x);
            for b in SAMPLES {
                let y = Mersenne61::new(b);
                let expected = |value: u128| Some((value % modulus) as u64);
                assert_eq!((x + y).value(), expected(u128::from(a) + u128::from(b)));
                assert_eq!((x * y).value(), expected(u128::from(a) * u128::from(b)));
                assert_eq!(x - y, -(y - x));
                for c in SAMPLES.map(Mersenne61::new) {
                    assert_eq!((x + y) * c, x * c + y * c);
                    assert_eq!((x * y) * c, x * (y * c));
                }
            }
            if a != 0 {
                assert_eq!(x * x.inverse(), Mersenne61::one());
                assert_eq!(x / x, Mersenne61::one());
            }
        }
    }

    #[test]
    fn powers() {
        let three = Mersenne61::new(3);
        assert_eq!(three.pow(0), Mersenne61::one());
        assert_eq!(three.pow(5), Mersenne61::new(243));
        assert_eq!(three.pow(Mersenne61::MODULUS - 1), Mersenne61::one());
        assert_eq!(three.pow(Mersenne61::MODULUS), three);
        assert_eq!(Mersenne61::zero().pow(0), Mersenne61::one());
        assert_eq!(Mersenne61::zero().pow(3), Mersenne61::zero());
        assert_eq!(Mersenne61::UNDEFINED.pow(0), Mersenne61::UNDEFINED);
    }

    #[test]
    fn square_roots() {
        assert_eq!(
            Mersenne61::new(2).sqrt(),
            Some(Mersenne61::new(1 << 31)),
            "2^62 is 2 modulo the prime"
        );
        assert_eq!(Mersenne61::zero().sqrt(), Some(Mersenne61::zero()));
        assert_eq!(Mersenne61::one().sqrt(), Some(Mersenne61::one()));
        for non_residue in [3, 7, Mersenne61::MODULUS - 1] {
            assert_eq!(Mersenne61::new(non_residue).sqrt(), None);
        }
        assert_eq!(Mersenne61::UNDEFINED.sqrt(), None);
        for square in SAMPLES.map(|value| Mersenne61::new(value).pow(2)) {
            assert_eq!(square.sqrt().unwrap().pow(2), square);
        }
    }

    #[test]
    fn undefined_values_absorb() {
        fn results<'a, T>(a: &'a T, b: &'a T) -> [T; 4]
        where
            &'a T: Add<Output = T> + Sub<Output = T> + Mul<Output = T> + Div<Output = T>,
        {
            [a + b, a - b, a * b, a / b]
        }

        let undefined = Mersenne61::UNDEFINED;
        assert_eq!(Mersenne61::zero().inverse(), undefined);
        assert_eq!(undefined.inverse(), undefined);
        assert_eq!(-undefined, undefined);
        assert!(!undefined.is_zero());
        assert_eq!(undefined.ref_zero(), Mersenne61::zero());
        for value in SAMPLES.map(Mersenne61::new) {
            assert_eq!(value / Mersenne61::zero(), undefined);
            for result in results(&value, &undefined)
                .into_iter()
                .chain(results(&undefined, &value))
            {
                assert_eq!(result, undefined);
            }
            let mut assigned = [value; 4];
            assigned[0] += undefined;
            assigned[1] -= &undefined;
            assigned[2] *= undefined;
            assigned[3] /= &undefined;
            assert_eq!(assigned, [undefined; 4]);
        }

        let complex = |re, im| Complex::new(Mersenne61::new(re), Mersenne61::new(im));
        let pole = complex(1, 2) / complex(0, 0);
        assert!(!pole.is_defined() && !complex(0, 0).inv().is_defined());
        for partial in [
            pole,
            Complex::new(undefined, Mersenne61::zero()),
            Complex::new(Mersenne61::zero(), undefined),
        ] {
            assert!(!partial.is_defined());
            assert!(!partial.conj().is_defined());
            for value in [complex(0, 0), complex(3, 0), complex(0, 5), complex(3, 5)] {
                for result in results(&value, &partial)
                    .into_iter()
                    .chain(results(&partial, &value))
                {
                    assert!(!result.is_defined());
                }
            }
        }
    }

    #[test]
    fn complex_residues_form_a_field_with_frobenius_conjugation() {
        for re in SAMPLES {
            for im in SAMPLES {
                let value = Complex::new(Mersenne61::new(re), Mersenne61::new(im));
                if !value.is_zero() {
                    assert_eq!(value * value.inv(), Complex::one());
                    assert_eq!(value / value, Complex::one());
                }
                let mut frobenius = Complex::<Mersenne61>::one();
                for bit in (0..Mersenne61::BITS).rev() {
                    frobenius = frobenius * frobenius;
                    if Mersenne61::MODULUS >> bit & 1 == 1 {
                        frobenius *= value;
                    }
                }
                assert_eq!(frobenius, value.conj());
            }
        }
    }
}

#[cfg(all(test, feature = "symbolica"))]
mod reduction_tests {
    use symbolica::atom::{Atom, AtomCore};
    use symbolica::{function, parse, symbol};

    use super::*;

    fn reduce(atom: &Atom) -> Option<Complex<Mersenne61>> {
        let values = ["x", "y"]
            .map(|name| symbol!(name))
            .into_iter()
            .zip([5, 11]);
        Complex::reduce_atom(atom.as_view(), &|symbol| {
            values
                .clone()
                .find_map(|(name, value)| (name == symbol).then(|| Mersenne61::new(value)))
        })
    }

    fn real(value: i64) -> Complex<Mersenne61> {
        Complex::new_re(Mersenne61::from_i64(value))
    }

    #[test]
    fn rational_expressions_reduce_to_their_residues() {
        let i = Complex::<Mersenne61>::i();
        for (expression, expected) in [
            (parse!("0"), real(0)),
            (parse!("-3"), real(-3)),
            (Atom::i(), i),
            (parse!("(2+3*x)^2"), real(289)),
            (parse!("1/x - y/55"), real(0)),
            (parse!("x^(-2)*y"), real(11) / real(25)),
            ((Atom::i() * 2 + 1).pow(-1), (real(1) + i * real(2)).inv()),
            (parse!("2305843009213693952"), real(1)),
            // Large rationals on both sides and an imaginary one.
            (
                parse!("-100000000000000000000000000000000000007"),
                -(real(10).pow(38) + real(7)),
            ),
            (
                parse!("3/100000000000000000000000000000000000001"),
                real(3) / (real(10).pow(38) + real(1)),
            ),
            (
                Atom::i() * parse!("100000000000000000000000000000000000001/7"),
                i * (real(10).pow(38) + real(1)) / real(7),
            ),
        ] {
            assert_eq!(reduce(&expression), Some(expected), "{expression}");
        }
    }

    #[test]
    fn conjugation_is_compatible() {
        let value = parse!("x^2") * Atom::i() + parse!("2^(1/2)");
        let residue = reduce(&value).unwrap();
        assert_ne!(residue, residue.conj());
        for conj in [INBUILTS.conj, Symbol::CONJ] {
            assert_eq!(reduce(&function!(conj, &value)), Some(residue.conj()));
            assert_eq!(reduce(&function!(conj, parse!("x"))), Some(real(5)));
            assert_eq!(reduce(&function!(conj, parse!("z"))), None);
        }
    }

    #[test]
    fn square_roots_respect_the_identities_between_them() {
        let root = |radicand: i64| {
            let root = Atom::num(radicand).pow(Atom::num(1) / Atom::num(2));
            reduce(&root)
        };
        let two = root(2).unwrap();
        assert_eq!(two, real(1 << 31));
        assert_eq!(root(8), Some(real(2) * two));
        // 3 and 7 are no squares modulo the prime, so a root of the residue of 18 or 98 would
        // have the wrong sign.
        assert_eq!(root(18), Some(real(3) * two));
        assert_eq!(root(98), Some(real(7) * two));
        assert_ne!(
            Mersenne61::new(18).sqrt(),
            Mersenne61::new(2)
                .sqrt()
                .map(|root| Mersenne61::new(3) * root)
        );
        for (expression, expected) in [
            ("(1/8)^(1/2)", (real(2) * two).inv()),
            ("2^(-1/2)", two.inv()),
            ("2^(-3/2)", (real(2) * two).inv()),
            ("2^(5/2)", real(4) * two),
            ("(9/2)^(1/2)", real(3) / two),
            ("(2/9)^(-3/2)", (two / real(3)).pow(3).inv()),
        ] {
            assert_eq!(reduce(&parse!(expression)), Some(expected), "{expression}");
        }
        // The same rules on the integers themselves, which Symbolica may have rewritten above.
        let integer_root = |value: u64| Mersenne61::reduce_integer_sqrt(&Integer::from(value));
        let root_two = Mersenne61::new(1 << 31);
        assert_eq!(integer_root(18), Some(Mersenne61::new(3) * root_two));
        assert_eq!(integer_root(1), Some(Mersenne61::one()));
        let prime = (1 << 31) - 1;
        assert_eq!(integer_root(prime * prime), Some(Mersenne61::new(prime)));
        assert_eq!(integer_root(3), None);
        assert_eq!(integer_root(Mersenne61::MODULUS), None);
        assert_eq!(
            Mersenne61::reduce_integer_sqrt(&Integer::from(2).pow(64)),
            None,
            "a radicand of more than 64 bits is not factored"
        );
        let rational_root = |numerator: i64, denominator: i64| {
            Mersenne61::reduce_rational_sqrt(&Rational::from((numerator, denominator)))
        };
        assert_eq!(
            rational_root(1, 8),
            Some((Mersenne61::new(2) * root_two).inverse())
        );
        assert_eq!(rational_root(-1, 2), None);
        assert_eq!(rational_root(0, 1), None);
    }

    #[test]
    fn expressions_outside_the_domain_have_no_residue() {
        for expression in [
            "3^(1/2)",
            "7^(1/2)",
            "6^(1/2)",
            "2^(1/3)",
            "x^(1/2)",
            "2^x",
            "1/(x-5)",
            "0.5",
            "0.5*x",
            "1/2305843009213693951",
            "z",
            "x*z",
            "reduction_test_f(x)",
            "conj(x,y)",
        ] {
            assert_eq!(reduce(&parse!(expression)), None, "{expression}");
        }
        // A vanishing factor does not hide a vanishing denominator.
        assert_eq!(reduce(&parse!("(x-5)*(y-11)^(-1)")), None);

        // Roots of other numbers are in the domain only as far as Symbolica writes them as roots
        // of positive ones.
        let half = Atom::num(1) / Atom::num(2);
        assert_eq!(reduce(&(Atom::i() + 1).pow(&half)), None);
        let i = Complex::i();
        assert_eq!(Atom::num(-1).pow(&half), Atom::i());
        assert_eq!(reduce(&Atom::num(-1).pow(&half)), Some(i));
        assert_eq!(reduce(&Atom::num(-2).pow(&half)), Some(i * real(1 << 31)));
    }
}
