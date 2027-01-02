//! Truncated Taylor series over a ring of numbers with error bounds: dyadic ones, which are exact up
//! to a limited size, or binary64 ones.

use std::ops::Neg;

use smallvec::{SmallVec, smallvec};

use super::bounded_float::BoundedFloat;
use super::dyadic::Dyadic;
use super::dyadic_ball::{DyadicBall, Rounded};
use super::wide_float::TaylorShape;
use crate::utils::{F, FloatLike};

/// The numbers of a [`RingSeries`].
pub(super) trait RingElement: Clone + Neg<Output = Self> {
    /// The integer `n`.
    fn integer(n: usize) -> Self;

    /// Whether this is certainly zero.
    fn is_zero(&self) -> bool;

    /// Whether the approximate value of this number exceeds that of `rhs`, whatever their errors.
    fn exceeds(&self, rhs: &Self) -> bool;

    /// The product `self · rhs`.
    fn product(&self, rhs: &Self) -> Self;

    /// Adds `rhs`.
    fn add(&mut self, rhs: Self);
}

/// A truncated Taylor series in the variables of its [`TaylorShape`] with coefficients in the ring
/// `R`.
#[derive(Clone, Debug)]
pub(super) struct RingSeries<'s, R> {
    shape: &'s TaylorShape<'s>,
    coefficients: SmallVec<[R; 4]>,
}

/// A series whose coefficients are exact up to a limited size, and enclosed beyond.
pub(super) type EnclosedSeries<'s> = RingSeries<'s, DyadicBall>;

/// A series with binary64 coefficients and their error bounds.
pub(super) type BoundedSeries<'s> = RingSeries<'s, BoundedFloat>;

impl<'s, R: RingElement> RingSeries<'s, R> {
    fn new(shape: &'s TaylorShape<'s>, coefficients: SmallVec<[R; 4]>) -> Self {
        assert_eq!(
            coefficients.len(),
            shape.degrees.len(),
            "a series has one coefficient per monomial of its shape"
        );
        Self {
            shape,
            coefficients,
        }
    }

    /// The constant integer `n`.
    pub(super) fn integer(shape: &'s TaylorShape<'s>, n: usize) -> Self {
        let mut coefficients = smallvec![R::integer(0); shape.degrees.len()];
        coefficients[0] = R::integer(n);
        Self::new(shape, coefficients)
    }

    /// The constant Taylor coefficient.
    pub(super) fn value(&self) -> &R {
        &self.coefficients[0]
    }

    /// The sum `self + rhs`.
    pub(super) fn sum(mut self, rhs: Self) -> Self {
        for (coefficient, rhs) in self.coefficients.iter_mut().zip(rhs.coefficients) {
            coefficient.add(rhs);
        }
        self
    }

    /// The difference `self - rhs`.
    pub(super) fn difference(mut self, rhs: Self) -> Self {
        for (coefficient, rhs) in self.coefficients.iter_mut().zip(rhs.coefficients) {
            coefficient.add(-rhs);
        }
        self
    }

    /// The product `self · rhs`, which skips the vanishing coefficients of sparse factors.
    pub(super) fn product(&self, rhs: &Self) -> Self {
        let mut product: SmallVec<[R; 4]> = self
            .coefficients
            .iter()
            .map(|coefficient| coefficient.product(rhs.value()))
            .collect();
        for (target, products) in product.iter_mut().zip(&self.shape.products) {
            for &(i, j) in products {
                if self.coefficients[i].is_zero() || rhs.coefficients[j].is_zero() {
                    continue;
                }
                target.add(self.coefficients[i].product(&rhs.coefficients[j]));
            }
        }
        Self::new(self.shape, product)
    }

    /// The power `self^exponent`, which is one for a vanishing `exponent`, by repeated squaring.
    pub(super) fn powi(&self, mut exponent: usize) -> Self {
        let mut square = self.clone();
        let mut power: Option<Self> = None;
        while exponent > 0 {
            if !exponent.is_multiple_of(2) {
                power = Some(match power {
                    Some(power) => power.product(&square),
                    None => square.clone(),
                });
            }
            exponent /= 2;
            if exponent > 0 {
                square = square.product(&square);
            }
        }
        power.unwrap_or_else(|| Self::integer(self.shape, 1))
    }
}

impl<'s> EnclosedSeries<'s> {
    /// The series of the floats `coefficients`, whose sums and products take at most `budget` bits,
    /// or `None` if one of them is not finite, see [`Dyadic::from_float`].
    pub(super) fn from_floats<T: FloatLike>(
        shape: &'s TaylorShape<'s>,
        coefficients: &[F<T>],
        budget: u64,
    ) -> Option<Self> {
        let coefficients = coefficients
            .iter()
            .map(|value| Some(DyadicBall::exact(Dyadic::from_float(value)?, budget)))
            .collect::<Option<_>>()?;
        Some(Self::new(shape, coefficients))
    }

    /// The coefficients of the quotient `self / denominator`, each rounded by `round`, or `None` if
    /// the budget leaves one of them open, see [`DyadicBall::ratio`].
    pub(super) fn quotient<Q: Rounded>(
        &self,
        denominator: &Self,
        round: impl Fn(&Dyadic, &Dyadic) -> Option<Q>,
    ) -> Option<Vec<Q>> {
        self.fractions(denominator)
            .iter()
            .map(|(numerator, denominator)| numerator.ratio(denominator, &round))
            .collect()
    }

    /// The numerators and denominators of the coefficients `q_p = w_p/d₀^{|p|+1}` of the quotient
    /// `q = n/d` of `n = self` and `d = denominator`, for the components `p` of total degree `|p|`.
    ///
    /// `n = d q` gives `w₀ = n₀` and, in order of increasing degree,
    /// `w_p = d₀^{|p|} n_p - Σ_{i·j=p, j≠0} d₀^{|p|-1-|i|} d_j w_i`: neither a remainder nor a lower
    /// component rounds before a later term cancels it, and the quotient of proportional series
    /// keeps exactly vanishing derivatives. Vanishing components take no power of `d₀`, whose bits
    /// grow with the degree.
    ///
    /// A long division that rounds the scaled quotient `u = d₀ q` loses the remainders of its
    /// division by `d₀`: along `d = 3 + 2^52 t` and `n = 3·2^-104 + (3 + 2^-50) t + (2^52 + 1) t²`,
    /// with `q = 2^-104 + (1 + 2^-52) t + O(t³)`, binary64 would round `u₁ = 3(1 + 2^-52)` and
    /// leave `q₂ = 1/9`, where `w₁ = 9(1 + 2^-52)` takes more than 53 bits and
    /// `w₂ = 9(2^52 + 1) - 2^52 w₁` vanishes exactly.
    pub(super) fn fractions(&self, denominator: &Self) -> Vec<(DyadicBall, DyadicBall)> {
        /// Extends the `powers` of `base` up to `base^exponent`.
        fn extend_powers(powers: &mut Vec<DyadicBall>, base: &DyadicBall, exponent: usize) {
            while powers.len() <= exponent {
                powers.push(powers[powers.len() - 1].product(base));
            }
        }
        let shape = self.shape;
        let leading = denominator.value();
        let mut powers = vec![DyadicBall::integer(1)];
        let mut scaled = self.coefficients.clone();
        for &p in &shape.by_degree {
            let degree = shape.degrees[p];
            let mut sum = self.coefficients[p].clone();
            if degree > 0 && !sum.is_zero() {
                extend_powers(&mut powers, leading, degree);
                sum = sum.product(&powers[degree]);
            }
            for &(i, j) in &shape.products[p] {
                let factor = &denominator.coefficients[j];
                if scaled[i].is_zero() || factor.is_zero() {
                    continue;
                }
                // `i·j = p` with a non-constant `j` has `|i| < |p|`.
                let exponent = degree - 1 - shape.degrees[i];
                extend_powers(&mut powers, leading, exponent);
                sum.add(-powers[exponent].product(factor).product(&scaled[i]));
            }
            scaled[p] = sum;
        }
        scaled
            .into_iter()
            .zip(&shape.degrees)
            .map(|(scaled, &degree)| {
                if scaled.is_zero() {
                    return (scaled, leading.clone());
                }
                extend_powers(&mut powers, leading, degree + 1);
                (scaled, powers[degree + 1].clone())
            })
            .collect()
    }
}

impl<'s> BoundedSeries<'s> {
    /// The series of the binary64 `coefficients`, exactly, or `None` if one of them is not finite.
    pub(super) fn from_binary64(
        shape: &'s TaylorShape<'s>,
        coefficients: impl Iterator<Item = f64>,
    ) -> Option<Self> {
        let coefficients = coefficients
            .map(|value| value.is_finite().then(|| BoundedFloat::exact(value)))
            .collect::<Option<_>>()?;
        Some(Self::new(shape, coefficients))
    }

    /// The quotient by long division, `q_p = (n_p - Σ_{i·j=p, j≠0} q_i d_j)/d₀` for
    /// `n = self` and `d = denominator`.
    pub(super) fn quotient(&self, denominator: &Self) -> Self {
        let shape = self.shape;
        let mut quotient = self.clone();
        for &p in &shape.by_degree {
            let mut remainder = self.coefficients[p];
            for &(i, j) in &shape.products[p] {
                let factor = &denominator.coefficients[j];
                if quotient.coefficients[i].is_zero() || factor.is_zero() {
                    continue;
                }
                remainder.add(-quotient.coefficients[i].product(factor));
            }
            quotient.coefficients[p] = remainder.quotient(denominator.value());
        }
        quotient
    }

    /// The coefficients, if all of them are accurate, see [`BoundedFloat::certified`].
    pub(super) fn certified(&self) -> Option<SmallVec<[f64; 4]>> {
        self.coefficients
            .iter()
            .map(BoundedFloat::certified)
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use itertools::Itertools;
    use rug::Rational;
    use symbolica::domains::dual::HyperDual;

    use super::*;
    use crate::subtraction::DamperNumber;
    use crate::utils::hyperdual_utils::{mixed_derivative_shape, simple_n_deriv_shape};

    /// Powers by repeated squaring match repeated products, in two variables and exactly.
    #[test]
    fn powers_are_repeated_products() {
        let like = HyperDual::<F<f64>>::new(mixed_derivative_shape(&[2, 1]));
        let shape = TaylorShape::new(&like);
        let coefficients = (0..like.values.len())
            .map(|slot| F((0.3 - slot as f64) * 2.0_f64.powi([-900, 0, 800][slot % 3])))
            .collect_vec();
        let series = EnclosedSeries::from_floats(&shape, &coefficients, u64::MAX).unwrap();
        let mut expected = EnclosedSeries::integer(&shape, 1);
        for exponent in 0..=9 {
            let power = series.powi(exponent);
            for (mut actual, expected) in power.coefficients.into_iter().zip(&expected.coefficients)
            {
                actual.add(-expected.clone());
                assert!(actual.is_zero());
            }
            expected = expected.product(&series);
        }
    }

    /// A constant denominator of any number of variables and orders needs no power beyond the
    /// first one, whatever the gap between its summands.
    #[test]
    fn vanishing_derivatives_take_no_powers_of_the_denominator() {
        let like = HyperDual::<F<f64>>::new(simple_n_deriv_shape(60));
        let shape = TaylorShape::new(&like);
        let denominator = EnclosedSeries::integer(&shape, 3);
        let quotient = EnclosedSeries::integer(&shape, 1)
            .quotient(&denominator, |n, d| {
                // The denominator stays 3, rather than a power of it.
                assert_eq!(
                    d.ratio::<f64>(&Dyadic::power_of_two(0).unwrap()),
                    Some(F(3.0))
                );
                n.ratio::<f64>(d)
            })
            .unwrap();
        assert_eq!(quotient[0], F(1.0 / 3.0));
        assert!(quotient[1..].iter().all(|coefficient| coefficient.0 == 0.0));
    }

    /// Every certified coefficient of the quotient lies within its error bound of the exact one.
    #[test]
    fn bounded_quotients_match_exact_ones() {
        let like = HyperDual::<F<f64>>::new(mixed_derivative_shape(&[2, 2]));
        let shape = TaylorShape::new(&like);
        let slots = like.monomials().len();
        let series = |seed: usize| {
            (0..slots)
                .map(|slot| F(1.0 + ((7 * slot + 5 * seed) % 11) as f64 / 3.0))
                .collect_vec()
        };
        let bounded = |values: &[F<f64>]| {
            BoundedSeries::from_binary64(&shape, values.iter().map(|value| value.0)).unwrap()
        };
        for seed in 0..20 {
            let [numerator, denominator] = [series(seed), series(seed + 3)];
            let [exact_numerator, exact_denominator] = [&numerator, &denominator]
                .map(|values| EnclosedSeries::from_floats(&shape, values, u64::MAX).unwrap());
            let exact = exact_numerator
                .quotient(&exact_denominator, Dyadic::ratio::<f64>)
                .unwrap();
            let quotient = bounded(&numerator).quotient(&bounded(&denominator));
            for (actual, expected) in quotient.coefficients.iter().zip(&exact) {
                if let Some(value) = actual.certified() {
                    let error = Rational::from_f64(value).unwrap()
                        - Rational::from_f64(expected.0).unwrap();
                    assert!(error.abs().to_f64() <= 1.2e-13 * expected.0.abs());
                }
            }
            assert!(quotient.coefficients[0].certified().is_some());
        }
    }
}
