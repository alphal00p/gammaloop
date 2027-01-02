//! Dyadic numbers of limited size with rigorous error bounds, which decide how a quotient rounds
//! without always taking its exact value, see [`EnclosedSeries`](super::ring_series::EnclosedSeries).

use std::ops::Neg;

use itertools::Itertools;
use rug::Integer;
use smallvec::{SmallVec, smallvec};
use symbolica::domains::float::Numeric;

use super::dyadic::{Dyadic, exponent_sum};
use super::ring_series::RingElement;
use crate::utils::{F, FloatLike};

/// The bits which a [`DyadicBall`] stores at most, in the order in which an evaluation tries them.
/// They include [`MERGED_BINARY_GAP`](super::dyadic::MERGED_BINARY_GAP) bits of overhead for every
/// limb beside its mantissa, see [`Dyadic::truncated`].
///
/// The first one holds every number of an ordinary evaluation exactly. Exact powers can be far
/// larger, by the bits of a mantissa or by the number of limbs: `(1 + 2^8192 + 2^8388608)^1024` has
/// more than half a million of them. The last one takes at most 256 limbs, so a product takes at
/// most `2^16` products of limbs.
pub(super) const BUDGETS: [u64; 2] = [1 << 16, LARGEST_BUDGET];

/// The last of the [`BUDGETS`].
const LARGEST_BUDGET: u64 = 1 << 20;

/// A rounded quotient.
pub(super) trait Rounded {
    /// Whether this is the same number as `rhs`, with the same sign of a zero.
    fn is_identical(&self, rhs: &Self) -> bool;
}

impl<T: FloatLike> Rounded for F<T> {
    fn is_identical(&self, rhs: &Self) -> bool {
        let limbs = [self, rhs].map(|value| value.0.double_double_limbs());
        if let [Some(limbs), Some(rhs)] = limbs {
            return limbs.map(f64::to_bits) == rhs.map(f64::to_bits);
        }
        // Any other value is exact in its own precision.
        let [value, rhs] = [self, rhs].map(|value| value.0.mpfr_enclosure(value.get_precision()).0);
        value == rhs && value.is_sign_negative() == rhs.is_sign_negative()
    }
}

/// A mantissa and its binary exponent.
impl<T: FloatLike> Rounded for (F<T>, i128) {
    fn is_identical(&self, rhs: &Self) -> bool {
        self.1 == rhs.1 && self.0.is_identical(&rhs.0)
    }
}

/// The numbers within `2^error` of the `center`, or the `center` alone without an `error`.
#[derive(Clone, Debug)]
struct Enclosure {
    center: Dyadic,
    error: Option<i128>,
}

/// The exponent of a bound on the sum of an `error` and of `2^exponent`, or `None` beyond the
/// exponents of a [`Dyadic`].
fn joined(error: Option<i128>, exponent: i128) -> Option<i128> {
    match error {
        Some(error) => exponent_sum(error.max(exponent), 1),
        None => Some(exponent),
    }
}

/// Every operation is `None` beyond the exponents of a [`Dyadic`].
impl Enclosure {
    /// This number with a center of at most `budget` bits.
    fn within(self, budget: u64) -> Option<Self> {
        let (center, rest) = self.center.truncated(budget)?;
        let error = match rest {
            Some(rest) => Some(joined(self.error, rest)?),
            None => self.error,
        };
        Some(Self { center, error })
    }

    /// The product `self · rhs`.
    fn product(&self, rhs: &Self) -> Option<Self> {
        let center = self.center.product(&rhs.center)?;
        // |xy - XY| ≤ |x| δy + |y| δx + δx δy
        let terms = [
            (self.center.top(), rhs.error),
            (rhs.center.top(), self.error),
            (self.error, rhs.error),
        ];
        let mut error = None;
        for term in terms {
            if let (Some(x), Some(y)) = term {
                error = Some(joined(error, exponent_sum(x, y)?)?);
            }
        }
        Some(Self { center, error })
    }

    /// The sum `self + rhs`.
    fn sum(self, rhs: Self) -> Option<Self> {
        let error = match rhs.error {
            Some(error) => Some(joined(self.error, error)?),
            None => self.error,
        };
        let center = self.center.sum(rhs.center)?;
        Some(Self { center, error })
    }

    /// The smallest and the largest number.
    fn ends(&self) -> Option<SmallVec<[Dyadic; 2]>> {
        let Some(error) = self.error else {
            return Some(smallvec![self.center.clone()]);
        };
        let radius = Dyadic::power_of_two(error)?;
        [-radius.clone(), radius]
            .into_iter()
            .map(|offset| self.center.clone().sum(offset))
            .collect()
    }
}

/// A real number, which is exact unless that takes more bits than its budget. Beyond the budget,
/// it keeps its leading bits, among them limbs at any distance, and a bound on its error.
///
/// Beyond the exponents of a [`Dyadic`], the number is unknown.
#[derive(Clone, Debug)]
pub(super) struct DyadicBall {
    enclosure: Option<Enclosure>,
    /// The bits that results take at most, the fewest of all operands.
    budget: u64,
}

impl DyadicBall {
    /// `value` itself, with a `budget` for the results that it enters.
    pub(super) fn exact(value: Dyadic, budget: u64) -> Self {
        let enclosure = Some(Enclosure {
            center: value,
            error: None,
        });
        Self { enclosure, budget }
    }

    /// The quotient `self / denominator`, rounded by `round`, which has to be monotonic in the
    /// quotient, such as [`Dyadic::ratio`].
    ///
    /// Where the operands have errors, all quotients between the ends have to round to the identical
    /// number, up to the sign of a zero. Otherwise, the quotient is `None`: a larger budget can
    /// decide it, but no approximate quotient takes its place. That leaves an exact tie open, and
    /// also a cancellation down to zero.
    ///
    /// Also `None` for an unknown number, and for a denominator that may vanish without being zero.
    pub(super) fn ratio<Q: Rounded>(
        &self,
        denominator: &Self,
        round: impl Fn(&Dyadic, &Dyadic) -> Option<Q>,
    ) -> Option<Q> {
        let numerator = self.enclosure.as_ref()?;
        let denominator = denominator.enclosure.as_ref()?;
        let nearest = round(&numerator.center, &denominator.center)?;
        if numerator.error.is_none() && denominator.error.is_none() {
            return Some(nearest);
        }
        let [numerators, denominators] = [numerator.ends()?, denominator.ends()?];
        let may_vanish = denominators.iter().any(Dyadic::is_zero)
            || !denominators.iter().map(Dyadic::is_negative).all_equal();
        if may_vanish {
            return None;
        }
        numerators
            .iter()
            .cartesian_product(&denominators)
            .all(|(n, d)| round(n, d).is_some_and(|end| end.is_identical(&nearest)))
            .then_some(nearest)
    }

    /// The exact value, or `None` where this number has an error.
    #[cfg(test)]
    pub(super) fn exact_value(&self) -> Option<&Dyadic> {
        self.enclosure
            .as_ref()
            .filter(|enclosure| enclosure.error.is_none())
            .map(|enclosure| &enclosure.center)
    }
}

impl Neg for DyadicBall {
    type Output = Self;

    fn neg(mut self) -> Self {
        self.enclosure = self.enclosure.map(|Enclosure { center, error }| Enclosure {
            center: -center,
            error,
        });
        self
    }
}

impl RingElement for DyadicBall {
    fn integer(n: usize) -> Self {
        Self::exact(Dyadic::from(Integer::from(n)), LARGEST_BUDGET)
    }

    fn is_zero(&self) -> bool {
        self.enclosure
            .as_ref()
            .is_some_and(|enclosure| enclosure.error.is_none() && enclosure.center.is_zero())
    }

    /// Compares the centers, whatever their errors.
    fn exceeds(&self, rhs: &Self) -> bool {
        let centers = self.enclosure.as_ref().zip(rhs.enclosure.as_ref());
        centers
            .and_then(|(x, y)| x.center.clone().sum(-y.center.clone()))
            .is_some_and(|difference| !difference.is_zero() && !difference.is_negative())
    }

    fn product(&self, rhs: &Self) -> Self {
        let budget = self.budget.min(rhs.budget);
        let factors = self.enclosure.as_ref().zip(rhs.enclosure.as_ref());
        Self {
            enclosure: factors
                .and_then(|(x, y)| x.product(y))
                .and_then(|product| product.within(budget)),
            budget,
        }
    }

    fn add(&mut self, rhs: Self) {
        self.budget = self.budget.min(rhs.budget);
        let summands = self.enclosure.take().zip(rhs.enclosure);
        self.enclosure = summands
            .and_then(|(x, y)| x.sum(y))
            .and_then(|sum| sum.within(self.budget));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::{ArbPrec, f128};

    /// The sum of the powers of two of the `exponents`, with a `budget`.
    fn powers_of_two(exponents: &[i128], budget: u64) -> DyadicBall {
        let mut sum = Dyadic::zero(false);
        for &exponent in exponents {
            sum = sum.sum(Dyadic::power_of_two(exponent).unwrap()).unwrap();
        }
        DyadicBall::exact(sum, budget)
    }

    /// `base^(2^squarings)`.
    fn squared(base: DyadicBall, squarings: usize) -> DyadicBall {
        (0..squarings).fold(base, |power, _| power.product(&power))
    }

    /// Whether the numbers of `ball` include `value`.
    fn encloses(ball: &DyadicBall, value: &Dyadic) -> bool {
        let enclosure = ball.enclosure.as_ref().unwrap();
        let ends = enclosure.ends().unwrap();
        let below = |x: &Dyadic, y: &Dyadic| !y.clone().sum(-x.clone()).unwrap().is_negative();
        below(&ends[0], value) && below(value, &ends[ends.len() - 1])
    }

    /// Sums, differences and products beyond the budget enclose the exact ones, of both signs.
    #[test]
    fn enclosures_hold() {
        let exact = |digits: usize, exponents: &[i128]| {
            let digits = DyadicBall::integer(digits);
            squared(digits.product(&powers_of_two(exponents, u64::MAX)), 3)
        };
        let numbers = [
            exact(12_345_677, &[0, 9_000]),
            -exact(7_654_321, &[-20_000, 5, 9_001]),
            exact(3, &[-1]),
        ];
        let narrow = |value: &DyadicBall, budget: u64| DyadicBall {
            enclosure: value
                .enclosure
                .clone()
                .and_then(|value| value.within(budget)),
            budget,
        };
        let mut inexact = 0;
        for budget in [4_160, 8_300, 20_000] {
            for x in &numbers {
                for y in &numbers {
                    for y in [y.clone(), -y.clone()] {
                        let mut sum = x.clone();
                        sum.add(y.clone());
                        let product = x.product(&y);
                        let [narrow_x, narrow_y] = [x, &y].map(|value| narrow(value, budget));
                        let mut narrow_sum = narrow_x.clone();
                        narrow_sum.add(narrow_y.clone());
                        let narrow_product = narrow_x.product(&narrow_y);
                        for (narrow, exact) in [(narrow_sum, sum), (narrow_product, product)] {
                            inexact += usize::from(narrow.exact_value().is_none());
                            assert!(encloses(&narrow, exact.exact_value().unwrap()));
                        }
                    }
                }
            }
        }
        assert!(inexact > 50);
    }

    /// Powers of sparse sums and of long mantissas stay within the budget, and still decide
    /// quotients: `S^1024` of `S = 1 + 2^8192 + 2^8388608` would have more than half a million
    /// limbs, and `3^(2^34)` would take 27 billion bits.
    #[test]
    fn powers_stay_within_the_budget() {
        for budget in BUDGETS {
            let power = squared(powers_of_two(&[0, 8_192, 8_388_608], budget), 10);
            assert!(power.exact_value().is_none());
            let limbs = power.enclosure.as_ref().unwrap().center.limb_count();
            assert!(limbs as u64 <= budget / 4_096);
            let leading = powers_of_two(&[8_388_608 << 10], budget);
            let ratio = power.ratio(&leading, Dyadic::ratio::<ArbPrec>);
            assert_eq!(ratio, Some(F(ArbPrec::from_f64_exact_binary(1.0))));

            let power = squared(
                DyadicBall::exact(Dyadic::from(Integer::from(3)), budget),
                34,
            );
            let ratio = power.product(&power).ratio(
                &power.product(&power).product(&DyadicBall::integer(3)),
                Dyadic::ratio::<f64>,
            );
            assert_eq!(ratio, Some(F(1.0 / 3.0)));
        }
    }

    /// A quotient stays open where its enclosure does not decide the rounding, whatever the budget:
    /// at the difference of equal numbers, whose sign is open even if it rounds to zero, and at an
    /// exact tie.
    #[test]
    fn undecided_quotients_have_no_value() {
        let one = DyadicBall::integer(1);
        for budget in BUDGETS {
            let power = squared(powers_of_two(&[0, 8_192, 8_388_608], budget), 10);
            let mut difference = power.clone();
            difference.add(-power.clone());
            assert!(difference.ratio(&power, Dyadic::ratio::<ArbPrec>).is_none());
            assert!(difference.ratio(&power, Dyadic::ratio::<f64>).is_none());
            assert!(difference.ratio(&power, Dyadic::ratio::<f128>).is_none());
            // Nor does a number that may vanish divide.
            assert!(one.ratio(&difference, Dyadic::ratio::<f64>).is_none());
            let tie = power.product(&powers_of_two(&[0, -53], budget));
            assert!(tie.ratio(&power, Dyadic::ratio::<f64>).is_none());
            // The rest of an exact leading limb rounds to zero on both sides.
            let ratio = power.ratio(&power, Dyadic::ratio::<f128>).unwrap();
            assert_eq!(ratio.0.double_double_limbs(), Some([1.0, 0.0]));
            // A term far below the tie decides it, at any distance within the exponents.
            let tie = powers_of_two(&[0, -53, -(1 << 40)], budget);
            assert_eq!(
                tie.ratio(&one, Dyadic::ratio::<f64>),
                Some(F(1.0 + f64::EPSILON))
            );
        }
    }

    /// Zeros of opposite signs are equal, but not identical.
    #[test]
    fn identical_numbers_have_the_same_sign() {
        fn check<T: FloatLike>() {
            let [zero, one] = [0.0, 1.0].map(|x| F(T::from_f64_exact_binary(x)));
            assert!(zero.is_identical(&zero) && one.is_identical(&one));
            assert!(!one.is_identical(&zero) && !one.is_identical(&-one.clone()));
            let negative = -zero.clone();
            assert!(negative == zero && !negative.is_identical(&zero));
            assert!(negative.is_identical(&negative));
            assert!(!(one.clone(), 0).is_identical(&(one.clone(), 1)));
            assert!(!(negative, 0).is_identical(&(zero, 0)));
        }
        check::<f64>();
        check::<f128>();
        check::<ArbPrec>();
    }

    /// Numbers beyond the largest exponent are unknown, and leave no result.
    #[test]
    fn exponents_never_wrap() {
        for step in [1, -1] {
            let huge = squared(powers_of_two(&[step], u64::MAX), 125);
            assert!(huge.exact_value().is_some());
            let mut double = huge.clone();
            double.add(huge.clone());
            assert_eq!(double.exact_value().is_some(), step < 0);
            let unknown = huge.product(&huge);
            assert!(unknown.exact_value().is_none() && !unknown.is_zero());
            let mut sum = unknown.clone();
            sum.add(DyadicBall::integer(1));
            for value in [&unknown, &sum, &-unknown.clone()] {
                assert!(value.ratio(&huge, Dyadic::ratio::<f128>).is_none());
                assert!(huge.ratio(value, Dyadic::ratio::<f128>).is_none());
            }
        }
    }
}
