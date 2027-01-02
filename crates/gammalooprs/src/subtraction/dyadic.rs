//! Exact arithmetic on dyadic rationals, for the sums and products of floats whose cancellations
//! no rounding may disturb, see [`DyadicBall`](super::dyadic_ball::DyadicBall).

use std::ops::Neg;

use rug::ops::NegAssign;
use rug::{Float, Integer};
use smallvec::{SmallVec, smallvec};
use symbolica::domains::float::Numeric;

use crate::utils::{ArbPrec, F, FloatLike};

/// The number of zero bits between two limbs of a [`Dyadic`] up to which they share one integer.
///
/// It exceeds the binary gaps between binary64 values, so sums of products of a few of them stay
/// in one limb, while limbs further apart would mostly store zeros. It also exceeds the bits of
/// every quotient that [`Dyadic::ratio`] rounds.
pub(super) const MERGED_BINARY_GAP: u32 = 4096;

/// The largest magnitude of the exponent of a [`Limb`] or of an error bound, up to which no sum of
/// two exponents overflows. The exponents of floats stay below `2^31`.
const LARGEST_EXPONENT: i128 = 1 << 125;

/// The significant bits of a binary64 mantissa.
const BINARY64_BITS: u32 = 53;

/// The least number of terms of a [`Dyadic::product`] which it merges at once.
const MERGED_TERMS: usize = 64;

/// Whether the magnitude of `exponent` is at most the [`LARGEST_EXPONENT`].
fn is_in_range(exponent: i128) -> bool {
    exponent.unsigned_abs() <= LARGEST_EXPONENT.unsigned_abs()
}

/// The sum of two exponents, or `None` beyond the [`LARGEST_EXPONENT`].
pub(super) fn exponent_sum(x: i128, y: i128) -> Option<i128> {
    x.checked_add(y).filter(|&sum| is_in_range(sum))
}

/// The summand `mantissa · 2^exponent` of a [`Dyadic`], with an odd mantissa.
#[derive(Clone, Debug)]
struct Limb {
    mantissa: Integer,
    exponent: i128,
}

impl Limb {
    /// This limb with the factors of two of its mantissa moved into the exponent, or `None` for
    /// zero.
    fn normalized(mut self) -> Option<Self> {
        let twos = self.mantissa.find_one(0)?;
        if twos > 0 {
            self.mantissa >>= twos;
            self.exponent += i128::from(twos);
        }
        Some(self)
    }

    /// The exponent of the smallest power of two above the magnitude of this limb.
    fn top(&self) -> i128 {
        self.exponent + i128::from(self.mantissa.significant_bits())
    }
}

/// A dyadic rational, kept exactly as the sum of its limbs, in order of increasing magnitude:
/// none for zero, which has a sign like that of a float.
///
/// More than [`MERGED_BINARY_GAP`] zero bits separate neighboring limbs, so the largest limb has
/// the sign of the sum. The size of a sum follows the bits of its summands rather than the gaps
/// between them. No exponent of a limb exceeds the [`LARGEST_EXPONENT`]: sums, products and
/// scalings with such a limb are `None`.
#[derive(Clone, Debug)]
pub(super) struct Dyadic {
    limbs: SmallVec<[Limb; 1]>,
    /// Whether this is the negative zero.
    is_negative_zero: bool,
}

impl Dyadic {
    /// The zero with the given sign.
    pub(super) fn zero(is_negative: bool) -> Self {
        Self {
            limbs: SmallVec::new(),
            is_negative_zero: is_negative,
        }
    }

    /// `2^exponent`.
    pub(super) fn power_of_two(exponent: i128) -> Option<Self> {
        let mantissa = Integer::from(1);
        Self::from_limbs(smallvec![Limb { mantissa, exponent }])
    }

    /// The sum of `limbs` in any order.
    fn from_limbs(limbs: SmallVec<[Limb; 1]>) -> Option<Self> {
        let limbs = Self::merged(limbs);
        // A limb takes the factors of two of its mantissa into its exponent.
        let is_representable = limbs.iter().all(|limb| is_in_range(limb.exponent));
        is_representable.then_some(Self {
            limbs,
            is_negative_zero: false,
        })
    }

    /// The limbs of the sum of `limbs` in any order.
    fn merged(mut limbs: SmallVec<[Limb; 1]>) -> SmallVec<[Limb; 1]> {
        if limbs.len() < 2 {
            return limbs.into_iter().filter_map(Limb::normalized).collect();
        }
        // From the lowest bits up, no later limb reaches below the one in progress.
        limbs.sort_unstable_by_key(|limb| limb.exponent);
        let mut merged = SmallVec::new();
        let mut progress: Option<Limb> = None;
        for limb in limbs {
            match &mut progress {
                Some(sum) if limb.exponent - sum.top() <= i128::from(MERGED_BINARY_GAP) => {
                    // At most the bits of the sum and the merged gap.
                    let shift = (limb.exponent - sum.exponent) as usize;
                    sum.mantissa += limb.mantissa << shift;
                }
                _ => {
                    let finished = progress.replace(limb);
                    merged.extend(finished.and_then(Limb::normalized));
                }
            }
        }
        merged.extend(progress.and_then(Limb::normalized));
        merged
    }

    /// `value` itself, or `None` if it is not finite.
    ///
    /// A double-double value is the exact sum of its binary64 limbs, however far they lie apart.
    pub(super) fn from_float<T: FloatLike>(value: &F<T>) -> Option<Self> {
        let limb = |float: Float| {
            let (mantissa, exponent) = float.to_integer_exp()?;
            let exponent = i128::from(exponent);
            Some(Limb { mantissa, exponent }.normalized())
        };
        let (limbs, is_negative) = match value.0.double_double_limbs() {
            Some([high, low]) => {
                let limbs = [high, low].map(|value| limb(Float::with_val(BINARY64_BITS, value)));
                let [high_limb, low_limb] = limbs;
                ([high_limb?, low_limb?], high.is_sign_negative())
            }
            // Any other value is exact in its own precision.
            None => {
                let float = value.0.mpfr_enclosure(value.get_precision()).0;
                let is_negative = float.is_sign_negative();
                ([limb(float)?, None], is_negative)
            }
        };
        let mut value = Self::from_limbs(limbs.into_iter().flatten().collect())?;
        value.is_negative_zero = value.is_zero() && is_negative;
        Some(value)
    }

    /// Whether this is zero, of either sign.
    pub(super) fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    /// Whether this is negative, or the negative zero.
    pub(super) fn is_negative(&self) -> bool {
        self.limbs.last().map_or(self.is_negative_zero, |leading| {
            leading.mantissa.is_negative()
        })
    }

    /// The exponent of the smallest power of two above the magnitude of this number, or `None` for
    /// zero.
    pub(super) fn top(&self) -> Option<i128> {
        self.limbs.last().map(Limb::top)
    }

    /// The magnitude of this number.
    fn abs(self) -> Self {
        if self.is_negative() { -self } else { self }
    }

    /// `self · 2^pow2`.
    pub(super) fn scaled_pow2(mut self, pow2: i128) -> Option<Self> {
        for limb in &mut self.limbs {
            limb.exponent = exponent_sum(limb.exponent, pow2)?;
        }
        Some(self)
    }

    /// The product `self · rhs`, which merges its terms along the way, so that it stores few more
    /// than its result takes.
    pub(super) fn product(&self, rhs: &Self) -> Option<Self> {
        if self.is_zero() || rhs.is_zero() {
            return Some(Self::zero(self.is_negative() != rhs.is_negative()));
        }
        let mut limbs = SmallVec::new();
        let mut limit = MERGED_TERMS;
        for x in &self.limbs {
            for y in &rhs.limbs {
                limbs.push(Limb {
                    mantissa: Integer::from(&x.mantissa * &y.mantissa),
                    exponent: exponent_sum(x.exponent, y.exponent)?,
                });
            }
            if limbs.len() > limit {
                limbs = Self::merged(limbs);
                limit = MERGED_TERMS.max(2 * limbs.len());
            }
        }
        Self::from_limbs(limbs)
    }

    /// The sum `self + rhs`. Like for floats, only two negative zeros add up to the negative zero.
    pub(super) fn sum(self, rhs: Self) -> Option<Self> {
        let is_negative_zero = self.is_negative_zero && rhs.is_negative_zero;
        let mut limbs = self.limbs;
        limbs.extend(rhs.limbs);
        Some(Self {
            is_negative_zero,
            ..Self::from_limbs(limbs)?
        })
    }

    /// The number of limbs.
    #[cfg(test)]
    pub(super) fn limb_count(&self) -> usize {
        self.limbs.len()
    }

    /// The leading part of this number that stores at most `budget` bits, where every limb counts
    /// [`MERGED_BINARY_GAP`] bits more than its mantissa, and an exponent `e` for which the omitted
    /// rest lies below `2^e`, or no exponent if nothing is left out.
    ///
    /// The limbs lie further apart than that, so the rest lies below `2^(MERGED_BINARY_GAP -
    /// budget)` of the number.
    pub(super) fn truncated(mut self, budget: u64) -> Option<(Self, Option<i128>)> {
        let mut remaining = budget;
        for index in (0..self.limbs.len()).rev() {
            let limb = &mut self.limbs[index];
            let bits = limb.mantissa.significant_bits();
            let available = remaining.saturating_sub(u64::from(MERGED_BINARY_GAP));
            if u64::from(bits) <= available {
                remaining = available - u64::from(bits);
                continue;
            }
            // Fewer than the bits of the mantissa.
            let omitted = bits - available as u32;
            let rest = exponent_sum(limb.exponent, i128::from(omitted))?;
            // Towards zero, so that the limb does not grow.
            let is_negative = limb.mantissa.is_negative();
            limb.mantissa.abs_mut();
            limb.mantissa >>= omitted;
            if is_negative {
                limb.mantissa.neg_assign();
            }
            limb.exponent = rest;
            let leading = self.limbs.drain(index..).collect();
            return Some((Self::from_limbs(leading)?, Some(rest)));
        }
        Some((self, None))
    }

    /// `self / denominator`, rounded once to the nearest number of the precision and of the
    /// exponent range of `T`, with ties to even: also where that number is subnormal, and to
    /// infinity only beyond the largest one. A double-double ratio rounds its leading limb to
    /// binary64, then the exact rest.
    ///
    /// Zeros follow IEEE 754: a vanishing ratio, exact or rounded, keeps the sign of the exact one,
    /// and a vanishing denominator leaves the infinity of the sign of the operands, or NaN for a
    /// vanishing numerator.
    ///
    /// `None` if an exponent exceeds the [`LARGEST_EXPONENT`].
    pub(super) fn ratio<T: FloatLike>(&self, denominator: &Self) -> Option<F<T>> {
        let float = |value: f64| F(T::from_f64_exact_binary(value));
        let is_negative = self.is_negative() != denominator.is_negative();
        let signed = |magnitude: F<T>| if is_negative { -magnitude } else { magnitude };
        if denominator.is_zero() {
            return Some(if self.is_zero() {
                float(f64::NAN)
            } else {
                signed(float(f64::INFINITY))
            });
        }
        if self.is_zero() {
            return Some(signed(float(0.0)));
        }
        if float(0.0).0.double_double_limbs().is_some() {
            let high = self.ratio::<f64>(denominator)?;
            if high.0 == 0.0 {
                // The rest rounds to zero as well. A sum of the limbs would lose their sign.
                return Some(signed(float(0.0)));
            }
            let Some(exact_high) = Self::from_float(&high) else {
                return Some(float(high.0));
            };
            let rest = self.clone().sum(-exact_high.product(denominator)?)?;
            let mut low = rest.ratio::<f64>(denominator)?.0;
            if low == 0.0 {
                // The leading limb alone carries the sign.
                return Some(float(high.0));
            }
            if (high.0 + low).is_infinite() {
                // Next to the end of the range, half an ulp of the leading limb is out of reach.
                low = f64::from_bits(low.to_bits() - 1);
            }
            return Some(float(high.0) + float(low));
        }
        // Two bits beyond the precision and the sticky bit decide every rounding, also one to the
        // fewer bits of a subnormal number.
        let precision = float(0.0).get_precision() + 2;
        let (quotient, exponent, is_exact) = self.floor_ratio(denominator, precision)?;
        let sticky = (quotient << 1u32) + u32::from(!is_exact);
        let mut rounded = Float::with_val(sticky.significant_bits().max(2), &sticky);
        // Every exponent range ends far within that of `i32`.
        rounded <<= (exponent - 1).clamp(i128::from(i32::MIN), i128::from(i32::MAX)) as i32;
        if is_negative {
            rounded = -rounded;
        }
        Some(F(T::from_arb(&ArbPrec::from(rounded))))
    }

    /// The integer `q = ⌊|self/denominator| 2^-e⌋` of at least `bits` bits, its exponent `e`, and
    /// whether the quotient is `q 2^e` exactly, for non-zero numbers.
    fn floor_ratio(&self, denominator: &Self, bits: u32) -> Option<(Integer, i128, bool)> {
        let [upper, lower] = [self, denominator].map(|value| {
            let leading = value.limbs.last().expect("the number is not zero");
            (
                Integer::from(leading.mantissa.abs_ref()),
                leading.exponent,
                leading.top(),
            )
        });
        let exponent = exponent_sum(upper.2, -lower.2)? - i128::from(bits) - 1;
        // The quotient of the leading limbs, aligned to the exponent.
        let shift = upper.1 - lower.1 - exponent;
        let [mut numerator, mut divisor] = [upper.0, lower.0];
        if shift >= 0 {
            numerator <<= shift as usize;
        } else {
            divisor <<= shift.unsigned_abs() as usize;
        }
        let (mut quotient, remainder) = numerator.div_rem(divisor);
        if self.limbs.len() == 1 && denominator.limbs.len() == 1 {
            return Some((quotient, exponent, remainder.is_zero()));
        }
        // The lower limbs change the quotient by less than `2^-MERGED_BINARY_GAP` of itself, so it
        // is off by at most one, which the sign of the exact remainder tells.
        let divisor = denominator.clone().abs();
        let mut remainder = self.clone().abs().scaled_pow2(-exponent)?;
        remainder = remainder.sum(-divisor.product(&Self::from(quotient.clone()))?)?;
        while remainder.is_negative() {
            quotient -= 1;
            remainder = remainder.sum(divisor.clone())?;
        }
        loop {
            let next = remainder.clone().sum(-divisor.clone())?;
            if next.is_negative() {
                return Some((quotient, exponent, remainder.is_zero()));
            }
            quotient += 1;
            remainder = next;
        }
    }

    /// The ratio as a mantissa whose leading limb lies in `[1, 2)` and its binary exponent, whatever
    /// the magnitude of the ratio. The mantissa rounds like the [`Self::ratio`], at the scale of its
    /// own exponent, so that its low limb keeps every bit which the range of `T` holds there. At the
    /// largest exponent of a [`WideFloat`](super::wide_float::WideFloat), the leading limb of a
    /// double-double mantissa below two stays at two, since the next exponent would be out of range.
    pub(super) fn ratio_with_exponent<T: FloatLike>(
        &self,
        denominator: &Self,
    ) -> Option<(F<T>, i128)> {
        if self.is_zero() || denominator.is_zero() {
            return Some((self.ratio(denominator)?, 0));
        }
        let (quotient, lowest, _) = self.floor_ratio(denominator, 1)?;
        let mantissa = |exponent: i128| self.clone().scaled_pow2(-exponent)?.ratio(denominator);
        // The binary exponent of the exact ratio.
        let exponent = lowest + i128::from(quotient.significant_bits()) - 1;
        let below_two: F<T> = mantissa(exponent)?;
        let is_below_two = match below_two.0.double_double_limbs() {
            Some([high, _]) if exponent != i128::from(i64::MAX) => high.abs() < 2.0,
            // Both limbs of a double-double mantissa.
            _ => below_two.abs() < below_two.from_usize(2),
        };
        if is_below_two {
            return Some((below_two, exponent));
        }
        // The leading limb rounds up to the next power of two.
        Some((mantissa(exponent + 1)?, exponent + 1))
    }
}

impl From<Integer> for Dyadic {
    fn from(mantissa: Integer) -> Self {
        let limb = Limb {
            mantissa,
            exponent: 0,
        };
        Self {
            limbs: limb.normalized().into_iter().collect(),
            is_negative_zero: false,
        }
    }
}

impl Neg for Dyadic {
    type Output = Self;

    fn neg(mut self) -> Self {
        for limb in &mut self.limbs {
            limb.mantissa.neg_assign();
        }
        self.is_negative_zero = self.is_zero() && !self.is_negative_zero;
        self
    }
}

#[cfg(test)]
mod tests {
    use symbolica::prelude::SingleFloat;

    use super::*;
    use crate::utils::{SamplingFloat, f128};

    /// `x` in the precision `T`, without the decimal rounding of [`F::from_f64`].
    fn exact<T: FloatLike>(x: f64) -> F<T> {
        F(T::from_f64_exact_binary(x))
    }

    fn dyadic(x: f64) -> Dyadic {
        Dyadic::from_float(&F(x)).unwrap()
    }

    /// `2^exponent`.
    fn power(exponent: i128) -> Dyadic {
        Dyadic::power_of_two(exponent).unwrap()
    }

    fn difference(x: &Dyadic, y: &Dyadic) -> Dyadic {
        x.clone().sum(-y.clone()).unwrap()
    }

    /// Every finite value keeps all its bits, also a subnormal one, the limbs of a double-double
    /// value 2000 bits apart, and an exponent far beyond the binary64 range, while non-finite
    /// values have none.
    #[test]
    fn floats_convert_exactly() {
        fn check<T: FloatLike>() {
            let one = dyadic(1.0);
            for x in [0.0, 1.0, -0.1, 3.0e300, f64::MAX, -f64::MAX, 5.0e-324] {
                let value = Dyadic::from_float(&exact::<T>(x)).unwrap();
                assert!(difference(&value, &dyadic(x)).is_zero());
                assert_eq!(value.ratio::<T>(&one), Some(exact::<T>(x)));
                assert_eq!(value.ratio::<f64>(&one), Some(F(x)));
            }
            for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                assert!(Dyadic::from_float(&exact::<T>(x)).is_none());
            }
        }
        check::<f64>();
        check::<f128>();
        check::<SamplingFloat>();
        check::<ArbPrec>();

        let (high, low) = (2.0_f64.powi(1000), 2.0_f64.powi(-1000));
        let sparse = Dyadic::from_float(&(exact::<f128>(high) + exact::<f128>(low))).unwrap();
        assert!(difference(&difference(&sparse, &dyadic(high)), &dyadic(low)).is_zero());

        for step in [high, low] {
            // 2^(±1000·2^14)
            let far = (0..14).fold(exact::<ArbPrec>(step), |power, _| power.clone() * &power);
            let value = Dyadic::from_float(&far).unwrap();
            assert_eq!(value.ratio::<ArbPrec>(&dyadic(1.0)), Some(far));
            assert_eq!(value.ratio::<f64>(&value), Some(F(1.0)));
        }
    }

    /// Sums and products lose no bit, and store no gap between far limbs, whose exponents lie
    /// beyond `2^32` apart.
    #[test]
    fn far_sums_are_exact_and_sparse() {
        let far = dyadic(3.0).scaled_pow2(1 << 33).unwrap();
        let near = dyadic(-5.0).scaled_pow2(-(1 << 33)).unwrap();
        let mut sum = far.clone();
        sum = sum.sum(near.clone()).unwrap();
        assert_eq!(sum.limbs.len(), 2);
        // (x + y)² - x² - 2xy = y²
        let product = |x: &Dyadic, y: &Dyadic| x.product(y).unwrap();
        let square = product(&sum, &sum);
        assert_eq!(square.limbs.len(), 3);
        assert!(
            square
                .limbs
                .iter()
                .all(|limb| limb.mantissa.significant_bits() < 8)
        );
        let mut rest = difference(&square, &product(&far, &far));
        rest = rest
            .sum(-product(&dyadic(2.0), &product(&far, &near)))
            .unwrap();
        assert!(difference(&rest, &product(&near, &near)).is_zero());
        assert!(difference(&sum, &sum).is_zero());
        assert!((-near.clone()).ratio::<f64>(&near) == Some(F(-1.0)));

        // Limbs of equal exponents carry past the next one, or cancel.
        let ones = |count: usize| {
            let limb = dyadic(1.0).limbs[0].clone();
            Dyadic::from_limbs(smallvec![limb; count]).unwrap()
        };
        for count in 1..=9 {
            assert!(difference(&ones(count), &Dyadic::from(Integer::from(count))).is_zero());
        }
        let mut limbs = ones(1).limbs;
        limbs.extend((-ones(1)).limbs);
        limbs.extend(far.clone().limbs);
        assert!(difference(&Dyadic::from_limbs(limbs).unwrap(), &far).is_zero());

        // Limbs merge up to the limit, and a cancellation leaves the lower one.
        for (gap, limbs) in [(4096, 1), (4097, 2)] {
            // The lower limb ends below `2^1`.
            let upper = power(gap + 1);
            let mut sum = dyadic(1.0);
            sum = sum.sum(upper.clone()).unwrap();
            assert_eq!(sum.limbs.len(), limbs);
            assert!(difference(&difference(&sum, &upper), &dyadic(1.0)).is_zero());
        }
    }

    /// A ratio rounds once: ties go to even, and the sign of the exact rest decides a ratio next
    /// to a tie, however far below it lies and whatever the precision.
    #[test]
    fn ratios_round_once() {
        fn check<T: FloatLike>() {
            let precision = i128::from(exact::<T>(1.0).get_precision());
            let one = dyadic(1.0);
            let ulp = power(1 - precision);
            let half = power(-precision);
            let mut odd = one.clone();
            odd = odd.sum(ulp.clone()).unwrap();
            let mut even = odd.clone();
            even = even.sum(ulp).unwrap();
            // Half an ulp above one and above its successor, and slightly next to them.
            for (lower, upper, tie) in [(&one, &odd, &one), (&odd, &even, &even)] {
                let mut middle = lower.clone();
                middle = middle.sum(half.clone()).unwrap();
                for shift in [-200, -100_000] {
                    let step = power(shift - precision);
                    for denominator in [dyadic(1.0), dyadic(3.0)] {
                        for (step, expected) in [
                            (None, tie),
                            (Some(step.clone()), upper),
                            (Some(-step.clone()), lower),
                        ] {
                            let mut numerator = middle.clone();
                            if let Some(step) = step {
                                numerator = numerator.sum(step).unwrap();
                            }
                            let ratio = |denominator: &Dyadic| -> F<T> {
                                let numerator = numerator.product(denominator).unwrap();
                                numerator.ratio(denominator).unwrap()
                            };
                            assert!(
                                difference(
                                    &Dyadic::from_float(&ratio(&denominator)).unwrap(),
                                    expected
                                )
                                .is_zero()
                            );
                            // A sparse denominator divides the same way.
                            let mut sparse = denominator.clone();
                            sparse = sparse.sum(power(-300_000)).unwrap();
                            let ratio = ratio(&sparse);
                            assert!(
                                difference(&Dyadic::from_float(&ratio).unwrap(), expected)
                                    .is_zero()
                            );
                        }
                    }
                }
            }
        }
        check::<f64>();
        check::<SamplingFloat>();
        check::<ArbPrec>();
    }

    /// Ratios round into the subnormal range and up to the largest number in one step, in binary64
    /// and in both limbs of double-double precision.
    #[test]
    fn ratios_round_at_the_ends_of_the_exponent_range() {
        fn check<T: FloatLike>() {
            let one = dyadic(1.0);

            let ratio = |value: &Dyadic| value.ratio::<T>(&one).unwrap().into_ff64().0;
            let mut above = power(-1075);
            assert_eq!(ratio(&above), 0.0);
            above = above.sum(power(-5000)).unwrap();
            assert_eq!(ratio(&above), f64::from_bits(1));
            assert_eq!(ratio(&-above), -f64::from_bits(1));
            let mut below = power(1024);
            below = below.sum(-power(970)).unwrap();
            assert_eq!(ratio(&below), f64::INFINITY);
            below = below.sum(-power(-5000)).unwrap();
            assert_eq!(ratio(&below), f64::MAX);
            assert_eq!(ratio(&power(1 << 40)), f64::INFINITY);
            assert_eq!(ratio(&power(-(1 << 40))), 0.0);
        }
        check::<f64>();
        check::<f128>();

        // Each limb of a double-double ratio is the nearest one.
        let third = dyadic(1.0).ratio::<f128>(&dyadic(3.0)).unwrap();
        let [high, low] = third.0.double_double_limbs().unwrap();
        assert_eq!(high, 1.0 / 3.0);
        let mut rest = dyadic(1.0);
        rest = rest
            .sum(-dyadic(3.0).product(&dyadic(high)).unwrap())
            .unwrap();
        assert_eq!(rest.ratio(&dyadic(3.0)), Some(F(low)));
    }

    /// Zeros have the signs of IEEE 754 in every operation: where a ratio rounds to zero, `-2^-1076`
    /// for one, where it is exactly zero, and where it divides by zero.
    #[test]
    fn zeros_keep_their_signs() {
        fn check<T: FloatLike>() {
            let sign = |value: &F<T>| value.0.mpfr_enclosure(53).0.is_sign_negative();
            let zero = |is_negative: bool| {
                if is_negative {
                    -exact::<T>(0.0)
                } else {
                    exact(0.0)
                }
            };
            for x in [false, true] {
                assert_eq!(Dyadic::from_float(&zero(x)).unwrap().is_negative(), x);
                for y in [false, true] {
                    let numbers = [x, y].map(|is_negative| {
                        let one = dyadic(if is_negative { -1.0 } else { 1.0 });
                        (one, Dyadic::from_float(&zero(is_negative)).unwrap())
                    });
                    let [(one_x, zero_x), (one_y, zero_y)] = numbers;
                    let ratio = zero_x.ratio::<T>(&one_y).unwrap();
                    assert!(ratio.is_zero());
                    assert_eq!(sign(&ratio), x != y);
                    let ratio = one_x.ratio::<T>(&zero_y).unwrap().into_ff64().0;
                    let infinity = if x != y {
                        f64::NEG_INFINITY
                    } else {
                        f64::INFINITY
                    };
                    assert_eq!(ratio, infinity);
                    assert!(zero_x.ratio::<T>(&zero_y).unwrap().is_nan());
                    assert_eq!(zero_x.product(&one_y).unwrap().is_negative(), x != y);
                    let mut sum = zero_x.clone();
                    sum = sum.sum(zero_y).unwrap();
                    assert_eq!(sum.is_negative(), x && y);
                }
            }
            assert!(!difference(&dyadic(-1.0), &dyadic(-1.0)).is_negative());
        }
        check::<f64>();
        check::<f128>();
        check::<SamplingFloat>();
        check::<ArbPrec>();

        // Half of the smallest subnormal number, a tie, and a quarter of it vanish.
        for exponent in [-1075, -1076] {
            let ratio = (-power(exponent)).ratio::<f64>(&dyadic(1.0));
            assert_eq!(ratio.unwrap().0.to_bits(), (-0.0_f64).to_bits());
            let ratio = power(exponent).ratio::<f128>(&dyadic(-1.0));
            let limbs = ratio.unwrap().0.double_double_limbs().unwrap();
            assert_eq!(limbs.map(f64::to_bits), [(-0.0_f64).to_bits(); 2]);
        }
    }

    /// The mantissa of a ratio rounds at the scale of its own exponent: `1.5 + 2^-1074` keeps its
    /// low limb, and a leading limb which rounds up to two leaves the low one at the next scale.
    #[test]
    fn ratios_round_at_their_own_exponent() {
        let smallest = f64::from_bits(1);
        let limbs = |numerator: &Dyadic, denominator: &Dyadic| {
            let (mantissa, exponent) = numerator.ratio_with_exponent::<f128>(denominator).unwrap();
            (mantissa.0.double_double_limbs().unwrap(), exponent)
        };
        for shift in [0, 5000, -(1 << 40)] {
            let mut numerator = dyadic(1.5);
            numerator = numerator.sum(dyadic(smallest)).unwrap();
            for denominator in [1.0, 1.25, 1.75] {
                let denominator = dyadic(denominator);
                let numerator = numerator.product(&denominator).unwrap();
                let numerator = numerator.scaled_pow2(shift).unwrap();
                assert_eq!(limbs(&numerator, &denominator), ([1.5, smallest], shift));
            }
        }
        // 2 - 1.5·2^-1074 = 2 (1 - 0.75·2^-1074)
        let mut below_two = dyadic(2.0);
        below_two = below_two
            .sum(-dyadic(1.5).product(&dyadic(smallest)).unwrap())
            .unwrap();
        assert_eq!(limbs(&below_two, &dyadic(1.0)), ([1.0, -smallest], 1));
        assert_eq!(limbs(&dyadic(-1.0), &dyadic(3.0)).1, -2);

        // At the largest exponent of a wide float, a mantissa below two stays there.
        let largest = i128::from(i64::MAX);
        for sign in [1.0, -1.0] {
            let below_two = dyadic(sign * 2.0).sum(-dyadic(sign * smallest)).unwrap();
            for (shift, expected) in [
                (largest - 1, ([sign, 0.0], largest)),
                (largest, ([sign * 2.0, -sign * smallest], largest)),
                (largest + 1, ([sign, 0.0], largest + 2)),
            ] {
                let numerator = below_two.clone().scaled_pow2(shift).unwrap();
                assert_eq!(limbs(&numerator, &dyadic(1.0)), expected);
            }
            let two = dyadic(sign * 2.0).scaled_pow2(largest).unwrap();
            assert_eq!(limbs(&two, &dyadic(1.0)), ([sign, 0.0], largest + 1));
        }

        // A long mantissa keeps its exponent where binary64 rounds it to two.
        let below_two = dyadic(2.0).sum(-power(-100)).unwrap();
        let (mantissa, exponent) = below_two
            .ratio_with_exponent::<ArbPrec>(&dyadic(1.0))
            .unwrap();
        assert_eq!(exponent, 0);
        assert!(difference(&Dyadic::from_float(&mantissa).unwrap(), &below_two).is_zero());
    }

    /// The leading part of a number leaves less than the reported rest, of either sign.
    #[test]
    fn truncations_leave_a_bounded_rest() {
        let mut value = Dyadic::from(Integer::from(Integer::u_pow_u(3, 5000)));
        value = value.sum(-power(-10_000)).unwrap();
        value = value.sum(power(-20_000)).unwrap();
        for value in [value.clone(), -value] {
            let mut inexact = 0;
            for budget in (4_100..30_000).step_by(500) {
                let (leading, rest) = value.clone().truncated(budget).unwrap();
                let omitted = difference(&value, &leading);
                let Some(rest) = rest else {
                    assert!(omitted.is_zero());
                    continue;
                };
                inexact += 1;
                assert!(omitted.top().unwrap() <= rest);
                assert!(rest <= value.top().unwrap() + 4_096 - i128::from(budget));
            }
            assert!(inexact > 20);
        }
    }

    /// Exponents beyond the limit leave no number, rather than a wrapped one.
    #[test]
    fn exponents_beyond_the_limit_are_rejected() {
        for exponent in [LARGEST_EXPONENT, -LARGEST_EXPONENT] {
            let number = power(exponent);
            assert!(number.product(&number).is_none());
            assert!(number.clone().scaled_pow2(exponent.signum()).is_none());
            assert!(number.scaled_pow2(-exponent).is_some());
        }
        // Equal powers add up to the next one, and opposite ones cancel.
        for sign in [1, -1] {
            let number = power(sign * LARGEST_EXPONENT);
            let sum = number.clone().sum(number.clone());
            assert_eq!(sum.is_none(), sign > 0);
            assert!((-number.clone()).sum(-number.clone()).is_none() == (sign > 0));
            assert!(number.clone().sum(-number).unwrap().is_zero());
        }
        assert!(Dyadic::power_of_two(LARGEST_EXPONENT + 1).is_none());
        let mantissa = Integer::from(6);
        let exponent = LARGEST_EXPONENT;
        assert!(Dyadic::from_limbs(smallvec![Limb { mantissa, exponent }]).is_none());
        let [huge, tiny] = [1, -1].map(|sign| power(sign * LARGEST_EXPONENT));
        assert!(huge.ratio::<f64>(&tiny).is_none());
        assert!(tiny.ratio_with_exponent::<f128>(&huge).is_none());
        assert_eq!(huge.ratio::<f64>(&huge), Some(F(1.0)));
    }
}
