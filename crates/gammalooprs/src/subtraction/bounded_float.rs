//! Binary64 arithmetic with rigorous error bounds, which certifies the results of ordinary
//! evaluations without exact arithmetic, see [`BoundedSeries`](super::ring_series::BoundedSeries).

use std::ops::Neg;

use super::ring_series::RingElement;

/// The largest relative rounding error of a binary64 operation.
const UNIT_ROUNDOFF: f64 = f64::EPSILON / 2.0;

/// The factor on every error bound which covers the few roundings and underflows of the bound
/// itself.
const INFLATION: f64 = 1.0 + 16.0 * f64::EPSILON;

/// The largest relative error of a [`BoundedFloat::certified`] value, below `1.2·10^-13`.
const CERTIFIED_ERROR: f64 = 1024.0 * UNIT_ROUNDOFF;

/// The exact power of two `2^exponent` within the normal binary64 range.
const fn pow2(exponent: i64) -> f64 {
    f64::from_bits(((1023 + exponent) as u64) << 52)
}

/// The magnitudes of the products and quotients of a [`BoundedFloat`]. Any other non-zero one
/// leaves an infinite error. Within them, whatever underflows in an error bound stays far below
/// the rounding error of the value, and so within the [`INFLATION`] of the bound.
const SMALLEST: f64 = pow2(-400);
const LARGEST: f64 = pow2(400);

/// A binary64 approximation of a real number with a bound on its absolute error.
///
/// A number with an infinite or NaN error is unknown.
#[derive(Clone, Copy, Debug)]
pub(super) struct BoundedFloat {
    value: f64,
    error: f64,
}

impl BoundedFloat {
    /// `value` itself, exactly.
    pub(super) fn exact(value: f64) -> Self {
        Self { value, error: 0.0 }
    }

    /// The rounded product or quotient `value`, whose operands contribute `error`.
    fn rounded(value: f64, error: f64) -> Self {
        let error = if (SMALLEST..=LARGEST).contains(&value.abs()) {
            (error + UNIT_ROUNDOFF * value.abs()) * INFLATION
        } else {
            f64::INFINITY
        };
        Self { value, error }
    }

    /// The value, if its relative error is certainly at most [`CERTIFIED_ERROR`]. A vanishing
    /// value has to be exact, so a cancellation is never certified.
    pub(super) fn certified(&self) -> Option<f64> {
        (self.value.is_finite() && self.error <= CERTIFIED_ERROR * self.value.abs())
            .then_some(self.value)
    }

    /// The quotient `self / denominator`, which is unknown unless the denominator certainly does
    /// not vanish.
    pub(super) fn quotient(&self, denominator: &Self) -> Self {
        let value = self.value / denominator.value;
        let margin = denominator.value.abs() - denominator.error;
        if margin.is_nan() || margin <= 0.0 {
            return Self {
                value,
                error: f64::INFINITY,
            };
        }
        if self.is_zero() {
            return *self;
        }
        // |n/d - N/D| ≤ (δn + |n/d| δd)/|D|, for the exact `N` and `D`.
        Self::rounded(
            value,
            self.error / margin + value.abs() * (denominator.error / margin),
        )
    }
}

impl Neg for BoundedFloat {
    type Output = Self;

    fn neg(self) -> Self {
        Self {
            value: -self.value,
            error: self.error,
        }
    }
}

impl RingElement for BoundedFloat {
    fn integer(n: usize) -> Self {
        let value = n as f64;
        // Every integer below 2^53 is exact.
        Self {
            value,
            error: if value < pow2(53) { 0.0 } else { f64::INFINITY },
        }
    }

    fn is_zero(&self) -> bool {
        self.value == 0.0 && self.error == 0.0
    }

    fn exceeds(&self, rhs: &Self) -> bool {
        self.value > rhs.value
    }

    fn product(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            // Unless the other factor is unknown.
            return Self {
                value: 0.0,
                error: 0.0 * (self.value + self.error + rhs.value + rhs.error),
            };
        }
        Self::rounded(
            self.value * rhs.value,
            self.value.abs() * rhs.error + rhs.value.abs() * self.error + self.error * rhs.error,
        )
    }

    fn add(&mut self, rhs: Self) {
        let value = self.value + rhs.value;
        // A sum never underflows: one below the normal range is exact.
        self.error = (self.error + rhs.error + UNIT_ROUNDOFF * value.abs()) * INFLATION;
        self.value = value;
    }
}

#[cfg(test)]
mod tests {
    use rug::Rational;

    use super::*;

    /// The exact result of every operation lies within the error bound, also where the operands
    /// have errors of their own and cancel.
    #[test]
    fn error_bounds_hold() {
        let exact = |x: f64| Rational::from_f64(x).unwrap();
        // Rounded numbers beside the exact ones.
        let numbers = [
            (exact(0.1), BoundedFloat::exact(0.1)),
            (
                Rational::from((1, 3)),
                BoundedFloat::exact(1.0).quotient(&BoundedFloat::exact(3.0)),
            ),
            (
                exact(0.1) * exact(0.7),
                BoundedFloat::exact(0.1).product(&BoundedFloat::exact(0.7)),
            ),
            (exact(-1.0e50), BoundedFloat::exact(-1.0e50)),
            (exact(3.0e-60), BoundedFloat::exact(3.0e-60)),
        ];
        let check = |expected: Rational, actual: BoundedFloat| {
            assert!(actual.error.is_finite());
            let error = (expected - exact(actual.value)).abs();
            assert!(error <= exact(actual.error), "{actual:?}");
        };
        for (x, bounded_x) in &numbers {
            for (y, bounded_y) in &numbers {
                let mut sum = *bounded_x;
                sum.add(*bounded_y);
                check(Rational::from(x + y), sum);
                let mut difference = *bounded_x;
                difference.add(-*bounded_y);
                check(Rational::from(x - y), difference);
                check(Rational::from(x * y), bounded_x.product(bounded_y));
                check(Rational::from(x / y), bounded_x.quotient(bounded_y));
            }
        }
    }

    /// Cancellations, overflows, underflows, unknown numbers and divisions by zero have no
    /// certificate, while exact zeros have one.
    #[test]
    fn only_accurate_values_are_certified() {
        let exact = BoundedFloat::exact;
        let third = exact(1.0).quotient(&exact(3.0));
        assert_eq!(third.certified(), Some(1.0 / 3.0));
        let mut cancelled = third;
        cancelled.add(-third);
        assert_eq!(cancelled.value, 0.0);
        assert_eq!(cancelled.certified(), None);
        let huge = exact(f64::MAX);
        let tiny = exact(f64::MIN_POSITIVE);
        for unknown in [
            huge.product(&huge),
            tiny.product(&tiny),
            exact(1.0).quotient(&exact(0.0)),
            exact(1.0).quotient(&cancelled),
            exact(0.0).product(&exact(f64::NAN)),
            exact(0.0).product(&exact(f64::INFINITY)),
            exact(f64::NAN),
            exact(f64::INFINITY),
        ] {
            assert_eq!(unknown.certified(), None, "{unknown:?}");
        }
        assert_eq!(exact(0.0).product(&third).certified(), Some(0.0));
        assert_eq!(exact(0.0).quotient(&third).certified(), Some(0.0));
    }
}
