//! Neumaier-compensated binary64 summation of correlated fills.

/// Opposite-sign fills of one draw can cancel far below their binary64 rounding
/// error, for example bare and counterterm weights across cuts and groups. The
/// plain recursive sum is kept with the rounding errors of its additions, which
/// are recovered through the larger-magnitude addend of each addition.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(crate) struct CompensatedSum {
    total: f64,
    correction: f64,
}

impl CompensatedSum {
    pub(crate) fn add(&mut self, value: f64) {
        let total = self.total + value;
        self.correction += if self.total.abs() >= value.abs() {
            (self.total - total) + value
        } else {
            (value - total) + self.total
        };
        self.total = total;
    }

    /// The compensated sum rounded once. A nonfinite recursive sum is returned
    /// unchanged, so an overflow stays infinite instead of becoming NaN through
    /// its correction.
    pub(crate) fn value(self) -> f64 {
        if self.total.is_finite() {
            self.total + self.correction
        } else {
            self.total
        }
    }
}

impl FromIterator<f64> for CompensatedSum {
    fn from_iter<Values: IntoIterator<Item = f64>>(values: Values) -> Self {
        let mut sum = Self::default();
        for value in values {
            sum.add(value);
        }
        sum
    }
}

#[cfg(test)]
mod tests {
    use super::CompensatedSum;

    #[test]
    fn cancelling_terms_keep_their_net_and_overflow_stays_infinite() {
        let big = 2.0_f64.powi(53);
        assert_eq!([big, 1.0, -big].into_iter().sum::<f64>(), 0.0);
        let sum = [big, 1.0, -big].into_iter().collect::<CompensatedSum>();
        assert_eq!(sum.value(), 1.0);
        let overflowing = [f64::MAX, f64::MAX, -f64::MAX]
            .into_iter()
            .collect::<CompensatedSum>();
        assert_eq!(overflowing.value(), f64::INFINITY);
    }
}
