//! Neumaier-compensated sums of one draw's correlated fills at their own precision.
//!
//! [`CompensatedSum`] is the only summation primitive of a draw: bins, misbinning cluster
//! means, same-draw parts, and integral and dyadic totals all use it. [`SampleBins`] rounds
//! each bin to binary64 once, when the draw becomes sparse [`BinContribution`]s.

use crate::{BinContribution, ObservableScalar};
use std::collections::BTreeMap;

/// Opposite-sign fills of one draw can cancel far below their rounding error, for
/// example bare and counterterm weights across cuts and groups. The plain recursive
/// sum is kept with the rounding errors of its additions, which are recovered
/// through the larger-magnitude addend of each addition.
///
/// Scalars that loosely track their precision shorten every cancelling result.
/// Both parts are therefore raised to an incoming finer precision, and a coarser
/// addend to theirs, before each operation; every result returns to the widest
/// precision seen.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct CompensatedSum<Scalar> {
    total: Scalar,
    correction: Scalar,
}

impl<Scalar: ObservableScalar> CompensatedSum<Scalar> {
    /// An empty sum at the precision of `zero`.
    pub(crate) fn new(zero: Scalar) -> Self {
        Self {
            correction: zero.clone(),
            total: zero,
        }
    }

    pub(crate) fn add(&mut self, value: &Scalar) {
        let precision = self.total.get_precision().max(value.get_precision());
        if self.total.get_precision() < precision {
            self.total.set_precision(precision);
            self.correction.set_precision(precision);
        }
        let at_precision = |mut scalar: Scalar| {
            scalar.set_precision(precision);
            scalar
        };
        // A coarser addend would round the recovered error `larger - total` at its own
        // precision.
        let promoted;
        let value = if value.get_precision() < precision {
            promoted = at_precision(value.clone());
            &promoted
        } else {
            value
        };
        let total = at_precision(self.total.clone() + value);
        let (larger, smaller) = if self.total.norm() >= value.norm() {
            (&self.total, value)
        } else {
            (value, &self.total)
        };
        let rounding_error = at_precision(at_precision(larger.clone() - &total) + smaller);
        self.correction = at_precision(self.correction.clone() + rounding_error);
        self.total = total;
    }

    /// The compensated sum rounded once. A nonfinite recursive sum is returned
    /// unchanged, so an overflow stays infinite instead of becoming NaN through
    /// its correction. A finite recursive sum can still round to infinity here.
    pub(crate) fn value(&self) -> Scalar {
        if self.total.is_finite() {
            self.total.clone() + &self.correction
        } else {
            self.total.clone()
        }
    }
}

/// The fills of one bin within one draw. Their weights are summed with
/// compensation at the precision of `Scalar`, so cancelling fills keep their net.
/// Event fills sum at event precision across cuts and event groups. Same-draw
/// parts were already rounded to binary64 and sum at that precision.
#[derive(Debug, Clone)]
pub(crate) struct GroupBinContribution<Scalar> {
    pub(crate) projected_weight: CompensatedSum<Scalar>,
    pub(crate) entry_count: usize,
    pub(crate) mitigated_fill_count: usize,
    /// Sum of the fills' shares; see [`crate::HistogramBinSnapshot::weighted_count`].
    pub(crate) weighted_count: f64,
}

/// The occupied bins of one draw, keyed by canonical index with flow bins at `B` and `B + 1`.
#[derive(Debug, Clone)]
pub(crate) struct SampleBins<Scalar>(BTreeMap<usize, GroupBinContribution<Scalar>>);

impl<Scalar> Default for SampleBins<Scalar> {
    fn default() -> Self {
        Self(BTreeMap::new())
    }
}

impl<Scalar: ObservableScalar> SampleBins<Scalar> {
    /// The bin at `index`. A bin without fills starts at the precision of `reference`.
    pub(crate) fn bin_mut(
        &mut self,
        index: usize,
        reference: &Scalar,
    ) -> &mut GroupBinContribution<Scalar> {
        self.0.entry(index).or_insert_with(|| GroupBinContribution {
            projected_weight: CompensatedSum::new(reference.zero()),
            entry_count: 0,
            mitigated_fill_count: 0,
            weighted_count: 0.0,
        })
    }

    /// Fill a whole entry, which `mitigated` marks as a member of a non-singleton cluster.
    pub(crate) fn add_fill(&mut self, index: usize, projected_weight: &Scalar, mitigated: bool) {
        let bin = self.bin_mut(index, projected_weight);
        bin.projected_weight.add(projected_weight);
        bin.entry_count += 1;
        bin.mitigated_fill_count += usize::from(mitigated);
        bin.weighted_count += 1.0;
    }

    /// Fill the `share` of an entry that carries `projected_weight` of its weight. A share
    /// below one counts as a mitigated fill.
    pub(crate) fn add_share(&mut self, index: usize, projected_weight: &Scalar, share: f64) {
        let bin = self.bin_mut(index, projected_weight);
        bin.projected_weight.add(projected_weight);
        bin.entry_count += 1;
        bin.mitigated_fill_count += usize::from(share < 1.0);
        bin.weighted_count += share;
    }

    /// Round every bin's sum to the binary64 wire format once.
    pub(crate) fn to_contributions(&self) -> Vec<BinContribution> {
        self.0
            .iter()
            .map(|(&index, bin)| BinContribution {
                index,
                weight: bin.projected_weight.value().to_f64(),
                entry_count: bin.entry_count,
                mitigated_fill_count: bin.mitigated_fill_count,
                weighted_count: bin.weighted_count,
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::CompensatedSum;
    use crate::ObservableScalar;
    use numerica::domains::float::{Float, FloatLike, SingleFloat};

    fn sum<Scalar: ObservableScalar>(zero: Scalar, values: &[Scalar]) -> Scalar {
        let mut sum = CompensatedSum::new(zero);
        for value in values {
            sum.add(value);
        }
        sum.value()
    }

    #[test]
    fn cancelling_terms_keep_their_net_and_overflow_stays_infinite() {
        let big = 2.0_f64.powi(53);
        assert_eq!([big, 1.0, -big].into_iter().sum::<f64>(), 0.0);
        assert_eq!(sum(0.0, &[big, 1.0, -big]), 1.0);
        assert_eq!(sum(0.0, &[f64::MAX, f64::MAX, -f64::MAX]), f64::INFINITY);
        // The recursive sum stays finite, but its correction reaches the halfway
        // point above the largest binary64 number.
        let step = 2.0_f64.powi(969);
        assert_eq!([f64::MAX, step, step].into_iter().sum::<f64>(), f64::MAX);
        assert_eq!(sum(0.0, &[f64::MAX, step, step]), f64::INFINITY);
    }

    #[test]
    fn precision_tracking_scalars_keep_nets_below_their_own_precision() {
        let one = Float::with_val(192, 1);
        let big = one.from_usize(2).pow(192);
        let third = one.clone() / one.from_usize(3);
        assert!((big.clone() + &third - &big).is_zero());
        let net = sum(one.zero(), &[big.clone(), third.clone(), -big]);
        assert_eq!(net, third);
        assert_eq!(net.get_precision(), 192);
    }

    #[test]
    fn higher_precision_fills_raise_a_lower_precision_sum_before_adding() {
        // Binary64-precision fills leave a nonzero correction at their precision,
        // which bounds the loosely tracked precision of its sums with finer fills
        // unless both parts are first raised to the incoming precision.
        let low = Float::with_val(53, 1);
        let low_big = low.from_usize(2).pow(53);
        let one = Float::with_val(192, 1);
        let big = one.from_usize(2).pow(192);
        let third = one.clone() / one.from_usize(3);
        let expected = one.from_usize(2).pow(53) + &one + &third;
        for values in [
            vec![low_big.clone(), low.clone(), third.clone()],
            vec![
                low_big.clone(),
                low.clone(),
                big.clone(),
                third.clone(),
                -big,
            ],
        ] {
            let net = sum(low.zero(), &values);
            assert_eq!(net, expected);
            assert_eq!(net.get_precision(), 192);
        }
    }

    #[test]
    fn coarser_addends_are_raised_to_the_sum_precision_before_adding() {
        // -1 + 2^-80 needs 81 bits. A binary64-precision 1 must not round the recovered
        // error `larger - total` at its own precision, which would give 2^-79.
        let wide = Float::with_val(192, 1);
        let tail = wide.clone() / wide.from_usize(2).pow(80);
        let nearly_minus_one = -wide + &tail;
        let narrow_one = Float::with_val(53, 1);
        for values in [
            [nearly_minus_one.clone(), narrow_one.clone()],
            [narrow_one, nearly_minus_one],
        ] {
            let net = sum(values[0].zero(), &values);
            assert_eq!(net, tail);
            assert_eq!(net.get_precision(), 192);
        }
    }

    #[test]
    fn rounding_error_keeps_working_precision_before_accumulating_into_correction() {
        let one = Float::with_val(113, 1);
        let two = one.from_usize(2);
        let pow112 = two.pow(112);
        let pow111 = two.pow(111);
        let tiny = one.clone() / one.from_usize(64);
        let half = one.clone() / one.from_usize(2);
        let third_term = pow111.clone() + &half;
        assert_ne!(third_term, pow111);
        let expected = one.from_usize(33) / one.from_usize(64);
        let net = sum(
            one.zero(),
            &[pow112.clone(), tiny, third_term, -(pow112 + pow111)],
        );
        assert_eq!(net, expected);
        assert_eq!(net.get_precision(), 113);
    }
}
