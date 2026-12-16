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
/// Both parts therefore return to the widest precision seen after each operation.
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
        let at_precision = |mut scalar: Scalar| {
            scalar.set_precision(precision);
            scalar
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
        })
    }

    pub(crate) fn add_fill(&mut self, index: usize, projected_weight: &Scalar, mitigated: bool) {
        let bin = self.bin_mut(index, projected_weight);
        bin.projected_weight.add(projected_weight);
        bin.entry_count += 1;
        bin.mitigated_fill_count += usize::from(mitigated);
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
