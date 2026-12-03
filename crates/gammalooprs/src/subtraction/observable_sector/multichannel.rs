//! Precision-generic evaluation of the multi-channel partition of unity, Eq. (5).

use std::cmp::Ordering;

use thiserror::Error;
use typed_index_collections::{TiSlice, TiVec};

use crate::utils::{F, FloatLike};

use super::cut_mask::{CutMask, FamilyCutId};
use super::sector_plan::{CutFamilySectorPlan, IrBlockPlan};

/// The term of Eq. (5) selected by `sigma_i`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ChannelBranch {
    /// `sigma_i = 0`: `MC_{i,0}`, which vanishes on the threshold of cut `i`.
    Suppressed,
    /// `sigma_i = 1`: `MC_{i,1}`, which vanishes on the thresholds of the partners `J_i`.
    Kept,
}

/// Why one cut's multi-channel factors cannot be evaluated.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Error)]
pub enum ChannelWeightError {
    #[error("the multi-channel scale Q^2 must be positive")]
    NonPositiveScale,
    #[error(
        "the Eq. (5) denominator is not positive: the threshold meets a partner threshold, so \
         the point lies outside the sector"
    )]
    NonPositiveDenominator,
}

/// Why the multi-channel factors of a sector cannot be evaluated.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Error)]
pub enum MultiChannelError {
    #[error("{found} E-surface values were supplied for a family of {expected} cuts")]
    EtaCount { expected: usize, found: usize },
    #[error("multi-channel factors of cut {cut}", cut = cut.0)]
    Cut {
        cut: FamilyCutId,
        #[source]
        source: ChannelWeightError,
    },
}

/// The two terms `MC_{i,0}` and `MC_{i,1}` of Eq. (5) for one active cut `i`,
///
/// ```text
/// MC_{i,0} = eta_i^2 / (eta_i^2 + P_i),   MC_{i,1} = P_i / (eta_i^2 + P_i),
/// P_i = Q^2 prod_{j in J_i} (eta_j^2 / Q^2),
/// ```
///
/// where `eta_j` is the E-surface function of cut `j`. Both terms are computed from their own
/// numerators rather than as a complement, so `MC_{i,1}` keeps its relative precision where
/// `MC_{i,0}` approaches one and conversely. On the threshold of cut `i` the terms are exactly
/// `MC_{i,0} = 0` and `MC_{i,1} = 1`.
///
/// A cut without partners needs no multi-channeling: its factors are `MC_{i,0} = 0` and
/// `MC_{i,1} = 1` identically, rather than the literal empty-product value of Eq. (5).
///
/// ```
/// use gammalooprs::subtraction::observable_sector::{ChannelBranch, ChannelWeights};
/// use gammalooprs::utils::F;
///
/// let q_squared = F(4.0);
/// let weights = ChannelWeights::try_new(&F(0.0), [&F(0.5)], &q_squared)?;
/// assert_eq!(weights.branch(ChannelBranch::Suppressed), &F(0.0));
/// assert_eq!(weights.branch(ChannelBranch::Kept), &F(1.0));
/// # Ok::<(), gammalooprs::subtraction::observable_sector::ChannelWeightError>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct ChannelWeights<T: FloatLike> {
    suppressed: F<T>,
    kept: F<T>,
}

impl<T: FloatLike> ChannelWeights<T> {
    /// The factors of a cut without partners: `MC_{i,0} = 0` and `MC_{i,1} = 1`.
    #[must_use]
    pub fn trivial(reference: &F<T>) -> Self {
        Self {
            suppressed: reference.zero(),
            kept: reference.one(),
        }
    }

    /// Evaluate Eq. (5) from the E-surface values of the cut and its partners.
    ///
    /// All values must be taken at the same point: the current residue or counterterm point of
    /// the cut being evaluated. A partner's `eta_j` is never taken at its own root. Without
    /// partners the result is [`Self::trivial`].
    ///
    /// # Errors
    ///
    /// Returns [`ChannelWeightError::NonPositiveScale`] for `q_squared <= 0`, and
    /// [`ChannelWeightError::NonPositiveDenominator`] when `eta_i` and a partner vanish together
    /// or a value is not a number. Inside the sector the paper's statement excludes such
    /// points, so the error signals a point outside the sector or an inconsistent partner set.
    pub fn try_new<'a>(
        eta: &F<T>,
        partner_etas: impl IntoIterator<Item = &'a F<T>>,
        q_squared: &F<T>,
    ) -> Result<Self, ChannelWeightError>
    where
        T: 'a,
    {
        let zero = eta.zero();
        if q_squared.partial_cmp(&zero) != Some(Ordering::Greater) {
            return Err(ChannelWeightError::NonPositiveScale);
        }
        let mut partner_etas = partner_etas.into_iter().peekable();
        if partner_etas.peek().is_none() {
            return Ok(Self::trivial(eta));
        }
        let partner_product = partner_etas.fold(q_squared.clone(), |product, partner| {
            product * (partner.square() / q_squared)
        });
        let eta_squared = eta.square();
        let denominator = &eta_squared + &partner_product;
        if denominator.partial_cmp(&zero) != Some(Ordering::Greater) {
            return Err(ChannelWeightError::NonPositiveDenominator);
        }
        Ok(Self {
            suppressed: eta_squared / &denominator,
            kept: partner_product / denominator,
        })
    }

    /// `MC_{i,0}` or `MC_{i,1}`.
    #[must_use]
    pub fn branch(&self, branch: ChannelBranch) -> &F<T> {
        match branch {
            ChannelBranch::Suppressed => &self.suppressed,
            ChannelBranch::Kept => &self.kept,
        }
    }
}

/// The Eq. (5) factors of every active cut of a sector, evaluated at one point.
///
/// Build it with [`CutFamilySectorPlan::channel_weights`].
#[derive(Clone, Debug, PartialEq)]
pub struct SectorChannelWeights<T: FloatLike> {
    weights: TiVec<FamilyCutId, Option<ChannelWeights<T>>>,
}

impl<T: FloatLike> SectorChannelWeights<T> {
    /// The factors of an active cut, or `None` for an inactive one.
    #[must_use]
    pub fn get(&self, cut: FamilyCutId) -> Option<&ChannelWeights<T>> {
        self.weights.get(cut).and_then(Option::as_ref)
    }

    /// The multi-channel product `prod_{k in I_a} MC_{k,sigma_k}` of Eqs. (6) and (7) for the
    /// block `I_a` and the choice `sigma` whose kept cuts are `kept`.
    ///
    /// # Panics
    ///
    /// Panics if `block` contains an inactive cut, which happens only when the block does not
    /// belong to the plan the weights were evaluated for, or if `kept` is not a subset of it.
    #[must_use]
    pub fn product(&self, block: &IrBlockPlan, kept: CutMask) -> F<T> {
        assert!(
            kept.is_subset(block.cuts),
            "kept cuts {kept} are not a subset of block {}",
            block.cuts
        );
        let weight = |cut: FamilyCutId| {
            self.get(cut)
                .expect("an IR block contains only active cuts of its own sector")
        };
        let first = block.cuts.first().expect("an IR block is never empty");
        block
            .cuts
            .iter()
            .fold(weight(first).kept.one(), |product, cut| {
                let branch = if kept.contains(cut) {
                    ChannelBranch::Kept
                } else {
                    ChannelBranch::Suppressed
                };
                product * weight(cut).branch(branch)
            })
    }
}

impl CutFamilySectorPlan {
    /// Evaluate Eq. (5) for every active cut from the E-surface values `etas` of all family cuts.
    ///
    /// Every entry must be the E-surface function of its cut evaluated at one and the same
    /// point: the current residue or counterterm point. Inactive cuts outside every partner set
    /// are ignored.
    ///
    /// # Errors
    ///
    /// Returns [`MultiChannelError::EtaCount`] when `etas` does not cover the family, and
    /// [`MultiChannelError::Cut`] when a cut's factors fail (see [`ChannelWeights::try_new`]).
    pub fn channel_weights<T: FloatLike>(
        &self,
        etas: &TiSlice<FamilyCutId, F<T>>,
        q_squared: &F<T>,
    ) -> Result<SectorChannelWeights<T>, MultiChannelError> {
        let partners = self.all_channel_partners();
        if etas.len() != partners.len() {
            return Err(MultiChannelError::EtaCount {
                expected: partners.len(),
                found: etas.len(),
            });
        }
        let weights = partners
            .iter_enumerated()
            .map(|(cut, partners)| {
                self.active()
                    .contains(cut)
                    .then(|| {
                        ChannelWeights::try_new(
                            &etas[cut],
                            partners.iter().map(|partner| &etas[partner]),
                            q_squared,
                        )
                        .map_err(|source| MultiChannelError::Cut { cut, source })
                    })
                    .transpose()
            })
            .collect::<Result<_, _>>()?;
        Ok(SectorChannelWeights { weights })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::subtraction::observable_sector::IrConnectivity;
    use crate::utils::ArbPrec;

    fn cuts(positions: &[usize]) -> CutMask {
        positions.iter().copied().map(FamilyCutId).collect()
    }

    fn etas<T: FloatLike>(values: &[f64]) -> TiVec<FamilyCutId, F<T>> {
        values.iter().copied().map(F::from_f64).collect()
    }

    /// The chain 0-1-2-3-4 used by the planner tests, sector I = {0, 1, 3}.
    fn chain_plan() -> CutFamilySectorPlan {
        IrConnectivity::try_from_pairs(
            5,
            [(0, 1), (1, 2), (2, 3), (3, 4)].map(|(a, b)| (FamilyCutId(a), FamilyCutId(b))),
        )
        .unwrap()
        .sector_plan(cuts(&[0, 1, 3]))
    }

    fn check_partition_of_unity<T: FloatLike>(tolerance: f64) {
        let plan = chain_plan();
        let q_squared = F::<T>::from_f64(2.25);
        let samples = [
            [0.3, -0.7, 0.11, 1.9, -0.05],
            [-1.2, 0.002, 0.8, -0.4, 0.6],
            [0.0, 0.5, -0.25, 0.0, 3.0],
        ];
        for sample in samples {
            let etas = etas::<T>(&sample);
            let weights = plan.channel_weights(&etas, &q_squared).unwrap();
            for block in plan.blocks() {
                // Sum over every sigma in {0, 1}^{I_a}, including the pruned masks.
                let total = block
                    .cuts
                    .supersets_within(CutMask::EMPTY)
                    .fold(q_squared.zero(), |total, kept| {
                        total + weights.product(block, kept)
                    });
                let error = (total - q_squared.one()).into_ff64().0.abs();
                assert!(error <= tolerance, "partition of unity off by {error:e}");
                // Pruned non-empty masks lack a cut without partners and carry a vanishing product;
                // the empty mask is pruned because it has no residue.
                for kept in block.cuts.supersets_within(CutMask::EMPTY) {
                    if !kept.is_empty() && !block.kept_masks.iter().any(|mask| mask.kept == kept) {
                        assert_eq!(weights.product(block, kept), q_squared.zero());
                    }
                }
            }
        }
    }

    #[test]
    fn eq5_is_a_partition_of_unity_in_f64_and_arb() {
        check_partition_of_unity::<f64>(4.0 * f64::EPSILON);
        check_partition_of_unity::<ArbPrec>(1e-30);
    }

    fn check_residue_limits<T: FloatLike>() {
        let q_squared = F::<T>::from_f64(9.0);
        let partners = etas::<T>(&[0.4, -2.0]);
        let on_threshold =
            ChannelWeights::try_new(&F::from_f64(0.0), partners.iter(), &q_squared).unwrap();
        assert_eq!(
            on_threshold.branch(ChannelBranch::Suppressed),
            &q_squared.zero()
        );
        assert_eq!(on_threshold.branch(ChannelBranch::Kept), &q_squared.one());
        // A partner threshold suppresses the kept branch with a double zero.
        let on_partner =
            ChannelWeights::try_new(&F::from_f64(0.7), etas::<T>(&[0.0, 1.0]).iter(), &q_squared)
                .unwrap();
        assert_eq!(on_partner.branch(ChannelBranch::Kept), &q_squared.zero());
        assert_eq!(
            on_partner.branch(ChannelBranch::Suppressed),
            &q_squared.one()
        );
        let near_partner = |eta: f64| {
            ChannelWeights::try_new(&F::from_f64(0.7), etas::<T>(&[eta, 1.0]).iter(), &q_squared)
                .unwrap()
                .branch(ChannelBranch::Kept)
                .into_ff64()
                .0
        };
        let ratio = near_partner(1e-4) / near_partner(1e-3);
        assert!(
            (ratio - 1e-2).abs() < 1e-6,
            "kept branch scales as eta_j^2, got {ratio}"
        );
    }

    #[test]
    fn residue_and_partner_limits_are_exact() {
        check_residue_limits::<f64>();
        check_residue_limits::<ArbPrec>();
    }

    #[test]
    fn denominators_and_scales_are_validated() {
        let q_squared = F(1.0);
        assert_eq!(
            ChannelWeights::try_new(&F(0.0), [&F(0.0)], &q_squared),
            Err(ChannelWeightError::NonPositiveDenominator)
        );
        assert_eq!(
            ChannelWeights::try_new(&F(f64::NAN), [&F(1.0)], &q_squared),
            Err(ChannelWeightError::NonPositiveDenominator)
        );
        assert_eq!(
            ChannelWeights::try_new(&F(1.0), [&F(1.0)], &F(0.0)),
            Err(ChannelWeightError::NonPositiveScale)
        );
        assert_eq!(
            ChannelWeights::try_new(&F(0.3), [], &q_squared),
            Ok(ChannelWeights::trivial(&q_squared))
        );
        let plan = chain_plan();
        assert_eq!(
            plan.channel_weights(&etas::<f64>(&[1.0; 4]), &q_squared),
            Err(MultiChannelError::EtaCount {
                expected: 5,
                found: 4
            })
        );
        // Cut 1 and its partner 2 vanish together: the point is outside the sector.
        assert_eq!(
            plan.channel_weights(&etas::<f64>(&[1.0, 0.0, 0.0, 1.0, 1.0]), &q_squared),
            Err(MultiChannelError::Cut {
                cut: FamilyCutId(1),
                source: ChannelWeightError::NonPositiveDenominator
            })
        );
    }

    #[test]
    fn f64_and_arb_agree_away_from_cancellations() {
        let plan = chain_plan();
        let sample = [0.37, -1.1, 0.013, 0.52, -0.9];
        let low = plan
            .channel_weights(&etas::<f64>(&sample), &F(2.0))
            .unwrap();
        let high = plan
            .channel_weights(&etas::<ArbPrec>(&sample), &F::from_f64(2.0))
            .unwrap();
        for cut in plan.active().iter() {
            for branch in [ChannelBranch::Suppressed, ChannelBranch::Kept] {
                let low = low.get(cut).unwrap().branch(branch).0;
                let high = high.get(cut).unwrap().branch(branch).into_ff64().0;
                assert!((low - high).abs() <= 4.0 * f64::EPSILON * high.abs().max(1.0));
            }
        }
        assert!(low.get(FamilyCutId(2)).is_none());
    }
}
