//! Precision-generic evaluation of the multi-channel partition of unity, Eq. (5).

use std::cmp::Ordering;

use symbolica::domains::dual::HyperDual;
use thiserror::Error;
use typed_index_collections::{TiSlice, TiVec};

use crate::utils::hyperdual_utils::new_constant;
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

pub(super) fn scaled_power<T: FloatLike>(eta: &F<T>, power: usize, q_squared: &F<T>) -> F<T> {
    debug_assert!(power >= 1);
    let base = eta.square() / q_squared;
    let mut result = base.clone();
    for _ in 1..power {
        result *= &base;
    }
    result
}

pub(super) fn scaled_power_dual<T: FloatLike>(
    eta: &HyperDual<F<T>>,
    power: usize,
    q_sq_dual: &HyperDual<F<T>>,
) -> HyperDual<F<T>> {
    debug_assert!(power >= 1);
    let base = (eta.clone() * eta.clone()) / q_sq_dual.clone();
    let mut result = base.clone();
    for _ in 1..power {
        result *= base.clone();
    }
    result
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
        Self::try_new_with_powers(
            eta,
            1,
            partner_etas.into_iter().map(|partner| (partner, 1)),
            q_squared,
        )
    }

    /// Generalized Eq. (5) with per-cut even exponents `2 * power`, where `power >= 1` is chosen
    /// so `2 * power >= pole_order` for raised poles (`order >= 3`).
    pub(crate) fn try_new_with_powers<'a>(
        eta: &F<T>,
        power: usize,
        partner_etas: impl IntoIterator<Item = (&'a F<T>, usize)>,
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
        let one = eta.one();
        let partner_product = partner_etas.fold(one, |product, (partner, partner_power)| {
            product * scaled_power(partner, partner_power, q_squared)
        });
        let eta_term = scaled_power(eta, power, q_squared);
        let denominator = &eta_term + &partner_product;
        if denominator.partial_cmp(&zero) != Some(Ordering::Greater) {
            return Err(ChannelWeightError::NonPositiveDenominator);
        }
        Ok(Self {
            suppressed: eta_term / &denominator,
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
        let unit_powers: TiVec<FamilyCutId, usize> = (0..etas.len()).map(|_| 1).collect();
        self.channel_weights_with_powers(etas, &unit_powers, q_squared)
    }

    /// Evaluate generalized Eq. (5) for every active cut using per-cut even exponents `2 * powers[cut]`.
    pub(crate) fn channel_weights_with_powers<T: FloatLike>(
        &self,
        etas: &TiSlice<FamilyCutId, F<T>>,
        powers: &TiSlice<FamilyCutId, usize>,
        q_squared: &F<T>,
    ) -> Result<SectorChannelWeights<T>, MultiChannelError> {
        self.channel_weights_for_cuts_with_powers(
            self.active(),
            CutMask::EMPTY,
            etas,
            powers,
            q_squared,
        )
    }

    /// Evaluate generalized Eq. (5) for the active cuts in `evaluated_cuts`, treating cuts in
    /// `trivial_cuts` (such as the cut whose own residue is being evaluated, where `eta_k === 0`
    /// identically) analytically as [`ChannelWeights::trivial`].
    pub(crate) fn channel_weights_for_cuts_with_powers<T: FloatLike>(
        &self,
        evaluated_cuts: CutMask,
        trivial_cuts: CutMask,
        etas: &TiSlice<FamilyCutId, F<T>>,
        powers: &TiSlice<FamilyCutId, usize>,
        q_squared: &F<T>,
    ) -> Result<SectorChannelWeights<T>, MultiChannelError> {
        let partners = self.all_channel_partners();
        if etas.len() != partners.len() {
            return Err(MultiChannelError::EtaCount {
                expected: partners.len(),
                found: etas.len(),
            });
        }
        debug_assert_eq!(powers.len(), partners.len());
        let target_cuts = self.active().intersection(evaluated_cuts);
        let weights = partners
            .iter_enumerated()
            .map(|(cut, partners)| {
                target_cuts
                    .contains(cut)
                    .then(|| {
                        if trivial_cuts.contains(cut) {
                            let zero = etas[cut].zero();
                            if q_squared.partial_cmp(&zero) != Some(Ordering::Greater) {
                                return Err(MultiChannelError::Cut {
                                    cut,
                                    source: ChannelWeightError::NonPositiveScale,
                                });
                            }
                            return Ok(ChannelWeights::trivial(&etas[cut]));
                        }
                        ChannelWeights::try_new_with_powers(
                            &etas[cut],
                            powers[cut],
                            partners
                                .iter()
                                .map(|partner| (&etas[partner], powers[partner])),
                            q_squared,
                        )
                        .map_err(|source| MultiChannelError::Cut { cut, source })
                    })
                    .transpose()
            })
            .collect::<Result<_, _>>()?;
        Ok(SectorChannelWeights { weights })
    }

    /// Evaluate Eq. (5) for every active cut from `HyperDual` E-surface jets with unit powers.
    #[cfg(test)]
    pub(crate) fn channel_weights_dual<T: FloatLike>(
        &self,
        etas: &TiSlice<FamilyCutId, HyperDual<F<T>>>,
        q_squared: &F<T>,
    ) -> Result<SectorChannelWeightsDual<T>, MultiChannelError> {
        let unit_powers: TiVec<FamilyCutId, usize> = (0..etas.len()).map(|_| 1).collect();
        self.channel_weights_dual_with_powers(etas, &unit_powers, q_squared)
    }

    /// Evaluate generalized Eq. (5) for every active cut from `HyperDual` E-surface jets in the LU
    /// cut / threshold variables, using per-cut even exponents `2 * powers[cut]`.
    #[cfg(test)]
    pub(crate) fn channel_weights_dual_with_powers<T: FloatLike>(
        &self,
        etas: &TiSlice<FamilyCutId, HyperDual<F<T>>>,
        powers: &TiSlice<FamilyCutId, usize>,
        q_squared: &F<T>,
    ) -> Result<SectorChannelWeightsDual<T>, MultiChannelError> {
        self.channel_weights_dual_for_cuts_with_powers(
            self.active(),
            CutMask::EMPTY,
            etas,
            powers,
            q_squared,
        )
    }

    /// Evaluate generalized Eq. (5) on `HyperDual` jets for the active cuts in `evaluated_cuts`,
    /// treating cuts in `trivial_cuts` analytically as [`ChannelWeightsDual::trivial`].
    ///
    /// For a residue cut `k` of pole order `M_k`, `2 * powers[k] >= M_k > M_k - 1`, so
    /// `(eta_k(t)^2 / Q^2)^{powers[k]}` vanishes identically through derivative order `M_k - 1`
    /// at `t = t_k^*`, making `MC_{k,0} = 0` and `MC_{k,1} = 1` exact in the jet.
    pub(crate) fn channel_weights_dual_for_cuts_with_powers<T: FloatLike>(
        &self,
        evaluated_cuts: CutMask,
        trivial_cuts: CutMask,
        etas: &TiSlice<FamilyCutId, HyperDual<F<T>>>,
        powers: &TiSlice<FamilyCutId, usize>,
        q_squared: &F<T>,
    ) -> Result<SectorChannelWeightsDual<T>, MultiChannelError> {
        let partners = self.all_channel_partners();
        if etas.len() != partners.len() {
            return Err(MultiChannelError::EtaCount {
                expected: partners.len(),
                found: etas.len(),
            });
        }
        debug_assert_eq!(powers.len(), partners.len());
        let target_cuts = self.active().intersection(evaluated_cuts);
        let weights = partners
            .iter_enumerated()
            .map(|(cut, partners)| {
                target_cuts
                    .contains(cut)
                    .then(|| {
                        if trivial_cuts.contains(cut) {
                            let zero = q_squared.zero();
                            if q_squared.partial_cmp(&zero) != Some(Ordering::Greater) {
                                return Err(MultiChannelError::Cut {
                                    cut,
                                    source: ChannelWeightError::NonPositiveScale,
                                });
                            }
                            return Ok(ChannelWeightsDual::trivial(&etas[cut]));
                        }
                        ChannelWeightsDual::try_new_with_powers(
                            &etas[cut],
                            powers[cut],
                            partners
                                .iter()
                                .map(|partner| (&etas[partner], powers[partner])),
                            q_squared,
                        )
                        .map_err(|source| MultiChannelError::Cut { cut, source })
                    })
                    .transpose()
            })
            .collect::<Result<_, _>>()?;
        Ok(SectorChannelWeightsDual { weights })
    }
}

/// `HyperDual` counterpart of [`ChannelWeights`] for raised LU cut or threshold poles (`order >= 2`).
#[derive(Clone, Debug)]
pub(crate) struct ChannelWeightsDual<T: FloatLike> {
    suppressed: HyperDual<F<T>>,
    kept: HyperDual<F<T>>,
}

impl<T: FloatLike> ChannelWeightsDual<T> {
    fn trivial(reference: &HyperDual<F<T>>) -> Self {
        Self {
            suppressed: new_constant(reference, &reference.values[0].zero()),
            kept: new_constant(reference, &reference.values[0].one()),
        }
    }

    fn try_new_with_powers<'a>(
        eta: &HyperDual<F<T>>,
        power: usize,
        partner_etas: impl IntoIterator<Item = (&'a HyperDual<F<T>>, usize)>,
        q_squared: &F<T>,
    ) -> Result<Self, ChannelWeightError>
    where
        T: 'a,
    {
        let zero = q_squared.zero();
        if q_squared.partial_cmp(&zero) != Some(Ordering::Greater) {
            return Err(ChannelWeightError::NonPositiveScale);
        }
        let mut partner_etas = partner_etas.into_iter().peekable();
        if partner_etas.peek().is_none() {
            return Ok(Self::trivial(eta));
        }
        let q_sq_dual = new_constant(eta, q_squared);
        let one_dual = new_constant(eta, &eta.values[0].one());
        let partner_product = partner_etas.fold(one_dual, |product, (partner, partner_power)| {
            product * scaled_power_dual(partner, partner_power, &q_sq_dual)
        });
        let eta_term = scaled_power_dual(eta, power, &q_sq_dual);
        let denominator = eta_term.clone() + partner_product.clone();
        if denominator.values[0].partial_cmp(&zero) != Some(Ordering::Greater) {
            return Err(ChannelWeightError::NonPositiveDenominator);
        }
        Ok(Self {
            suppressed: eta_term / denominator.clone(),
            kept: partner_product / denominator,
        })
    }

    fn branch(&self, branch: ChannelBranch) -> &HyperDual<F<T>> {
        match branch {
            ChannelBranch::Suppressed => &self.suppressed,
            ChannelBranch::Kept => &self.kept,
        }
    }
}

/// `HyperDual` counterpart of [`SectorChannelWeights`] for raised LU cut poles (`order >= 2`).
#[derive(Clone, Debug)]
pub(crate) struct SectorChannelWeightsDual<T: FloatLike> {
    weights: TiVec<FamilyCutId, Option<ChannelWeightsDual<T>>>,
}

impl<T: FloatLike> SectorChannelWeightsDual<T> {
    fn get(&self, cut: FamilyCutId) -> Option<&ChannelWeightsDual<T>> {
        self.weights.get(cut).and_then(Option::as_ref)
    }

    pub(crate) fn product(&self, block: &IrBlockPlan, kept: CutMask) -> HyperDual<F<T>> {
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
        let one = {
            let kept = &weight(first).kept;
            new_constant(kept, &kept.values[0].one())
        };
        block.cuts.iter().fold(one, |product, cut| {
            let branch = if kept.contains(cut) {
                ChannelBranch::Kept
            } else {
                ChannelBranch::Suppressed
            };
            product * weight(cut).branch(branch).clone()
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::subtraction::observable_sector::IrConnectivity;
    use crate::utils::ArbPrec;
    use crate::utils::hyperdual_utils::{extract_t_derivatives, simple_n_deriv_shape};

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

    #[test]
    fn dual_eq5_matches_finite_differences_and_preserves_partition_of_unity() {
        let plan = chain_plan();
        let q_squared = F(2.25_f64);
        let base = [0.3, -0.7, 0.45, 1.9, -0.25];
        let vel = [0.4, -0.2, 0.8, -0.5, 0.3];
        let acc = [0.1, 0.3, -0.2, 0.05, -0.15];

        let shape = HyperDual::<F<f64>>::new(simple_n_deriv_shape(2));
        let t = shape.variable(0, F(0.0));
        let t_sq = t.clone() * t.clone();
        let eval_scalar = |dt: f64| {
            let etas: TiVec<FamilyCutId, F<f64>> = (0..5)
                .map(|i| F(base[i] + vel[i] * dt + 0.5 * acc[i] * dt * dt))
                .collect();
            plan.channel_weights(&etas, &q_squared).unwrap()
        };
        let dual_etas: TiVec<FamilyCutId, HyperDual<F<f64>>> = (0..5)
            .map(|i| {
                new_constant(&t, &F(base[i]))
                    + new_constant(&t, &F(vel[i])) * t.clone()
                    + new_constant(&t, &F(0.5 * acc[i])) * t_sq.clone()
            })
            .collect();
        let dual_weights = plan.channel_weights_dual(&dual_etas, &q_squared).unwrap();

        let h = 1.0e-5_f64;
        let w_m = eval_scalar(-h);
        let w_0 = eval_scalar(0.0);
        let w_p = eval_scalar(h);

        for block in plan.blocks() {
            // Partition of unity holds identically across all Taylor orders: 1 + 0*t + 0*t^2.
            let total = block
                .cuts
                .supersets_within(CutMask::EMPTY)
                .fold(new_constant(&t, &F(0.0)), |sum, kept| {
                    sum + dual_weights.product(block, kept)
                });
            let derivs = extract_t_derivatives(total);
            assert!((derivs[0].0 - 1.0).abs() < 1e-13);
            assert!(derivs[1].0.abs() < 1e-13);
            assert!(derivs[2].0.abs() < 1e-12);

            for kept in &block.kept_masks {
                let derivs = extract_t_derivatives(dual_weights.product(block, kept.kept));
                let f_m = w_m.product(block, kept.kept).0;
                let f_0 = w_0.product(block, kept.kept).0;
                let f_p = w_p.product(block, kept.kept).0;
                let fd1 = (f_p - f_m) / (2.0 * h);
                let fd2 = (f_p - 2.0 * f_0 + f_m) / (h * h);
                assert!((derivs[0].0 - f_0).abs() < 1e-13);
                assert!(
                    (derivs[1].0 - fd1).abs() < 1e-7 * (1.0 + fd1.abs()),
                    "1st deriv mismatch: dual={} fd={}",
                    derivs[1].0,
                    fd1
                );
                assert!(
                    (derivs[2].0 - fd2).abs() < 1e-4 * (1.0 + fd2.abs()),
                    "2nd deriv mismatch: dual={} fd={}",
                    derivs[2].0,
                    fd2
                );
            }
        }
    }

    #[test]
    fn raised_order_three_cut_vanishing_derivatives_on_threshold() {
        // For a cut of pole order M = 3 (like a 2L double self-energy), power p = ceil(3/2) = 2
        // yields (eta^2 / Q^2)^2 = O(t^4), so at eta_i(t*) = 0 the kept branch satisfies
        // MC_{i,1}(t*) = 1, d/dt = 0, d^2/dt^2 = 0 (no 1/eta_partner^2 blowup) and the suppressed
        // branch satisfies MC_{i,0} = O(t^4), killing the 1/t^3 pole completely.
        let plan = chain_plan();
        let q_squared = F(4.0_f64);
        let powers: TiVec<FamilyCutId, usize> = vec![2, 1, 1, 1, 1].into();

        let shape = HyperDual::<F<f64>>::new(simple_n_deriv_shape(3));
        let t = shape.variable(0, F(0.0));
        // Cut 0 sits on its threshold eta_0(0) = 0 with non-zero velocity; partner cut 1 is
        // near a soft pinch (small eta_1 = 1e-3).
        let dual_etas: TiVec<FamilyCutId, HyperDual<F<f64>>> = vec![
            new_constant(&t, &F(1.7)) * t.clone(),
            new_constant(&t, &F(1.0e-3)) + new_constant(&t, &F(0.3)) * t.clone(),
            new_constant(&t, &F(0.5)) - new_constant(&t, &F(0.2)) * t.clone(),
            new_constant(&t, &F(0.8)) + new_constant(&t, &F(0.1)) * t.clone(),
            new_constant(&t, &F(0.6)) - new_constant(&t, &F(0.4)) * t.clone(),
        ]
        .into();

        let weights = plan
            .channel_weights_dual_with_powers(&dual_etas, &powers, &q_squared)
            .unwrap();
        let kept = extract_t_derivatives(
            weights
                .get(FamilyCutId(0))
                .unwrap()
                .branch(ChannelBranch::Kept)
                .clone(),
        );
        let suppressed = extract_t_derivatives(
            weights
                .get(FamilyCutId(0))
                .unwrap()
                .branch(ChannelBranch::Suppressed)
                .clone(),
        );
        assert!((kept[0].0 - 1.0).abs() < 1e-15);
        assert!(kept[1].0.abs() < 1e-15);
        assert!(kept[2].0.abs() < 1e-15);
        assert!(kept[3].0.abs() < 1e-15);
        for d in &suppressed {
            assert!(d.0.abs() < 1e-15, "expected zero jet, got {d:?}");
        }
    }

    #[test]
    fn block_scoped_and_trivial_residue_weights_avoid_spurious_zero_over_zero() {
        let plan = chain_plan();
        let q_squared = F(2.25_f64);
        let unit_powers: TiVec<FamilyCutId, usize> = (0..5).map(|_| 1).collect();
        // Block 0 = {0, 1} (partner of 1 is 2), Block 1 = {3} (partners of 3 are 2, 4).
        let block_0 = &plan.blocks()[0];
        let block_1 = &plan.blocks()[1];
        assert_eq!(block_0.cuts, cuts(&[0, 1]));
        assert_eq!(block_1.cuts, cuts(&[3]));

        // Case 1: Evaluating on residue 1 with partner 2 also numerically ~0 AND unrelated block 1
        // hitting exact 0/0 (eta_3 = 0, eta_4 = 0). Full evaluation fails with NonPositiveDenominator,
        // while block-scoped evaluation with cut 1 marked trivial succeeds cleanly with MC_{1} = (0, 1).
        let degenerate = etas::<f64>(&[0.5, 1e-16, 0.0, 0.0, 0.0]);
        assert_eq!(
            plan.channel_weights_with_powers(&degenerate, &unit_powers, &q_squared),
            Err(MultiChannelError::Cut {
                cut: FamilyCutId(3),
                source: ChannelWeightError::NonPositiveDenominator
            })
        );
        let scoped = plan
            .channel_weights_for_cuts_with_powers(
                block_0.cuts,
                cuts(&[1]),
                &degenerate,
                &unit_powers,
                &q_squared,
            )
            .unwrap();
        assert_eq!(
            scoped.get(FamilyCutId(1)).unwrap(),
            &ChannelWeights::trivial(&q_squared)
        );
        assert!(scoped.get(FamilyCutId(3)).is_none());
        assert_eq!(scoped.product(block_0, cuts(&[0, 1])), F(1.0));

        // Case 2: Dual variant with cut 3 marked trivial avoids 0/0 when partner eta_2 = 0 and
        // unrelated block 0 hits 0/0 (eta_1 = 0, eta_2 = 0).
        let shape = HyperDual::<F<f64>>::new(simple_n_deriv_shape(1));
        let t = shape.variable(0, F(0.0));
        let dual_etas: TiVec<FamilyCutId, HyperDual<F<f64>>> = [0.5, 0.0, 0.0, 0.0, 1.0]
            .into_iter()
            .enumerate()
            .map(|(i, base)| {
                let slope = if i == 3 { 2.0 } else { 0.3 };
                new_constant(&t, &F(base)) + new_constant(&t, &F(slope)) * t.clone()
            })
            .collect();
        let scoped_dual = plan
            .channel_weights_dual_for_cuts_with_powers(
                block_1.cuts,
                cuts(&[3]),
                &dual_etas,
                &unit_powers,
                &q_squared,
            )
            .unwrap();
        let derivs = extract_t_derivatives(scoped_dual.product(block_1, cuts(&[3])));
        assert_eq!(derivs[0], F(1.0));
        assert_eq!(derivs[1], F(0.0));
    }
}
