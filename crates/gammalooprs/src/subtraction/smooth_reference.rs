//! Single-pass smooth reference subtraction of a discrete LU observable.
//!
//! Every bin `alpha` of the configured observable integrates
//! `S^alpha = sum_k O_k^alpha R_k`. Each residue `R_k` and every threshold
//! counterterm is evaluated once; the bins only differ by scalar weights:
//!
//! * the bare residue of cut group `k` carries `O_k^alpha` of its own event;
//! * a counterterm at a threshold that is a cut carries
//!   `O_k^alpha(k*) - O_ref^alpha(k*)` at its projected point `k*`;
//! * any other counterterm carries `O_k^alpha(k*)`.
//!
//! Observables at `k*` are rebuilt on each cut's own LU root, so they are
//! constant along LU rays. A weight is used as a constant scalar along the
//! radial counterterm map. For a raised pole this holds only in the fixed (F)
//! and origin (H) cases of the cut edges, which this module certifies or refuses.

use crate::graph::{LmbIndex, LoopMomentumBasis};
use crate::momentum::{SignOrZero, ThreeMomentum, sample::LoopIndex};
use crate::observables::{
    EventProcessingRuntime, HistogramBinPosition, HistogramEstimator, HistogramSnapshotKind,
    ObservableBinEntry,
};
use crate::processes::CutGroupId;
use crate::settings::RuntimeSettings;
use crate::settings::runtime::{SmoothPrimaryTerm, SmoothReference, SmoothReferenceSettings};
use crate::subtraction::lu_counterterm::LUThresholdSide;
use crate::utils::{F, FloatLike};
use linnet::half_edge::involution::EdgeIndex;
use spenso::algebra::complex::Complex;
use std::collections::BTreeSet;
use std::ops::Index;
use thiserror::Error;
use typed_index_collections::TiVec;

/// Configuration and evaluation failures of smooth reference subtraction.
#[derive(Debug, Error)]
pub(crate) enum SmoothReferenceError {
    #[error("smooth reference subtraction needs the configured observable '{0}'")]
    UnknownObservable(String),
    #[error("smooth reference observable '{0}' must use a discrete histogram")]
    NotDiscrete(String),
    #[error(
        "smooth reference observable '{0}' must not use histogram selections or misbinning mitigation"
    )]
    Selected(String),
    #[error("smooth reference subtraction needs every residue, so it rejects active selectors")]
    GlobalSelectors,
    #[error("smooth reference subtraction applies only to cross sections")]
    NotCrossSection,
    #[error("smooth reference primary bin {bin_id} is not a bin of observable '{observable}'")]
    UnknownPrimaryBin { observable: String, bin_id: isize },
    #[error("smooth reference primary repeats bin {0}")]
    RepeatedPrimaryBin(isize),
    #[error("smooth reference primary coefficient {coefficient} of bin {bin_id} is not finite")]
    NonFiniteCoefficient { bin_id: isize, coefficient: f64 },
    #[error("graph '{graph}' has no active reference cut group {group}")]
    InactiveReferenceGroup { graph: String, group: usize },
    #[error("graph '{graph}' threshold {energies:?} coincides with cuts of several cut groups")]
    AmbiguousThreshold {
        graph: String,
        energies: Vec<EdgeIndex>,
    },
    #[error(
        "graph '{graph}' cut group {owner}: the {class:?} weight of threshold {energies:?} at threshold order {threshold_order} and LU order {lu_order} cannot be certified constant along its counterterm map: {reason}"
    )]
    UncertifiedRaisedWeight {
        graph: String,
        owner: usize,
        class: SmoothWeightClass,
        energies: Vec<Vec<EdgeIndex>>,
        threshold_order: usize,
        lu_order: usize,
        reason: String,
    },
}

/// The validated smooth reference configuration of one evaluation.
#[derive(Debug, Clone)]
pub(crate) struct SmoothReferencePlan<'a> {
    pub(crate) settings: &'a SmoothReferenceSettings,
    /// Canonical bins of the observable, including underflow and overflow.
    pub(crate) bin_count: usize,
    /// Canonical bin indices and coefficients of the primary integrand.
    primary: Vec<(usize, f64)>,
}

impl<'a> SmoothReferencePlan<'a> {
    /// Validate `subtraction.smooth_reference` against the compiled observables.
    /// Returns `None` when smooth reference subtraction is not configured.
    pub(crate) fn compile(
        settings: &'a RuntimeSettings,
        runtime: Option<&EventProcessingRuntime>,
    ) -> Result<Option<Self>, SmoothReferenceError> {
        let Some(smooth) = &settings.subtraction.smooth_reference else {
            return Ok(None);
        };
        let unknown = || SmoothReferenceError::UnknownObservable(smooth.observable.clone());
        let runtime = runtime.ok_or_else(unknown)?;
        if runtime.has_selectors() {
            return Err(SmoothReferenceError::GlobalSelectors);
        }
        let (_, histogram) = runtime
            .definition()
            .histograms()
            .find(|(name, _)| *name == smooth.observable)
            .ok_or_else(unknown)?;
        let min_bin_id = match (histogram.kind, histogram.discrete_min_bin_id) {
            (HistogramSnapshotKind::Discrete, Some(min_bin_id)) => min_bin_id,
            _ => return Err(SmoothReferenceError::NotDiscrete(smooth.observable.clone())),
        };
        if histogram.estimator != HistogramEstimator::Unmodified
            || settings
                .observables
                .get(&smooth.observable)
                .is_some_and(|observable| !observable.selections.is_empty())
        {
            return Err(SmoothReferenceError::Selected(smooth.observable.clone()));
        }
        let default_primary = [SmoothPrimaryTerm {
            bin_id: 0,
            coefficient: 1.0,
        }];
        let terms = if smooth.primary.is_empty() {
            &default_primary[..]
        } else {
            &smooth.primary[..]
        };
        let mut seen = BTreeSet::new();
        let primary = terms
            .iter()
            .map(|term| {
                if !term.coefficient.is_finite() {
                    return Err(SmoothReferenceError::NonFiniteCoefficient {
                        bin_id: term.bin_id,
                        coefficient: term.coefficient,
                    });
                }
                if !seen.insert(term.bin_id) {
                    return Err(SmoothReferenceError::RepeatedPrimaryBin(term.bin_id));
                }
                let index = term.bin_id.abs_diff(min_bin_id);
                if term.bin_id < min_bin_id || index >= histogram.n_bins {
                    return Err(SmoothReferenceError::UnknownPrimaryBin {
                        observable: smooth.observable.clone(),
                        bin_id: term.bin_id,
                    });
                }
                Ok((index, term.coefficient))
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Some(Self {
            settings: smooth,
            bin_count: histogram.n_bins + 2,
            primary,
        }))
    }

    /// Bins of the classified entries of one event: summed modifiers per
    /// canonical bin. A rejected event fills no bin.
    pub(crate) fn bins<T: FloatLike>(
        &self,
        entries: Option<Vec<ObservableBinEntry<F<T>>>>,
        zero: &F<T>,
    ) -> Vec<Complex<F<T>>> {
        let n_bins = self.bin_count - 2;
        let mut bins = vec![Complex::new_re(zero.clone()); self.bin_count];
        for entry in entries.into_iter().flatten() {
            let index = match entry.position {
                HistogramBinPosition::InRange(index) => index,
                HistogramBinPosition::Underflow => n_bins,
                HistogramBinPosition::Overflow => n_bins + 1,
            };
            bins[index] += entry.weight_modifier;
        }
        bins
    }

    /// The primary integrand of the configured bins.
    pub(crate) fn primary<T: FloatLike>(&self, bins: &[Complex<F<T>>]) -> Complex<F<T>> {
        let zero = bins[0].re.zero();
        self.primary
            .iter()
            .fold(Complex::new_re(zero), |total, (index, coefficient)| {
                total + bins[*index].clone() * Complex::new_re(F::<T>::from_f64(*coefficient))
            })
    }
}

/// The cut group, if any, whose cut a threshold coincides with.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ThresholdTarget {
    CutGroup(CutGroupId),
    Other,
}

/// Classify a threshold by its sorted energy edges against the cuts of active groups.
///
/// # Errors
/// A threshold matching cuts of several active cut groups is ambiguous.
pub(crate) fn threshold_target<'cut>(
    graph: &str,
    energies: &[EdgeIndex],
    active_group_cuts: impl Iterator<Item = (CutGroupId, &'cut [EdgeIndex])>,
) -> Result<ThresholdTarget, SmoothReferenceError> {
    let mut groups = active_group_cuts
        .filter(|(_, cut)| {
            cut.len() == energies.len() && {
                let mut cut = cut.to_vec();
                cut.sort();
                cut == energies
            }
        })
        .map(|(group, _)| group)
        .collect::<BTreeSet<_>>()
        .into_iter();
    match (groups.next(), groups.next()) {
        (None, _) => Ok(ThresholdTarget::Other),
        (Some(group), None) => Ok(ThresholdTarget::CutGroup(group)),
        _ => Err(SmoothReferenceError::AmbiguousThreshold {
            graph: graph.to_owned(),
            energies: energies.to_vec(),
        }),
    }
}

/// How the counterterm of a threshold is weighted for each bin.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SmoothWeightClass {
    /// The threshold is a cut of the owner itself: the reference term cancels it.
    Zero,
    /// `O_owner(k*)`, for a threshold that is no cut or a zero reference.
    Residue,
    /// `O_owner(k*) - O_ref(k*)`, for a threshold that is a cut of another group.
    ResidueMinusReference,
}

impl SmoothWeightClass {
    pub(crate) fn single(
        target: ThresholdTarget,
        reference: SmoothReference,
        owner: CutGroupId,
    ) -> Self {
        match (target, reference) {
            (ThresholdTarget::Other, _) | (_, SmoothReference::Zero) => Self::Residue,
            (ThresholdTarget::CutGroup(group), _) if group == owner => Self::Zero,
            (ThresholdTarget::CutGroup(_), _) => Self::ResidueMinusReference,
        }
    }

    /// An iterated counterterm follows its cut threshold, whichever side it is on.
    pub(crate) fn iterated(left: Self, right: Self) -> Self {
        if left == Self::Residue { right } else { left }
    }
}

/// How the rebuilt event of a cut moves along a radial counterterm map, from
/// the loop parts `M_x` of its cut edges in the threshold's own LMB.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum CutProjection {
    /// F: no cut edge depends on the active coordinates, `M_x^A = 0`.
    Fixed,
    /// H: every cut edge depends only on active coordinates, `M_x^B = 0`, and
    /// `M_x^A c = 0` for the counterterm centre `c`.
    Origin,
    /// `M_x^B = 0`, but the centre shifts the cut edges: `M_x^A c != 0`.
    ShiftedOrigin,
    /// Some cut edges are F and the others H.
    Mixed,
    /// A cut edge depends on both active and complement coordinates.
    Varying,
}

impl CutProjection {
    /// Classify the cut `edges` against one threshold side.
    pub(crate) fn classify(
        edges: &[EdgeIndex],
        lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        side: &LUThresholdSide,
    ) -> Self {
        let lmb = &lmbs[side.parent_lmb];
        let mut fixed = false;
        let mut origin = false;
        let mut shifted = false;
        for edge in edges {
            let signature = &lmb.edge_signatures[*edge].internal;
            let mut active_zero = true;
            let mut complement_zero = true;
            for (loop_index, sign) in signature.iter_enumerated() {
                if *sign != SignOrZero::Zero {
                    if side.active.contains(&loop_index) {
                        active_zero = false;
                    } else {
                        complement_zero = false;
                    }
                }
            }
            if active_zero {
                fixed = true;
            } else if complement_zero {
                origin = true;
                shifted |= !centre_projection_is_zero(signature, side);
            } else {
                return Self::Varying;
            }
        }
        match (fixed, origin) {
            (true, true) => Self::Mixed,
            (false, true) if shifted => Self::ShiftedOrigin,
            (false, true) => Self::Origin,
            _ => Self::Fixed,
        }
    }
}

/// Whether `sum_a M_a c_a` vanishes exactly for the identity-frame centre.
fn centre_projection_is_zero<S>(signature: &S, side: &LUThresholdSide) -> bool
where
    S: Index<LoopIndex, Output = SignOrZero>,
{
    let zero = F(0.0);
    let mut sum = ThreeMomentum::new(zero, zero, zero);
    for (loop_index, centre) in side.active.iter().zip(&side.center) {
        match signature[*loop_index] {
            SignOrZero::Plus => sum += *centre,
            SignOrZero::Minus => sum -= *centre,
            SignOrZero::Zero => {}
        }
    }
    sum.px == zero && sum.py == zero && sum.pz == zero
}

/// Whether a counterterm weight that needs the cuts `needed` is constant along
/// the radial maps of `sides`, for the raised-pole rule of a piece of
/// threshold order `threshold_order` and owner LU order `lu_order`.
/// `owner_shift_is_zero` reports the premise for LU order two and above.
///
/// # Errors
/// Returns the reason why a weight cannot be certified.
pub(crate) fn certify_constant_weight<'cut>(
    needed: impl Iterator<Item = &'cut [EdgeIndex]>,
    lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
    sides: &[LUThresholdSide],
    threshold_order: usize,
    lu_order: usize,
    owner_shift_is_zero: bool,
) -> Result<(), String> {
    if threshold_order.max(lu_order) <= 1 {
        return Ok(());
    }
    if lu_order >= 2 && !owner_shift_is_zero {
        return Err("the owner's cut edges carry a spatial external shift".to_owned());
    }
    for cut in needed {
        let classes = sides
            .iter()
            .map(|side| CutProjection::classify(cut, lmbs, side))
            .collect::<Vec<_>>();
        let admitted = match classes.as_slice() {
            [CutProjection::Fixed | CutProjection::Origin] => true,
            [left, right] => matches!(
                (left, right),
                (CutProjection::Fixed, CutProjection::Fixed)
                    | (CutProjection::Origin, CutProjection::Fixed)
                    | (CutProjection::Fixed, CutProjection::Origin)
            ),
            _ => false,
        };
        if !admitted {
            return Err(format!("cut edges {cut:?} are {classes:?}"));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::momentum::signature::LoopExtSignature;
    use linnet::half_edge::involution::EdgeVec;
    use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike};
    use std::slice;
    use typed_index_collections::ti_vec;

    /// One LMB with two loops whose edges carry the given loop signatures.
    fn lmbs(rows: &[[isize; 2]]) -> TiVec<LmbIndex, LoopMomentumBasis> {
        ti_vec![LoopMomentumBasis {
            tree: SuBitGraph::empty(0),
            loop_edges: vec![EdgeIndex::from(0), EdgeIndex::from(1)].into(),
            ext_edges: vec![].into(),
            edge_signatures: rows
                .iter()
                .map(|row| LoopExtSignature::from((row.to_vec(), vec![])))
                .collect::<EdgeVec<_>>(),
        }]
    }

    fn side(active: &[usize], centre: &[[f64; 3]]) -> LUThresholdSide {
        LUThresholdSide {
            energies: vec![],
            parent_lmb: LmbIndex::from(0),
            active: active.iter().map(|&index| LoopIndex(index)).collect(),
            center: centre
                .iter()
                .map(|[x, y, z]| ThreeMomentum::new(F(*x), F(*y), F(*z)))
                .collect(),
        }
    }

    fn edges(indices: &[usize]) -> Vec<EdgeIndex> {
        indices
            .iter()
            .map(|&index| EdgeIndex::from(index))
            .collect()
    }

    // Edges: 0 = k0, 1 = k1, 2 = k0 + k1, 3 = k0 - k1, 4 = k1 again.
    const ROWS: [[isize; 2]; 5] = [[1, 0], [0, 1], [1, 1], [1, -1], [0, 1]];

    fn certify(cut: &[usize], sides: &[LUThresholdSide], n: usize, m: usize) -> bool {
        let lmbs = lmbs(&ROWS);
        let cut = edges(cut);
        certify_constant_weight([cut.as_slice()].into_iter(), &lmbs, sides, n, m, true).is_ok()
    }

    #[test]
    fn simple_poles_are_always_admitted() {
        let shifted = side(&[0], &[[1.0, 0.0, 0.0]]);
        assert!(certify(&[2], slice::from_ref(&shifted), 1, 1));
    }

    #[test]
    fn fixed_cuts_are_admitted_at_any_order() {
        // Active loop 0; cut edges {1, 4} depend only on k1: F.
        let active = side(&[0], &[[3.0, -1.0, 2.0]]);
        let lmbs = lmbs(&ROWS);
        assert_eq!(
            CutProjection::classify(&edges(&[1, 4]), &lmbs, &active),
            CutProjection::Fixed
        );
        for (n, m) in [(2, 1), (3, 1), (1, 2), (2, 2)] {
            assert!(certify(&[1, 4], slice::from_ref(&active), n, m));
        }
    }

    #[test]
    fn origin_cuts_need_a_zero_centre_projection() {
        let lmbs = lmbs(&ROWS);
        // Active loop 1; cut edges {1, 4} depend only on k1: H.
        let zero = side(&[1], &[[0.0, 0.0, 0.0]]);
        let nonzero = side(&[1], &[[0.0, 0.5, 0.0]]);
        assert_eq!(
            CutProjection::classify(&edges(&[1, 4]), &lmbs, &zero),
            CutProjection::Origin
        );
        assert_eq!(
            CutProjection::classify(&edges(&[1, 4]), &lmbs, &nonzero),
            CutProjection::ShiftedOrigin
        );
        for order in [2, 3] {
            assert!(certify(&[1, 4], slice::from_ref(&zero), order, 1));
            assert!(!certify(&[1, 4], slice::from_ref(&nonzero), order, 1));
        }
        // Both loops active with opposite centres: k0 - k1 has M^A c = 0 only if
        // c0 = c1, k0 + k1 only if c0 = -c1.
        let symmetric = side(&[0, 1], &[[1.0, 2.0, 3.0], [1.0, 2.0, 3.0]]);
        assert_eq!(
            CutProjection::classify(&edges(&[3]), &lmbs, &symmetric),
            CutProjection::Origin
        );
        assert_eq!(
            CutProjection::classify(&edges(&[2]), &lmbs, &symmetric),
            CutProjection::ShiftedOrigin
        );
    }

    #[test]
    fn varying_and_mixed_cuts_are_refused_at_raised_orders() {
        let lmbs = lmbs(&ROWS);
        let active = side(&[0], &[[0.0, 0.0, 0.0]]);
        // k0 + k1 depends on both the active k0 and the complement k1: V.
        assert_eq!(
            CutProjection::classify(&edges(&[2]), &lmbs, &active),
            CutProjection::Varying
        );
        // k0 is H and k1 is F: mixed.
        assert_eq!(
            CutProjection::classify(&edges(&[0, 1]), &lmbs, &active),
            CutProjection::Mixed
        );
        for (n, m) in [(2, 1), (3, 1)] {
            assert!(!certify(&[2], slice::from_ref(&active), n, m));
            assert!(!certify(&[0, 1], slice::from_ref(&active), n, m));
        }
        assert!(certify(&[2], slice::from_ref(&active), 1, 1));
    }

    #[test]
    fn iterated_cuts_live_on_one_side_or_are_fixed_on_both() {
        let left = side(&[0], &[[0.0, 0.0, 0.0]]);
        let right = side(&[1], &[[0.0, 0.0, 0.0]]);
        let shifted_left = side(&[0], &[[1.0, 0.0, 0.0]]);
        // Cut {0} lives on the left (H there) and is F for the right.
        assert!(certify(&[0], &[left.clone(), right.clone()], 2, 1));
        assert!(certify(&[1, 4], &[left.clone(), right.clone()], 2, 1));
        // A shifted centre on the side the cut lives on is refused.
        assert!(!certify(&[0], &[shifted_left, right.clone()], 2, 1));
        // k0 + k1 lives on both sides.
        assert!(!certify(&[2], &[left.clone(), right.clone()], 2, 1));
        // Fixed for both: neither side is active for the cut edges.
        let empty_left = side(&[], &[]);
        assert!(certify(&[1], &[empty_left, left], 3, 1));
    }

    #[test]
    fn raised_lu_orders_need_an_unshifted_owner() {
        let lmbs = lmbs(&ROWS);
        let active = side(&[0], &[[0.0, 0.0, 0.0]]);
        let cut = edges(&[1]);
        let certify = |shift_is_zero| {
            certify_constant_weight(
                [cut.as_slice()].into_iter(),
                &lmbs,
                slice::from_ref(&active),
                1,
                2,
                shift_is_zero,
            )
        };
        assert!(certify(true).is_ok());
        assert!(certify(false).is_err());
    }

    #[test]
    fn weight_classes_follow_cut_thresholds() {
        use SmoothReference::{CutGroup, Mean, Zero};
        let owner = CutGroupId(0);
        let other = ThresholdTarget::CutGroup(CutGroupId(1));
        let own = ThresholdTarget::CutGroup(owner);
        assert_eq!(
            SmoothWeightClass::single(ThresholdTarget::Other, CutGroup, owner),
            SmoothWeightClass::Residue
        );
        assert_eq!(
            SmoothWeightClass::single(other, Zero, owner),
            SmoothWeightClass::Residue
        );
        assert_eq!(
            SmoothWeightClass::single(own, CutGroup, owner),
            SmoothWeightClass::Zero
        );
        assert_eq!(
            SmoothWeightClass::single(other, Mean, owner),
            SmoothWeightClass::ResidueMinusReference
        );
        assert_eq!(
            SmoothWeightClass::iterated(
                SmoothWeightClass::Residue,
                SmoothWeightClass::ResidueMinusReference
            ),
            SmoothWeightClass::ResidueMinusReference
        );
        assert_eq!(
            SmoothWeightClass::iterated(SmoothWeightClass::Zero, SmoothWeightClass::Residue),
            SmoothWeightClass::Zero
        );
    }

    #[test]
    fn thresholds_match_cuts_by_sorted_energies() {
        let a = edges(&[3, 1]);
        let b = edges(&[2, 4, 5]);
        let groups = [(CutGroupId(0), a.as_slice()), (CutGroupId(1), b.as_slice())];
        assert_eq!(
            threshold_target("g", &edges(&[1, 3]), groups.into_iter()).unwrap(),
            ThresholdTarget::CutGroup(CutGroupId(0))
        );
        assert_eq!(
            threshold_target("g", &edges(&[1, 2]), groups.into_iter()).unwrap(),
            ThresholdTarget::Other
        );
        let twice = [(CutGroupId(0), a.as_slice()), (CutGroupId(2), a.as_slice())];
        assert!(threshold_target("g", &edges(&[1, 3]), twice.into_iter()).is_err());
    }
}
