//! Single-pass smooth reference subtraction of a discrete LU observable.
//!
//! Every bin `alpha` of the configured observable integrates
//! `S^alpha = sum_k O_k^alpha R_k`. Each residue `R_k` and every threshold
//! counterterm is evaluated once; the bins only differ by their weights:
//!
//! * the bare residue of cut group `k` carries `O_k^alpha` of its own event;
//! * a counterterm at a threshold that is a cut carries
//!   `O_k^alpha(k*) - O_ref^alpha(k*)` at its projected point `k*`;
//! * any other counterterm carries `O_k^alpha(k*)`.
//!
//! At simple poles the weights are scalars. Observables at `k*` are then rebuilt on
//! each cut's own LU root, so they are constant along LU rays.
//!
//! A raised pole differentiates its weighted integrand in the variables of its
//! residue. Where a weight is certified constant along the counterterm map, which
//! holds in the fixed (F) and origin (H) cases of the cut edges and, for a raised LU
//! pole, for an observable constant under a common rescaling of an unshifted final
//! state, the scalar weight is used. Otherwise the weight is the Taylor jet of the
//! observable `O_c` of each cut evaluated directly on the jet of the loop momenta,
//! without re-solving an LU root, see [`dual`]. `O_ref(t k)` is then one smooth
//! function of the LU variable shared by all cuts, so the counterterms of coalescing
//! cut thresholds still cancel, and `O_owner - O_owner` still vanishes identically.
//! Residues are linear in the pass-one jet, so each weighted residue contracts the
//! jet of the weight with the residues of the unit monomials of the jet shape.
//! Observables without a smooth description are refused at raised orders.

use crate::graph::{LmbIndex, LoopMomentumBasis};
use crate::momentum::SignOrZero;
use crate::momentum::sample::{ExternalFourMomenta, ExternalIndex};
use crate::momentum::signature::LoopExtSignature;
use crate::observables::{
    EventProcessingRuntime, HistogramBinPosition, HistogramEstimator, HistogramSnapshotKind,
    ObservableBinEntry,
};
use crate::processes::CutGroupId;
use crate::settings::RuntimeSettings;
use crate::settings::runtime::{SmoothPrimaryTerm, SmoothReference, SmoothReferenceSettings};
use crate::subtraction::lu_counterterm::LUThresholdSide;
use crate::utils::{F, FloatLike};
use feynkit_observables::{SmoothDualError, SmoothDualSpec};
use linnet::half_edge::involution::EdgeIndex;
use rug::Rational;
use spenso::algebra::complex::Complex;
use std::collections::BTreeSet;
use thiserror::Error;
use typed_index_collections::TiVec;

pub(crate) mod dual;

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
    #[error("smooth reference cut group overrides unknown graph '{graph}'")]
    UnknownReferenceGraph { graph: String },
    #[error("graph '{graph}' has no active reference cut group {group}")]
    InactiveReferenceGroup { graph: String, group: usize },
    #[error(
        "graph '{graph}' was generated without the counterterms of its thresholds that are cuts, which smooth reference subtraction weights; regenerate with `enable_thresholds = true` and `skip_thresholds_that_are_cuts = false`, or set `subtraction.disable_threshold_subtraction = true` for a run without counterterms"
    )]
    SkippedCutThresholds { graph: String },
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

/// The smooth reference `O_ref` of a plan, with its cut group resolved.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ResolvedSmoothReference {
    /// `O_ref = O_c` of this cut group.
    CutGroup(CutGroupId),
    /// The mean of `O_c` over all active cut groups.
    Mean,
    /// `O_ref = 0`.
    Zero,
}

/// The validated smooth reference configuration of one evaluation.
#[derive(Debug, Clone)]
pub(crate) struct SmoothReferencePlan<'a> {
    pub(crate) settings: &'a SmoothReferenceSettings,
    /// Canonical bins of the observable, including underflow and overflow.
    pub(crate) bin_count: usize,
    /// Canonical bin indices and coefficients of the primary integrand.
    primary: Vec<(usize, f64)>,
    /// Whether the observable is homogeneous of degree zero in the outgoing spatial
    /// momenta, see [`ObservableBundleDefinition::histogram_is_outgoing_scale_invariant`].
    ///
    /// [`ObservableBundleDefinition::histogram_is_outgoing_scale_invariant`]:
    /// crate::observables::ObservableBundleDefinition::histogram_is_outgoing_scale_invariant
    pub(crate) scale_invariant: bool,
    /// The observable as a smooth function of the outgoing momenta, needed for the
    /// jets of raised-pole weights that are not certified constant.
    dual: Result<SmoothDualSpec, SmoothDualError>,
    /// Negative-control runs without threshold counterterms need no cut-threshold
    /// counterterms.
    pub(crate) counterterms_disabled: bool,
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
        let definition = runtime.definition();
        let (_, histogram) = definition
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
            scale_invariant: definition
                .histogram_is_outgoing_scale_invariant(&smooth.observable)
                .unwrap_or(false),
            dual: definition.smooth_dual_spec(&smooth.observable),
            counterterms_disabled: settings.subtraction.disable_threshold_subtraction,
        }))
    }

    /// The observable as a smooth function of the outgoing momenta.
    ///
    /// # Errors
    /// Returns why the observable has no smooth description.
    pub(crate) fn dual_spec(&self) -> Result<&SmoothDualSpec, &SmoothDualError> {
        self.dual.as_ref()
    }

    /// The configured reference cut group id for `graph_name`, applying any
    /// per-graph override in `reference_cut_groups`.
    pub(crate) fn reference_cut_group_for(&self, graph_name: &str) -> usize {
        self.settings
            .reference_cut_groups
            .get(graph_name)
            .copied()
            .unwrap_or(self.settings.reference_cut_group)
    }

    /// The configured reference for `graph_name` with its cut group resolved.
    pub(crate) fn reference_for(&self, graph_name: &str) -> ResolvedSmoothReference {
        match self.settings.reference {
            SmoothReference::CutGroup => ResolvedSmoothReference::CutGroup(CutGroupId(
                self.reference_cut_group_for(graph_name),
            )),
            SmoothReference::Mean => ResolvedSmoothReference::Mean,
            SmoothReference::Zero => ResolvedSmoothReference::Zero,
        }
    }

    /// Reject per-graph reference overrides that do not match any graph in the
    /// integrand when `reference = "cut_group"`. Ignored for `Mean` and `Zero`.
    ///
    /// # Errors
    /// Returns [`SmoothReferenceError::UnknownReferenceGraph`] for the first
    /// unknown graph name in `reference_cut_groups`.
    pub(crate) fn validate_graph_names<'b>(
        &self,
        known_graphs: impl IntoIterator<Item = &'b str>,
    ) -> Result<(), SmoothReferenceError> {
        if self.settings.reference != SmoothReference::CutGroup {
            return Ok(());
        }
        let known: BTreeSet<&str> = known_graphs.into_iter().collect();
        for graph in self.settings.reference_cut_groups.keys() {
            if !known.contains(graph.as_str()) {
                return Err(SmoothReferenceError::UnknownReferenceGraph {
                    graph: graph.clone(),
                });
            }
        }
        Ok(())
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
    /// `O_owner(k*) - O_ref(k*)` vanishes identically: the owner is the reference.
    Zero,
    /// `O_owner(k*)`, for a threshold that is no cut or a zero reference.
    Residue,
    /// `O_owner(k*) - O_ref(k*)`, for a threshold that is a cut.
    ResidueMinusReference,
}

impl SmoothWeightClass {
    /// The class of a single threshold of the residue of `owner`. A threshold that
    /// is a cut of any active group carries `O_owner - O_ref`, which vanishes
    /// exactly when the reference is the owner's own cut group.
    pub(crate) fn single(
        target: ThresholdTarget,
        reference: ResolvedSmoothReference,
        owner: CutGroupId,
    ) -> Self {
        match (target, reference) {
            (ThresholdTarget::Other, _) | (_, ResolvedSmoothReference::Zero) => Self::Residue,
            (ThresholdTarget::CutGroup(_), ResolvedSmoothReference::CutGroup(group))
                if group == owner =>
            {
                Self::Zero
            }
            (ThresholdTarget::CutGroup(_), _) => Self::ResidueMinusReference,
        }
    }

    /// An iterated counterterm follows its cut threshold, whichever side it is on:
    /// a vanishing weight dominates, then the reference difference. The result is
    /// symmetric in its arguments.
    pub(crate) fn iterated(left: Self, right: Self) -> Self {
        match (left, right) {
            (Self::Zero, _) | (_, Self::Zero) => Self::Zero,
            (Self::ResidueMinusReference, _) | (_, Self::ResidueMinusReference) => {
                Self::ResidueMinusReference
            }
            (Self::Residue, Self::Residue) => Self::Residue,
        }
    }
}

/// The weights `sum_g (O_owner - O_g)` of the owner's bins `owner` against the bins of the
/// reference groups `references`, divided by `active_groups` for the mean over that many
/// active cut groups. Each difference is formed before it is summed, so a weight vanishes
/// exactly wherever the observables agree.
pub(crate) fn reference_differences<T: FloatLike>(
    owner: &[Complex<F<T>>],
    references: &[Vec<Complex<F<T>>>],
    active_groups: Option<usize>,
) -> Vec<Complex<F<T>>> {
    let mut weights = owner
        .iter()
        .map(|bin| Complex::new_re(bin.re.zero()))
        .collect::<Vec<_>>();
    for reference in references {
        for ((weight, owner), bin) in weights.iter_mut().zip(owner).zip(reference) {
            *weight += owner.clone() - bin;
        }
    }
    if let Some(count) = active_groups {
        for weight in &mut weights {
            let count = weight.re.one().from_usize(count);
            weight.re = &weight.re / &count;
            weight.im = &weight.im / &count;
        }
    }
    weights
}

/// Spatial components of the unrotated identity-frame external momenta as exact
/// rationals, for the exact shift certificates of raised poles. A component that
/// its native value does not represent exactly at the enclosure precision is
/// `None`, and no certificate that needs it is issued.
#[derive(Debug, Clone)]
pub(crate) struct ExactExternalShifts(TiVec<ExternalIndex, [Option<Rational>; 3]>);

impl ExactExternalShifts {
    const ENCLOSURE_PRECISION: u32 = 2048;

    pub(crate) fn new<T: FloatLike>(externals: &ExternalFourMomenta<F<T>>) -> Self {
        Self(
            externals
                .iter()
                .map(|momentum| {
                    [
                        &momentum.spatial.px,
                        &momentum.spatial.py,
                        &momentum.spatial.pz,
                    ]
                    .map(|component| {
                        let (lower, upper) = component.0.mpfr_enclosure(Self::ENCLOSURE_PRECISION);
                        if lower == upper {
                            lower.to_rational()
                        } else {
                            None
                        }
                    })
                })
                .collect(),
        )
    }

    /// The exact spatial external part `sum_i s_i p_i` of `signature`.
    fn shift(&self, signature: &LoopExtSignature) -> Option<[Rational; 3]> {
        let mut shift = [Rational::new(), Rational::new(), Rational::new()];
        for (index, sign) in signature.external.iter_enumerated() {
            if *sign == SignOrZero::Zero {
                continue;
            }
            for (total, component) in shift.iter_mut().zip(self.0.get(index)?) {
                let component = component.as_ref()?;
                if *sign == SignOrZero::Plus {
                    *total += component;
                } else {
                    *total -= component;
                }
            }
        }
        Some(shift)
    }

    /// Whether the graph-LMB loop part `M_e^{sub,A} c_A + p_e^{sub} - p_e^{graph}` of an
    /// edge with signature `threshold` in the threshold LMB and `graph` in the graph
    /// LMB vanishes exactly at the canonical centre `c` of `side`. The sum is formed
    /// with exact rationals.
    fn centre_loop_part_is_zero(
        &self,
        threshold: &LoopExtSignature,
        graph: &LoopExtSignature,
        side: &LUThresholdSide,
    ) -> bool {
        let (Some(mut total), Some(graph_shift)) = (self.shift(threshold), self.shift(graph))
        else {
            return false;
        };
        for (total, component) in total.iter_mut().zip(&graph_shift) {
            *total -= component;
        }
        for (loop_index, centre) in side.active.iter().zip(&side.center) {
            let sign = threshold.internal[*loop_index];
            if sign == SignOrZero::Zero {
                continue;
            }
            for (total, component) in total.iter_mut().zip([&centre.px, &centre.py, &centre.pz]) {
                let Some(component) = Rational::from_f64(component.0) else {
                    return false;
                };
                if sign == SignOrZero::Plus {
                    *total += component;
                } else {
                    *total -= component;
                }
            }
        }
        total.iter().all(|component| *component == 0)
    }
}

/// How the rebuilt event of a cut moves along a radial counterterm map, from
/// the loop parts `M_x` of its cut edges in the threshold's own LMB.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum CutProjection {
    /// F: no cut edge depends on the active coordinates, `M_x^A = 0`.
    Fixed,
    /// H: every cut edge depends only on active coordinates, `M_x^B = 0`, and its
    /// graph-LMB loop part vanishes at the counterterm centre `c`:
    /// `M_x^A c + p_x^{sub} - p_x^{graph} = 0`.
    Origin,
    /// `M_x^B = 0`, but the graph-LMB loop part of a cut edge does not vanish at the
    /// centre, or that cannot be established exactly.
    ShiftedOrigin,
    /// Some cut edges are F and the others H.
    Mixed,
    /// A cut edge depends on both active and complement coordinates.
    Varying,
}

/// What the F/H certificate of a raised-pole weight reads: the loop-momentum bases
/// of the graph, its exact unrotated external momenta and whether the smooth
/// observable is constant under a common rescaling of the final state.
#[derive(Debug, Clone, Copy)]
pub(crate) struct RaisedPoleCertificate<'a> {
    pub(crate) lmbs: &'a TiVec<LmbIndex, LoopMomentumBasis>,
    /// The graph LMB, in which LU roots rescale the loop momenta.
    pub(crate) graph_lmb: &'a LoopMomentumBasis,
    pub(crate) externals: &'a ExactExternalShifts,
    pub(crate) scale_invariant: bool,
}

impl RaisedPoleCertificate<'_> {
    /// Classify the cut `edges` against one threshold side.
    ///
    /// Along the radial map `k^A -> c + lambda (k^A - c)`, the graph-LMB loop part of an
    /// H edge is `M^A c + p^{sub} - p^{graph} + lambda M^A (k^A - c)`. When the constant
    /// term vanishes, the loop parts of all cut edges scale by `lambda`, which the cut's
    /// own LU root absorbs, so its rebuilt event is unchanged. F edges do not move.
    pub(crate) fn classify(&self, edges: &[EdgeIndex], side: &LUThresholdSide) -> CutProjection {
        let lmb = &self.lmbs[side.parent_lmb];
        let mut fixed = false;
        let mut origin = false;
        let mut shifted = false;
        for edge in edges {
            let signature = &lmb.edge_signatures[*edge];
            let mut active_zero = true;
            let mut complement_zero = true;
            for (loop_index, sign) in signature.internal.iter_enumerated() {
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
                shifted |= !self.externals.centre_loop_part_is_zero(
                    signature,
                    &self.graph_lmb.edge_signatures[*edge],
                    side,
                );
            } else {
                return CutProjection::Varying;
            }
        }
        match (fixed, origin) {
            (true, true) => CutProjection::Mixed,
            (false, true) if shifted => CutProjection::ShiftedOrigin,
            (false, true) => CutProjection::Origin,
            _ => CutProjection::Fixed,
        }
    }

    /// Whether every edge of `cut` has exactly zero spatial external shift in the
    /// graph LMB.
    pub(crate) fn cut_shift_is_zero(&self, cut: &[EdgeIndex]) -> bool {
        cut.iter().all(|edge| {
            self.externals
                .shift(&self.graph_lmb.edge_signatures[*edge])
                .is_some_and(|shift| shift.iter().all(|component| *component == 0))
        })
    }

    /// The premise of a weight at LU order `lu_order`. A raised LU residue
    /// differentiates the observable of the owner's cuts along the LU ray. Their
    /// spatial momenta scale uniformly along it only without a spatial external
    /// shift, and the observable is then constant only if it is homogeneous of
    /// degree zero in the outgoing spatial momenta.
    ///
    /// # Errors
    /// Returns the reason why the premise fails.
    pub(crate) fn certify_lu_order<'cut>(
        &self,
        lu_order: usize,
        owner_cuts: impl IntoIterator<Item = &'cut [EdgeIndex]>,
    ) -> Result<(), String> {
        if lu_order <= 1 {
            return Ok(());
        }
        if !self.scale_invariant {
            return Err(
                "the observable is not certified homogeneous of degree zero in the outgoing spatial momenta"
                    .to_owned(),
            );
        }
        for cut in owner_cuts {
            if !self.cut_shift_is_zero(cut) {
                return Err(format!(
                    "the owner's cut edges {cut:?} carry a spatial external shift"
                ));
            }
        }
        Ok(())
    }

    /// Whether a counterterm weight of `class` that needs the cuts `needed` is
    /// constant along the radial maps of `sides`, for the raised-pole rule of a
    /// piece of threshold order `threshold_order` and owner LU order `lu_order`,
    /// with the owner's cuts `owner_cuts`.
    ///
    /// For `SmoothWeightClass::ResidueMinusReference`, a raised threshold or LU
    /// pole can couple a simple cut (`lu_order == 1`) with a raised cut
    /// (`lu_order > 1`). The scalar path evaluates rebuilt observables
    /// `O_c(t_c*(k) k)` while the jet path evaluates direct observables `O_c(k)`,
    /// so `Scalar` is sound only when `O_c^direct == O_c^rebuilt` on every needed
    /// cut (scale-invariant observable and zero spatial external shift on each
    /// cut in `needed`).
    ///
    /// # Errors
    /// Returns the reason why a weight cannot be certified.
    pub(crate) fn certify_constant_weight<'cut>(
        &self,
        needed: impl IntoIterator<Item = &'cut [EdgeIndex]>,
        owner_cuts: impl IntoIterator<Item = &'cut [EdgeIndex]>,
        sides: &[LUThresholdSide],
        class: SmoothWeightClass,
        threshold_order: usize,
        lu_order: usize,
    ) -> Result<(), String> {
        let max_order = threshold_order.max(lu_order);
        if max_order <= 1 {
            return Ok(());
        }
        let needed: Vec<&'cut [EdgeIndex]> = needed.into_iter().collect();
        match class {
            SmoothWeightClass::ResidueMinusReference => {
                self.certify_lu_order(max_order, needed.iter().copied())?;
            }
            SmoothWeightClass::Residue | SmoothWeightClass::Zero => {
                self.certify_lu_order(lu_order, owner_cuts)?;
            }
        }
        for cut in needed {
            let classes = sides
                .iter()
                .map(|side| self.classify(cut, side))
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
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::momentum::sample::LoopIndex;
    use crate::momentum::{FourMomentum, ThreeMomentum};
    use linnet::half_edge::involution::EdgeVec;
    use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike};
    use std::slice;
    use typed_index_collections::ti_vec;

    /// One LMB with two loops and two externals whose edges carry the given loop and
    /// external signatures.
    fn lmb(rows: &[([isize; 2], [isize; 2])]) -> LoopMomentumBasis {
        LoopMomentumBasis {
            tree: SuBitGraph::empty(0),
            loop_edges: vec![EdgeIndex::from(0), EdgeIndex::from(1)].into(),
            ext_edges: vec![].into(),
            edge_signatures: rows
                .iter()
                .map(|(internal, external)| {
                    LoopExtSignature::from((internal.to_vec(), external.to_vec()))
                })
                .collect::<EdgeVec<_>>(),
        }
    }

    /// Edges: 0 = k0, 1 = k1, 2 = k0 + k1, 3 = k0 - k1, 4 = k1 again, none shifted.
    const ROWS: [([isize; 2], [isize; 2]); 5] = [
        ([1, 0], [0, 0]),
        ([0, 1], [0, 0]),
        ([1, 1], [0, 0]),
        ([1, -1], [0, 0]),
        ([0, 1], [0, 0]),
    ];

    /// Externals `p0 = (1/3, 0, 2)` and `p1 = (0.1, -0.7, 0)`. Neither third is exact in
    /// binary64, so only an exact sum certifies their cancellations.
    fn externals() -> ExactExternalShifts {
        let momentum =
            |px: f64, py: f64, pz: f64| FourMomentum::from([F(0.0), F(px), F(py), F(pz)]);
        ExactExternalShifts::new(&ti_vec![
            momentum(1.0 / 3.0, 0.0, 2.0),
            momentum(0.1, -0.7, 0.0),
        ])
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

    /// Classify and certify against threshold rows `sub` and graph rows `graph`.
    struct Setup {
        lmbs: TiVec<LmbIndex, LoopMomentumBasis>,
        graph: LoopMomentumBasis,
        externals: ExactExternalShifts,
    }

    impl Setup {
        fn new(sub: &[([isize; 2], [isize; 2])], graph: &[([isize; 2], [isize; 2])]) -> Self {
            Self {
                lmbs: ti_vec![lmb(sub)],
                graph: lmb(graph),
                externals: externals(),
            }
        }

        fn unshifted() -> Self {
            Self::new(&ROWS, &ROWS)
        }

        fn certificate(&self, scale_invariant: bool) -> RaisedPoleCertificate<'_> {
            RaisedPoleCertificate {
                lmbs: &self.lmbs,
                graph_lmb: &self.graph,
                externals: &self.externals,
                scale_invariant,
            }
        }

        fn classify(&self, cut: &[usize], side: &LUThresholdSide) -> CutProjection {
            self.certificate(true).classify(&edges(cut), side)
        }

        fn certify(&self, cut: &[usize], sides: &[LUThresholdSide], n: usize, m: usize) -> bool {
            let cut = edges(cut);
            self.certificate(true)
                .certify_constant_weight(
                    [cut.as_slice()],
                    [cut.as_slice()],
                    sides,
                    SmoothWeightClass::Residue,
                    n,
                    m,
                )
                .is_ok()
        }
    }

    #[test]
    fn simple_poles_are_always_admitted() {
        let shifted = side(&[0], &[[1.0, 0.0, 0.0]]);
        assert!(Setup::unshifted().certify(&[2], slice::from_ref(&shifted), 1, 1));
    }

    #[test]
    fn fixed_cuts_are_admitted_at_any_order() {
        let setup = Setup::unshifted();
        // Active loop 0; cut edges {1, 4} depend only on k1: F.
        let active = side(&[0], &[[3.0, -1.0, 2.0]]);
        assert_eq!(setup.classify(&[1, 4], &active), CutProjection::Fixed);
        for (n, m) in [(2, 1), (3, 1), (1, 2), (2, 2)] {
            assert!(setup.certify(&[1, 4], slice::from_ref(&active), n, m));
        }
    }

    #[test]
    fn origin_cuts_need_a_zero_centre_projection() {
        let setup = Setup::unshifted();
        // Active loop 1; cut edges {1, 4} depend only on k1: H.
        let zero = side(&[1], &[[0.0, 0.0, 0.0]]);
        let nonzero = side(&[1], &[[0.0, 0.5, 0.0]]);
        assert_eq!(setup.classify(&[1, 4], &zero), CutProjection::Origin);
        assert_eq!(
            setup.classify(&[1, 4], &nonzero),
            CutProjection::ShiftedOrigin
        );
        for order in [2, 3] {
            assert!(setup.certify(&[1, 4], slice::from_ref(&zero), order, 1));
            assert!(!setup.certify(&[1, 4], slice::from_ref(&nonzero), order, 1));
        }
        // Both loops active with equal centres: k0 - k1 has M^A c = 0 only if
        // c0 = c1, k0 + k1 only if c0 = -c1.
        let symmetric = side(&[0, 1], &[[1.0, 2.0, 3.0], [1.0, 2.0, 3.0]]);
        assert_eq!(setup.classify(&[3], &symmetric), CutProjection::Origin);
        assert_eq!(
            setup.classify(&[2], &symmetric),
            CutProjection::ShiftedOrigin
        );
    }

    /// An LMB change between the threshold's parent LMB and the graph LMB shifts the
    /// loop parts of the cut edges: H holds only when the centre cancels that shift
    /// exactly, summed with exact rationals.
    #[test]
    fn origin_cuts_include_the_lmb_change_shift_exactly() {
        // In the threshold LMB edge 1 is `k1 + p0 + p1`, in the graph LMB `k1'`.
        let mut sub = ROWS;
        sub[1].1 = [1, 1];
        let setup = Setup::new(&sub, &ROWS);
        let p0_plus_p1 = [1.0 / 3.0 + 0.1, -0.7, 2.0];
        // A zero centre leaves the shift `p0 + p1`.
        assert_eq!(
            setup.classify(&[1], &side(&[1], &[[0.0; 3]])),
            CutProjection::ShiftedOrigin
        );
        // The rounded binary64 sum of `p0 + p1` does not cancel it exactly.
        let rounded = side(&[1], &[p0_plus_p1.map(|component| -component)]);
        assert_eq!(setup.classify(&[1], &rounded), CutProjection::ShiftedOrigin);
        assert!(!setup.certify(&[1], slice::from_ref(&rounded), 2, 1));
        // With `p1 = 0` along x, a centre `-p0` cancels the shift exactly.
        let mut sub = ROWS;
        sub[1].1 = [1, 0];
        let setup = Setup::new(&sub, &ROWS);
        let cancelled = side(&[1], &[[-1.0 / 3.0, 0.0, -2.0]]);
        assert_eq!(setup.classify(&[1], &cancelled), CutProjection::Origin);
        assert!(setup.certify(&[1], slice::from_ref(&cancelled), 2, 1));
        // The same shift in both LMBs cancels for a zero centre.
        let setup = Setup::new(&sub, &sub);
        assert_eq!(
            setup.classify(&[1], &side(&[1], &[[0.0; 3]])),
            CutProjection::Origin
        );
    }

    #[test]
    fn varying_and_mixed_cuts_are_refused_at_raised_orders() {
        let setup = Setup::unshifted();
        let active = side(&[0], &[[0.0, 0.0, 0.0]]);
        // k0 + k1 depends on both the active k0 and the complement k1: V.
        assert_eq!(setup.classify(&[2], &active), CutProjection::Varying);
        // k0 is H and k1 is F: mixed.
        assert_eq!(setup.classify(&[0, 1], &active), CutProjection::Mixed);
        for (n, m) in [(2, 1), (3, 1)] {
            assert!(!setup.certify(&[2], slice::from_ref(&active), n, m));
            assert!(!setup.certify(&[0, 1], slice::from_ref(&active), n, m));
        }
        assert!(setup.certify(&[2], slice::from_ref(&active), 1, 1));
    }

    #[test]
    fn iterated_cuts_live_on_one_side_or_are_fixed_on_both() {
        let setup = Setup::unshifted();
        let left = side(&[0], &[[0.0, 0.0, 0.0]]);
        let right = side(&[1], &[[0.0, 0.0, 0.0]]);
        let shifted_left = side(&[0], &[[1.0, 0.0, 0.0]]);
        // Cut {0} lives on the left (H there) and is F for the right.
        assert!(setup.certify(&[0], &[left.clone(), right.clone()], 2, 1));
        assert!(setup.certify(&[1, 4], &[left.clone(), right.clone()], 2, 1));
        // A shifted centre on the side the cut lives on is refused.
        assert!(!setup.certify(&[0], &[shifted_left, right.clone()], 2, 1));
        // k0 + k1 lives on both sides.
        assert!(!setup.certify(&[2], &[left.clone(), right.clone()], 2, 1));
        // Fixed for both: neither side is active for the cut edges.
        let empty_left = side(&[], &[]);
        assert!(setup.certify(&[1], &[empty_left, left], 3, 1));
    }

    /// Raised LU orders need an unshifted owner and a scale-invariant observable.
    #[test]
    fn raised_lu_orders_need_an_unshifted_owner_and_a_scale_invariant_observable() {
        let unshifted = Setup::unshifted();
        let mut rows = ROWS;
        rows[1].1 = [1, -1];
        let shifted = Setup::new(&rows, &rows);
        let active = side(&[0], &[[0.0, 0.0, 0.0]]);
        let cut = edges(&[1]);
        let certify = |setup: &Setup, scale_invariant| {
            setup
                .certificate(scale_invariant)
                .certify_constant_weight(
                    [cut.as_slice()],
                    [cut.as_slice()],
                    slice::from_ref(&active),
                    SmoothWeightClass::Residue,
                    1,
                    2,
                )
                .is_ok()
        };
        assert!(certify(&unshifted, true));
        assert!(!certify(&unshifted, false));
        assert!(!certify(&shifted, true));
        // A raised cut threshold (`threshold_order = 2, lu_order = 1`) with a
        // reference cut couples simple and raised cuts across the threshold, so
        // `ResidueMinusReference` requires scale invariance and zero spatial
        // external shift on every needed cut (including the reference cut).
        let owner_cut = edges(&[0]);
        let ref_cut = edges(&[1]);
        assert!(
            unshifted
                .certificate(true)
                .certify_constant_weight(
                    [owner_cut.as_slice(), ref_cut.as_slice()],
                    [owner_cut.as_slice()],
                    slice::from_ref(&active),
                    SmoothWeightClass::ResidueMinusReference,
                    2,
                    1,
                )
                .is_ok()
        );
        assert!(
            unshifted
                .certificate(false)
                .certify_constant_weight(
                    [owner_cut.as_slice(), ref_cut.as_slice()],
                    [owner_cut.as_slice()],
                    slice::from_ref(&active),
                    SmoothWeightClass::ResidueMinusReference,
                    2,
                    1,
                )
                .is_err()
        );
        assert!(
            shifted
                .certificate(true)
                .certify_constant_weight(
                    [owner_cut.as_slice(), ref_cut.as_slice()],
                    [owner_cut.as_slice()],
                    slice::from_ref(&active),
                    SmoothWeightClass::ResidueMinusReference,
                    2,
                    1,
                )
                .is_err()
        );
        // A simple LU pole needs neither premise.
        assert!(
            shifted
                .certificate(false)
                .certify_lu_order(1, [cut.as_slice()])
                .is_ok()
        );
    }

    /// A cut shift `p0 - p1` vanishes only for exactly equal externals.
    #[test]
    fn exact_external_shifts_cancel_only_exactly() {
        let mut rows = ROWS;
        rows[1].1 = [1, -1];
        let setup = Setup::new(&ROWS, &rows);
        let momentum = |px: f64| FourMomentum::from([F(0.0), F(px), F(0.1), F(-0.7)]);
        for (p1, cancels) in [
            (1.0 / 3.0, true),
            (f64::from_bits((1.0_f64 / 3.0).to_bits() + 1), false),
        ] {
            let externals = ExactExternalShifts::new(&ti_vec![momentum(1.0 / 3.0), momentum(p1)]);
            let certificate = RaisedPoleCertificate {
                externals: &externals,
                ..setup.certificate(true)
            };
            assert!(certificate.cut_shift_is_zero(&edges(&[0])));
            assert_eq!(certificate.cut_shift_is_zero(&edges(&[0, 1])), cancels);
        }
    }

    #[test]
    fn weight_classes_follow_cut_thresholds() {
        let owner = CutGroupId(0);
        let other = ThresholdTarget::CutGroup(CutGroupId(1));
        let own = ThresholdTarget::CutGroup(owner);
        let owner_reference = ResolvedSmoothReference::CutGroup(owner);
        let other_reference = ResolvedSmoothReference::CutGroup(CutGroupId(1));
        assert_eq!(
            SmoothWeightClass::single(ThresholdTarget::Other, owner_reference, owner),
            SmoothWeightClass::Residue
        );
        assert_eq!(
            SmoothWeightClass::single(other, ResolvedSmoothReference::Zero, owner),
            SmoothWeightClass::Residue
        );
        // `O_owner - O_owner` vanishes for every cut threshold, whichever group it is a cut of.
        for target in [own, other] {
            assert_eq!(
                SmoothWeightClass::single(target, owner_reference, owner),
                SmoothWeightClass::Zero
            );
            assert_eq!(
                SmoothWeightClass::single(target, other_reference, owner),
                SmoothWeightClass::ResidueMinusReference
            );
        }
        assert_eq!(
            SmoothWeightClass::single(other, ResolvedSmoothReference::Mean, owner),
            SmoothWeightClass::ResidueMinusReference
        );
    }

    #[test]
    fn iterated_weight_classes_are_symmetric() {
        let classes = [
            SmoothWeightClass::Zero,
            SmoothWeightClass::Residue,
            SmoothWeightClass::ResidueMinusReference,
        ];
        for left in classes {
            for right in classes {
                assert_eq!(
                    SmoothWeightClass::iterated(left, right),
                    SmoothWeightClass::iterated(right, left),
                    "{left:?} and {right:?}"
                );
            }
        }
        assert_eq!(
            SmoothWeightClass::iterated(
                SmoothWeightClass::Residue,
                SmoothWeightClass::ResidueMinusReference
            ),
            SmoothWeightClass::ResidueMinusReference
        );
        assert_eq!(
            SmoothWeightClass::iterated(
                SmoothWeightClass::ResidueMinusReference,
                SmoothWeightClass::Zero
            ),
            SmoothWeightClass::Zero
        );
        assert_eq!(
            SmoothWeightClass::iterated(SmoothWeightClass::Residue, SmoothWeightClass::Residue),
            SmoothWeightClass::Residue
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

    /// With `O = 1`, every difference `O_owner - O_g` vanishes, so the mean weight over
    /// `N = 49` active groups is exactly zero without relying on `N (1/N)` rounding to one.
    #[test]
    fn mean_reference_weight_vanishes_exactly_for_a_constant_observable() {
        const ACTIVE: usize = 49;
        let bin = |re: f64, im: f64| Complex::new(F(re), F(im));
        let owner = vec![bin(1.0, 0.0), bin(0.3, -0.7)];
        let references = (1..ACTIVE)
            .map(|group| vec![bin(1.0, 0.0), bin(0.3 + group as f64 * 1e-3, -0.7)])
            .collect::<Vec<_>>();
        let weights = reference_differences(&owner, &references, Some(ACTIVE));
        assert_eq!(weights[0].re, F(0.0));
        assert_eq!(weights[0].im, F(0.0));
        assert_eq!(weights[1].im, F(0.0));
        let expected = -(1..ACTIVE).map(|group| group as f64 * 1e-3).sum::<f64>() / 49.0;
        assert!((weights[1].re.0 - expected).abs() < 1e-13);
        let reference = reference_differences(&owner, &references[..1], None);
        assert_eq!(reference[0], bin(0.0, 0.0));
        assert!((reference[1].re.0 + 1e-3).abs() < 1e-15);
    }

    #[test]
    fn reference_cut_group_overrides_resolve_and_validate_graph_names() {
        fn make_plan<'a>(settings: &'a SmoothReferenceSettings) -> SmoothReferencePlan<'a> {
            SmoothReferencePlan {
                settings,
                bin_count: 1,
                primary: vec![(0, 1.0)],
                scale_invariant: true,
                dual: Err(SmoothDualError::UnknownObservable("test".to_string())),
                counterterms_disabled: false,
            }
        }
        let mut settings = SmoothReferenceSettings {
            observable: "obs".to_string(),
            reference: SmoothReference::CutGroup,
            reference_cut_group: 3,
            ..Default::default()
        };
        settings.reference_cut_groups.insert("GL10".to_string(), 0);
        let plan = make_plan(&settings);
        assert_eq!(plan.reference_cut_group_for("GL10"), 0);
        assert_eq!(plan.reference_cut_group_for("GL11"), 3);
        assert_eq!(
            plan.reference_for("GL10"),
            ResolvedSmoothReference::CutGroup(CutGroupId(0))
        );
        assert_eq!(
            plan.reference_for("GL11"),
            ResolvedSmoothReference::CutGroup(CutGroupId(3))
        );
        assert!(plan.validate_graph_names(["GL10", "GL11"]).is_ok());
        let err = plan.validate_graph_names(["GL11"]).unwrap_err();
        assert!(
            matches!(err, SmoothReferenceError::UnknownReferenceGraph { ref graph } if graph == "GL10"),
            "{err:?}"
        );

        for reference in [SmoothReference::Mean, SmoothReference::Zero] {
            let mut non_cut = settings.clone();
            non_cut.reference = reference;
            let plan = make_plan(&non_cut);
            assert!(plan.validate_graph_names(["GL11"]).is_ok());
            let expected = match reference {
                SmoothReference::Mean => ResolvedSmoothReference::Mean,
                SmoothReference::Zero => ResolvedSmoothReference::Zero,
                SmoothReference::CutGroup => unreachable!(),
            };
            assert_eq!(plan.reference_for("GL10"), expected);
        }
    }
}
