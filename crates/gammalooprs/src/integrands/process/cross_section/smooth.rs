//! Smooth reference weights of the LU residues and counterterms of one graph.
//!
//! See [`crate::subtraction::smooth_reference`] for the subtraction scheme.

use super::{CrossSectionGraphTerm, CutEventGenerationContext};
use crate::integrands::process::SamplingChannelId;
use crate::model::Model;
use crate::momentum::sample::{ExternalFourMomenta, ExternalIndex, MomentumSample};
use crate::momentum::{Rotation, SignOrZero, ThreeMomentum};
use crate::observables::EventProcessingRuntime;
use crate::processes::{CutGroupId, CutId};
use crate::settings::runtime::SmoothReference;
use crate::subtraction::lu_counterterm::LUThresholdPieceTotal;
use crate::subtraction::smooth_reference::{
    SmoothReferenceError, SmoothReferencePlan, SmoothWeightClass, certify_constant_weight,
    threshold_target,
};
use crate::utils::newton_solver::{
    NewtonIterationResult, RadialRootDiagnostics, RadialRootIdentity,
};
use crate::utils::{F, FloatLike};
use color_eyre::Result;
use itertools::Itertools;
use linnet::half_edge::involution::EdgeVec;
use spenso::algebra::complex::Complex;
use std::iter;

/// What rebuilding an event at a projected point needs, borrowed for one use.
pub(super) struct SmoothEventContext<'a, T: FloatLike> {
    pub(super) plan: &'a SmoothReferencePlan<'a>,
    pub(super) runtime: &'a EventProcessingRuntime,
    pub(super) model: &'a Model,
    pub(super) channel_id: Option<SamplingChannelId>,
    pub(super) rotation: &'a Rotation,
    pub(super) masses: &'a EdgeVec<F<T>>,
    pub(super) e_cm: F<T>,
}

impl CrossSectionGraphTerm {
    /// Reject a reference cut group that this graph does not evaluate.
    pub(super) fn validate_smooth_reference(&self, plan: &SmoothReferencePlan<'_>) -> Result<()> {
        let group = plan.settings.reference_cut_group;
        if plan.settings.reference == SmoothReference::CutGroup
            && (group >= self.cut_group_data.cut_groups.len()
                || !self.counterterm.cut_group_is_active(CutGroupId(group)))
        {
            return Err(SmoothReferenceError::InactiveReferenceGroup {
                graph: self.graph.name.clone(),
                group,
            }
            .into());
        }
        Ok(())
    }

    /// Bins of the event of `cut_id` at its LU root `solution` of `point`, in the
    /// unrotated frame.
    pub(super) fn smooth_event_bins<T: FloatLike>(
        &self,
        context: &SmoothEventContext<'_, T>,
        solution: &NewtonIterationResult<T>,
        point: &MomentumSample<T>,
        cut_id: CutId,
    ) -> Result<Vec<Complex<F<T>>>> {
        let mut event = self.generate_event_for_cut(
            CutEventGenerationContext {
                model: context.model,
                channel_id: context.channel_id,
            },
            solution,
            point,
            cut_id,
            &self.cuts[cut_id],
        )?;
        event.inverse_rotate(context.rotation);
        let event = event.to_observable_event()?;
        let entries = context
            .runtime
            .event_classifier(&event)
            .classify(&context.plan.settings.observable)?;
        Ok(context.plan.bins(entries, &point.zero()))
    }

    /// Bins of the representative cut of `group` rebuilt on its own LU root about
    /// the loop origin, or `None` if that root does not exist.
    fn smooth_bins_at<T: FloatLike>(
        &self,
        context: &SmoothEventContext<'_, T>,
        group: CutGroupId,
        point: &MomentumSample<T>,
    ) -> Result<Option<Vec<Complex<F<T>>>>> {
        let cut_id = self.cut_group_data.cut_groups[group].cuts[0];
        let identity = RadialRootIdentity::new(format!(
            "smooth reference graph '{}' cut group {} at a projected point",
            self.graph.name, group.0,
        ));
        let Ok((_, solution)) = self.cut_esurface[cut_id].solve_lu_cut(
            point.loop_moms(),
            point.external_moms(),
            context.masses,
            &self.graph.loop_momentum_basis,
            &context.e_cm,
            &mut RadialRootDiagnostics::default(),
            &identity,
        ) else {
            return Ok(None);
        };
        self.smooth_event_bins(context, &solution, point, cut_id)
            .map(Some)
    }

    /// Whether every cut edge of `group` has zero spatial external shift.
    pub(super) fn cut_group_shift_is_zero<T: FloatLike>(
        &self,
        group: CutGroupId,
        externals: &ExternalFourMomenta<F<T>>,
    ) -> bool {
        self.cut_group_data.cut_groups[group]
            .cuts
            .iter()
            .flat_map(|cut| &self.cut_esurface[*cut].energies)
            .all(|edge| {
                let zero = externals[ExternalIndex::from(0)].temporal.value.zero();
                let mut shift = ThreeMomentum::new(zero.clone(), zero.clone(), zero.clone());
                for (index, sign) in self.graph.loop_momentum_basis.edge_signatures[*edge]
                    .external
                    .iter_enumerated()
                {
                    match sign {
                        SignOrZero::Plus => shift += &externals[index].spatial,
                        SignOrZero::Minus => shift -= &externals[index].spatial,
                        SignOrZero::Zero => {}
                    }
                }
                shift.px == zero && shift.py == zero && shift.pz == zero
            })
    }

    /// Per-bin weights of one projected counterterm point: `None` for a weight
    /// that vanishes identically, NaN weights when an observable cannot be
    /// rebuilt at the projected point.
    ///
    /// # Errors
    /// Rejects ambiguous thresholds and raised-pole weights that cannot be
    /// certified constant along the counterterm map.
    pub(super) fn smooth_counterterm_weights<T: FloatLike>(
        &self,
        context: &SmoothEventContext<'_, T>,
        owner: CutGroupId,
        piece: &LUThresholdPieceTotal<T>,
    ) -> Result<Option<Vec<Complex<F<T>>>>> {
        let settings = context.plan.settings;
        let active_groups = self
            .cut_group_data
            .cut_groups
            .iter_enumerated()
            .filter(|(group, _)| self.counterterm.cut_group_is_active(*group))
            .collect_vec();
        let classes = piece
            .sides
            .iter()
            .map(|side| {
                let target = threshold_target(
                    &self.graph.name,
                    &side.energies,
                    active_groups.iter().flat_map(|(group, data)| {
                        data.cuts
                            .iter()
                            .map(|cut| (*group, self.cut_esurface[*cut].energies.as_slice()))
                    }),
                )?;
                Ok(SmoothWeightClass::single(target, settings.reference, owner))
            })
            .collect::<Result<Vec<_>, SmoothReferenceError>>()?;
        let class = classes
            .into_iter()
            .reduce(SmoothWeightClass::iterated)
            .unwrap_or(SmoothWeightClass::Residue);
        let reference_groups = match (class, settings.reference) {
            (SmoothWeightClass::Zero, _) => return Ok(None),
            (SmoothWeightClass::Residue, _) | (_, SmoothReference::Zero) => vec![],
            (SmoothWeightClass::ResidueMinusReference, SmoothReference::CutGroup) => {
                let group = CutGroupId(settings.reference_cut_group);
                if group == owner {
                    // O_owner - O_owner vanishes exactly at every point.
                    return Ok(None);
                }
                vec![group]
            }
            (SmoothWeightClass::ResidueMinusReference, SmoothReference::Mean) => {
                active_groups.iter().map(|(group, _)| *group).collect()
            }
        };

        let needed = iter::once(owner)
            .chain(reference_groups.iter().copied())
            .unique()
            .collect_vec();
        certify_constant_weight(
            needed.iter().flat_map(|group| {
                self.cut_group_data.cut_groups[*group]
                    .cuts
                    .iter()
                    .map(|cut| self.cut_esurface[*cut].energies.as_slice())
            }),
            &self.lmbs,
            &piece.sides,
            piece.max_threshold_order,
            piece.max_lu_order,
            self.cut_group_shift_is_zero(owner, piece.projected_point.external_moms()),
        )
        .map_err(|reason| SmoothReferenceError::UncertifiedRaisedWeight {
            graph: self.graph.name.clone(),
            owner: owner.0,
            class,
            energies: piece
                .sides
                .iter()
                .map(|side| side.energies.clone())
                .collect(),
            threshold_order: piece.max_threshold_order,
            lu_order: piece.max_lu_order,
            reason,
        })?;

        let point = &piece.projected_point;
        let nan = || {
            let nan = F::<T>::from_f64(f64::NAN);
            Some(vec![Complex::new(nan.clone(), nan); context.plan.bin_count])
        };
        let Some(mut weights) = self.smooth_bins_at(context, owner, point)? else {
            return Ok(nan());
        };
        if reference_groups.is_empty() {
            return Ok(Some(weights));
        }
        let mut reference = vec![Complex::new_re(point.zero()); context.plan.bin_count];
        for group in &reference_groups {
            let Some(bins) = self.smooth_bins_at(context, *group, point)? else {
                return Ok(nan());
            };
            for (total, bin) in reference.iter_mut().zip(bins) {
                *total += bin;
            }
        }
        let one = point.one();
        let mean = Complex::new_re(&one / one.from_usize(reference_groups.len()));
        // Subtract at evaluation precision before the counterterm multiplies the weight.
        for (weight, reference) in weights.iter_mut().zip(reference) {
            *weight -= reference * &mean;
        }
        Ok(Some(weights))
    }
}
