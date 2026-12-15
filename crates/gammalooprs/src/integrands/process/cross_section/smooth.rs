//! Smooth reference weights of the LU residues and counterterms of one graph.
//!
//! See [`crate::subtraction::smooth_reference`] for the subtraction scheme.

use super::{CrossSectionGraphTerm, CutEventGenerationContext};
use crate::integrands::evaluation::EvaluationMetaData;
use crate::integrands::process::SamplingChannelId;
use crate::model::Model;
use crate::momentum::Rotation;
use crate::momentum::sample::MomentumSample;
use crate::observables::EventProcessingRuntime;
use crate::processes::{CutGroupId, CutId};
use crate::settings::runtime::SmoothReference;
use crate::subtraction::lu_counterterm::LUThresholdPieceTotal;
use crate::subtraction::smooth_reference::{
    ExactExternalShifts, RaisedPoleCertificate, ResolvedSmoothReference, SmoothReferenceError,
    SmoothReferencePlan, SmoothWeightClass, reference_differences, threshold_target,
};
use crate::utils::newton_solver::{NewtonIterationResult, RadialRootIdentity};
use crate::utils::{F, FloatLike};
use color_eyre::Result;
use itertools::Itertools;
use linnet::half_edge::involution::{EdgeIndex, EdgeVec};
use spenso::algebra::complex::Complex;

/// What rebuilding an event at a projected point needs, borrowed for one use.
pub(super) struct SmoothEventContext<'a, T: FloatLike> {
    pub(super) plan: &'a SmoothReferencePlan<'a>,
    pub(super) runtime: &'a EventProcessingRuntime,
    pub(super) model: &'a Model,
    pub(super) channel_id: Option<SamplingChannelId>,
    pub(super) rotation: &'a Rotation,
    pub(super) masses: &'a EdgeVec<F<T>>,
    pub(super) e_cm: F<T>,
    /// Exact unrotated external momenta of the raised-pole certificates.
    pub(super) externals: &'a ExactExternalShifts,
}

impl<T: FloatLike> SmoothEventContext<'_, T> {
    /// Per-bin NaN weights of an observable that cannot be rebuilt.
    fn nan_bins(&self) -> Vec<Complex<F<T>>> {
        let nan = F::<T>::from_f64(f64::NAN);
        vec![Complex::new(nan.clone(), nan); self.plan.bin_count]
    }
}

impl CrossSectionGraphTerm {
    /// Reject a reference cut group that this graph does not evaluate, and a graph
    /// generated without the counterterms of its thresholds that are cuts.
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
        if self.skipped_cut_thresholds && !plan.counterterms_disabled {
            return Err(SmoothReferenceError::SkippedCutThresholds {
                graph: self.graph.name.clone(),
            }
            .into());
        }
        Ok(())
    }

    /// Sorted energy edges of every cut of `group`.
    pub(super) fn cut_group_edges(
        &self,
        group: CutGroupId,
    ) -> impl Iterator<Item = &[EdgeIndex]> + '_ {
        self.cut_group_data.cut_groups[group]
            .cuts
            .iter()
            .map(|cut| self.cut_esurface[*cut].energies.as_slice())
    }

    /// The raised-pole certificate of this graph for `externals`.
    pub(super) fn raised_pole_certificate<'a>(
        &'a self,
        externals: &'a ExactExternalShifts,
        scale_invariant: bool,
    ) -> RaisedPoleCertificate<'a> {
        RaisedPoleCertificate {
            lmbs: &self.lmbs,
            graph_lmb: &self.graph.loop_momentum_basis,
            externals,
            scale_invariant,
        }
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
    /// the loop origin at the projected point of `piece`. A root that does not
    /// exist is recorded as a threshold counterterm failure, which invalidates the
    /// sample at this precision, and gives `None`.
    fn smooth_bins_at<T: FloatLike>(
        &self,
        context: &SmoothEventContext<'_, T>,
        group: CutGroupId,
        piece: &LUThresholdPieceTotal<T>,
        metadata: &mut EvaluationMetaData,
    ) -> Result<Option<Vec<Complex<F<T>>>>> {
        let cut_id = self.cut_group_data.cut_groups[group].cuts[0];
        let point = &piece.projected_point;
        let identity = RadialRootIdentity::new(format!(
            "smooth reference graph '{}' cut group {} at projected point {:?} probe rotation {}",
            self.graph.name, group.0, piece.key, context.rotation.method,
        ));
        match self.cut_esurface[cut_id].solve_lu_cut(
            point.loop_moms(),
            point.external_moms(),
            context.masses,
            &self.graph.loop_momentum_basis,
            &context.e_cm,
            &mut metadata.radial_root_diagnostics,
            &identity,
        ) {
            Ok((_, solution)) => self
                .smooth_event_bins(context, &solution, point, cut_id)
                .map(Some),
            Err(error) => {
                metadata.record_threshold_counterterm_error(format!(
                    "Could not solve the LU root of cut group {} of graph '{}', edges {:?}, at the smooth reference projected point {:?}: {error:?}",
                    group.0, self.graph.name, self.cut_esurface[cut_id].energies, piece.key,
                ));
                Ok(None)
            }
        }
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
        metadata: &mut EvaluationMetaData,
    ) -> Result<Option<Vec<Complex<F<T>>>>> {
        let reference = context.plan.reference();
        let active_groups = self
            .cut_group_data
            .cut_groups
            .iter_enumerated()
            .filter(|(group, _)| self.counterterm.cut_group_is_active(*group))
            .map(|(group, _)| group)
            .collect_vec();
        let class = piece
            .sides
            .iter()
            .map(|side| {
                let target = threshold_target(
                    &self.graph.name,
                    &side.energies,
                    active_groups.iter().flat_map(|group| {
                        self.cut_group_edges(*group).map(move |cut| (*group, cut))
                    }),
                )?;
                Ok(SmoothWeightClass::single(target, reference, owner))
            })
            .collect::<Result<Vec<_>, SmoothReferenceError>>()?
            .into_iter()
            .reduce(SmoothWeightClass::iterated)
            .unwrap_or(SmoothWeightClass::Residue);
        let reference_groups = match (class, reference) {
            (SmoothWeightClass::Zero, _) => return Ok(None),
            (SmoothWeightClass::Residue, _) | (_, ResolvedSmoothReference::Zero) => vec![],
            (
                SmoothWeightClass::ResidueMinusReference,
                ResolvedSmoothReference::CutGroup(group),
            ) => {
                vec![group]
            }
            (SmoothWeightClass::ResidueMinusReference, ResolvedSmoothReference::Mean) => {
                active_groups
                    .iter()
                    .copied()
                    .filter(|group| *group != owner)
                    .collect()
            }
        };
        if class == SmoothWeightClass::ResidueMinusReference && reference_groups.is_empty() {
            // The owner is the only active group, so `O_owner - mean O` vanishes.
            return Ok(None);
        }

        self.raised_pole_certificate(context.externals, context.plan.scale_invariant)
            .certify_constant_weight(
                [owner]
                    .into_iter()
                    .chain(reference_groups.iter().copied())
                    .flat_map(|group| self.cut_group_edges(group)),
                self.cut_group_edges(owner),
                &piece.sides,
                piece.max_threshold_order,
                piece.max_lu_order,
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

        let Some(owner_bins) = self.smooth_bins_at(context, owner, piece, metadata)? else {
            return Ok(Some(context.nan_bins()));
        };
        if reference_groups.is_empty() {
            return Ok(Some(owner_bins));
        }
        let mut references = Vec::with_capacity(reference_groups.len());
        for group in &reference_groups {
            let Some(bins) = self.smooth_bins_at(context, *group, piece, metadata)? else {
                return Ok(Some(context.nan_bins()));
            };
            references.push(bins);
        }
        // Subtract at evaluation precision before the counterterm multiplies the weight.
        Ok(Some(reference_differences(
            &owner_bins,
            &references,
            (reference == ResolvedSmoothReference::Mean).then_some(active_groups.len()),
        )))
    }
}
