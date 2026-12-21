//! Smooth reference weights of the LU residues and counterterms of one graph.
//!
//! See [`crate::subtraction::smooth_reference`] for the subtraction scheme.

use super::{CrossSectionGraphTerm, CutEventGenerationContext};
use crate::integrands::evaluation::EvaluationMetaData;
use crate::integrands::process::SamplingChannelId;
use crate::model::Model;
use crate::momentum::sample::{ExternalFourMomenta, LoopMomenta, MomentumSample};
use crate::momentum::{Rotation, ThreeMomentum};
use crate::observables::EventProcessingRuntime;
use crate::processes::{CutGroupId, CutId};
use crate::settings::runtime::SmoothReference;
use crate::subtraction::lu_counterterm::{
    LUThresholdPieceTotal, LUThresholdSide, SmoothPieceCollection,
};
use crate::subtraction::smooth_reference::dual::{
    DualCutEvent, DualParticle, InverseRotation, Jet, WeightJets, contract,
    jet_reference_differences, moment_bins,
};
use crate::subtraction::smooth_reference::{
    ExactExternalShifts, RaisedPoleCertificate, ResolvedSmoothReference, SmoothReferenceError,
    SmoothReferencePlan, SmoothWeightClass, reference_differences, threshold_target,
};
use crate::utils::hyperdual_utils::{CutCFFVariableIndices, MonomialOrder, new_constant};
use crate::utils::newton_solver::{NewtonIterationResult, RadialRootIdentity};
use crate::utils::{F, FloatLike};
use color_eyre::Result;
use eyre::eyre;
use feynkit_observables::{ParticleMomentsSpec, SmoothDualSpec};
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
    /// The inverse of `rotation`, applied to momentum jets.
    pub(super) inverse_rotation: &'a InverseRotation<T>,
    pub(super) masses: &'a EdgeVec<F<T>>,
    pub(super) e_cm: F<T>,
    /// Exact unrotated external momenta of the raised-pole certificates.
    pub(super) externals: &'a ExactExternalShifts,
}

impl<T: FloatLike> SmoothEventContext<'_, T> {
    /// Per-bin NaN weights of an observable that cannot be rebuilt.
    pub(super) fn nan_bins(&self) -> Vec<Complex<F<T>>> {
        let nan = F::<T>::from_f64(f64::NAN);
        vec![Complex::new(nan.clone(), nan); self.plan.bin_count]
    }
}

/// How a raised residue weights its bins.
pub(super) enum RaisedWeight<'a> {
    /// The scalar weight, constant along the residue's map.
    Scalar,
    /// The jets of the moments of `spec` along the residue's map.
    Jets(&'a ParticleMomentsSpec),
}

impl<'a> RaisedWeight<'a> {
    /// The scalar weight when `certified` proves it constant or the observable is
    /// constant, and otherwise the jets of its smooth description.
    ///
    /// # Errors
    /// Returns the certificate's reason, together with why the observable has no
    /// smooth description, when neither applies.
    pub(super) fn select(
        plan: &'a SmoothReferencePlan<'_>,
        certified: Result<(), String>,
    ) -> Result<Self, String> {
        match (certified, plan.dual_spec()) {
            (Ok(()), _) | (_, Ok(SmoothDualSpec::Constant)) => Ok(Self::Scalar),
            (Err(_), Ok(SmoothDualSpec::ParticleMoments(spec))) => Ok(Self::Jets(spec)),
            (Err(reason), Err(error)) => Err(format!(
                "{reason}, and its jet cannot be evaluated because {error}"
            )),
        }
    }
}

/// Immutable graph view used to classify and certify smooth threshold pieces
/// without borrowing `self.counterterm` or `self.param_builder`.
pub(super) struct SmoothPieceClassifier<'a> {
    pub(super) graph_name: &'a str,
    pub(super) cut_group_data: &'a crate::processes::CutGroupData,
    pub(super) cut_esurface:
        &'a typed_index_collections::TiVec<CutId, crate::cff::esurface::Esurface>,
    pub(super) active_groups: &'a [CutGroupId],
    pub(super) certificate: RaisedPoleCertificate<'a>,
}

type ClassifiedSmoothPiece = (SmoothWeightClass, Vec<CutGroupId>, Option<usize>);

impl<'a> SmoothPieceClassifier<'a> {
    fn cut_group_edges(&self, group: CutGroupId) -> impl Iterator<Item = &[EdgeIndex]> + '_ {
        self.cut_group_data.cut_groups[group]
            .cuts
            .iter()
            .map(|cut| self.cut_esurface[*cut].energies.as_slice())
    }

    fn classify_piece(
        &self,
        reference: ResolvedSmoothReference,
        owner: CutGroupId,
        sides: &[LUThresholdSide],
    ) -> Result<Option<ClassifiedSmoothPiece>, SmoothReferenceError> {
        let class = sides
            .iter()
            .map(|side| {
                let target = threshold_target(
                    self.graph_name,
                    &side.energies,
                    self.active_groups.iter().flat_map(|group| {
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
            (SmoothWeightClass::ResidueMinusReference, ResolvedSmoothReference::Mean) => self
                .active_groups
                .iter()
                .copied()
                .filter(|group| *group != owner)
                .collect(),
        };
        if class == SmoothWeightClass::ResidueMinusReference && reference_groups.is_empty() {
            // The owner is the only active group, so `O_owner - mean O` vanishes.
            return Ok(None);
        }
        let mean_over =
            (reference == ResolvedSmoothReference::Mean).then_some(self.active_groups.len());
        Ok(Some((class, reference_groups, mean_over)))
    }

    pub(super) fn collection_mode(
        &self,
        plan: &SmoothReferencePlan<'_>,
        owner: CutGroupId,
        owner_max_lu_order: usize,
        sides: &[LUThresholdSide],
        threshold_order: usize,
        lu_order: usize,
    ) -> SmoothPieceCollection {
        let Ok(classified) = self.classify_piece(plan.reference_for(self.graph_name), owner, sides)
        else {
            // Keep the piece so `smooth_counterterm_contributions` reports the error.
            return SmoothPieceCollection::ScalarOnly;
        };
        let Some((class, reference_groups, _)) = classified else {
            return SmoothPieceCollection::Skip;
        };
        if matches!(plan.dual_spec(), Ok(SmoothDualSpec::Constant)) {
            return SmoothPieceCollection::ScalarOnly;
        }
        let certified = self.certificate.certify_constant_weight(
            [owner]
                .into_iter()
                .chain(reference_groups.iter().copied())
                .flat_map(|group| self.cut_group_edges(group)),
            self.cut_group_edges(owner),
            sides,
            class,
            threshold_order,
            owner_max_lu_order.max(lu_order),
        );
        if certified.is_ok() {
            SmoothPieceCollection::ScalarOnly
        } else {
            SmoothPieceCollection::WithMonomials
        }
    }
}

impl CrossSectionGraphTerm {
    /// Reject a reference cut group that this graph does not evaluate, and a graph
    /// generated without the counterterms of its thresholds that are cuts.
    pub(super) fn validate_smooth_reference(&self, plan: &SmoothReferencePlan<'_>) -> Result<()> {
        let group = plan.reference_cut_group_for(&self.graph.name);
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

    /// The final state of the representative cut of `group`, as for
    /// [`Self::generate_event_for_cut`], evaluated directly on the jets `loop_moms` of
    /// the graph-LMB loop momenta with the real `externals`, both in the
    /// probe-rotated frame. No LU root is solved.
    fn dual_cut_event<T: FloatLike>(
        &self,
        context: &SmoothEventContext<'_, T>,
        group: CutGroupId,
        loop_moms: &LoopMomenta<Jet<T>>,
        externals: &ExternalFourMomenta<F<T>>,
    ) -> Result<DualCutEvent<T>> {
        let cut_id = self.cut_group_data.cut_groups[group].cuts[0];
        let external_spatial = externals
            .iter()
            .map(|momentum| momentum.spatial.clone())
            .collect_vec();
        let shape = &loop_moms.0[0].px;
        let outgoing = self
            .cut_legs::<T>(context.model, &self.cuts[cut_id])?
            .into_iter()
            .map(|leg| {
                let signature = &self.graph.loop_momentum_basis.edge_signatures[leg.edge];
                let shift = signature.external.try_apply(&external_spatial);
                let mut momentum = match signature.internal.try_apply(&loop_moms.0) {
                    Some(momentum) => momentum,
                    None => ThreeMomentum::new(
                        new_constant(shape, &shape.values[0].zero()),
                        new_constant(shape, &shape.values[0].zero()),
                        new_constant(shape, &shape.values[0].zero()),
                    ),
                };
                if let Some(shift) = shift {
                    momentum = ThreeMomentum::new(
                        momentum.px + shift.px,
                        momentum.py + shift.py,
                        momentum.pz + shift.pz,
                    );
                }
                if leg.reversed {
                    momentum = -momentum;
                }
                DualParticle {
                    pdg: leg.pdg,
                    mass: leg.mass.unwrap_or_else(|| shape.values[0].zero()),
                    momentum: context.inverse_rotation.apply(momentum),
                }
            })
            .collect();
        Ok(DualCutEvent {
            incoming_pdgs: self.event_incoming_pdgs(context.model),
            incoming: external_spatial
                .iter()
                .map(|momentum| context.rotation.inverse_rotate_three(momentum))
                .collect(),
            outgoing,
        })
    }

    /// Bin jets of the representative cut of `group` on the loop momentum jets
    /// `loop_moms`, or `None` if a coefficient is not finite. See
    /// [`Self::dual_cut_event`].
    fn dual_bins<T: FloatLike>(
        &self,
        context: &SmoothEventContext<'_, T>,
        spec: &ParticleMomentsSpec,
        group: CutGroupId,
        loop_moms: &LoopMomenta<Jet<T>>,
        externals: &ExternalFourMomenta<F<T>>,
    ) -> Result<Option<Vec<Jet<T>>>> {
        let event = self.dual_cut_event(context, group, loop_moms, externals)?;
        Ok(moment_bins(
            spec,
            &event,
            context.plan.bin_count,
            &loop_moms.0[0].px,
        ))
    }

    /// Weighted bare residue `sum_r O^(r) B_r` of the jets of the owner's
    /// observable along its LU ray, where `B_r` is the residue of the unit monomial
    /// `eps_t^r` times the pass-one jet. NaN contributions mark nonfinite jets.
    pub(super) fn smooth_bare_jet_contributions<T: FloatLike>(
        &self,
        context: &SmoothEventContext<'_, T>,
        spec: &ParticleMomentsSpec,
        owner: CutGroupId,
        point: &MomentumSample<T>,
        basis: &[(MonomialOrder, Complex<F<T>>)],
    ) -> Result<Vec<Complex<F<T>>>> {
        let loop_moms =
            point.sample.dual_loop_moms.as_ref().ok_or_else(|| {
                eyre!("a raised LU residue requires the jets of its loop momenta")
            })?;
        let Some(bins) = self.dual_bins(context, spec, owner, loop_moms, point.external_moms())?
        else {
            return Ok(context.nan_bins());
        };
        let weights = [WeightJets {
            axes: CutCFFVariableIndices::LU_RESIDUE,
            bins,
        }];
        contract(&weights, basis, &point.zero()).ok_or_else(|| {
            eyre!(
                "internal error: the LU jet of graph '{}' cut group {} lacks a residue monomial",
                self.graph.name,
                owner.0
            )
        })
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

    /// Per-bin weighted contributions of one projected counterterm point: `None`
    /// for a weight that vanishes identically, NaN contributions when an observable
    /// cannot be rebuilt at the projected point or its jet is not finite.
    ///
    /// # Errors
    /// Rejects ambiguous thresholds and raised-pole weights that are neither
    /// certified constant along the counterterm map nor smooth.
    pub(super) fn smooth_counterterm_contributions<T: FloatLike>(
        &self,
        context: &SmoothEventContext<'_, T>,
        owner: CutGroupId,
        piece: &LUThresholdPieceTotal<T>,
        metadata: &mut EvaluationMetaData,
    ) -> Result<Option<Vec<Complex<F<T>>>>> {
        let active_groups = self
            .cut_group_data
            .cut_groups
            .iter_enumerated()
            .filter(|(group, _)| self.counterterm.cut_group_is_active(*group))
            .map(|(group, _)| group)
            .collect_vec();
        let classifier = SmoothPieceClassifier {
            graph_name: &self.graph.name,
            cut_group_data: &self.cut_group_data,
            cut_esurface: &self.cut_esurface,
            active_groups: &active_groups,
            certificate: self
                .raised_pole_certificate(context.externals, context.plan.scale_invariant),
        };
        let Some((class, reference_groups, mean_over)) = classifier.classify_piece(
            context.plan.reference_for(&self.graph.name),
            owner,
            &piece.sides,
        )?
        else {
            return Ok(None);
        };

        let certified = classifier.certificate.certify_constant_weight(
            [owner]
                .into_iter()
                .chain(reference_groups.iter().copied())
                .flat_map(|group| self.cut_group_edges(group)),
            self.cut_group_edges(owner),
            &piece.sides,
            class,
            piece.max_threshold_order,
            piece.max_lu_order,
        );
        let weight = RaisedWeight::select(context.plan, certified).map_err(|reason| {
            SmoothReferenceError::UncertifiedRaisedWeight {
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
            }
        })?;
        match weight {
            RaisedWeight::Scalar => self
                .smooth_scalar_weights(
                    context,
                    owner,
                    &reference_groups,
                    mean_over,
                    piece,
                    metadata,
                )
                .map(|weights| {
                    Some(
                        weights
                            .into_iter()
                            .map(|weight| weight * &piece.total)
                            .collect(),
                    )
                }),
            RaisedWeight::Jets(spec) => self
                .smooth_jet_contributions(context, spec, owner, &reference_groups, mean_over, piece)
                .map(Some),
        }
    }

    /// Scalar weights `O_owner - O_ref` of `piece`, each observable rebuilt on its own
    /// LU root at the projected point.
    fn smooth_scalar_weights<T: FloatLike>(
        &self,
        context: &SmoothEventContext<'_, T>,
        owner: CutGroupId,
        reference_groups: &[CutGroupId],
        mean_over: Option<usize>,
        piece: &LUThresholdPieceTotal<T>,
        metadata: &mut EvaluationMetaData,
    ) -> Result<Vec<Complex<F<T>>>> {
        let Some(owner_bins) = self.smooth_bins_at(context, owner, piece, metadata)? else {
            return Ok(context.nan_bins());
        };
        if reference_groups.is_empty() {
            return Ok(owner_bins);
        }
        let mut references = Vec::with_capacity(reference_groups.len());
        for group in reference_groups {
            let Some(bins) = self.smooth_bins_at(context, *group, piece, metadata)? else {
                return Ok(context.nan_bins());
            };
            references.push(bins);
        }
        // Subtract at evaluation precision before the counterterm multiplies the weight.
        Ok(reference_differences(&owner_bins, &references, mean_over))
    }

    /// Weighted contributions `sum_r W^(r) C_r` of `piece`, with the jets of
    /// `W = O_owner - O_ref` evaluated directly on each jet of its projected point.
    fn smooth_jet_contributions<T: FloatLike>(
        &self,
        context: &SmoothEventContext<'_, T>,
        spec: &ParticleMomentsSpec,
        owner: CutGroupId,
        reference_groups: &[CutGroupId],
        mean_over: Option<usize>,
        piece: &LUThresholdPieceTotal<T>,
    ) -> Result<Vec<Complex<F<T>>>> {
        let externals = piece.projected_point.external_moms();
        let mut weights = Vec::with_capacity(piece.dual_projected_loop_moms.len());
        for projected in &piece.dual_projected_loop_moms {
            let loop_moms = &projected.loop_moms;
            let Some(owner_bins) = self.dual_bins(context, spec, owner, loop_moms, externals)?
            else {
                return Ok(context.nan_bins());
            };
            let bins = if reference_groups.is_empty() {
                owner_bins
            } else {
                let mut references = Vec::with_capacity(reference_groups.len());
                for group in reference_groups {
                    let Some(bins) = self.dual_bins(context, spec, *group, loop_moms, externals)?
                    else {
                        return Ok(context.nan_bins());
                    };
                    references.push(bins);
                }
                jet_reference_differences(&owner_bins, &references, mean_over)
            };
            weights.push(WeightJets {
                axes: projected.axes,
                bins,
            });
        }
        contract(&weights, &piece.basis_totals, &piece.projected_point.zero()).ok_or_else(|| {
            eyre!(
                "internal error: the jets of the projected point {:?} of graph '{}' cut group {} lack a residue monomial",
                piece.key,
                self.graph.name,
                owner.0
            )
        })
    }
}
