//! Certified lower-precision preparation of canonical threshold geometry.
//!
//! The full pass solves every active LU cut and classifies every threshold at canonical precision,
//! but only discrete decisions and `f64` solver input leave it. This module computes the same
//! quantities at the fixed sampling precision together with a bound on their distance from the
//! full pass. It returns nothing when any decision or rounding could differ.
//!
//! The certificate locates the root accepted by the full pass. It does not establish that the full
//! pass would reach its residual tolerance, so a point on which that solver fails to converge can
//! still be accepted here.

use crate::cff::esurface::KinematicErrorBall;
use crate::graph::FeynmanGraph;
use crate::integrands::process::GraphTermEvaluationContext;
use crate::integrands::process::cross_section::{CrossSectionGraphTerm, CutEventGenerationContext};
use crate::integrands::process::sampling::maps::SamplingEvaluationError;
use crate::model::Model;
use crate::momentum::sample::{MomentumSample, Subspace};
use crate::processes::CutGroupId;
use crate::settings::RuntimeSettings;
use crate::subtraction::lu_counterterm::CanonicalGeometry;
use crate::utils::newton_solver::{RadialRootDiagnostics, RadialRootIdentity};
use crate::utils::{ArbPrec, F, Length, SamplingFloat};
use color_eyre::Result;
use linnet::half_edge::involution::EdgeVec;

/// Bound on the relative roundoff of any sum formed here. It exceeds the unit roundoff of the
/// sampling precision by more than the number of terms in a physical momentum routing.
const ROUNDOFF_BITS: i32 = -240;

/// Relative distance by which an `f64` root seed is moved outside the surface. One further
/// Newton step from there is already more accurate than the seed.
const SEED_MARGIN_BITS: i32 = -40;

impl CrossSectionGraphTerm {
    /// Prepare the canonical geometry of every active cut, or return `None` when only the full
    /// canonical precision can decide it. Event selectors are not evaluated here.
    pub(super) fn guarded_canonical_geometry(
        &mut self,
        source: &MomentumSample<ArbPrec>,
        model: &Model,
        settings: &RuntimeSettings,
    ) -> Option<CanonicalGeometry> {
        let sample = source.materialize::<SamplingFloat>().ok()?;
        let seed_sample = source.materialize::<f64>().ok()?;
        let source_masses = self.graph.get_real_mass_vector::<ArbPrec>(model);
        let seed_masses = self.graph.get_real_mass_vector::<f64>(model);
        let masses: EdgeVec<F<SamplingFloat>> = source_masses
            .iter()
            .map(|(_, mass)| F::from_arb(&mass.0).ok())
            .collect::<Option<Vec<_>>>()?
            .into_iter()
            .collect();
        let e_cm = F::<SamplingFloat>::from_f64(settings.kinematics.e_cm);
        let seed_e_cm = F(settings.kinematics.e_cm);
        let two = e_cm.from_i64(2);
        let roundoff = two.powi(ROUNDOFF_BITS);
        let seed_factor = e_cm.one() + two.powi(SEED_MARGIN_BITS);
        // Every scale below includes the collision energy, external momenta and masses.
        let fixed_scale = sample
            .external_moms()
            .iter()
            .flat_map(|p| {
                [
                    &p.temporal.value,
                    &p.spatial.px,
                    &p.spatial.py,
                    &p.spatial.pz,
                ]
            })
            .chain(masses.iter().map(|(_, mass)| mass))
            .fold(e_cm.abs(), |scale, value| scale.max(value.abs()));
        let loop_scale = sample
            .loop_moms()
            .iter()
            .flat_map(|p| [&p.px, &p.py, &p.pz])
            .fold(e_cm.zero(), |scale, value| scale.max(value.abs()));
        let momentum_terms = sample.loop_moms().len() + sample.external_moms().len();

        let active_cuts: Vec<(CutGroupId, _)> = self
            .cut_group_data
            .cut_groups
            .iter_enumerated()
            .filter(|(cut_group_id, _)| self.counterterm.cut_group_is_active(*cut_group_id))
            .map(|(cut_group_id, group)| (cut_group_id, group.cuts[0]))
            .collect();
        let mut representatives = Vec::with_capacity(active_cuts.len());
        for (cut_group_id, cut_id) in active_cuts {
            let surface = &self.cut_esurface[cut_id];
            let lmb = &self.graph.loop_momentum_basis;
            let identity = RadialRootIdentity::new(format!(
                "guarded physical overlap graph '{}' cut group {}",
                self.graph.name, cut_group_id.0,
            ));
            let (_, seed) = surface
                .solve_lu_cut(
                    seed_sample.loop_moms(),
                    seed_sample.external_moms(),
                    &seed_masses,
                    lmb,
                    &seed_e_cm,
                    &mut RadialRootDiagnostics::default(),
                    &identity,
                )
                .ok()?;
            let guess = F(SamplingFloat::from_f64_exact_binary(seed.solution.0)) * &seed_factor;
            let ray = surface.lu_cut_ray(sample.loop_moms(), sample.external_moms(), &masses, lmb);
            // Fresh diagnostics keep this attempt out of every other precision's root history.
            let solution = ray
                .solve_lu_cut_from(
                    &guess,
                    &e_cm,
                    &mut RadialRootDiagnostics::default(),
                    &identity,
                )
                .ok()?;
            let scale = fixed_scale.clone().max(&loop_scale * &solution.solution);
            let residual_error =
                e_cm.from_usize(surface.growth_bound(momentum_terms)) * &scale * &roundoff;
            let root_error = ray.certified_root_error(&solution, &residual_error)?;
            representatives.push((
                cut_group_id,
                sample.rescaled_loop_momenta(&solution.solution, Subspace::None),
                KinematicErrorBall {
                    scale,
                    relative_error: root_error + &roundoff,
                },
            ));
        }
        self.counterterm.guarded_canonical_geometry(
            &representatives,
            source.external_moms(),
            &source_masses,
            &self.graph,
            &masses,
            &self.lmbs,
            settings,
        )
    }

    /// Prepare the canonical geometry of every selector-accepted active cut at canonical
    /// precision. This is the authority which the guarded pass reproduces.
    pub(super) fn full_canonical_geometry(
        &mut self,
        sample: &MomentumSample<ArbPrec>,
        context: &mut GraphTermEvaluationContext<'_, '_, ArbPrec>,
    ) -> Result<CanonicalGeometry> {
        let masses = self.graph.get_real_mass_vector(context.model);
        let e_cm = F::from_f64(context.settings.kinematics.e_cm);
        let mut representatives = Vec::new();
        for (cut_group_id, group) in self.cut_group_data.cut_groups.iter_enumerated() {
            if !self.counterterm.cut_group_is_active(cut_group_id) {
                continue;
            }
            let cut_id = group.cuts[0];
            // The center prescription uses the complete physical equation in
            // the generation parent for every channel, including bare raw input.
            // Native evaluation keeps its existing host adoption and root owner.
            let identity = RadialRootIdentity::new(format!(
                "canonical physical overlap graph '{}' cut group {}",
                self.graph.name, cut_group_id.0,
            ));
            let (_, solution) = self.cut_esurface[cut_id]
                .solve_lu_cut(
                    sample.loop_moms(),
                    sample.external_moms(),
                    &masses,
                    &self.graph.loop_momentum_basis,
                    &e_cm,
                    &mut context.evaluation_metadata.radial_root_diagnostics,
                    &identity,
                )
                .map_err(|error| SamplingEvaluationError::UncertifiedRoot {
                    detail: format!("{identity}: {error:?}"),
                })?;
            if let Some(runtime) = context.event_processing_runtime.as_deref_mut()
                && runtime.has_selectors()
            {
                let mut event = self.generate_event_for_cut(
                    CutEventGenerationContext {
                        model: context.model,
                        channel_id: context.sampling_channel,
                    },
                    &solution,
                    sample,
                    cut_id,
                    &self.cuts[cut_id],
                )?;
                if !runtime.process_event_for_selectors(&mut event) {
                    continue;
                }
            }
            representatives.push((
                cut_group_id,
                sample.rescaled_loop_momenta(&solution.solution, Subspace::None),
            ));
        }
        self.counterterm.canonical_geometry(
            &representatives
                .iter()
                .map(|(cut, sample)| (*cut, sample))
                .collect::<Vec<_>>(),
            &self.graph,
            &masses,
            &self.lmbs,
            context.settings,
        )
    }
}

#[cfg(test)]
pub(crate) mod shadow {
    use super::*;
    use crate::DependentMomentaConstructor;
    use crate::integrands::evaluation::EvaluationMetaData;
    use crate::momentum::sample::LoopMomenta;
    use crate::momentum::{Rotation, RotationMethod, ThreeMomentum};
    use crate::settings::global::RepresentationMode;
    use std::time::{Duration, Instant};

    /// Both canonical passes at one point, rendered without losing any `f64` bit.
    pub(crate) struct ShadowGeometry {
        pub(crate) guarded: Option<String>,
        /// An unresolved canonical point, such as an exact soft endpoint, keeps its error.
        pub(crate) full: Result<String>,
        pub(crate) guarded_time: Duration,
        pub(crate) full_time: Duration,
    }

    impl CrossSectionGraphTerm {
        pub(crate) fn shadow_canonical_geometry(
            &mut self,
            loop_momenta: &[ThreeMomentum<F<f64>>],
            model: &Model,
            settings: &RuntimeSettings,
        ) -> Result<ShadowGeometry> {
            let sample = MomentumSample::<ArbPrec>::new(
                loop_momenta
                    .iter()
                    .map(|p| p.map_ref(&|x| F::from_ff64(*x)))
                    .collect::<LoopMomenta<_>>(),
                0,
                &settings.kinematics.externals,
                0,
                F::default().one(),
                DependentMomentaConstructor::CrossSection,
                None,
            )?;
            let started = Instant::now();
            let guarded = self.guarded_canonical_geometry(&sample, model, settings);
            let guarded_time = started.elapsed();
            let started = Instant::now();
            let full = self.full_canonical_geometry(
                &sample,
                &mut GraphTermEvaluationContext {
                    representation: RepresentationMode::Cff,
                    model,
                    settings,
                    event_processing_runtime: None,
                    rotation: &Rotation::new(RotationMethod::Identity),
                    evaluation_metadata: &mut EvaluationMetaData::new_empty(),
                    sampling_channel: None,
                    graph_id: 0,
                    prepared_lu_hosts: &[],
                    canonical_sample: None,
                    sampling_accuracy_budget: 1.0e-6,
                },
            );
            let full_time = started.elapsed();
            Ok(ShadowGeometry {
                guarded: guarded.map(|geometry| format!("{geometry:?}")),
                full: full.map(|geometry| format!("{geometry:?}")),
                guarded_time,
                full_time,
            })
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn certified_rounding_rejects_a_ball_across_a_rounding_boundary() {
        let one = F::<SamplingFloat>::default().one();
        let two = one.from_i64(2);
        let midpoint = &one + two.powi(-53);
        let error = two.powi(-200);
        assert_eq!(midpoint.certified_f64(&error), None);
        assert_eq!(one.certified_f64(&error), Some(F(1.0)));
        assert_eq!(
            (&midpoint + two.powi(-190)).certified_f64(&error),
            Some(F(1.0 + f64::EPSILON)),
        );
        // A vanishing coordinate has no certified sign.
        assert_eq!(one.zero().certified_f64(&error), None);
    }
}
