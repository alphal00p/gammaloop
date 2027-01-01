//! Certified lower-precision preparation of canonical threshold geometry.
//!
//! The full pass solves every active LU cut and classifies every threshold at canonical precision,
//! but only discrete decisions and `f64` solver input leave it. This module computes the same
//! quantities at the fixed sampling precision together with a bound on their distance from the
//! full pass. It returns nothing when any decision or rounding could differ.
//!
//! The certificate establishes that the full pass accepts every cut root, and then locates those
//! roots. `EsurfaceRay::certified_root_error` states the certified domain. Outside it the full
//! pass decides, including whether the point has a canonical root at all.

use crate::cff::esurface::KinematicErrorBall;
use crate::graph::FeynmanGraph;
use crate::integrands::process::GraphTermEvaluationContext;
use crate::integrands::process::cross_section::{CrossSectionGraphTerm, CutEventGenerationContext};
use crate::integrands::process::sampling::maps::SamplingEvaluationError;
use crate::model::Model;
use crate::momentum::flow::LuFlow;
use crate::momentum::sample::MomentumSample;
use crate::processes::CutGroupId;
use crate::settings::RuntimeSettings;
use crate::subtraction::lu_counterterm::CanonicalGeometry;
use crate::utils::newton_solver::{RadialRootDiagnostics, RadialRootIdentity};
use crate::utils::{ArbPrec, F, Length, SamplingFloat};
use color_eyre::Result;
use linnet::half_edge::involution::EdgeVec;
use symbolica::domains::float::FixedPrecision;

/// Bound on the relative roundoff of any sum formed here. It exceeds the unit roundoff of the
/// sampling precision by more than the number of terms in a physical momentum routing.
const ROUNDOFF_BITS: i32 = -240;

const _: () = assert!(
    SamplingFloat::BINARY_PRECISION >= (-ROUNDOFF_BITS) as usize + 16,
    "ROUNDOFF_BITS must leave at least 16 guard bits above SamplingFloat unit roundoff"
);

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
        // The certificate decides whether a precision suffices, so the cheap one is tried first.
        self.guarded_canonical_geometry_at::<crate::utils::f128>(source, model, settings, -92)
            .or_else(|| {
                self.guarded_canonical_geometry_at::<SamplingFloat>(
                    source,
                    model,
                    settings,
                    ROUNDOFF_BITS,
                )
            })
    }

    fn guarded_canonical_geometry_at<T: crate::utils::FloatLike>(
        &mut self,
        source: &MomentumSample<ArbPrec>,
        model: &Model,
        settings: &RuntimeSettings,
        roundoff_bits: i32,
    ) -> Option<CanonicalGeometry> {
        let sample = source.materialize::<T>().ok()?;
        let seed_sample = source.materialize::<f64>().ok()?;
        let source_masses = self.graph.get_real_mass_vector::<ArbPrec>(model);
        let seed_masses = self.graph.get_real_mass_vector::<f64>(model);
        let masses: EdgeVec<F<T>> = source_masses
            .iter()
            .map(|(_, mass)| F::from_arb(&mass.0).ok())
            .collect::<Option<Vec<_>>>()?
            .into_iter()
            .collect();
        let e_cm = F::<T>::from_f64(settings.kinematics.e_cm);
        let seed_e_cm = F(settings.kinematics.e_cm);
        let two = e_cm.from_i64(2);
        let roundoff = two.powi(roundoff_bits);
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
            let guess = F(T::from_f64_exact_binary(seed.solution.0)) * &seed_factor;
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
            // With a fixed line, `|C + t (k - C)| <= t |k| + |1 - t| |C|`, and `C` is at most the sum of all loop momenta.
            let growth = match LuFlow::get() {
                Some(_) => {
                    &solution.solution
                        + (e_cm.one() - &solution.solution).abs()
                            * e_cm.from_usize(sample.loop_moms().len())
                }
                None => solution.solution.clone(),
            };
            let scale = fixed_scale.clone().max(&loop_scale * &growth);
            let magnitude = e_cm.from_usize(surface.growth_bound(momentum_terms)) * &scale;
            let residual_error = &magnitude * &roundoff;
            let root_error =
                ray.certified_root_error(&solution, &e_cm, &magnitude, &residual_error, |edge| {
                    let signature = &lmb.edge_signatures[edge].internal;
                    signature.iter().any(|sign| sign.is_sign())
                        && !LuFlow::get().is_some_and(|flow| {
                            flow.fixes(signature) && flow.is_constant(sample.loop_moms())
                        })
                })?;
            representatives.push((
                cut_group_id,
                sample.at_lu_scale(&solution.solution),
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
                let event = self.generate_event_for_cut(
                    CutEventGenerationContext {
                        model: context.model,
                        channel_id: context.sampling_channel,
                    },
                    &solution,
                    sample,
                    cut_id,
                    &self.cuts[cut_id],
                )?;
                if !runtime.process_event(&event)? {
                    continue;
                }
            }
            representatives.push((cut_group_id, sample.at_lu_scale(&solution.solution)));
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
    use crate::integrands::process::GraphTerm;
    use crate::momentum::sample::LoopMomenta;
    use crate::momentum::{Rotation, RotationMethod, ThreeMomentum};
    use crate::settings::global::RepresentationMode;
    use crate::subtraction::lu_counterterm::CanonicalPrecision;
    use std::time::{Duration, Instant};

    /// Both canonical passes at one point, rendered without losing any `f64` bit.
    pub(crate) struct ShadowGeometry {
        pub(crate) guarded: Option<String>,
        /// An unresolved canonical point, such as an exact soft endpoint, keeps its error.
        pub(crate) full: Result<String>,
        pub(crate) guarded_time: Duration,
        pub(crate) full_time: Duration,
    }

    /// The exact binary64 point, promoted as production promotes explicit momentum input.
    fn canonical_sample(
        loop_momenta: &[ThreeMomentum<F<f64>>],
        settings: &RuntimeSettings,
    ) -> Result<MomentumSample<ArbPrec>> {
        MomentumSample::new(
            loop_momenta
                .iter()
                .map(|p| p.map_ref(&|x| F(ArbPrec::from_f64_exact_binary(x.0))))
                .collect::<LoopMomenta<_>>(),
            0,
            &settings.kinematics.externals,
            0,
            F::default().one(),
            DependentMomentaConstructor::CrossSection,
            None,
        )
    }

    fn with_context<R>(
        model: &Model,
        settings: &RuntimeSettings,
        evaluate: impl FnOnce(GraphTermEvaluationContext<'_, '_, ArbPrec>) -> R,
    ) -> R {
        evaluate(GraphTermEvaluationContext {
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
        })
    }

    impl CrossSectionGraphTerm {
        pub(crate) fn shadow_canonical_geometry(
            &mut self,
            loop_momenta: &[ThreeMomentum<F<f64>>],
            model: &Model,
            settings: &RuntimeSettings,
        ) -> Result<ShadowGeometry> {
            let sample = canonical_sample(loop_momenta, settings)?;
            let started = Instant::now();
            let guarded = self.guarded_canonical_geometry(&sample, model, settings);
            let guarded_time = started.elapsed();
            let started = Instant::now();
            let full = with_context(model, settings, |mut context| {
                self.full_canonical_geometry(&sample, &mut context)
            });
            let full_time = started.elapsed();
            Ok(ShadowGeometry {
                guarded: guarded.map(|geometry| format!("{geometry:?}")),
                full: full.map(|geometry| format!("{geometry:?}")),
                guarded_time,
                full_time,
            })
        }

        /// Request guarded overlaps exactly as an evaluation which starts at `f64` does, and
        /// return the precision which established them.
        pub(crate) fn precision_of_guarded_request(
            &mut self,
            loop_momenta: &[ThreeMomentum<F<f64>>],
            model: &Model,
            settings: &RuntimeSettings,
        ) -> Result<CanonicalPrecision> {
            let sample = canonical_sample(loop_momenta, settings)?;
            let overlaps = with_context(model, settings, |context| {
                self.prepare_physical_overlaps(&sample, CanonicalPrecision::Guarded, context)
            })?
            .expect("a cross section owns physical overlaps");
            Ok(overlaps.precision())
        }
    }
}
