use crate::cff::Esurface;
use bincode_trait_derive::{Decode, Encode};
use eyre::Result;
use itertools::Itertools;
use linnet::half_edge::involution::EdgeVec;
use spenso::algebra::complex::Complex;
use symbolica::{
    atom::{Atom, AtomCore, Symbol},
    domains::{
        dual::{DualNumberStructure, HyperDual},
        float::Real,
    },
    evaluate::{FunctionMap, OptimizationSettings},
    function, parse,
    poly::PolyVariable,
    symbol,
};
use tracing::debug;
use typed_index_collections::TiVec;

use crate::{
    GammaLoopContext,
    graph::{LmbIndex, LoopMomentumBasis},
    integrands::{
        evaluation::EvaluationMetaData,
        process::{GenericEvaluator, evaluators::evaluate_evaluator},
    },
    momentum::{
        Energy, FourMomentum,
        sample::{MomentumSample, SubspaceData},
    },
    processes::EvaluatorSettings,
    settings::runtime::{
        IntegratedCounterTermRange, IntegratedCounterTermSettings, LocalCounterTermSettings,
        SoftPinchDampingSettings, UVLocalisationSettings,
    },
    utils::{
        self, F, FloatLike, GS,
        hyperdual_utils::{
            DualOrNot, extract_t_derivatives, mixed_derivative_shape, new_constant,
            simple_n_deriv_shape,
        },
    },
};

pub mod amplitude_counterterm;
pub mod lu_counterterm;
pub mod observable_sector;
pub mod overlap;
pub mod overlap_subspace;

fn evaluate_uv_damper<T: FloatLike>(
    radius: &F<T>,
    radius_star: &F<T>,
    e_cm: &F<T>,
    settings: &UVLocalisationSettings,
) -> F<T> {
    if settings.force_uv_dampers_to_one {
        return radius.one();
    }

    let normalizing_scale = match settings.dynamic_width {
        true => radius_star,
        false => e_cm,
    };

    let delta_r = radius - radius_star;
    let sliver_width = F::from_f64(settings.sliver_width) * normalizing_scale;

    if delta_r.abs() > sliver_width || (settings.smooth_sliver && delta_r.abs() == sliver_width) {
        return radius.zero();
    }

    let delta_r_sq = &delta_r * &delta_r;
    let width = F::from_f64(settings.gaussian_width) * normalizing_scale;
    let width_sq = &width * &width;

    let mut exponent = -&delta_r_sq / width_sq;
    if settings.smooth_sliver {
        // This even bump is one at the pole and flat to all orders at the edge.
        let gap = sliver_width.square() - &delta_r_sq;
        exponent -= delta_r_sq / gap;
    }
    exponent.exp()
}

fn evaluate_uv_damper_dual<T: FloatLike>(
    radius: &HyperDual<F<T>>,
    radius_star: &HyperDual<F<T>>,
    e_cm: &F<T>,
    settings: &UVLocalisationSettings,
) -> HyperDual<F<T>> {
    if settings.force_uv_dampers_to_one {
        return new_constant(radius, &radius.values[0].one());
    }

    let normalizing_scale = if settings.dynamic_width {
        radius_star.clone()
    } else {
        new_constant(radius, e_cm)
    };

    let delta_r = radius.clone() - radius_star.clone();
    let sliver_width =
        new_constant(radius, &F::from_f64(settings.sliver_width)) * normalizing_scale.clone();

    if delta_r.values[0].abs() > sliver_width.values[0]
        || (settings.smooth_sliver && delta_r.values[0].abs() == sliver_width.values[0])
    {
        return new_constant(radius, &radius.values[0].zero());
    }

    let delta_r_sq = delta_r.clone() * delta_r;
    let width = new_constant(radius, &F::from_f64(settings.gaussian_width)) * normalizing_scale;
    let width_sq = width.clone() * width;

    let mut exponent = -delta_r_sq.clone() / width_sq;
    if settings.smooth_sliver {
        let gap = sliver_width.clone() * sliver_width - delta_r_sq.clone();
        exponent -= delta_r_sq / gap;
    }
    exponent.exp()
}

/// Local threshold-counterterm envelopes at `r` and at its negative-radius mirror `-r`.
///
/// Both are the UV localisation damper, multiplied by the soft-pinch damper when `soft_scale`
/// is given. The latter is evaluated at the radial root and is therefore shared by both points:
/// the combined envelope stays an even function of the signed displacement from `r_star` on the
/// full line, so the mirror pair keeps its zero principal-value integral.
fn evaluate_local_ct_envelopes<T: FloatLike>(
    radius: &F<T>,
    radius_star: &F<T>,
    e_cm: &F<T>,
    settings: &LocalCounterTermSettings,
    soft_scale: Option<&F<T>>,
) -> (F<T>, F<T>) {
    let mirror_radius = -radius.clone();
    [radius, &mirror_radius]
        .map(|radius| {
            let uv_damper =
                evaluate_uv_damper(radius, radius_star, e_cm, &settings.uv_localisation);
            match soft_scale {
                Some(soft_scale) => {
                    let soft_pinch_damping = &settings.soft_pinch_damping;
                    uv_damper
                        * utils::pinch_dampening_function(
                            soft_scale / e_cm,
                            (radius - radius_star) / e_cm,
                            soft_pinch_damping_powers(soft_pinch_damping),
                            soft_pinch_damping.multiplier,
                        )
                }
                None => uv_damper,
            }
        })
        .into()
}

fn evaluate_local_ct_envelope_dual<T: FloatLike>(
    radius: &HyperDual<F<T>>,
    radius_star: &HyperDual<F<T>>,
    e_cm: &F<T>,
    settings: &LocalCounterTermSettings,
    soft_scale: Option<&F<T>>,
) -> HyperDual<F<T>> {
    let inverse_e_cm = new_constant(radius, &e_cm.inv());
    let uv_damper = evaluate_uv_damper_dual(radius, radius_star, e_cm, &settings.uv_localisation);
    match soft_scale {
        Some(soft_scale) => {
            let soft_pinch_damping = &settings.soft_pinch_damping;
            uv_damper
                * utils::pinch_dampening_function_dual(
                    &(soft_scale / e_cm),
                    &((radius.clone() - radius_star.clone()) * inverse_e_cm),
                    soft_pinch_damping_powers(soft_pinch_damping),
                    soft_pinch_damping.multiplier,
                )
        }
        None => uv_damper,
    }
}

fn evaluate_local_ct_envelopes_dual<T: FloatLike>(
    radius: &HyperDual<F<T>>,
    radius_star: &HyperDual<F<T>>,
    e_cm: &F<T>,
    settings: &LocalCounterTermSettings,
    soft_scale: Option<&F<T>>,
) -> (HyperDual<F<T>>, HyperDual<F<T>>) {
    let mirror_radius = -radius.clone();
    (
        evaluate_local_ct_envelope_dual(radius, radius_star, e_cm, settings, soft_scale),
        evaluate_local_ct_envelope_dual(&mirror_radius, radius_star, e_cm, settings, soft_scale),
    )
}

/// Evaluate the local CT envelope and its radial derivatives `[D(dx), D'(dx), ..., D^(k)(dx)]`
/// at `dx_+ = r - r_star` and `dx_- = -r - r_star`, holding `r_star` fixed.
///
/// Used for raised threshold poles (`order >= 2`) via the zero-Hadamard-finite-part
/// total-derivative kernel `K_p(dx) = (-1)^(p-1)/(p-1)! * d^(p-1)/d(dx)^(p-1) [D(dx) / dx]`.
pub(crate) fn evaluate_local_ct_envelope_jets<T: FloatLike>(
    radius: &F<T>,
    radius_star: &F<T>,
    e_cm: &F<T>,
    settings: &LocalCounterTermSettings,
    soft_scale: Option<&F<T>>,
    max_derivative_order: usize,
) -> (Vec<F<T>>, Vec<F<T>>) {
    if max_derivative_order == 0 {
        let (plus, minus) =
            evaluate_local_ct_envelopes(radius, radius_star, e_cm, settings, soft_scale);
        return (vec![plus], vec![minus]);
    }

    let shape = HyperDual::<F<T>>::new(simple_n_deriv_shape(max_derivative_order));
    let dual_radius_star = new_constant(&shape, radius_star);
    let eval_branch = |delta_r: F<T>| {
        let dual_radius = dual_radius_star.clone() + shape.variable(0, delta_r);
        let envelope = evaluate_local_ct_envelope_dual(
            &dual_radius,
            &dual_radius_star,
            e_cm,
            settings,
            soft_scale,
        );
        extract_t_derivatives(envelope)
    };
    let plus = eval_branch(radius - radius_star);
    let minus = eval_branch(-radius.clone() - radius_star);
    (plus, minus)
}

/// Plus- and minus-branch local-counterterm envelope derivative jets in the LU cut variable `t`.
pub(crate) type DualEnvelopeJetPair<T> = (Vec<HyperDual<F<T>>>, Vec<HyperDual<F<T>>>);

/// Evaluate `[D(dx(t)), D'(dx(t)), ..., D^(k)(dx(t))]` as 1D `HyperDual` jets in the LU cut
/// variable `t`, differentiating `D` with respect to `dx` at fixed `r_star(t)`.
pub(crate) fn evaluate_local_ct_envelope_jets_dual<T: FloatLike>(
    radius_t: &HyperDual<F<T>>,
    radius_star_t: &HyperDual<F<T>>,
    e_cm: &F<T>,
    settings: &LocalCounterTermSettings,
    soft_scale: Option<&F<T>>,
    max_derivative_order: usize,
) -> DualEnvelopeJetPair<T> {
    if max_derivative_order == 0 {
        let (plus, minus) =
            evaluate_local_ct_envelopes_dual(radius_t, radius_star_t, e_cm, settings, soft_scale);
        return (vec![plus], vec![minus]);
    }

    let lu_order = radius_t.values.len() - 1;
    let zero = radius_t.values[0].zero();
    let one = radius_t.values[0].one();
    let shape_2d = mixed_derivative_shape(&[lu_order, max_derivative_order]);
    let shape_t = simple_n_deriv_shape(lu_order);

    let mut rstar_2d = HyperDual::<F<T>>::new(shape_2d.clone());
    for (slot, orders) in rstar_2d.values.iter_mut().zip(&shape_2d) {
        *slot = if orders[1] == 0 {
            radius_star_t.values[orders[0]].clone()
        } else {
            zero.clone()
        };
    }

    let eval_branch = |delta_r_t: HyperDual<F<T>>| {
        let mut delta_r_2d = HyperDual::<F<T>>::new(shape_2d.clone());
        for (slot, orders) in delta_r_2d.values.iter_mut().zip(&shape_2d) {
            *slot = match (orders[0], orders[1]) {
                (it, 0) => delta_r_t.values[it].clone(),
                (0, 1) => one.clone(),
                _ => zero.clone(),
            };
        }
        let radius_2d = rstar_2d.clone() + delta_r_2d;
        let env_2d =
            evaluate_local_ct_envelope_dual(&radius_2d, &rstar_2d, e_cm, settings, soft_scale);

        let mut jets = Vec::with_capacity(max_derivative_order + 1);
        let mut ix_factorial = one.clone();
        for ix in 0..=max_derivative_order {
            if ix > 0 {
                ix_factorial = &ix_factorial * zero.from_usize(ix);
            }
            let mut jet_t = HyperDual::<F<T>>::new(shape_t.clone());
            for (orders, value) in shape_2d.iter().zip(&env_2d.values) {
                if orders[1] == ix {
                    jet_t.values[orders[0]] = value.clone() * &ix_factorial;
                }
            }
            jets.push(jet_t);
        }
        jets
    };

    let plus = eval_branch(radius_t.clone() - radius_star_t.clone());
    let minus = eval_branch(-radius_t.clone() - radius_star_t.clone());
    (plus, minus)
}

/// Symbolic parameter atom for the `derivative_order`-th radial derivative of the local CT
/// envelope on the left or right threshold (`+` or `-` mirror branch).
pub(crate) fn local_ct_envelope_atom(
    is_on_right: bool,
    is_minus: bool,
    derivative_order: usize,
) -> Atom {
    let symbol = match (is_on_right, is_minus) {
        (false, false) => GS.uv_damp_plus_left,
        (false, true) => GS.uv_damp_minus_left,
        (true, false) => GS.uv_damp_plus_right,
        (true, true) => GS.uv_damp_minus_right,
    };
    if derivative_order == 0 {
        Atom::var(symbol)
    } else {
        function!(symbol, Atom::num(derivative_order as i64))
    }
}

/// Symbolic zero-Hadamard-finite-part damped kernel for a pole of order `pole_order >= 1`:
/// `K_p(dx) = (-1)^(p-1)/(p-1)! * d^(p-1)/d(dx)^(p-1) [D(dx) / dx]`
/// `        = sum_{j=0}^{p-1} (-1)^j / j! * D^(j)(dx) / dx^(p - j)`.
pub(crate) fn local_pole_kernel_atom(delta_r: &Atom, dampers: &[Atom], pole_order: usize) -> Atom {
    debug_assert!(pole_order >= 1 && dampers.len() >= pole_order);
    let mut kernel = Atom::zero();
    let mut factorial: i64 = 1;
    for (deriv_order, damper) in dampers.iter().take(pole_order).enumerate() {
        if deriv_order > 0 {
            factorial *= deriv_order as i64;
        }
        let coeff = if deriv_order % 2 == 0 {
            Atom::num((1, factorial))
        } else {
            Atom::num((-1, factorial))
        };
        kernel += coeff * damper / delta_r.pow((pole_order - deriv_order) as i64);
    }
    kernel
}

/// `(p, 2q)`: the radial exponent is even by construction.
fn soft_pinch_damping_powers(settings: &SoftPinchDampingSettings) -> (u64, u64) {
    (settings.scale_power, 2 * settings.radial_power)
}

fn evaluate_integrated_ct_normalisation<T: FloatLike>(
    radius: &F<T>,
    radius_star: &F<T>,
    _e_cm: &F<T>,
    settings: &IntegratedCounterTermSettings,
) -> F<T> {
    match &settings.range {
        IntegratedCounterTermRange::Infinite {
            h_function_settings,
        } => {
            // The helper's inverse radial measure leaves dr, so this density must
            // integrate to one in r: dr / r_star = d(r / r_star).
            let h = utils::h(&(radius / radius_star), None, None, h_function_settings);
            h * (radius_star).inv()
        }
        IntegratedCounterTermRange::Compact {} => {
            todo!();
        }
    }
}

fn evaluate_integrated_ct_normalisation_dual<T: FloatLike>(
    radius: &HyperDual<F<T>>,
    radius_star: &HyperDual<F<T>>,
    _e_cm: &F<T>,
    settings: &IntegratedCounterTermSettings,
) -> HyperDual<F<T>> {
    match &settings.range {
        IntegratedCounterTermRange::Infinite {
            h_function_settings,
        } => {
            let h = utils::h_dual(
                &(radius.clone() / radius_star.clone()),
                None,
                None,
                h_function_settings,
            );
            h / radius_star.clone()
        }
        IntegratedCounterTermRange::Compact {} => {
            todo!();
        }
    }
}

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub(crate) struct RstarTDependenceEvaluator {
    dual_shape_for_esurface_evaluation: Vec<Vec<usize>>,
    implicit_function_theorem: Option<GenericEvaluator>,
}

impl RstarTDependenceEvaluator {
    pub(crate) fn supports_t_derivatives(&self) -> bool {
        self.implicit_function_theorem.is_some()
    }

    fn evaluate_alpha<T: FloatLike>(
        &mut self,
        input: RstarTDependenceInput<'_, T>,
        evaluation_metadata: &mut EvaluationMetaData,
    ) -> HyperDual<F<T>> {
        let RstarTDependenceInput {
            t_star,
            alpha,
            overlap_center,
            subspace,
            unrescaled_momentum_sample,
            representative_sample,
            masses,
            threshold_esurface,
            lmb,
            all_lmbs,
        } = input;
        debug!("t-star: {}", t_star);
        debug!("projection alpha: {}", alpha);

        let dual = HyperDual::new(self.dual_shape_for_esurface_evaluation.clone());
        let dual_alpha = dual.variable(0, alpha.clone());
        let dual_t = dual.variable(1, t_star.clone());

        let rescale_tstar = unrescaled_momentum_sample
            .loop_moms()
            .rescale_with_hyper_dual(&dual_t, None);

        let dualized_externals_three_momenta = unrescaled_momentum_sample
            .external_moms()
            .iter()
            .map(|fm: &FourMomentum<F<T>>| fm.spatial.map_ref(&|x| new_constant(&dual, x)))
            .collect();

        let mut lmb_transform = rescale_tstar.lmb_transform(
            lmb,
            subspace.get_lmb(all_lmbs),
            &dualized_externals_three_momenta,
        );

        // The derivative ray comes from raw generation data, while its base is
        // the actual transformed representative used by the projection solve.
        // Retain every derivative, aligning the base before differentiating eta.
        for (momentum, base) in lmb_transform
            .0
            .iter_mut()
            .zip(representative_sample.loop_moms().iter())
        {
            momentum.px.values[0] = base.px.clone();
            momentum.py.values[0] = base.py.clone();
            momentum.pz.values[0] = base.pz.clone();
        }

        let dualized_overlap_center = overlap_center
            .iter()
            .map(|momentum| momentum.map_ref(&|x| new_constant(&dual, x)))
            .collect::<crate::momentum::sample::LoopMomenta<_>>();

        let shifted_t_dependent_momenta = lmb_transform
            .iter()
            .zip(dualized_overlap_center.iter())
            .map(|(momentum, center)| momentum.clone() - center.clone())
            .collect::<crate::momentum::sample::LoopMomenta<_>>();

        let dualized_external_fourmomenta = dualized_externals_three_momenta
            .into_iter()
            .zip(unrescaled_momentum_sample.external_moms())
            .map(|(spatial, fm)| FourMomentum {
                spatial,
                temporal: Energy {
                    value: new_constant(&dual, &fm.temporal.value),
                },
            })
            .collect();

        // The same IFT backend differentiates the dimensionless root. Keep the
        // raw active displacement so null directions never enter a normalization.
        let rescale_rstar = shifted_t_dependent_momenta
            .rescale(&dual_alpha, subspace.as_subspace_simple())
            .iter()
            .zip(dualized_overlap_center.iter())
            .map(|(momentum, center)| momentum.clone() + center.clone())
            .collect::<crate::momentum::sample::LoopMomenta<_>>();

        let dual_esurface = threshold_esurface.compute_from_dual_momenta(
            subspace.get_lmb(all_lmbs),
            masses,
            &rescale_rstar,
            &dualized_external_fourmomenta,
        );

        debug!("Dual e-surface: {}", dual_esurface);

        // HyperDual stores Taylor coefficients, whereas the generated IFT
        // parameters are ordinary mixed partial derivatives.
        let params = dual_esurface.values[1..]
            .iter()
            .zip(dual_esurface.get_shape().into_iter().skip(1))
            .map(|(coefficient, orders)| {
                let derivative = orders
                    .iter()
                    .flat_map(|order| 2..=*order)
                    .fold(coefficient.clone(), |value, factor| {
                        value * coefficient.from_usize(factor)
                    });
                Complex::new_re(derivative)
            })
            .collect_vec();

        debug!("Parameters for implicit function theorem: {:#?}", params);

        let result = evaluate_evaluator(
            self.implicit_function_theorem
                .as_mut()
                .expect("alpha(t) evaluator requested without t-derivative support"),
            &params,
            evaluation_metadata,
        )
        .into_iter()
        .map(DualOrNot::unwrap_real)
        .collect_vec();

        debug!("Result from implicit function theorem: {:#?}", result);

        let mut dual_values = vec![alpha.clone()];
        let mut n_factorial = alpha.one();
        for (i, result) in result.into_iter().enumerate() {
            n_factorial *= alpha.from_usize(i + 1);
            dual_values.push(result.re / &n_factorial);
        }

        HyperDual::from_values(simple_n_deriv_shape(dual_values.len() - 1), dual_values)
    }
}

pub(crate) struct RstarTDependenceInput<'a, T: FloatLike> {
    pub t_star: &'a F<T>,
    pub alpha: &'a F<T>,
    pub overlap_center: &'a crate::momentum::sample::LoopMomenta<F<T>>,
    pub subspace: &'a SubspaceData,
    pub unrescaled_momentum_sample: &'a MomentumSample<T>,
    pub representative_sample: &'a MomentumSample<T>,
    pub masses: &'a EdgeVec<F<T>>,
    pub threshold_esurface: &'a Esurface,
    pub lmb: &'a LoopMomentumBasis,
    pub all_lmbs: &'a TiVec<LmbIndex, LoopMomentumBasis>,
}

// Use the chain rule to express derivatives of the projection root in terms of
// the mixed derivatives of eta(root(t), t). The neutral symbolic program names
// that scalar r_star; runtime supplies alpha and forms the physical radius later.
pub(crate) fn generate_rstar_t_dependence_evaluator(
    num_t_derivatives: usize,
) -> Result<RstarTDependenceEvaluator> {
    if num_t_derivatives == 0 {
        return Ok(RstarTDependenceEvaluator {
            dual_shape_for_esurface_evaluation: Vec::new(),
            implicit_function_theorem: None,
        });
    }

    let t = symbol!("t");

    let rstar = parse!("r_star(t)");
    let e_surface = function!(GS.eta, rstar.clone(), Atom::var(t));

    let mut rstar_derivatives = vec![];
    for i in 0..num_t_derivatives {
        if i == 0 {
            rstar_derivatives.push(rstar.derivative(t));
        } else {
            rstar_derivatives.push(rstar_derivatives.last().unwrap().derivative(t));
        }
    }

    let mut equations = vec![];
    for i in 0..num_t_derivatives {
        if i == 0 {
            equations.push(e_surface.derivative(t));
        } else {
            equations.push(equations.last().unwrap().derivative(t));
        }
    }

    let mut solutions = equations
        .iter()
        .zip(&rstar_derivatives)
        .map(|(eq, variable)| {
            let solutions = Atom::solve(std::slice::from_ref(eq))
                .wrt_with_exponent::<u8, _>(std::slice::from_ref(variable))
                .unwrap();
            let [solution] = solutions.iter().as_slice() else {
                panic!(
                    "expected one implicit-function solution, got {} branches",
                    solutions.len()
                );
            };
            assert!(
                solution.free_variables().is_empty(),
                "implicit-function solution is underdetermined"
            );
            let variable = PolyVariable::try_from(variable.clone()).unwrap();
            solution.get(&variable).cloned().unwrap()
        })
        .collect_vec();

    for i in 1..solutions.len() {
        for j in 0..i {
            solutions[i] = solutions[i]
                .replace(rstar_derivatives[j].clone())
                .with(solutions[j].clone());
        }
    }

    // dual shape is for e-surface derivatives, implict function theorem should NOT be dualized with this
    let mut dual_shape = vec![vec![0, 0]];
    let mut params = vec![];
    for i in 1..=num_t_derivatives {
        let mut eta_derivatives_at_this_order = vec![];

        let mut current_r_derivative_counter = 0;
        let mut current_t_derivative_counter = i;

        loop {
            dual_shape.push(vec![
                current_r_derivative_counter,
                current_t_derivative_counter,
            ]);
            let eta_derivative = function!(
                Symbol::DERIVATIVE,
                current_r_derivative_counter,
                current_t_derivative_counter,
                GS.eta,
                rstar.clone(),
                Atom::var(t)
            );

            eta_derivatives_at_this_order.push(eta_derivative);

            if current_t_derivative_counter == 0 {
                break;
            }
            current_r_derivative_counter += 1;
            current_t_derivative_counter -= 1;
        }

        params.extend(eta_derivatives_at_this_order);
    }

    let fn_map = FunctionMap::new();
    let fn_map_entries = vec![];
    let implict_function_theorem = GenericEvaluator::new_from_raw_params(
        solutions,
        &params,
        &fn_map,
        fn_map_entries,
        OptimizationSettings::default(),
        None,
        &EvaluatorSettings::default(),
    )?;

    Ok(RstarTDependenceEvaluator {
        dual_shape_for_esurface_evaluation: dual_shape,
        implicit_function_theorem: Some(implict_function_theorem),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        integrands::process::GenericEvaluatorFloat,
        processes::cross_section::CrossSectionGraph,
        settings::runtime::{HFunction, HFunctionSettings},
        utils::hyperdual_utils::new_from_values,
    };

    #[test]
    fn integrated_ct_profiles_preserve_the_radial_residue() {
        for (function, power) in [
            (HFunction::Exponential, None),
            (HFunction::PolyExponential, None),
            (HFunction::PolyExponential, Some(4)),
            (HFunction::PolyExponential, Some(16)),
            // This profile's p=0 normalization is a focused regression
            // check. Higher powers need log-space quadrature because their
            // integrable x -> 0 peak is too narrow for a uniform grid.
            (HFunction::PolyLeftRightExponential, None),
        ] {
            for sigma in [0.5, 2.0] {
                let settings = IntegratedCounterTermSettings {
                    range: IntegratedCounterTermRange::Infinite {
                        h_function_settings: HFunctionSettings {
                            function: function.clone(),
                            sigma,
                            power,
                            ..Default::default()
                        },
                    },
                };
                for radius_star in [0.3, 3.0] {
                    // The generated helper cancels r^(3L-1) from the measure.
                    // Gaussian profiles are negligible after 8 sigma. The
                    // left/right exponential has only exponential (rather than
                    // Gaussian) tails, so integrate it over a wider finite
                    // window before comparing its analytic normalization.
                    let tail_multiple = if function == HFunction::PolyLeftRightExponential {
                        64.0
                    } else {
                        8.0
                    };
                    let step = tail_multiple * sigma * radius_star / 2048.0;
                    let integral: f64 = (0..2048)
                        .map(|i| {
                            evaluate_integrated_ct_normalisation(
                                &F((i as f64 + 0.5) * step),
                                &F(radius_star),
                                &F(1.0),
                                &settings,
                            )
                            .0
                        })
                        .sum::<f64>()
                        * step;
                    let tolerance = if function == HFunction::PolyLeftRightExponential {
                        1.0e-8
                    } else {
                        2.0e-12
                    };
                    assert!(
                        (integral - 1.0).abs() < tolerance,
                        "{function:?}, power={power:?}, sigma={sigma}, r_star={radius_star}: {integral}"
                    );
                }
            }
        }
    }

    #[test]
    fn integrated_ct_profile_dual_matches_normalized_density_derivatives() {
        let sigma = 0.6_f64;
        let radius_star = 1.7_f64;
        let settings = IntegratedCounterTermSettings {
            range: IntegratedCounterTermRange::Infinite {
                h_function_settings: HFunctionSettings {
                    function: HFunction::Exponential,
                    sigma,
                    ..Default::default()
                },
            },
        };
        let shape = HyperDual::new(simple_n_deriv_shape(2));
        let dual_star = new_from_values(&shape, &[F(radius_star), F(1.0), F(0.0)]);
        for radius in [0.2_f64, 1.4, 4.0] {
            let dual_radius = new_from_values(&shape, &[F(radius), F(0.0), F(0.0)]);
            let actual = evaluate_integrated_ct_normalisation_dual(
                &dual_radius,
                &dual_star,
                &F(1.0),
                &settings,
            );
            // Analytic half-Gaussian density and its first two r_star derivatives.
            let x = radius / (sigma * radius_star);
            let density =
                2.0 * (-x * x).exp() / (std::f64::consts::PI.sqrt() * sigma * radius_star);
            let log_derivative = (2.0 * x * x - 1.0) / radius_star;
            let second_log_derivative = (1.0 - 6.0 * x * x) / radius_star.powi(2);
            let expected = [
                density,
                density * log_derivative,
                density * (log_derivative.powi(2) + second_log_derivative) / 2.0,
            ];
            for (actual, expected) in actual.values.iter().zip(expected) {
                assert!((actual.0 - expected).abs() < 2.0e-13 * expected.abs().max(1.0));
            }
        }
    }

    #[test]
    fn soft_pinch_damped_envelopes_keep_the_pole_and_a_zero_principal_value() {
        let settings = LocalCounterTermSettings {
            soft_pinch_damping: SoftPinchDampingSettings {
                enabled: true,
                ..Default::default()
            },
            ..Default::default()
        };
        let e_cm = F(400.0_f64);
        let radius_star = F(60.0_f64);
        // The helper pairs `r` with its mirror `-r`; together they cover the signed radial line.
        let full_line = |x: f64, soft_scale: f64| {
            let (plus, minus) = evaluate_local_ct_envelopes(
                &F(x.abs()),
                &radius_star,
                &e_cm,
                &settings,
                Some(&F(soft_scale)),
            );
            if x >= 0.0 { plus.0 } else { minus.0 }
        };
        let uv_damper =
            |x: f64| evaluate_uv_damper(&F(x), &radius_star, &e_cm, &settings.uv_localisation).0;

        for soft_scale in [40.0, 1.0e-2] {
            // The damper is one at the pole, so the full residue is still subtracted there.
            assert_eq!(full_line(radius_star.0, soft_scale), 1.0);
            // Evenness about `r_star` on the full line, including displacements that cross onto
            // the mirror branch, is the zero principal-value invariant of the local counterterm.
            for delta in [1.0e-3, 0.5, 30.0, 90.0, 250.0] {
                let above = full_line(radius_star.0 + delta, soft_scale);
                let below = full_line(radius_star.0 - delta, soft_scale);
                assert!((above - below).abs() <= 1.0e-12 * above.abs());
                assert!(above <= uv_damper(radius_star.0 + delta));
            }
        }

        // Along a soft ray `a ~ lambda`, `delta_r ~ lambda`, the default `a^4 / (a^4 + delta_r^2)`
        // vanishes like `lambda^2`, turning a `lambda^-3` counterterm remainder into `lambda^-1`.
        let along_soft_ray = |lambda: f64| {
            full_line(radius_star.0 + 0.3 * lambda * e_cm.0, 0.5 * lambda * e_cm.0)
                / uv_damper(radius_star.0 + 0.3 * lambda * e_cm.0)
        };
        for lambda in [1.0e-2, 1.0e-3] {
            let ratio = along_soft_ray(lambda) / along_soft_ray(0.1 * lambda);
            assert!((ratio - 100.0).abs() < 1.0, "soft-ray ratio {ratio}");
        }
        assert_eq!(
            evaluate_local_ct_envelopes(&F(70.0), &radius_star, &e_cm, &settings, None),
            (F(uv_damper(70.0)), F(uv_damper(-70.0)))
        );
    }

    #[test]
    fn soft_pinch_damped_dual_envelopes_match_their_scalar_values_and_slopes() {
        let settings = LocalCounterTermSettings {
            soft_pinch_damping: SoftPinchDampingSettings {
                enabled: true,
                ..Default::default()
            },
            ..Default::default()
        };
        let e_cm = F(400.0_f64);
        let radius_star = F(60.0_f64);
        let soft_scale = F(25.0_f64);
        let shape = HyperDual::new(simple_n_deriv_shape(1));
        let dual_star = new_from_values(&shape, &[radius_star, F(0.0)]);
        let scalar = |radius: f64| {
            evaluate_local_ct_envelopes(
                &F(radius),
                &radius_star,
                &e_cm,
                &settings,
                Some(&soft_scale),
            )
        };
        for radius in [60.0, 61.5, 75.0] {
            let dual_radius = new_from_values(&shape, &[F(radius), F(1.0)]);
            let (plus, minus) = evaluate_local_ct_envelopes_dual(
                &dual_radius,
                &dual_star,
                &e_cm,
                &settings,
                Some(&soft_scale),
            );
            let (scalar_plus, scalar_minus) = scalar(radius);
            assert!((plus.values[0].0 - scalar_plus.0).abs() <= 1.0e-15);
            assert!((minus.values[0].0 - scalar_minus.0).abs() <= 1.0e-15);
            let step = 1.0e-6;
            let slope = (scalar(radius + step).0.0 - scalar(radius - step).0.0) / (2.0 * step);
            assert!(
                (plus.values[1].0 - slope).abs() <= 1.0e-7,
                "{radius}: {slope}"
            );
        }
    }

    #[test]
    fn uv_smooth_sliver_preserves_pole_symmetry_and_hard_mode() {
        for dynamic_width in [false, true] {
            let settings = UVLocalisationSettings {
                smooth_sliver: true,
                sliver_width: 0.5,
                dynamic_width,
                ..Default::default()
            };
            let radius_star = F(2.0_f64);
            let e_cm = F(4.0_f64);
            let half_width = if dynamic_width { 1.0 } else { 2.0 };
            assert_eq!(
                evaluate_uv_damper(&radius_star, &radius_star, &e_cm, &settings),
                F(1.0)
            );
            for fraction in [0.25, 0.75] {
                let delta = F(fraction * half_width);
                assert_eq!(
                    evaluate_uv_damper(&(radius_star + delta), &radius_star, &e_cm, &settings),
                    evaluate_uv_damper(&(radius_star - delta), &radius_star, &e_cm, &settings)
                );
            }
            let hard = UVLocalisationSettings {
                smooth_sliver: false,
                ..settings.clone()
            };
            for sign in [-1.0, 1.0] {
                let edge = F(radius_star.0 + sign * half_width);
                assert_eq!(
                    evaluate_uv_damper(&edge, &radius_star, &e_cm, &settings),
                    F(0.0)
                );
                // The existing hard sliver includes its endpoints.
                assert_eq!(
                    evaluate_uv_damper(&edge, &radius_star, &e_cm, &hard),
                    F((-0.25_f64).exp())
                );
            }
            let forced = UVLocalisationSettings {
                force_uv_dampers_to_one: true,
                ..settings
            };
            assert_eq!(
                evaluate_uv_damper(&F(100.0), &radius_star, &e_cm, &forced),
                F(1.0)
            );
        }
    }

    #[test]
    fn uv_smooth_sliver_dual_matches_derivatives_and_flat_boundary() {
        let shape = HyperDual::new(simple_n_deriv_shape(2));
        let radius_star = new_from_values(&shape, &[F(2.0_f64), F(0.7), F(0.0)]);
        for dynamic_width in [false, true] {
            let settings = UVLocalisationSettings {
                smooth_sliver: true,
                sliver_width: 0.5,
                dynamic_width,
                ..Default::default()
            };
            let scale = if dynamic_width { 2.0 } else { 4.0 };
            let scale_derivative = if dynamic_width { 0.7 } else { 0.0 };
            for u in [-0.4_f64, 0.0, 0.125] {
                let radius = new_from_values(&shape, &[F(2.0 + u * scale), F(0.3), F(0.0)]);
                let actual = evaluate_uv_damper_dual(&radius, &radius_star, &F(4.0), &settings);
                // Differentiate the dimensionless even profile, including S(t).
                let gap = 0.25 - u * u;
                let value = (-u * u - u * u / gap).exp();
                let log_first = -2.0 * u - 0.5 * u / gap.powi(2);
                let log_second = -2.0 - 0.5 / gap.powi(2) - 2.0 * u * u / gap.powi(3);
                let u_first = (-0.4 - u * scale_derivative) / scale;
                let u_second = -2.0 * scale_derivative * u_first / scale;
                let expected = [
                    value,
                    value * log_first * u_first,
                    value
                        * ((log_first.powi(2) + log_second) * u_first.powi(2)
                            + log_first * u_second)
                        / 2.0,
                ];
                let scalar = evaluate_uv_damper(
                    &radius.values[0],
                    &radius_star.values[0],
                    &F(4.0),
                    &settings,
                );
                assert!((actual.values[0].0 - scalar.0).abs() < 2.0e-14);
                for (actual, expected) in actual.values.iter().zip(expected) {
                    assert!((actual.0 - expected).abs() < 2.0e-13 * expected.abs().max(1.0));
                }
            }
            for u in [-0.6_f64, -0.5, -0.4995, 0.4995, 0.5, 0.6] {
                let radius = new_from_values(&shape, &[F(2.0 + u * scale), F(0.3), F(0.0)]);
                let actual = evaluate_uv_damper_dual(&radius, &radius_star, &F(4.0), &settings);
                for coefficient in actual.values {
                    assert!(coefficient.0.abs() < 1.0e-190);
                    if u.abs() >= 0.5 {
                        assert_eq!(coefficient, F(0.0));
                    }
                }
            }
            let forced = UVLocalisationSettings {
                force_uv_dampers_to_one: true,
                ..settings
            };
            let radius = new_from_values(&shape, &[F(100.0), F(0.3), F(0.0)]);
            assert_eq!(
                evaluate_uv_damper_dual(&radius, &radius_star, &F(4.0), &forced).values,
                vec![F(1.0), F(0.0), F(0.0)]
            );
        }
    }

    #[test]
    fn uv_smooth_sliver_helper_preserves_signed_radial_principal_value() {
        crate::initialisation::test_initialise().unwrap();
        let settings = UVLocalisationSettings {
            smooth_sliver: true,
            sliver_width: 1.5,
            ..Default::default()
        };
        for loop_count in [1, 2] {
            let (pieces, _) =
                CrossSectionGraph::single_th_prefactor_helper_atoms(1, loop_count, false, false);
            let mut helper = GenericEvaluator::new_from_raw_params(
                [pieces.local],
                &CrossSectionGraph::single_th_prefactor_helper_params(1, false),
                &FunctionMap::new(),
                vec![],
                OptimizationSettings::default(),
                None,
                &EvaluatorSettings::default(),
            )
            .unwrap()
            .into_eager_only();
            for radius_star in [0.5, 2.0] {
                // Equal midpoint bins pair around the pole. W > r_star in the
                // first case requires the helper's negative-radius mirror term.
                let step = 1.0 / 2048.0;
                let steps = ((radius_star + settings.sliver_width) / step) as usize;
                let mut integral = 0.0;
                for i in 0..steps {
                    let radius = F((i as f64 + 0.5) * step);
                    let plus = evaluate_uv_damper(&radius, &F(radius_star), &F(1.0), &settings);
                    let minus = evaluate_uv_damper(&(-radius), &F(radius_star), &F(1.0), &settings);
                    let params = [F(1.0), F(1.0), radius, F(radius_star), plus, minus, F(0.0)]
                        .map(Complex::new_re);
                    let value = f64::get_evaluator_single(&mut helper)(&params);
                    integral += value.re.0 * radius.0.powi(3 * loop_count as i32 - 1) * step;
                }
                assert!(
                    integral.abs() < 1.0e-10,
                    "{loop_count} loops, r_star={radius_star}: PV={integral}"
                );
            }
        }
    }

    #[test]
    fn raised_pole_damped_local_helpers_vanish_outside_sliver_and_have_zero_hadamard_integral() {
        crate::initialisation::test_initialise().unwrap();
        let settings = LocalCounterTermSettings {
            uv_localisation: UVLocalisationSettings {
                smooth_sliver: true,
                sliver_width: 1.5,
                gaussian_width: 0.8,
                dynamic_width: false,
                force_uv_dampers_to_one: false,
            },
            soft_pinch_damping: SoftPinchDampingSettings {
                enabled: true,
                scale_power: 2,
                radial_power: 2,
                multiplier: 1.0,
            },
        };
        let zero_sliver_settings = LocalCounterTermSettings {
            uv_localisation: UVLocalisationSettings {
                sliver_width: 0.0,
                ..settings.uv_localisation.clone()
            },
            ..settings.clone()
        };

        for order in [2_u8, 3] {
            let (pieces, _) =
                CrossSectionGraph::single_th_prefactor_helper_atoms(order, 1, false, false);
            let mut helper = GenericEvaluator::new_from_raw_params(
                [pieces.local],
                &CrossSectionGraph::single_th_prefactor_helper_params(order, false),
                &FunctionMap::new(),
                vec![],
                OptimizationSettings::default(),
                None,
                &EvaluatorSettings::default(),
            )
            .unwrap()
            .into_eager_only();

            let make_params =
                |radius: F<f64>, radius_star: F<f64>, plus_jet: &[F<f64>], minus_jet: &[F<f64>]| {
                    // Pure pole f(r*) = 1, f'(r*) = ... = 0; eta(r) = r - r* => eta'(r*) = 1, higher = 0.
                    let mut params = Vec::new();
                    params.push(Complex::new_re(F(1.0)));
                    for _ in 1..order {
                        params.push(Complex::new_re(F(0.0)));
                    }
                    params.push(Complex::new_re(F(1.0)));
                    for _ in 1..order {
                        params.push(Complex::new_re(F(0.0)));
                    }
                    params.push(Complex::new_re(radius));
                    params.push(Complex::new_re(radius_star));
                    for value in plus_jet {
                        params.push(Complex::new_re(*value));
                    }
                    for value in minus_jet {
                        params.push(Complex::new_re(*value));
                    }
                    params.push(Complex::new_re(F(0.0)));
                    params
                };

            // Outside sliver (including sliver_width = 0.0), raised local CT must vanish identically.
            let (zero_plus, zero_minus) = evaluate_local_ct_envelope_jets(
                &F(1.3_f64),
                &F(1.0_f64),
                &F(1.0_f64),
                &zero_sliver_settings,
                Some(&F(0.5_f64)),
                (order - 1) as usize,
            );
            let zero_val = f64::get_evaluator_single(&mut helper)(&make_params(
                F(1.3),
                F(1.0),
                &zero_plus,
                &zero_minus,
            ));
            assert_eq!(zero_val.re.0, 0.0, "order {order} with sliver_width=0");

            // Check Hadamard finite part of r^(3L-1) * K_order(r-r*) + K_order(-r-r*) = 0
            // by integrating on |r - r*| > eps and subtracting the singular boundary piece
            // (2/eps for order=2; 0 for odd order=3).
            let radius_star = 0.7_f64;
            let eps = 0.1_f64;
            let soft_scale = F(0.4_f64);
            let r_max = radius_star + settings.uv_localisation.sliver_width;
            // Composite Simpson's rule (4th-order) resolves the 1/eps^2 and 1/eps^3 tails to ~1e-11.
            let integrate_interval = |a: f64, b: f64, helper: &mut GenericEvaluator| {
                let n = 4096_usize;
                let h = (b - a) / n as f64;
                let mut eval_at = |x: f64| {
                    let r = F(x);
                    let (plus, minus) = evaluate_local_ct_envelope_jets(
                        &r,
                        &F(radius_star),
                        &F(1.0),
                        &settings,
                        Some(&soft_scale),
                        (order - 1) as usize,
                    );
                    let val = f64::get_evaluator_single(helper)(&make_params(
                        r,
                        F(radius_star),
                        &plus,
                        &minus,
                    ));
                    val.re.0 * r.0.powi(2)
                };
                let mut sum = eval_at(a) + eval_at(b);
                for i in 1..n {
                    let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
                    sum += weight * eval_at(a + i as f64 * h);
                }
                sum * (h / 3.0)
            };
            let raw_integral = integrate_interval(1.0e-12, radius_star - 2.0 * eps, &mut helper)
                + integrate_interval(radius_star - 2.0 * eps, radius_star - eps, &mut helper)
                + integrate_interval(radius_star + eps, radius_star + 2.0 * eps, &mut helper)
                + integrate_interval(radius_star + 2.0 * eps, r_max, &mut helper);
            // For order 2: int_{0..inf \ [r*-eps, r*+eps]} [K_2(r-r*) + K_2(-r-r*)] dr
            //   = 2 D(eps)/eps - int_{r*-eps}^{r*+eps} K_2(-r-r*) dr
            //   = 2 D(eps)/eps - [D(2r*-eps)/(2r*-eps) - D(2r*+eps)/(2r*+eps)].
            // For order 3: K_3 is odd, so int_{0..inf \ [r*-eps, r*+eps]} = -int_{r*-eps}^{r*+eps} K_3(-r-r*) dr
            //   = (1/2)[K_2_antideriv] = -[ (D(x)/x^2 - D'(x)/x)/2 ]_{x=-(2r*+eps)}^{-(2r*-eps)}.
            let expected_cut_value = if order == 2 {
                let (d_eps, _) = evaluate_local_ct_envelope_jets(
                    &F(radius_star + eps),
                    &F(radius_star),
                    &F(1.0),
                    &settings,
                    Some(&soft_scale),
                    0,
                );
                let (d_m_lo, _) = evaluate_local_ct_envelope_jets(
                    &F(radius_star + (2.0 * radius_star - eps)),
                    &F(radius_star),
                    &F(1.0),
                    &settings,
                    Some(&soft_scale),
                    0,
                );
                let (d_m_hi, _) = evaluate_local_ct_envelope_jets(
                    &F(radius_star + (2.0 * radius_star + eps)),
                    &F(radius_star),
                    &F(1.0),
                    &settings,
                    Some(&soft_scale),
                    0,
                );
                let mirror_gap = d_m_lo[0].0 / (2.0 * radius_star - eps)
                    - d_m_hi[0].0 / (2.0 * radius_star + eps);
                2.0 * d_eps[0].0 / eps - mirror_gap
            } else {
                // K_3(x) = (1/2) d/dx [ -K_2(x) ] = (1/2) d/dx [ D'(x)/x - D(x)/x^2 ],
                // so int_{a}^{b} K_3(-r-r*) dr = int_{-(b+r*)}^{-(a+r*)} K_3(x) dx.
                let k2_even = |x: f64| {
                    let (j, _) = evaluate_local_ct_envelope_jets(
                        &F(radius_star + x),
                        &F(radius_star),
                        &F(1.0),
                        &settings,
                        Some(&soft_scale),
                        1,
                    );
                    j[0].0 / (x * x) - j[1].0 / x
                };
                let x_lo = 2.0 * radius_star - eps;
                let x_hi = 2.0 * radius_star + eps;
                // K_2(-x) = K_2(x), and -K_2(x)/2 evaluated from -x_hi to -x_lo:
                0.5 * (k2_even(x_lo) - k2_even(x_hi))
            };
            assert!(
                (raw_integral - expected_cut_value).abs() < 1.0e-8,
                "order {order}: raw={raw_integral}, expected={expected_cut_value}"
            );
        }
    }

    #[test]
    fn local_ct_envelope_jets_dual_matches_finite_differences_in_r_and_t() {
        let settings = LocalCounterTermSettings {
            uv_localisation: UVLocalisationSettings {
                smooth_sliver: true,
                sliver_width: 1.5,
                gaussian_width: 0.7,
                dynamic_width: true,
                force_uv_dampers_to_one: false,
            },
            soft_pinch_damping: SoftPinchDampingSettings {
                enabled: true,
                scale_power: 2,
                radial_power: 1,
                multiplier: 1.3,
            },
        };
        let e_cm = F(1.2_f64);
        let soft_scale = F(0.35_f64);
        let r0 = 1.15_f64;
        let dr_dt = 0.4_f64;
        let rs0 = 0.85_f64;
        let drs_dt = -0.25_f64;

        let shape_t = HyperDual::<F<f64>>::new(simple_n_deriv_shape(1));
        let r_t = new_from_values(&shape_t, &[F(r0), F(dr_dt)]);
        let rs_t = new_from_values(&shape_t, &[F(rs0), F(drs_dt)]);
        let (plus_jets, minus_jets) = evaluate_local_ct_envelope_jets_dual(
            &r_t,
            &rs_t,
            &e_cm,
            &settings,
            Some(&soft_scale),
            2,
        );

        let dt = 1.0e-6_f64;
        let (plus_hi, minus_hi) = evaluate_local_ct_envelope_jets(
            &F(r0 + dr_dt * dt),
            &F(rs0 + drs_dt * dt),
            &e_cm,
            &settings,
            Some(&soft_scale),
            2,
        );
        let (plus_lo, minus_lo) = evaluate_local_ct_envelope_jets(
            &F(r0 - dr_dt * dt),
            &F(rs0 - drs_dt * dt),
            &e_cm,
            &settings,
            Some(&soft_scale),
            2,
        );
        let (plus_mid, minus_mid) = evaluate_local_ct_envelope_jets(
            &F(r0),
            &F(rs0),
            &e_cm,
            &settings,
            Some(&soft_scale),
            2,
        );
        for order in 0..=2 {
            assert!(
                (plus_jets[order].values[0].0 - plus_mid[order].0).abs() < 1.0e-12,
                "plus order {order} value mismatch"
            );
            assert!(
                (minus_jets[order].values[0].0 - minus_mid[order].0).abs() < 1.0e-12,
                "minus order {order} value mismatch"
            );
            let fd_plus = (plus_hi[order].0 - plus_lo[order].0) / (2.0 * dt);
            let fd_minus = (minus_hi[order].0 - minus_lo[order].0) / (2.0 * dt);
            assert!(
                (plus_jets[order].values[1].0 - fd_plus).abs() < 1.0e-6,
                "plus order {order} d/dt mismatch: {} vs {}",
                plus_jets[order].values[1].0,
                fd_plus
            );
            assert!(
                (minus_jets[order].values[1].0 - fd_minus).abs() < 1.0e-6,
                "minus order {order} d/dt mismatch: {} vs {}",
                minus_jets[order].values[1].0,
                fd_minus
            );
        }
    }

    #[test]
    fn uv_damper_can_be_forced_to_one() {
        let settings = UVLocalisationSettings {
            force_uv_dampers_to_one: true,
            ..Default::default()
        };

        assert_eq!(
            evaluate_uv_damper(&F(100.0_f64), &F(1.0_f64), &F(1.0_f64), &settings),
            F(1.0_f64)
        );
    }

    #[test]
    fn uv_damper_dual_can_be_forced_to_constant_one() {
        let settings = UVLocalisationSettings {
            force_uv_dampers_to_one: true,
            ..Default::default()
        };
        let shape = HyperDual::new(simple_n_deriv_shape(1));
        let radius = new_from_values(&shape, &[F(100.0_f64), F(5.0_f64)]);
        let radius_star = new_from_values(&shape, &[F(1.0_f64), F(3.0_f64)]);

        let damper = evaluate_uv_damper_dual(&radius, &radius_star, &F(1.0_f64), &settings);

        assert_eq!(damper.values, vec![F(1.0_f64), F(0.0_f64)]);
    }

    #[test]
    fn test_rstar_t_dependence_evaluator() {
        generate_rstar_t_dependence_evaluator(3).unwrap();
    }

    #[test]
    fn test_rstar_t_dependence_evaluator_zero_derivatives() {
        let evaluator = generate_rstar_t_dependence_evaluator(0).unwrap();
        assert!(!evaluator.supports_t_derivatives());
    }
}
