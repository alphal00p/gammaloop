use crate::cff::Esurface;
use bincode_trait_derive::{Decode, Encode};
use eyre::Result;
use itertools::Itertools;
use linnet::half_edge::involution::EdgeVec;
use spenso::algebra::algebraic_traits::IsZero;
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
        IntegratedCounterTermRange, IntegratedCounterTermSettings, UVLocalisationSettings,
    },
    utils::{
        self, F, FloatLike, GS,
        hyperdual_utils::{DualOrNot, new_constant, simple_n_deriv_shape},
    },
};

pub mod amplitude_counterterm;
pub mod lu_counterterm;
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

/// The base damper `b̃` of the raised threshold poles and its slope `s̃ = Δ·∂_Δ b̃`, see
/// [`evaluate_raised_pole_damper`].
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct RaisedPoleDamper<N> {
    pub(crate) damp: N,
    pub(crate) slope: N,
}

impl<N> RaisedPoleDamper<N> {
    /// Applies `f` to the damper and to its slope.
    pub(crate) fn map<M>(self, f: impl Fn(N) -> M) -> RaisedPoleDamper<M> {
        RaisedPoleDamper {
            damp: f(self.damp),
            slope: f(self.slope),
        }
    }
}

/// The number of terms after which the series of [`exp_neg_quotient_series`] has converged at
/// the precision of `reference`, for every argument below one half.
///
/// The `n`-th term is then below `2^-n / n!`. Eight further terms keep the dual derivative
/// components, whose series start up to eight terms later, at the same precision.
fn exp_neg_quotient_series_terms<T: FloatLike>(reference: &F<T>) -> usize {
    let epsilon = reference.epsilon();
    let mut bound = reference.one();
    let mut terms = 0;
    while bound >= epsilon {
        terms += 1;
        bound /= reference.from_usize(2 * terms);
    }
    terms + 8
}

/// `(1 - exp(-x)) / x = Σ_{n≥1} (-x)^(n-1)/n!` for `0 ≤ x < 1/2`, without the cancellation of
/// `1 - exp(-x)` at small `x`.
fn exp_neg_quotient_series<T: FloatLike>(x: &F<T>) -> F<T> {
    let mut term = x.one();
    let mut sum = x.one();
    for n in 2..=exp_neg_quotient_series_terms(x) {
        term = -(term * x) / x.from_usize(n);
        sum += &term;
    }
    sum
}

/// [`exp_neg_quotient_series`] of a dual number whose value lies in `[0, 1/2)`.
fn exp_neg_quotient_series_dual<T: FloatLike>(x: &HyperDual<F<T>>) -> HyperDual<F<T>> {
    let one = new_constant(x, &x.values[0].one());
    let mut term = one.clone();
    let mut sum = one;
    for n in 2..=exp_neg_quotient_series_terms(&x.values[0]) {
        term = -(term * x.clone()) / new_constant(x, &x.values[0].from_usize(n));
        sum += term.clone();
    }
    sum
}

/// `1 - exp(-x)` for `x ≥ 0`.
fn one_minus_exp_neg<T: FloatLike>(x: &F<T>) -> F<T> {
    if *x < x.one() / x.from_usize(2) {
        x * exp_neg_quotient_series(x)
    } else {
        x.one() - (-x).exp()
    }
}

/// `1 - exp(-x)` of a dual number with a non-negative value.
fn one_minus_exp_neg_dual<T: FloatLike>(x: &HyperDual<F<T>>) -> HyperDual<F<T>> {
    let value = &x.values[0];
    if *value < value.one() / value.from_usize(2) {
        x.clone() * exp_neg_quotient_series_dual(x)
    } else {
        new_constant(x, &value.one()) - (-x.clone()).exp()
    }
}

/// The dimensionless edge ratio `R = W/σ` of a UV sliver of width `W` around a Gaussian of width
/// `σ`, which share their normalizing scale.
///
/// # Panics
///
/// Panics unless both widths are positive and finite and `R²` is finite, as
/// [`UVLocalisationSettings::validate`] requires of runtime settings.
fn uv_sliver_edge_ratio<T: FloatLike>(reference: &F<T>, settings: &UVLocalisationSettings) -> F<T> {
    if let Err(error) = settings.validate() {
        panic!("{error}");
    }
    reference.one() * F::from_f64(settings.sliver_width) / F::from_f64(settings.gaussian_width)
}

/// The base damper `b̃` of the raised threshold poles at `Δ = radius - radius_star`, and its slope
/// `s̃ = Δ·∂_Δ b̃` with `radius_star`, and so both widths, held fixed.
///
/// Inside the sliver `|Δ| < W` it renormalizes the simple-pole damper `b` of
/// [`evaluate_uv_damper`] to vanish at the sliver edge, `b̃ = (b - b(W⁻)) / (1 - b(W⁻))`, so
/// `s̃ = Δ·∂_Δ b / (1 - b(W⁻))`. [`raised_threshold_damper_atom`] needs `b̃ = 1 + O(Δ²)` at the
/// pole and a continuous `b̃(±W) = 0`: a profile that jumps from `P(W⁻)` to zero at the edge adds
/// `-2 P(W⁻) / ((k-1) W^(k-1))` to the Hadamard finite part of an even raised pole `1/Δ^k`.
///
/// A smooth sliver has `b(W⁻) = 0` and keeps `b̃ = b`. A hard sliver has `b(W⁻) = exp(-R²)` with
/// `R = W/σ`, and with `u = Δ/W` and `E(x) = 1 - exp(-x)`,
/// `b̃ = exp(-u²R²) E((1-u²)R²) / E(R²)` and `s̃ = -2u²R² exp(-u²R²) / E(R²)`. Both stay finite as
/// `R → 0`, where they tend to `1 - u²` and `-2u²`. Working in `u` and `R` keeps every
/// intermediate dimensionless.
fn evaluate_raised_pole_damper<T: FloatLike>(
    radius: &F<T>,
    radius_star: &F<T>,
    e_cm: &F<T>,
    settings: &UVLocalisationSettings,
) -> RaisedPoleDamper<F<T>> {
    let zero = || RaisedPoleDamper {
        damp: radius.zero(),
        slope: radius.zero(),
    };
    if settings.force_uv_dampers_to_one {
        return RaisedPoleDamper {
            damp: radius.one(),
            slope: radius.zero(),
        };
    }

    let normalizing_scale = if settings.dynamic_width {
        radius_star
    } else {
        e_cm
    };
    let sliver_width = F::from_f64(settings.sliver_width) * normalizing_scale;
    let u = (radius - radius_star) / sliver_width;
    // 1 - u², without cancellation at the sliver edge.
    let gap = (radius.one() - &u) * (radius.one() + &u);
    if gap <= radius.zero() {
        return zero();
    }
    let ratio = uv_sliver_edge_ratio(radius, settings);
    // Every intermediate is dimensionless: u, R and the finite R² of validated settings.
    let edge = ratio.square();
    let two = radius.from_usize(2);
    let gaussian = (&u * ratio).square();
    let u_sq = u.square();

    if settings.smooth_sliver {
        let sliver = &u_sq / &gap;
        let damp = (-(&gaussian + &sliver)).exp();
        if damp.is_zero() {
            // The logarithmic slope may overflow where the damper underflows.
            return zero();
        }
        let slope = -(&damp * two) * (gaussian + sliver / gap);
        return RaisedPoleDamper { damp, slope };
    }

    let gaussian_damp = (-&gaussian).exp();
    if gaussian_damp.is_zero() {
        return zero();
    }
    if edge < radius.one() / &two {
        let quotient = exp_neg_quotient_series(&edge);
        RaisedPoleDamper {
            damp: &gaussian_damp * &gap * exp_neg_quotient_series(&(&gap * &edge)) / &quotient,
            slope: -(gaussian_damp * two * u_sq) / quotient,
        }
    } else {
        let normalization = one_minus_exp_neg(&edge);
        RaisedPoleDamper {
            damp: &gaussian_damp * one_minus_exp_neg(&(gap * edge)) / &normalization,
            slope: -(gaussian_damp * two * gaussian) / normalization,
        }
    }
}

/// [`evaluate_raised_pole_damper`] of dual radii, whose components carry their derivatives.
fn evaluate_raised_pole_damper_dual<T: FloatLike>(
    radius: &HyperDual<F<T>>,
    radius_star: &HyperDual<F<T>>,
    e_cm: &F<T>,
    settings: &UVLocalisationSettings,
) -> RaisedPoleDamper<HyperDual<F<T>>> {
    let reference = &radius.values[0];
    let constant = |value: &F<T>| new_constant(radius, value);
    let zero = || RaisedPoleDamper {
        damp: constant(&reference.zero()),
        slope: constant(&reference.zero()),
    };
    if settings.force_uv_dampers_to_one {
        return RaisedPoleDamper {
            damp: constant(&reference.one()),
            slope: constant(&reference.zero()),
        };
    }

    let normalizing_scale = if settings.dynamic_width {
        radius_star.clone()
    } else {
        constant(e_cm)
    };
    let sliver_width = constant(&F::from_f64(settings.sliver_width)) * normalizing_scale;
    let u = (radius.clone() - radius_star.clone()) / sliver_width;
    let one = constant(&reference.one());
    let gap = (one.clone() - u.clone()) * (one + u.clone());
    if gap.values[0] <= reference.zero() {
        return zero();
    }
    let ratio = uv_sliver_edge_ratio(reference, settings);
    let edge = ratio.square();
    let two = constant(&reference.from_usize(2));
    let scaled = u.clone() * constant(&ratio);
    let gaussian = scaled.clone() * scaled;
    let u_sq = u.clone() * u;

    if settings.smooth_sliver {
        let sliver = u_sq / gap.clone();
        let damp = (-(gaussian.clone() + sliver.clone())).exp();
        if damp.values[0].is_zero() {
            return zero();
        }
        let slope = -(damp.clone() * two) * (gaussian + sliver / gap);
        return RaisedPoleDamper { damp, slope };
    }

    let gaussian_damp = (-gaussian.clone()).exp();
    if gaussian_damp.values[0].is_zero() {
        return zero();
    }
    if edge < reference.one() / reference.from_usize(2) {
        let quotient = constant(&exp_neg_quotient_series(&edge));
        RaisedPoleDamper {
            damp: gaussian_damp.clone()
                * gap.clone()
                * exp_neg_quotient_series_dual(&(gap * constant(&edge)))
                / quotient.clone(),
            slope: -(gaussian_damp * two * u_sq) / quotient,
        }
    } else {
        let normalization = constant(&one_minus_exp_neg(&edge));
        RaisedPoleDamper {
            damp: gaussian_damp.clone() * one_minus_exp_neg_dual(&(gap * constant(&edge)))
                / normalization.clone(),
            slope: -(gaussian_damp * two * gaussian) / normalization,
        }
    }
}

/// The localizing damper `D_k` of a raised threshold pole `1/Δ^k`, `k ≥ 2`, from the even base
/// damper `b̃(Δ)` of [`evaluate_raised_pole_damper`] and its slope `s̃ = Δ·∂_Δ b̃`.
///
/// With `m = ⌈(k-1)/2⌉` and `P = 1 - (1-b̃)^m = 1 + O(Δ^(2m))`, the damper
/// `D_k = P - Δ·P'/(k-1) = 1 - (1-b̃)^m - m (1-b̃)^(m-1) s̃/(k-1)` turns the pole into the exact
/// derivative `D_k/Δ^k = -d/dΔ [P / ((k-1) Δ^(k-1))]`:
/// - `D_k = 1 + O(Δ^k)` keeps every Laurent coefficient of the subtracted pole;
/// - since `P` vanishes continuously with `b̃` at the sliver edge, the Hadamard finite part of
///   `D_k/Δ^k` over the mirrored radial line vanishes, as it did for the undamped pole, so the
///   raised pole still has no integrated counterpart;
/// - `D_k` vanishes wherever `b̃` does.
pub(crate) fn raised_threshold_damper_atom(pole_order: u8, damp: &Atom, slope: &Atom) -> Atom {
    assert!(
        pole_order >= 2,
        "raised threshold poles start at order 2, not {pole_order}"
    );
    let m = i64::from(pole_order / 2);
    let complement = Atom::one() - damp;
    // Spelled out for m = 1, where (1-b)^0 would read 0^0 at a forced unit damper.
    let slope_factor = if m == 1 {
        Atom::one()
    } else {
        Atom::num(m) * complement.pow(m - 1)
    };
    Atom::one() - complement.pow(m) - slope_factor * slope / Atom::num(i64::from(pole_order) - 1)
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

    /// `D_k` of [`raised_threshold_damper_atom`], from the damper `b` and its slope `s`.
    fn raised_threshold_damper<T: FloatLike>(pole_order: u8, damp: &F<T>, slope: &F<T>) -> F<T> {
        let m = pole_order / 2;
        let complement = damp.one() - damp;
        let mut complement_power = damp.one();
        for _ in 1..m {
            complement_power *= &complement;
        }
        damp.one()
            - complement_power.clone() * &complement
            - F::from_f64(f64::from(m)) * complement_power * slope
                / F::from_f64(f64::from(pole_order - 1))
    }

    #[test]
    fn raised_threshold_damper_atom_matches_its_closed_form() {
        // b=1/3 and s=-1/5 give 1-(2/3)^m-m(2/3)^(m-1)(-1/5)/(k-1) with m=floor(k/2).
        for (pole_order, expected) in [(2, (8, 15)), (3, (13, 30)), (4, (29, 45)), (5, (28, 45))] {
            assert_eq!(
                raised_threshold_damper_atom(pole_order, &Atom::num((1, 3)), &Atom::num((-1, 5))),
                Atom::num(expected),
                "order {pole_order}"
            );
        }
        // Forcing the dampers to one leaves the raised poles undamped.
        for pole_order in 2..=5 {
            assert_eq!(
                raised_threshold_damper_atom(pole_order, &Atom::one(), &Atom::zero()),
                Atom::one()
            );
        }
    }

    type Q = crate::utils::f128;

    fn q(value: f64) -> F<Q> {
        F::<Q>::from_f64(value)
    }

    fn power(base: F<Q>, exponent: u8) -> F<Q> {
        (0..exponent).fold(q(1.0), |power, _| power * base)
    }

    /// `∫_a^b` of every component of `integrand`, by ten-point Gauss-Legendre on `panels` equal
    /// panels.
    fn gauss_legendre<const N: usize>(
        a: F<Q>,
        b: F<Q>,
        panels: usize,
        mut integrand: impl FnMut(F<Q>) -> [F<Q>; N],
    ) -> [F<Q>; N] {
        // Nodes and weights on [0, 1] of the symmetric rule on [-1, 1].
        let nodes = [
            (0.148_874_338_981_631_2, 0.295_524_224_714_752_9),
            (0.433_395_394_129_247_2, 0.269_266_719_309_996_4),
            (0.679_409_568_299_024_4, 0.219_086_362_515_982_04),
            (0.865_063_366_688_984_5, 0.149_451_349_150_580_6),
            (0.973_906_528_517_171_7, 0.066_671_344_308_688_14),
        ];
        let panel = (b - a) / q(panels as f64);
        let mut integral = [q(0.0); N];
        for index in 0..panels {
            let center = a + (q(index as f64) + q(0.5)) * panel;
            for (node, weight) in nodes {
                for sign in [-1.0, 1.0] {
                    let values = integrand(center + q(sign * node / 2.0) * panel);
                    for (sum, value) in integral.iter_mut().zip(values) {
                        *sum += value * q(weight / 2.0) * panel;
                    }
                }
            }
        }
        integral
    }

    /// The Hadamard finite parts of `∫_R D(t)/t^k dt` for the dampers `D` of `dampers` and their
    /// pole orders `k` in `orders`, when every `D = 1 + O(t^k)` vanishes beyond `|t| = half_line`.
    ///
    /// The finite part of `∫_{-W}^{W} dt/t^k` is `-2/((k-1) W^(k-1))` for even `k` and zero for odd
    /// `k`; the rest, `∫_{-W}^{W} (D(t)-1)/t^k dt`, converges and is integrated in quad precision.
    fn hadamard_finite_parts<const N: usize>(
        half_line: F<Q>,
        orders: [u8; N],
        dampers: impl Fn(F<Q>) -> [F<Q>; N],
    ) -> [f64; N] {
        let integrals: [F<Q>; N] = gauss_legendre(-half_line, half_line, 4000, |t| {
            let dampers = dampers(t);
            std::array::from_fn(|index| (dampers[index] - q(1.0)) / power(t, orders[index]))
        });
        std::array::from_fn(|index| {
            let order = orders[index];
            let mut finite_part = integrals[index];
            if order.is_multiple_of(2) {
                finite_part -= q(2.0) / (q(f64::from(order - 1)) * power(half_line, order - 1));
            }
            finite_part.into_ff64().0
        })
    }

    /// The Hadamard finite part a raised pole gains from a damper that jumps from `P(W⁻)` to zero
    /// at the sliver edge, for the simple-pole damper `edge_damp = b(W⁻)` used as `b̃`.
    fn sliver_edge_bias(pole_order: u8, edge_damp: F<Q>, half_line: F<Q>) -> F<Q> {
        if !pole_order.is_multiple_of(2) {
            return q(0.0);
        }
        let edge_value = q(1.0) - power(q(1.0) - edge_damp, pole_order / 2);
        -(q(2.0) * edge_value) / (q(f64::from(pole_order - 1)) * power(half_line, pole_order - 1))
    }

    /// The mirrored raised counterterm `∫_0^∞ dr [D_k(r-r*)/(r-r*)^k + D_k(-r-r*)/(-r-r*)^k]`
    /// is the Hadamard finite part of `∫_R dt D_k(t)/t^k`, which the undamped `D_k = 1`
    /// sets to zero. The base damper `b̃` of the hard sliver vanishes at its edge for every
    /// `R = W/σ`, while `b` itself keeps `exp(-R²)` there: the latter's finite parts are the edge
    /// bias.
    #[test]
    fn raised_threshold_dampers_keep_a_zero_hadamard_finite_part_and_the_laurent_coefficients() {
        let radius_star = q(1.3);
        let e_cm = q(1.0);
        let shape = HyperDual::new(simple_n_deriv_shape(1));
        let hard_dynamic = |sliver_width, gaussian_width| UVLocalisationSettings {
            dynamic_width: true,
            sliver_width,
            gaussian_width,
            ..Default::default()
        };
        for settings in [
            UVLocalisationSettings::default(),
            UVLocalisationSettings {
                dynamic_width: true,
                sliver_width: 0.5,
                smooth_sliver: true,
                ..Default::default()
            },
            hard_dynamic(10.0, 0.3),
            hard_dynamic(0.5, 1.0),
            hard_dynamic(1.0, 1.0),
            UVLocalisationSettings {
                sliver_width: 0.01,
                gaussian_width: 10.0,
                ..Default::default()
            },
        ] {
            let scale = if settings.dynamic_width {
                radius_star
            } else {
                e_cm
            };
            let width = q(settings.gaussian_width.min(settings.sliver_width)) * scale;
            let half_line = q(settings.sliver_width) * scale;
            let scalar = |t: F<Q>| {
                evaluate_raised_pole_damper(&(radius_star + t), &radius_star, &e_cm, &settings)
            };
            // The radius is the dual variable, so its derivative gives the slope at fixed r*.
            let dual = |t: F<Q>| {
                let radius = new_from_values(&shape, &[radius_star + t, q(1.0)]);
                let fixed_star = new_from_values(&shape, &[radius_star, q(0.0)]);
                evaluate_raised_pole_damper_dual(&radius, &fixed_star, &e_cm, &settings)
            };

            for u in [-0.99, -0.6, -0.1, 0.0, 0.05, 0.4, 0.9, 1.0 - 1.0e-9] {
                let t = q(u) * half_line;
                let (scalar, dual) = (scalar(t), dual(t));
                let tolerance = |value: F<Q>| 1.0e-28 * value.abs().into_ff64().0.max(1.0);
                for (actual, expected) in [
                    (dual.damp.values[0], scalar.damp),
                    (dual.slope.values[0], scalar.slope),
                    (dual.damp.values[1] * t, scalar.slope),
                ] {
                    assert!(
                        (actual - expected).abs().into_ff64().0 <= tolerance(expected),
                        "{settings:?} at u={u}: {actual} != {expected}"
                    );
                }
            }
            // b̃ is continuous at the edge of either sliver.
            let near_edge = scalar(q(1.0 - 1.0e-10) * half_line);
            assert!(
                near_edge.damp.into_ff64().0.abs() < 1.0e-8,
                "{settings:?}: {near_edge:?}"
            );

            // Scalar dampers first, then the values of the dual ones.
            let orders = [2, 3, 4, 5, 2, 3, 4, 5];
            let dampers = |t: F<Q>| {
                let (scalar, dual) = (scalar(t), dual(t));
                let [damp, slope] = [dual.damp.values[0], dual.slope.values[0]];
                std::array::from_fn(|index| {
                    if index < 4 {
                        raised_threshold_damper(orders[index], &scalar.damp, &scalar.slope)
                    } else {
                        raised_threshold_damper(orders[index], &damp, &slope)
                    }
                })
            };
            let finite_parts = hadamard_finite_parts(half_line, orders, dampers);
            for (finite_part, order) in finite_parts.into_iter().zip(orders) {
                let scale = power(width, order - 1).into_ff64().0;
                assert!(
                    finite_part.abs() * scale < 1.0e-12,
                    "{settings:?}: order {order} has finite part {finite_part}"
                );
            }

            // The bare simple-pole damper would shift the finite part of 1/t^2.
            let [bare] = hadamard_finite_parts(half_line, [2], |t| {
                [evaluate_uv_damper(
                    &(radius_star + t),
                    &radius_star,
                    &e_cm,
                    &settings,
                )]
            });
            assert!(
                bare.abs() > 0.1 / width.into_ff64().0,
                "{settings:?}: {bare}"
            );
            if !settings.smooth_sliver {
                // The raised dampers built from b rather than b̃ keep the edge bias.
                let ratio = settings.sliver_width / settings.gaussian_width;
                let edge_damp = q(-ratio * ratio).exp();
                let unnormalized = hadamard_finite_parts(half_line, [2, 3, 4, 5], |t| {
                    let b = evaluate_uv_damper(&(radius_star + t), &radius_star, &e_cm, &settings);
                    let slope = (q(1.0) - edge_damp) * scalar(t).slope;
                    [2, 3, 4, 5].map(|order| raised_threshold_damper(order, &b, &slope))
                });
                for (finite_part, order) in unnormalized.into_iter().zip([2, 3, 4, 5]) {
                    let expected = sliver_edge_bias(order, edge_damp, half_line).into_ff64().0;
                    let scale = power(width, order - 1).into_ff64().0;
                    assert!(
                        (finite_part - expected).abs() * scale < 1.0e-12,
                        "{settings:?}: unnormalized order {order}: {finite_part} != {expected}"
                    );
                }
            }

            for pole_order in 2..=5 {
                let damper = |t: F<Q>| {
                    let damper = scalar(t);
                    raised_threshold_damper(pole_order, &damper.damp, &damper.slope)
                };
                // D_k = 1 + O(t^k): a lower power would grow against t^k as t -> 0.
                for fraction in [1.0e-2, 1.0e-3, 1.0e-4] {
                    for sign in [-1.0, 1.0] {
                        let t = q(sign * fraction) * width;
                        let shifted = (damper(t) - q(1.0)).abs().into_ff64().0;
                        assert!(
                            shifted <= 1.0e2 * fraction.powi(i32::from(pole_order)),
                            "{settings:?}: order {pole_order} at t/w={}: {shifted}",
                            sign * fraction
                        );
                    }
                }
                // The damper still localizes: it vanishes with b̃ outside the sliver.
                for edge in [-1.01, 1.01, 2.0] {
                    assert_eq!(damper(q(edge) * half_line).into_ff64().0, 0.0);
                }
            }
        }
    }

    /// `b̃` and `s̃` depend on `Δ/W` and `R = W/σ` alone, at every scale and in every dual
    /// component, and stay finite where an exponential underflows or `R` is extreme.
    #[test]
    fn raised_pole_dampers_are_dimensionless_and_finite_at_extreme_scales() {
        let shape = HyperDual::new(simple_n_deriv_shape(2));
        let settings_list = [
            UVLocalisationSettings {
                dynamic_width: true,
                sliver_width: 0.5,
                ..Default::default()
            },
            UVLocalisationSettings {
                sliver_width: 2.0,
                gaussian_width: 1.0,
                ..Default::default()
            },
            UVLocalisationSettings {
                dynamic_width: true,
                sliver_width: 0.5,
                smooth_sliver: true,
                ..Default::default()
            },
            UVLocalisationSettings {
                sliver_width: 1.5,
                smooth_sliver: true,
                ..Default::default()
            },
        ];
        let fractions = [-0.95, -0.5, 0.0, 0.3, 0.9];
        // Radius and r* move with their scale, so every dual component is scale-free.
        let sample = |settings: &UVLocalisationSettings, fraction: f64, scale: f64| {
            let radius_star = 1.3 * scale;
            let width = settings.sliver_width
                * if settings.dynamic_width {
                    radius_star
                } else {
                    scale
                };
            let radius = radius_star + fraction * width;
            let e_cm = F(scale);
            let scalar = evaluate_raised_pole_damper(&F(radius), &F(radius_star), &e_cm, settings);
            let dual = evaluate_raised_pole_damper_dual(
                &new_from_values(&shape, &[F(radius), F(0.4 * scale), F(0.0)]),
                &new_from_values(&shape, &[F(radius_star), F(0.7 * scale), F(0.0)]),
                &e_cm,
                settings,
            );
            (scalar, dual)
        };
        for settings in &settings_list {
            for fraction in fractions {
                let (scalar, dual) = sample(settings, fraction, 1.0);
                for scale in [1.0e-150, 1.0e150] {
                    let (scaled_scalar, scaled_dual) = sample(settings, fraction, scale);
                    let close = |actual: F<f64>, expected: F<f64>| {
                        assert!(
                            actual.0.is_finite()
                                && (actual.0 - expected.0).abs()
                                    <= 1.0e-12 * expected.0.abs().max(1.0e-300),
                            "{settings:?} at u={fraction}, scale {scale}: {actual} != {expected}"
                        );
                    };
                    close(scaled_scalar.damp, scalar.damp);
                    close(scaled_scalar.slope, scalar.slope);
                    for (actual, expected) in scaled_dual
                        .damp
                        .values
                        .iter()
                        .chain(&scaled_dual.slope.values)
                        .zip(dual.damp.values.iter().chain(&dual.slope.values))
                    {
                        close(*actual, *expected);
                    }
                }
            }
            // A smooth damper underflows before the sliver edge; a hard one stays finite.
            for fraction in [0.99, 1.0 - 1.0e-6, 1.0 - 1.0e-12, 1.0 - 1.0e-15] {
                for scale in [1.0e-150, 1.0, 1.0e150] {
                    let (scalar, dual) = sample(settings, fraction, scale);
                    for value in [scalar.damp, scalar.slope]
                        .into_iter()
                        .chain(dual.damp.values)
                        .chain(dual.slope.values)
                    {
                        assert!(value.0.is_finite(), "{settings:?} at u={fraction}: {value}");
                    }
                }
            }
        }

        // R = 1e-160 leaves R² subnormal, at the R -> 0 limit b̃ = 1 - u² and s̃ = -2u², while
        // R = 1e150 confines b̃ to the pole.
        for gaussian_width in [1.0e160, 1.0e-150] {
            let settings = UVLocalisationSettings {
                sliver_width: 1.0,
                gaussian_width,
                ..Default::default()
            };
            for fraction in [-0.5, 0.0, 0.25] {
                let (scalar, dual) = sample(&settings, fraction, 1.0);
                let expected = if gaussian_width > 1.0 {
                    [1.0 - fraction * fraction, -2.0 * fraction * fraction]
                } else if fraction == 0.0 {
                    [1.0, 0.0]
                } else {
                    [0.0, 0.0]
                };
                for (actual, expected) in [scalar.damp, scalar.slope].into_iter().zip(expected) {
                    assert!(
                        (actual.0 - expected).abs() < 1.0e-15,
                        "σ={gaussian_width} at u={fraction}: {actual} != {expected}"
                    );
                }
                for value in dual.damp.values.iter().chain(&dual.slope.values) {
                    assert!(value.0.is_finite(), "σ={gaussian_width}: {dual:?}");
                }
            }
        }
    }

    #[test]
    fn uv_localisation_settings_reject_widths_the_dampers_cannot_use() {
        assert!(UVLocalisationSettings::default().validate().is_ok());
        for (sliver_width, gaussian_width) in [
            (0.0, 1.0),
            (1.0, -1.0),
            (f64::NAN, 1.0),
            (1.0, f64::INFINITY),
            (1.0e200, 1.0e-200),
        ] {
            let settings = UVLocalisationSettings {
                sliver_width,
                gaussian_width,
                ..Default::default()
            };
            assert!(
                settings.validate().is_err(),
                "{sliver_width} and {gaussian_width} were accepted"
            );
        }
    }

    /// The parameter roles of a single LU threshold helper of order `pole_order` on the left.
    #[derive(Clone, Copy, Debug)]
    enum HelperInput {
        F(usize),
        Eta(usize),
        Radius,
        RadiusStar,
        Damp(usize),
        HFunction,
        Raised(usize),
    }

    fn single_helper_inputs(pole_order: u8) -> Vec<HelperInput> {
        let f_jet = |order| {
            (0..order).fold(function!(symbol!("f"), GS.radius_star_left), |jet, _| {
                jet.derivative(GS.radius_star_left)
            })
        };
        let eta_jet = |order| {
            (0..order).fold(function!(GS.eta, GS.radius_star_left), |jet, _| {
                jet.derivative(GS.radius_star_left)
            })
        };
        let order = usize::from(pole_order);
        let raised = CrossSectionGraph::raised_pole_damper_symbols(false).map(Atom::var);
        CrossSectionGraph::single_th_prefactor_helper_params(pole_order, false)
            .iter()
            .map(|parameter| {
                if let Some(jet) = (0..order).find(|&jet| *parameter == f_jet(jet)) {
                    HelperInput::F(jet)
                } else if let Some(jet) = (1..=order).find(|&jet| *parameter == eta_jet(jet)) {
                    HelperInput::Eta(jet)
                } else if let Some(index) = raised.iter().position(|symbol| symbol == parameter) {
                    HelperInput::Raised(index)
                } else if *parameter == Atom::var(GS.radius_left) {
                    HelperInput::Radius
                } else if *parameter == Atom::var(GS.radius_star_left) {
                    HelperInput::RadiusStar
                } else if *parameter == Atom::var(GS.uv_damp_plus_left) {
                    HelperInput::Damp(0)
                } else if *parameter == Atom::var(GS.uv_damp_minus_left) {
                    HelperInput::Damp(1)
                } else if *parameter == Atom::var(GS.hfunction_left_th) {
                    HelperInput::HFunction
                } else {
                    panic!("unexpected helper parameter {parameter}")
                }
            })
            .collect()
    }

    /// The generated LU threshold helper of a pole `f/η^p` with `η = r - r*` and
    /// `f = (r - r*)^(p-k)` subtracts `a_{-k} J [D_k/(r-r*)^k + D_k/(-r-r*)^k]` with `a_{-k} = 1`.
    /// Over `r ≥ 0` its Hadamard finite part is that of `D_k(t)/t^k` over the whole line, so it
    /// vanishes as for the undamped `D_k = 1`. A sliver wider than `r*` puts the sliver edge of
    /// the mirrored pole at `r = W - r* > 0`, so the mirrored term is essential. Order four is
    /// left out: its generated Laurent coefficients still contain `feynkit_cff::residue_delta`, so
    /// its helper fails to build; the scalar finite-part test covers `D_4` and `D_5`.
    #[test]
    fn raised_threshold_helpers_keep_a_zero_radial_finite_part() {
        crate::initialisation::test_initialise().unwrap();
        let radius_star = q(0.5);
        let e_cm = q(1.0);
        for pole_order in 2..=3_u8 {
            let (pieces, _) =
                CrossSectionGraph::single_th_prefactor_helper_atoms(pole_order, 1, false, false);
            let inputs = single_helper_inputs(pole_order);
            let mut helper = GenericEvaluator::new_from_raw_params(
                [pieces.local],
                &CrossSectionGraph::single_th_prefactor_helper_params(pole_order, false),
                &FunctionMap::new(),
                vec![],
                OptimizationSettings::default(),
                None,
                &EvaluatorSettings::default(),
            )
            .unwrap()
            .into_eager_only();
            for smooth_sliver in [false, true] {
                let settings = UVLocalisationSettings {
                    sliver_width: 1.5,
                    gaussian_width: if smooth_sliver { 1.0 } else { 1.5 },
                    smooth_sliver,
                    ..Default::default()
                };
                let half_line = q(settings.sliver_width) * e_cm;
                let edge_damp = if smooth_sliver { q(0.0) } else { q(-1.0).exp() };
                let damped = |radius: F<Q>| {
                    let [plus, minus] = [radius, -radius].map(|radius| {
                        evaluate_raised_pole_damper(&radius, &radius_star, &e_cm, &settings)
                    });
                    [plus.damp, minus.damp, plus.slope, minus.slope]
                };
                // The raised dampers of b, whose slope is that of b̃ scaled by 1 - b(W⁻).
                let unnormalized = |radius: F<Q>| {
                    let [_, _, slope_plus, slope_minus] = damped(radius);
                    let [b_plus, b_minus] = [radius, -radius]
                        .map(|radius| evaluate_uv_damper(&radius, &radius_star, &e_cm, &settings));
                    let complement = q(1.0) - edge_damp;
                    [
                        b_plus,
                        b_minus,
                        complement * slope_plus,
                        complement * slope_minus,
                    ]
                };
                let undamped = |_: F<Q>| [q(1.0), q(1.0), q(0.0), q(0.0)];

                for laurent_order in 2..=pole_order {
                    let jet = usize::from(pole_order - laurent_order);
                    let mut evaluate = |radius: F<Q>, raised: [F<Q>; 4]| {
                        let [b_plus, b_minus] = [radius, -radius].map(|radius| {
                            evaluate_uv_damper(&radius, &radius_star, &e_cm, &settings)
                        });
                        let params = inputs
                            .iter()
                            .map(|input| {
                                Complex::new_re(match *input {
                                    HelperInput::F(order) if order == jet => {
                                        q((1..=jet).product::<usize>() as f64)
                                    }
                                    HelperInput::F(_) => q(0.0),
                                    HelperInput::Eta(order) => {
                                        q(if order == 1 { 1.0 } else { 0.0 })
                                    }
                                    HelperInput::Radius => radius,
                                    HelperInput::RadiusStar => radius_star,
                                    HelperInput::Damp(0) => b_plus,
                                    HelperInput::Damp(_) => b_minus,
                                    HelperInput::HFunction => q(0.0),
                                    HelperInput::Raised(index) => raised[index],
                                })
                            })
                            .collect::<Vec<_>>();
                        // r^(3L-1) cancels the helper's measure ratio.
                        Q::get_evaluator_single(&mut helper)(&params).re * radius * radius
                    };

                    // The undamped helper is the bare mirrored pole.
                    let probe = radius_star + half_line / q(2.0);
                    let bare = q(1.0) / power(probe - radius_star, laurent_order)
                        + q(1.0) / power(-probe - radius_star, laurent_order);
                    let undamped_probe = evaluate(probe, undamped(probe));
                    assert!(
                        ((undamped_probe - bare) / bare).abs().into_ff64().0 < 1.0e-28,
                        "order {pole_order}/{laurent_order}: {undamped_probe} != {bare}"
                    );

                    // The undamped finite part over r ≥ 0 vanishes, and both helpers vanish beyond
                    // r* + W, where only the undamped one remains. The windows end at both sliver
                    // edges and at the pole.
                    let outer = radius_star + half_line;
                    let breakpoints = [q(0.0), radius_star, half_line - radius_star, outer];
                    let radial_finite_part =
                        |raised: &dyn Fn(F<Q>) -> [F<Q>; 4],
                         evaluate: &mut dyn FnMut(F<Q>, [F<Q>; 4]) -> F<Q>| {
                            let mut finite_part = q(0.0);
                            for window in breakpoints.windows(2) {
                                let [piece] = gauss_legendre(window[0], window[1], 400, |radius| {
                                    [evaluate(radius, raised(radius))
                                        - evaluate(radius, undamped(radius))]
                                });
                                finite_part += piece;
                            }
                            // r = (r* + W)/y maps the undamped tail onto y in (0, 1].
                            let [tail] = gauss_legendre(q(0.0), q(1.0), 400, |y| {
                                let radius = outer / y;
                                [evaluate(radius, undamped(radius)) * radius / y]
                            });
                            (finite_part - tail).into_ff64().0
                        };
                    let scale = power(half_line, laurent_order - 1).into_ff64().0;
                    let finite_part = radial_finite_part(&damped, &mut evaluate);
                    assert!(
                        finite_part.abs() * scale < 1.0e-12,
                        "order {pole_order}/{laurent_order}, smooth {smooth_sliver}: {finite_part}"
                    );
                    if !smooth_sliver {
                        let expected = sliver_edge_bias(laurent_order, edge_damp, half_line)
                            .into_ff64()
                            .0;
                        let biased = radial_finite_part(&unnormalized, &mut evaluate);
                        assert!(
                            (biased - expected).abs() * scale < 1.0e-12,
                            "order {pole_order}/{laurent_order}: unnormalized {biased} != {expected}"
                        );
                        if laurent_order.is_multiple_of(2) {
                            assert!(expected.abs() * scale > 0.1, "{expected}");
                        }
                    }
                }
            }
        }
    }
}
