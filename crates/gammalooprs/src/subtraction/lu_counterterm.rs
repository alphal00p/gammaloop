use std::borrow::Cow;
use std::cell::OnceCell;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::{self, Display, Formatter};
use std::path::Path;
use std::slice;
use std::sync::{Arc, OnceLock};

use crate::cff::{Esurface, EsurfaceID, OrientationID};
use bincode_trait_derive::{Decode, Encode};
use color_eyre::Result;
use eyre::{Context, eyre};
use itertools::Itertools;
use linnet::half_edge::involution::{EdgeVec, Orientation};
use smallvec::{SmallVec, smallvec};
use spenso::algebra::{algebraic_traits::IsZero, complex::Complex};
use symbolica::domains::{
    dual::{DualNumberStructure, HyperDual},
    float::{Real, RealLike},
};
use tracing::{debug, warn};
use typed_index_collections::{TiVec, ti_vec};

use crate::uv::ParametricIntegrands;
use crate::{
    GammaLoopContext,
    cff::{
        CutCFFIndex,
        esurface::{
            EsurfaceCollection, EsurfaceSubspacePlan, ExistingEsurfaceId, ExistingThresholds,
            KinematicErrorBall, esurface_value_is_strictly_inside,
        },
    },
    graph::{Graph, LmbIndex, LoopMomentumBasis},
    integrands::{
        evaluation::EvaluationMetaData,
        process::{
            GenericEvaluator, ParamBuilder, ThresholdParams,
            evaluators::{
                EvaluatorStack, SingleOrAllOrientations, evaluate_evaluator,
                evaluate_evaluator_single,
            },
            param_builder::LUParams,
            sampling::maps::SamplingEvaluationError,
            threshold_multiplier::{
                ThresholdMultiplierEvaluatorCollection, ThresholdMultiplierInputWorkspace,
            },
        },
    },
    momentum::{
        Rotatable, Rotation, SignOrZero, ThreeMomentum,
        flow::LuFlow,
        sample::{
            ExternalFourMomenta, ExternalIndex, LoopIndex, LoopMomenta, MomentumSample,
            SubspaceData,
        },
        signature::LoopSignature,
    },
    observables::{
        GenericThresholdCountertermComponentWeight, ThresholdCountertermComponentOccurrence,
    },
    processes::{
        CutGroupId, EvaluatorBuildTimings, GraphGenerationStats, IteratedCtCollection,
        IteratedThresholdPieces, LUCounterTermData, LUThresholdHelperOutputs, LeftThresholdId,
        RightThresholdId, SingleThresholdPieces, ThresholdCountertermComponentKind,
        ThresholdCountertermMetadataRegistry, ThresholdCountertermSide,
        ThresholdCountertermVariantId, build_derivative_structure,
        cross_section::{LUThresholdHelperKind, LUThresholdHelperLayout},
    },
    settings::{
        GlobalSettings, RuntimeSettings,
        global::{FrozenCompilationMode, RepresentationMode},
    },
    subtraction::{
        DamperNumber, RstarTDependenceEvaluator, RstarTDependenceInput, ThresholdDamperProfile,
        evaluate_integrated_ct_normalisation, evaluate_integrated_ct_normalisation_dual,
        overlap_subspace::{self, OverlapGroup, OverlapInput, OverlapKinematics, OverlapStructure},
    },
    utils::{
        ArbPrec, F, FloatLike, Length, RuntimeCache,
        hyperdual_utils::{
            DualOrNot, dualize_dual_t_to_dual_r_t, extract_coefficient_t_duals,
            extract_t_derivatives, extract_t_derivatives_complex, new_constant,
            shape_from_cut_cff_index, simple_n_deriv_shape, times_power_of_t,
            variable_indices_from_cut_cff_index,
        },
        newton_solver::{NewtonIterationResult, RadialRootIdentity},
    },
};

fn zero_dual_or_not_complex<T: FloatLike>(order: usize, zero: &F<T>) -> DualOrNot<Complex<F<T>>> {
    if order == 0 {
        DualOrNot::NonDual(Complex::new_re(zero.clone()))
    } else {
        DualOrNot::Dual(HyperDual::new(simple_n_deriv_shape(order)))
    }
}

fn negate_dual_or_not_complex<T: FloatLike>(
    value: DualOrNot<Complex<F<T>>>,
) -> DualOrNot<Complex<F<T>>> {
    match value {
        DualOrNot::Dual(dual) => DualOrNot::Dual(-dual),
        DualOrNot::NonDual(non_dual) => DualOrNot::NonDual(-non_dual),
    }
}

fn multiply_dual_or_not_complex<T: FloatLike>(
    lhs: DualOrNot<Complex<F<T>>>,
    rhs: &DualOrNot<Complex<F<T>>>,
) -> DualOrNot<Complex<F<T>>> {
    match (lhs, rhs) {
        (DualOrNot::NonDual(lhs), DualOrNot::NonDual(rhs)) => DualOrNot::NonDual(lhs * rhs),
        (DualOrNot::Dual(lhs), DualOrNot::Dual(rhs)) => DualOrNot::Dual(lhs * rhs.clone()),
        (DualOrNot::Dual(lhs), DualOrNot::NonDual(rhs)) => {
            let rhs_dual = new_constant(&lhs, rhs);
            DualOrNot::Dual(lhs * rhs_dual)
        }
        (DualOrNot::NonDual(lhs), DualOrNot::Dual(rhs)) => {
            let lhs_dual = new_constant(rhs, &lhs);
            DualOrNot::Dual(lhs_dual * rhs.clone())
        }
    }
}

struct ThresholdHelperEvaluation<T, P> {
    legacy: Option<T>,
    pieces: Option<P>,
}

type ThresholdHelperValue<T> = DualOrNot<Complex<F<T>>>;
type SingleThresholdHelperEvaluation<T> = ThresholdHelperEvaluation<
    ThresholdHelperValue<T>,
    SingleThresholdPieces<ThresholdHelperValue<T>>,
>;
type IteratedThresholdHelperEvaluation<T> = ThresholdHelperEvaluation<
    ThresholdHelperValue<T>,
    IteratedThresholdPieces<ThresholdHelperValue<T>>,
>;

struct ThresholdHelperEvaluationContext<'a, T: FloatLike> {
    helper: &'a mut GenericEvaluator,
    cut_cff_index: &'a CutCFFIndex,
    threshold_result: &'a ThresholdHelperValue<T>,
    outputs: LUThresholdHelperOutputs,
    evaluation_meta_data: &'a mut EvaluationMetaData,
}

/// The raised-pole inputs `h_{-k}^±`, `k = 2..=p_max`, of one side of an LU threshold helper, on
/// the positive and the mirrored radius, see [`ThresholdDamperProfile::raised_pole_dampers`] and
/// [`CrossSectionGraph::raised_pole_damper_params`].
///
/// They are specific to the LU threshold helpers: amplitude threshold helpers and integrand
/// parameters only read [`ThresholdParams`].
#[derive(Clone)]
struct RaisedPoleDampers<T: FloatLike> {
    /// `h_{-k}^+` at index `k - 2`, as the `t`-Taylor coefficients a helper reads.
    plus: Vec<DualOrNot<F<T>>>,
    /// `h_{-k}^-` at index `k - 2`, as the `t`-Taylor coefficients a helper reads.
    minus: Vec<DualOrNot<F<T>>>,
}

impl<T: FloatLike> RaisedPoleDampers<T> {
    /// The dampers of `profile` at the radii of `params`, for helpers differentiated in
    /// `t_variable`.
    ///
    /// A helper reads only the `t`-Taylor coefficients of the threshold-independent part of its
    /// radii, see [`extend_plain_helper_real_params`], so the dampers take those radii alone.
    ///
    /// # Panics
    ///
    /// Panics if only one of the radius and `r*` is dual: an `r*` projection derives both from the
    /// same LU derivative order.
    fn new(
        params: &ThresholdParams<T>,
        e_cm: &F<T>,
        profile: &ThresholdDamperProfile<'_>,
        t_variable: Option<usize>,
    ) -> Self {
        let helper_input = |value: &DualOrNot<F<T>>| match (value, t_variable) {
            (DualOrNot::Dual(dual), Some(t_variable)) => {
                DualOrNot::Dual(extract_zero_threshold_coefficient_t_dual(dual, t_variable))
            }
            (DualOrNot::Dual(dual), None) => DualOrNot::NonDual(dual.values[0].clone()),
            (DualOrNot::NonDual(value), _) => DualOrNot::NonDual(value.clone()),
        };
        match (
            helper_input(&params.radius),
            helper_input(&params.radius_star),
        ) {
            (DualOrNot::NonDual(radius), DualOrNot::NonDual(radius_star)) => {
                Self::at(&radius, &radius_star, e_cm, profile, DualOrNot::NonDual)
            }
            (DualOrNot::Dual(radius), DualOrNot::Dual(radius_star)) => {
                Self::at(&radius, &radius_star, e_cm, profile, DualOrNot::Dual)
            }
            _ => panic!("an r* projection has a dual radius exactly when its r* is dual"),
        }
    }

    fn at<X: DamperNumber<T>>(
        radius: &X,
        radius_star: &X,
        e_cm: &F<T>,
        profile: &ThresholdDamperProfile<'_>,
        wrap: fn(X) -> DualOrNot<F<T>>,
    ) -> Self {
        let evaluate = |radius: &X| {
            profile
                .raised_pole_dampers(radius, radius_star, e_cm)
                .into_iter()
                .map(wrap)
                .collect()
        };
        Self {
            plus: evaluate(radius),
            minus: evaluate(&-radius.clone()),
        }
    }

    /// Appends the inputs of a side of threshold order `order`: `h_{-k}^+, h_{-k}^-` for
    /// `k = 2, …, order`.
    ///
    /// # Panics
    ///
    /// Panics if `order` exceeds the highest threshold order of the side.
    fn extend_helper_params(&self, params: &mut Vec<Complex<F<T>>>, order: usize) {
        assert!(
            order <= self.plus.len() + 1,
            "a side of threshold order {order} exceeds its highest threshold order {}",
            self.plus.len() + 1
        );
        for (plus, minus) in self.plus.iter().zip(&self.minus).take(order - 1) {
            for value in [plus, minus] {
                match value {
                    DualOrNot::Dual(dual) => {
                        params.extend(dual.values.iter().cloned().map(Complex::new_re));
                    }
                    DualOrNot::NonDual(value) => params.push(Complex::new_re(value.clone())),
                }
            }
        }
    }
}

/// The inputs one threshold side contributes to an LU threshold helper.
struct ThresholdHelperSide<'a, T: FloatLike> {
    params: &'a ThresholdParams<T>,
    /// The raised-pole inputs, evaluated by the first helper with raised poles on this side:
    /// simple-pole helpers never read them.
    raised_pole_dampers: &'a OnceCell<RaisedPoleDampers<T>>,
    e_cm: &'a F<T>,
    /// The damper profile which every pole of this side shares, including the simple-pole
    /// dampers of `params`.
    damper_profile: ThresholdDamperProfile<'a>,
}

impl<T: FloatLike> ThresholdHelperSide<'_, T> {
    /// The radii, simple-pole dampers and integrated normalization of this side, in the helper
    /// parameter order that precedes every raised-pole input.
    fn extend_plain_helper_params(
        &self,
        params: &mut Vec<Complex<F<T>>>,
        t_variable: Option<usize>,
    ) {
        for value in [
            &self.params.radius,
            &self.params.radius_star,
            &self.params.uv_damp_plus,
            &self.params.uv_damp_minus,
            &self.params.h_function,
        ] {
            extend_plain_helper_real_params(params, value, t_variable);
        }
    }

    /// Appends the raised-pole inputs of this side of threshold order `order`, evaluating them on
    /// first use.
    fn extend_raised_helper_params(
        &self,
        params: &mut Vec<Complex<F<T>>>,
        order: usize,
        t_variable: Option<usize>,
    ) {
        self.raised_pole_dampers
            .get_or_init(|| {
                RaisedPoleDampers::new(self.params, self.e_cm, &self.damper_profile, t_variable)
            })
            .extend_helper_params(params, order);
    }
}

/// Asserts that `params` supply exactly the inputs of `helper`.
///
/// # Panics
///
/// Panics on any other parameter count: generation and evaluation disagree on the helper layout.
fn assert_threshold_helper_arity<T: FloatLike>(
    helper: &GenericEvaluator,
    params: &[Complex<F<T>>],
    cut_cff_index: &CutCFFIndex,
) {
    assert_eq!(
        params.len(),
        helper.input_len(),
        "LU threshold helper {cut_cff_index:?} expects {} inputs, but its threshold sides supply {}",
        helper.input_len(),
        params.len(),
    );
}

impl<T, P> ThresholdHelperEvaluation<T, P> {
    fn into_legacy(self) -> T {
        self.legacy
            .expect("legacy LU threshold helper output is unavailable")
    }

    fn into_pieces(self) -> P {
        self.pieces
            .expect("split LU threshold helper outputs are unavailable")
    }
}

#[derive(Clone, Debug)]
struct SingleMultiplierCoefficients<T: FloatLike> {
    local: F<T>,
    integrated: F<T>,
}

#[derive(Clone, Copy, Debug)]
enum SingleMultiplierComponent {
    Local,
    Integrated,
}

fn single_multiplier_context<'a, S>(
    component: SingleMultiplierComponent,
    base: &'a S,
    root: &'a S,
) -> (&'a S, &'a S) {
    // The absent side's threshold-rescaling map is the identity: its coordinates stay at `base`,
    // while the original integrand factor on that side remains part of the expanded term.
    match component {
        SingleMultiplierComponent::Local => (base, root),
        SingleMultiplierComponent::Integrated => (root, root),
    }
}

impl<T: FloatLike> SingleMultiplierCoefficients<T> {
    fn all_zero(&self) -> bool {
        self.local.is_zero() && self.integrated.is_zero()
    }
}

#[derive(Clone, Debug)]
struct IteratedMultiplierCoefficients<T: FloatLike> {
    local_local: PairMultiplierCoefficient<T>,
    local_integrated: PairMultiplierCoefficient<T>,
    integrated_local: PairMultiplierCoefficient<T>,
    integrated_integrated: PairMultiplierCoefficient<T>,
}

#[derive(Clone, Debug)]
struct PairMultiplierCoefficient<T: FloatLike> {
    left: F<T>,
    right: F<T>,
}

impl<T: FloatLike> PairMultiplierCoefficient<T> {
    fn effective(&self) -> F<T> {
        &self.left * &self.right
    }

    fn is_zero(&self) -> bool {
        self.left.is_zero() || self.right.is_zero()
    }
}

#[derive(Clone, Copy, Debug)]
enum IteratedMultiplierComponent {
    LocalLocal,
    LocalIntegrated,
    IntegratedLocal,
    IntegratedIntegrated,
}

fn iterated_multiplier_context<'a, S>(
    component: IteratedMultiplierComponent,
    base: &'a S,
    left_root: &'a S,
    right_root: &'a S,
    merged_root: &'a S,
) -> (&'a S, &'a S) {
    match component {
        IteratedMultiplierComponent::LocalLocal => (base, merged_root),
        IteratedMultiplierComponent::LocalIntegrated => (right_root, merged_root),
        IteratedMultiplierComponent::IntegratedLocal => (left_root, merged_root),
        IteratedMultiplierComponent::IntegratedIntegrated => (merged_root, merged_root),
    }
}

impl<T: FloatLike> IteratedMultiplierCoefficients<T> {
    fn all_zero(&self) -> bool {
        self.local_local.is_zero()
            && self.local_integrated.is_zero()
            && self.integrated_local.is_zero()
            && self.integrated_integrated.is_zero()
    }
}

#[allow(clippy::too_many_arguments)]
fn evaluate_single_multiplier_context<T: FloatLike>(
    collection: &mut ThresholdMultiplierEvaluatorCollection,
    workspace: &mut ThresholdMultiplierInputWorkspace<T>,
    variant_id: ThresholdCountertermVariantId,
    generation_lmb: &LoopMomentumBasis,
    masses: &EdgeVec<F<T>>,
    model_values: &[Complex<F<f64>>],
    additional_values: &[F<T>],
    effective: &MomentumSample<T>,
    star: &MomentumSample<T>,
    evaluation_meta_data: &mut EvaluationMetaData,
) -> Result<F<T>> {
    let Some(evaluator_id) = collection.evaluator_id_for_variant(variant_id)? else {
        return Ok(effective.sample.one());
    };
    let values = workspace.bind(
        collection.layout(),
        generation_lmb,
        masses,
        model_values,
        additional_values,
        effective,
        star,
    )?;
    collection.evaluators_mut()[evaluator_id.0].evaluate(values, evaluation_meta_data)
}

#[allow(clippy::too_many_arguments)]
fn evaluate_pair_multiplier_context<T: FloatLike>(
    collection: &mut ThresholdMultiplierEvaluatorCollection,
    workspace: &mut ThresholdMultiplierInputWorkspace<T>,
    left_variant_id: ThresholdCountertermVariantId,
    right_variant_id: ThresholdCountertermVariantId,
    generation_lmb: &LoopMomentumBasis,
    masses: &EdgeVec<F<T>>,
    model_values: &[Complex<F<f64>>],
    additional_values: &[F<T>],
    effective: &MomentumSample<T>,
    star: &MomentumSample<T>,
    evaluation_meta_data: &mut EvaluationMetaData,
) -> Result<(F<T>, F<T>)> {
    let left_evaluator_id = collection.evaluator_id_for_variant(left_variant_id)?;
    let right_evaluator_id = collection.evaluator_id_for_variant(right_variant_id)?;
    if left_evaluator_id.is_none() && right_evaluator_id.is_none() {
        return Ok((effective.sample.one(), effective.sample.one()));
    }

    let values = workspace.bind(
        collection.layout(),
        generation_lmb,
        masses,
        model_values,
        additional_values,
        effective,
        star,
    )?;
    if let (Some(left_evaluator_id), Some(right_evaluator_id)) =
        (left_evaluator_id, right_evaluator_id)
        && left_evaluator_id == right_evaluator_id
    {
        // Expression interning gives equal functions one evaluator ID. Both sides receive the
        // same bound input slice, so evaluate the shared function once and reuse its value.
        let value = collection.evaluators_mut()[left_evaluator_id.0]
            .evaluate(values, evaluation_meta_data)?;
        return Ok((value.clone(), value));
    }
    let left = if let Some(evaluator_id) = left_evaluator_id {
        collection.evaluators_mut()[evaluator_id.0].evaluate(values, evaluation_meta_data)?
    } else {
        effective.sample.one()
    };
    // Deliberately evaluate the right factor even when the left factor is exactly zero. This
    // keeps finite/real validation symmetric and makes one global context authoritative.
    let right = if let Some(evaluator_id) = right_evaluator_id {
        collection.evaluators_mut()[evaluator_id.0].evaluate(values, evaluation_meta_data)?
    } else {
        effective.sample.one()
    };
    Ok((left, right))
}

fn weight_single_multiplier_pieces<T: FloatLike>(
    pieces: SingleThresholdPieces<DualOrNot<Complex<F<T>>>>,
    coefficients: &SingleMultiplierCoefficients<T>,
    order: usize,
    zero: &F<T>,
) -> DualOrNot<Complex<F<T>>> {
    let mut result = zero_dual_or_not_complex(order, zero);
    if !coefficients.local.is_zero() {
        result += multiply_dual_or_not_complex(
            pieces.local,
            &DualOrNot::NonDual(Complex::new_re(coefficients.local.clone())),
        );
    }
    if !coefficients.integrated.is_zero() {
        result += multiply_dual_or_not_complex(
            pieces.integrated,
            &DualOrNot::NonDual(Complex::new_re(coefficients.integrated.clone())),
        );
    }
    result
}

fn weight_iterated_multiplier_pieces<T: FloatLike>(
    pieces: IteratedThresholdPieces<DualOrNot<Complex<F<T>>>>,
    coefficients: &IteratedMultiplierCoefficients<T>,
    order: usize,
    zero: &F<T>,
) -> DualOrNot<Complex<F<T>>> {
    let mut result = zero_dual_or_not_complex(order, zero);
    if !coefficients.local_local.is_zero() {
        result += multiply_dual_or_not_complex(
            pieces.local_local,
            &DualOrNot::NonDual(Complex::new_re(coefficients.local_local.effective())),
        );
    }
    if !coefficients.local_integrated.is_zero() {
        result += multiply_dual_or_not_complex(
            pieces.local_integrated,
            &DualOrNot::NonDual(Complex::new_re(coefficients.local_integrated.effective())),
        );
    }
    if !coefficients.integrated_local.is_zero() {
        result += multiply_dual_or_not_complex(
            pieces.integrated_local,
            &DualOrNot::NonDual(Complex::new_re(coefficients.integrated_local.effective())),
        );
    }
    if !coefficients.integrated_integrated.is_zero() {
        result += multiply_dual_or_not_complex(
            pieces.integrated_integrated,
            &DualOrNot::NonDual(Complex::new_re(
                coefficients.integrated_integrated.effective(),
            )),
        );
    }
    result
}

fn extract_zero_threshold_coefficient_t_dual<
    T: Clone + spenso::algebra::algebraic_traits::RefZero + Default,
>(
    dual: &HyperDual<T>,
    t_variable: usize,
) -> HyperDual<T> {
    let (coefficient_orders, coefficient_duals) = extract_coefficient_t_duals(dual, t_variable);
    let zero_index = coefficient_orders
        .iter()
        .position(|orders| orders.iter().all(|order| *order == 0))
        .expect("Could not find zero-threshold coefficient in mixed dual");

    coefficient_duals[zero_index].clone()
}

fn embed_t_dual_in_target_shape<T: FloatLike>(
    t_dual: &HyperDual<F<T>>,
    target_shape: &HyperDual<F<T>>,
    t_variable: Option<usize>,
) -> HyperDual<F<T>> {
    match t_variable {
        Some(t_variable) => {
            dualize_dual_t_to_dual_r_t(t_dual.clone(), target_shape.clone(), t_variable)
        }
        None => new_constant(target_shape, &t_dual.values[0]),
    }
}

fn activate_threshold_variable_in_target_shape<T: FloatLike>(
    dual: &mut HyperDual<F<T>>,
    variable: Option<usize>,
) {
    let Some(variable) = variable else {
        return;
    };

    let n_variables = dual.get_shape()[0].len();
    let mut derivative_shape = vec![0; n_variables];
    derivative_shape[variable] = 1;

    let derivative_index = dual
        .get_shape()
        .iter()
        .position(|shape| shape == &derivative_shape)
        .expect("Could not find threshold-variable derivative slot in target shape");

    dual.values[derivative_index] = dual.values[0].one();
}

fn embed_real_dual_or_not_in_target_shape<T: FloatLike>(
    value: &DualOrNot<F<T>>,
    target_shape: &Option<HyperDual<F<T>>>,
    t_variable: Option<usize>,
) -> DualOrNot<F<T>> {
    match (value, target_shape) {
        (DualOrNot::Dual(dual), Some(target_shape)) => {
            DualOrNot::Dual(embed_t_dual_in_target_shape(dual, target_shape, t_variable))
        }
        (DualOrNot::NonDual(value), Some(target_shape)) => {
            DualOrNot::Dual(new_constant(target_shape, value))
        }
        _ => value.clone(),
    }
}

fn embedded_dual_loop_momenta_for_cut_cff_index<T: FloatLike>(
    sample: &MomentumSample<T>,
    target_shape: &Option<HyperDual<F<T>>>,
    t_variable: Option<usize>,
) -> Option<LoopMomenta<HyperDual<F<T>>>> {
    match target_shape {
        Some(target_shape) => Some(match sample.sample.dual_loop_moms.as_ref() {
            Some(dual_loop_moms) => dual_loop_moms
                .iter()
                .map(|momentum| {
                    momentum.map_ref(&|component| {
                        embed_t_dual_in_target_shape(component, target_shape, t_variable)
                    })
                })
                .collect(),
            None => sample
                .loop_moms()
                .iter()
                .map(|momentum| {
                    momentum.map_ref(&|component| new_constant(target_shape, component))
                })
                .collect(),
        }),
        None => sample.sample.dual_loop_moms.clone(),
    }
}

// An LU threshold helper of LU order `n + 1 ≥ 2` is vectorized over the `t`-shape
// `simple_n_deriv_shape(n)` and evaluates in its Taylor arithmetic: each parameter takes the Taylor
// coefficients `f^(j)/j!` of its input in the LU rescaling `t`, and each output returns them, which
// `LUCounterTermEvaluators::evaluate_residue_from_esurface` only then turns into derivatives. The
// `extend_*_params` builders below therefore pass every `t`-dual input as its raw coefficients.

/// Appends a real input of an LU threshold helper: its value, or the `t`-Taylor coefficients of its
/// threshold-independent part when the helper is differentiated in `t_variable`.
fn extend_plain_helper_real_params<T: FloatLike>(
    params: &mut Vec<Complex<F<T>>>,
    value: &DualOrNot<F<T>>,
    t_variable: Option<usize>,
) {
    match value {
        DualOrNot::Dual(dual) => {
            if let Some(t_variable) = t_variable {
                params.extend(
                    extract_zero_threshold_coefficient_t_dual(dual, t_variable)
                        .values
                        .into_iter()
                        .map(Complex::new_re),
                );
            } else {
                params.push(Complex::new_re(dual.values[0].clone()));
            }
        }
        DualOrNot::NonDual(value) => params.push(Complex::new_re(value.clone())),
    }
}

/// Appends the threshold expansion of the integrand an LU threshold helper subtracts, each
/// threshold coefficient as its `t`-Taylor coefficients when the helper is differentiated in
/// `t_variable`.
fn extend_extracted_f_params<T: FloatLike>(
    params: &mut Vec<Complex<F<T>>>,
    value: &DualOrNot<Complex<F<T>>>,
    t_variable: Option<usize>,
) {
    match value {
        DualOrNot::Dual(dual) => {
            if let Some(t_variable) = t_variable {
                let (_, coefficient_duals) = extract_coefficient_t_duals(dual, t_variable);
                for coefficient_dual in coefficient_duals {
                    params.extend(coefficient_dual.values);
                }
            } else {
                params.extend(dual.values.iter().cloned());
            }
        }
        DualOrNot::NonDual(value) => params.push(value.clone()),
    }
}

/// Appends the E-surface derivatives an LU threshold helper reads along `threshold_variable`, each
/// as its `t`-Taylor coefficients when the helper is differentiated in `lu_variable`.
fn extend_extracted_eta_params<T: FloatLike>(
    params: &mut Vec<Complex<F<T>>>,
    value: &DualOrNot<F<T>>,
    lu_variable: Option<usize>,
    threshold_variable: Option<usize>,
) {
    match value {
        DualOrNot::Dual(dual) => {
            if let Some(lu_variable) = lu_variable {
                let (coefficient_orders, coefficient_duals) =
                    extract_coefficient_t_duals(dual, lu_variable);
                let projected_threshold_variable = threshold_variable.map(|variable| {
                    if variable > lu_variable {
                        variable - 1
                    } else {
                        variable
                    }
                });
                for (orders, coefficient_dual) in
                    coefficient_orders.into_iter().zip(coefficient_duals)
                {
                    if orders.iter().enumerate().any(|(variable, &order)| {
                        Some(variable) != projected_threshold_variable && order != 0
                    }) {
                        continue;
                    }
                    params.extend(coefficient_dual.values.into_iter().map(Complex::new_re));
                }
            } else {
                params.extend(
                    dual.get_shape()
                        .iter()
                        .zip(&dual.values)
                        .filter(|(orders, _)| {
                            !orders.iter().enumerate().any(|(variable, &order)| {
                                Some(variable) != threshold_variable && order != 0
                            })
                        })
                        .map(|(_, value)| Complex::new_re(value.clone())),
                );
            }
        }
        DualOrNot::NonDual(value) => params.push(Complex::new_re(value.clone())),
    }
}

fn evaluate_threshold_helper_single<
    T: FloatLike + crate::integrands::process::evaluators::GenericEvaluatorFloat,
>(
    context: ThresholdHelperEvaluationContext<'_, T>,
    side: ThresholdHelperSide<'_, T>,
) -> SingleThresholdHelperEvaluation<T> {
    let ThresholdHelperEvaluationContext {
        helper,
        cut_cff_index,
        threshold_result,
        outputs,
        evaluation_meta_data,
    } = context;
    let variable_indices = variable_indices_from_cut_cff_index(cut_cff_index);
    let t_variable = variable_indices.lu_cut;
    let mut helper_params = Vec::new();
    extend_extracted_f_params(&mut helper_params, threshold_result, t_variable);
    extend_extracted_eta_params(
        &mut helper_params,
        &side.params.esurface_derivative,
        t_variable,
        variable_indices
            .left_threshold
            .or(variable_indices.right_threshold),
    );
    side.extend_plain_helper_params(&mut helper_params, t_variable);
    // Helpers of the original layout end here; appended ones read the raised-pole inputs of their
    // side next. Loading validates the layout of every helper, see `LUThresholdHelperLayout`.
    if helper.input_len() > helper_params.len() {
        let order = cut_cff_index
            .left_threshold_order
            .or(cut_cff_index.right_threshold_order)
            .expect("a single LU threshold helper has a threshold order");
        side.extend_raised_helper_params(&mut helper_params, order, t_variable);
    }
    assert_threshold_helper_arity(helper, &helper_params, cut_cff_index);

    debug!(
        "LU threshold helper input (single): cut_cff_index={:?}, t_variable={:?}, param_count={}",
        cut_cff_index,
        t_variable,
        helper_params.len()
    );
    for (idx, value) in helper_params.iter().enumerate() {
        debug!(
            "LU threshold helper param (single): cut_cff_index={:?}, index={}, value={}",
            cut_cff_index, idx, value
        );
    }

    let mut result = evaluate_evaluator(helper, &helper_params, evaluation_meta_data);

    match outputs {
        LUThresholdHelperOutputs::Legacy => {
            assert_eq!(
                result.len(),
                1,
                "legacy single LU threshold helper must return one combined output",
            );
            ThresholdHelperEvaluation {
                legacy: result.pop(),
                pieces: None,
            }
        }
        LUThresholdHelperOutputs::Pieces => {
            assert_eq!(
                result.len(),
                2,
                "single LU threshold helper must return local and integrated pieces",
            );
            let integrated = result.pop().unwrap();
            let local = result.pop().unwrap();
            ThresholdHelperEvaluation {
                legacy: None,
                pieces: Some(SingleThresholdPieces { local, integrated }),
            }
        }
        LUThresholdHelperOutputs::LegacyAndPieces => {
            assert_eq!(
                result.len(),
                3,
                "recording single LU threshold helper must return legacy, local, and integrated outputs",
            );
            let integrated = result.pop().unwrap();
            let local = result.pop().unwrap();
            let legacy = result.pop().unwrap();
            ThresholdHelperEvaluation {
                legacy: Some(legacy),
                pieces: Some(SingleThresholdPieces { local, integrated }),
            }
        }
    }
}

fn evaluate_threshold_helper_iterated<
    T: FloatLike + crate::integrands::process::evaluators::GenericEvaluatorFloat,
>(
    context: ThresholdHelperEvaluationContext<'_, T>,
    left: ThresholdHelperSide<'_, T>,
    right: ThresholdHelperSide<'_, T>,
) -> IteratedThresholdHelperEvaluation<T> {
    let ThresholdHelperEvaluationContext {
        helper,
        cut_cff_index,
        threshold_result,
        outputs,
        evaluation_meta_data,
    } = context;
    let variable_indices = variable_indices_from_cut_cff_index(cut_cff_index);
    let t_variable = variable_indices.lu_cut;
    let mut helper_params = Vec::new();
    extend_extracted_f_params(&mut helper_params, threshold_result, t_variable);
    extend_extracted_eta_params(
        &mut helper_params,
        &left.params.esurface_derivative,
        t_variable,
        variable_indices.left_threshold,
    );
    extend_extracted_eta_params(
        &mut helper_params,
        &right.params.esurface_derivative,
        t_variable,
        variable_indices.right_threshold,
    );
    left.extend_plain_helper_params(&mut helper_params, t_variable);
    right.extend_plain_helper_params(&mut helper_params, t_variable);
    // Helpers of the original layout end here; appended ones read the raised-pole inputs of
    // each side with raised poles next. Loading validates the layout of every helper, see
    // `LUThresholdHelperLayout`.
    if helper.input_len() > helper_params.len() {
        for (order, side) in [
            (cut_cff_index.left_threshold_order, &left),
            (cut_cff_index.right_threshold_order, &right),
        ] {
            let order = order.expect("an iterated LU threshold helper has both threshold orders");
            if order >= 2 {
                side.extend_raised_helper_params(&mut helper_params, order, t_variable);
            }
        }
    }
    assert_threshold_helper_arity(helper, &helper_params, cut_cff_index);

    debug!(
        "LU threshold helper input (iterated): cut_cff_index={:?}, t_variable={:?}, param_count={}",
        cut_cff_index,
        t_variable,
        helper_params.len()
    );
    for (idx, value) in helper_params.iter().enumerate() {
        debug!(
            "LU threshold helper param (iterated): cut_cff_index={:?}, index={}, value={}",
            cut_cff_index, idx, value
        );
    }

    let mut result = evaluate_evaluator(helper, &helper_params, evaluation_meta_data);

    match outputs {
        LUThresholdHelperOutputs::Legacy => {
            assert_eq!(
                result.len(),
                1,
                "legacy iterated LU threshold helper must return one combined output",
            );
            ThresholdHelperEvaluation {
                legacy: result.pop(),
                pieces: None,
            }
        }
        LUThresholdHelperOutputs::Pieces | LUThresholdHelperOutputs::LegacyAndPieces => {
            let expected = if outputs == LUThresholdHelperOutputs::Pieces {
                4
            } else {
                5
            };
            assert_eq!(
                result.len(),
                expected,
                "iterated LU threshold helper must return the configured legacy and/or LL, LI, IL, and II outputs",
            );
            let integrated_integrated = result.pop().unwrap();
            let integrated_local = result.pop().unwrap();
            let local_integrated = result.pop().unwrap();
            let local_local = result.pop().unwrap();
            let legacy = (outputs == LUThresholdHelperOutputs::LegacyAndPieces)
                .then(|| result.pop().unwrap());
            ThresholdHelperEvaluation {
                legacy,
                pieces: Some(IteratedThresholdPieces {
                    local_local,
                    local_integrated,
                    integrated_local,
                    integrated_integrated,
                }),
            }
        }
    }
}

fn real_dual_to_complex<T: FloatLike>(dual: HyperDual<F<T>>) -> HyperDual<Complex<F<T>>> {
    let shape = dual.get_shape().iter().map(|v| v.to_vec()).collect();
    let values = dual.values.into_iter().map(Complex::new_re).collect_vec();
    HyperDual::from_values(shape, values)
}

fn dualize_external_momenta<T: FloatLike>(
    shape: &HyperDual<F<T>>,
    external_moms: &ExternalFourMomenta<F<T>>,
) -> ExternalFourMomenta<HyperDual<F<T>>> {
    external_moms
        .iter()
        .map(|momentum| momentum.map_ref(&|component| new_constant(shape, component)))
        .collect()
}

fn dualize_loop_momenta<T: FloatLike>(
    shape: &HyperDual<F<T>>,
    loop_moms: &LoopMomenta<F<T>>,
) -> LoopMomenta<HyperDual<F<T>>> {
    loop_moms
        .iter()
        .map(|momentum| momentum.map_ref(&|component| new_constant(shape, component)))
        .collect()
}

fn dual_shifted_radius<T: FloatLike>(
    shifted_momenta: &LoopMomenta<HyperDual<F<T>>>,
    subspace: &SubspaceData,
) -> HyperDual<F<T>> {
    let zero = new_constant(
        &shifted_momenta[LoopIndex(0)].px,
        &shifted_momenta[LoopIndex(0)].px.values[0].zero(),
    );

    subspace
        .iter_lmb_indices()
        .fold(zero, |acc, loop_index| {
            acc + shifted_momenta[loop_index].norm_squared()
        })
        .sqrt()
}

fn compute_shift_part_from_dual_momenta_in_subspace<T: FloatLike>(
    esurface: &Esurface,
    loop_moms: &LoopMomenta<HyperDual<F<T>>>,
    external_moms: &ExternalFourMomenta<HyperDual<F<T>>>,
    subspace: &SubspaceData,
    all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
    graph: &Graph,
    masses: &EdgeVec<F<T>>,
) -> HyperDual<F<T>> {
    let lmb = subspace.get_lmb(all_lmbs);
    let zero = new_constant(
        &external_moms[ExternalIndex(0)].temporal.value,
        &external_moms[ExternalIndex(0)].temporal.value.values[0].zero(),
    );

    let full_external_shift = esurface
        .external_shift
        .iter()
        .map(|(index, sign)| {
            let external_signature = &lmb.edge_signatures[*index].external;
            let sign = new_constant(&zero, &F::from_f64(*sign as f64));
            let external_energy = external_signature
                .try_apply(&external_moms.raw)
                .map(|momentum| momentum.temporal.value)
                .unwrap_or_else(|| zero.clone());

            sign * external_energy
        })
        .reduce(|acc, value| acc + value)
        .unwrap_or_else(|| zero.clone());

    let spatial_externals = external_moms
        .iter()
        .map(|momentum| momentum.spatial.clone())
        .collect::<TiVec<ExternalIndex, _>>();

    let remaining_shift = subspace
        .does_not_contain_with_multiplicity(&esurface.energies, graph)
        .map(|index| {
            let signature = &lmb.edge_signatures[index];
            let momentum = signature
                .try_compute_momentum(&loop_moms.0, &spatial_externals.raw)
                .unwrap_or_else(|| unreachable!());
            let mass = &masses[index];
            let lifted_mass = new_constant(&momentum.px, mass);

            (momentum.norm_squared() + lifted_mass.clone() * lifted_mass).sqrt()
        })
        .reduce(|acc, value| acc + value)
        .unwrap_or_else(|| zero.clone());

    full_external_shift + remaining_shift
}

#[allow(clippy::too_many_arguments)]
fn compute_self_and_r_derivative_subspace_dual<T: FloatLike>(
    esurface: &Esurface,
    radius: &HyperDual<F<T>>,
    shifted_unit_loops_in_subspace: &LoopMomenta<HyperDual<F<T>>>,
    center_in_subspace: &LoopMomenta<HyperDual<F<T>>>,
    external_moms: &ExternalFourMomenta<HyperDual<F<T>>>,
    real_mass_vector: &EdgeVec<F<T>>,
    subspace: &SubspaceData,
    all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
    graph: &Graph,
) -> (HyperDual<F<T>>, HyperDual<F<T>>) {
    let spatial_part_of_externals = external_moms
        .iter()
        .map(|momentum| momentum.spatial.clone())
        .collect::<TiVec<ExternalIndex, _>>();

    let loops: LoopMomenta<HyperDual<F<T>>> = shifted_unit_loops_in_subspace
        .iter_enumerated()
        .map(|(loop_index, shifted_unit_momenta)| {
            if subspace.contains_loop_index(loop_index) {
                shifted_unit_momenta * radius + &center_in_subspace[loop_index]
            } else {
                shifted_unit_momenta.clone()
            }
        })
        .collect();

    let shift = compute_shift_part_from_dual_momenta_in_subspace(
        esurface,
        shifted_unit_loops_in_subspace,
        external_moms,
        subspace,
        all_lmbs,
        graph,
        real_mass_vector,
    );

    let lmb = subspace.get_lmb(all_lmbs);
    let zero = new_constant(radius, &radius.values[0].zero());
    let (derivative, energy_sum) = subspace
        .contains_with_multiplicity(&esurface.energies, graph)
        .map(|index| {
            let signature = &lmb.edge_signatures[index];
            let momentum = signature
                .try_compute_momentum(&loops.0, &spatial_part_of_externals.raw)
                .unwrap_or_else(|| unreachable!());
            let unit_loop_part = compute_loop_part_subspace_dual(
                &signature.internal,
                shifted_unit_loops_in_subspace,
                subspace,
            );
            let mass = &real_mass_vector[index];
            let lifted_mass = new_constant(&momentum.px, mass);
            let energy = (momentum.norm_squared() + lifted_mass.clone() * lifted_mass).sqrt();
            let numerator = momentum * &unit_loop_part;

            (numerator / &energy, energy)
        })
        .fold((zero.clone(), zero), |(der_sum, en_sum), (der, en)| {
            (der_sum + der, en_sum + en)
        });

    (energy_sum + shift, derivative)
}

fn compute_loop_part_subspace_dual<T: FloatLike>(
    loop_signature: &LoopSignature,
    loop_moms: &LoopMomenta<HyperDual<F<T>>>,
    subspace: &SubspaceData,
) -> ThreeMomentum<HyperDual<F<T>>> {
    let projected: LoopSignature = subspace.project_loop_signature(loop_signature).collect();
    let zero = new_constant(
        &loop_moms[LoopIndex(0)].px,
        &loop_moms[LoopIndex(0)].px.values[0].zero(),
    );
    let mut result = ThreeMomentum::new(zero.clone(), zero.clone(), zero);

    for (loop_index, sign) in projected.iter_enumerated() {
        match sign {
            SignOrZero::Zero => {}
            SignOrZero::Plus => result += &loop_moms[loop_index],
            SignOrZero::Minus => result -= &loop_moms[loop_index],
        }
    }

    result
}

/// The highest threshold orders `(p_max^L, p_max^R)` whose raised poles one cut group damps on
/// its left and right sides, by LU cut order, see
/// [`LUThresholdHelperEvaluators::damped_threshold_orders`].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct DampedThresholdOrders(BTreeMap<usize, (usize, usize)>);

impl DampedThresholdOrders {
    /// The orders at LU cut order `lu_cut_order`, each `1` on a side without damped raised poles.
    pub(crate) fn at(&self, lu_cut_order: usize) -> (usize, usize) {
        self.0.get(&lu_cut_order).copied().unwrap_or((1, 1))
    }
}

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct LUThresholdHelperEvaluators {
    pub left_thresholds: TiVec<LeftThresholdId, BTreeMap<CutCFFIndex, GenericEvaluator>>,
    pub right_thresholds: TiVec<RightThresholdId, BTreeMap<CutCFFIndex, GenericEvaluator>>,
    pub iterated: IteratedCtCollection<BTreeMap<CutCFFIndex, GenericEvaluator>>,
}

impl LUThresholdHelperEvaluators {
    fn for_each_generic_evaluator_mut(
        &mut self,
        mut f: impl FnMut(&mut GenericEvaluator) -> color_eyre::Result<()>,
    ) -> color_eyre::Result<()> {
        for evaluators in self.left_thresholds.iter_mut() {
            for evaluator in evaluators.values_mut() {
                f(evaluator)?;
            }
        }
        for evaluators in self.right_thresholds.iter_mut() {
            for evaluator in evaluators.values_mut() {
                f(evaluator)?;
            }
        }
        for evaluators in self.iterated.iter_mut() {
            for evaluator in evaluators.values_mut() {
                f(evaluator)?;
            }
        }

        Ok(())
    }

    /// The helpers of one collection, each with its kind and [`CutCFFIndex`].
    fn collection_entries(
        kind: LUThresholdHelperKind,
        helpers: &BTreeMap<CutCFFIndex, GenericEvaluator>,
    ) -> impl Iterator<Item = (LUThresholdHelperKind, &CutCFFIndex, &GenericEvaluator)> {
        helpers
            .iter()
            .map(move |(cut_cff_index, helper)| (kind, cut_cff_index, helper))
    }

    /// Every helper with its collection and [`CutCFFIndex`].
    fn iter(
        &self,
    ) -> impl Iterator<Item = (LUThresholdHelperKind, &CutCFFIndex, &GenericEvaluator)> {
        let left = self
            .left_thresholds
            .iter()
            .flat_map(|helpers| Self::collection_entries(LUThresholdHelperKind::Left, helpers));
        let right = self
            .right_thresholds
            .iter()
            .flat_map(|helpers| Self::collection_entries(LUThresholdHelperKind::Right, helpers));
        let iterated = self
            .iterated
            .iter()
            .flat_map(|helpers| Self::collection_entries(LUThresholdHelperKind::Iterated, helpers));
        left.chain(right).chain(iterated)
    }

    /// The highest threshold orders `(p_max^L, p_max^R)` whose raised poles the helpers of active
    /// thresholds damp on the left and the right sides, single and iterated helpers alike, at each
    /// LU cut order.
    ///
    /// The counterterms of all thresholds on one side of a cut group at one LU order add up to one
    /// sum, whose dampers share one profile, see [`ThresholdDamperProfile`]. Its hard-sliver edge
    /// order grows with `p_max`. Only helpers that can be evaluated count: orientation masking
    /// keeps the helpers of inactive thresholds, which evaluation never reaches. Of those, only
    /// helpers that read raised-pole dampers count, which evaluation decides from their arity, see
    /// [`Self::reads_raised_pole_dampers`]. The raised poles of the other helpers, such as those
    /// of the [`LUThresholdHelperLayout::Original`] layout, are undamped, and their simple poles
    /// keep the edge order `N = n` of a side with simple poles alone.
    pub(crate) fn damped_threshold_orders(
        &self,
        active_left: &TiVec<LeftThresholdId, bool>,
        active_right: &TiVec<RightThresholdId, bool>,
        active_iterated: &IteratedCtCollection<bool>,
    ) -> DampedThresholdOrders {
        let left = self
            .left_thresholds
            .iter()
            .zip(active_left.iter())
            .map(|(helpers, active)| (LUThresholdHelperKind::Left, helpers, *active));
        let right = self
            .right_thresholds
            .iter()
            .zip(active_right.iter())
            .map(|(helpers, active)| (LUThresholdHelperKind::Right, helpers, *active));
        let iterated = self
            .iterated
            .iter()
            .zip(active_iterated.iter())
            .map(|(helpers, active)| (LUThresholdHelperKind::Iterated, helpers, *active));
        let mut orders = BTreeMap::new();
        for (kind, cut_cff_index, helper) in left
            .chain(right)
            .chain(iterated)
            .filter(|(_, _, active)| *active)
            .flat_map(|(kind, helpers, _)| Self::collection_entries(kind, helpers))
        {
            let Some(lu_cut_order) = cut_cff_index.lu_cut_order else {
                continue;
            };
            let sides = [
                cut_cff_index.left_threshold_order,
                cut_cff_index.right_threshold_order,
            ];
            if !sides.into_iter().flatten().any(|order| order >= 2)
                || !Self::reads_raised_pole_dampers(kind, cut_cff_index, helper)
            {
                continue;
            }
            let (left, right) = orders.entry(lu_cut_order).or_insert((1, 1));
            *left = cut_cff_index
                .left_threshold_order
                .map_or(*left, |order| order.max(*left));
            *right = cut_cff_index
                .right_threshold_order
                .map_or(*right, |order| order.max(*right));
        }
        DampedThresholdOrders(orders)
    }

    /// Whether `helper` reads the raised-pole dampers of its sides with raised poles after its
    /// original inputs, which evaluation decides from its arity alone, as loading validates the
    /// layout of every helper.
    fn reads_raised_pole_dampers(
        kind: LUThresholdHelperKind,
        cut_cff_index: &CutCFFIndex,
        helper: &GenericEvaluator,
    ) -> bool {
        LUThresholdHelperLayout::Original
            .helper_parameters(kind, cut_cff_index)
            .is_ok_and(|parameters| helper.parameter_count() > parameters.len())
    }

    /// Whether a helper has a side with raised poles, whose inputs depend on the layout.
    pub(crate) fn has_raised_poles(&self) -> bool {
        self.iter().any(|(_, cut_cff_index, _)| {
            [
                cut_cff_index.left_threshold_order,
                cut_cff_index.right_threshold_order,
            ]
            .into_iter()
            .flatten()
            .any(|order| order >= 2)
        })
    }

    /// Checks that every helper reads exactly the parameters of `layout`.
    ///
    /// # Errors
    ///
    /// Returns the first error of [`LUThresholdHelperLayout::checked_helper_parameters`].
    pub(crate) fn validate_layout(&self, layout: LUThresholdHelperLayout) -> Result<()> {
        self.iter().try_for_each(|(kind, cut_cff_index, helper)| {
            layout
                .checked_helper_parameters(kind, cut_cff_index, helper)
                .map(drop)
        })
    }
}

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct LUCounterTermRepresentationEvaluators {
    pub left_thresholds_evaluator: TiVec<LeftThresholdId, BTreeMap<CutCFFIndex, EvaluatorStack>>,
    pub right_thresholds_evaluator: TiVec<RightThresholdId, BTreeMap<CutCFFIndex, EvaluatorStack>>,
    pub iterated_evaluator: IteratedCtCollection<BTreeMap<CutCFFIndex, EvaluatorStack>>,
}

impl LUCounterTermRepresentationEvaluators {
    fn generic_compileable_evaluator_count(&self) -> usize {
        // Ignore eager-only helper and multiplier evaluators, as well as pass-two evaluators.
        self.left_thresholds_evaluator
            .iter()
            .chain(self.right_thresholds_evaluator.iter())
            .chain(self.iterated_evaluator.iter())
            .flat_map(|evaluators| evaluators.values())
            .map(EvaluatorStack::generic_evaluator_count)
            .sum()
    }
}

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct LUCounterTermEvaluators {
    pub integrands: BTreeMap<RepresentationMode, LUCounterTermRepresentationEvaluators>,
    pub threshold_helpers: LUThresholdHelperEvaluators,
    pub threshold_multipliers: Option<ThresholdMultiplierEvaluatorCollection>,
    pub residue_from_e_surface_evaluators: Vec<GenericEvaluator>,
}

impl LUCounterTermEvaluators {
    fn residue_evaluators(
        parametric_integrands: &ParametricIntegrands,
        representation: RepresentationMode,
        param_builder: &ParamBuilder,
        settings: &GlobalSettings,
        orientations: &TiVec<OrientationID, EdgeVec<Orientation>>,
        production_orientation_ids: &[OrientationID],
    ) -> (BTreeMap<CutCFFIndex, EvaluatorStack>, EvaluatorBuildTimings) {
        let mut timings = EvaluatorBuildTimings::default();
        let evaluators = parametric_integrands
            .integrands
            .iter()
            .map(|(index, integrand)| {
                let dual_shape = shape_from_cut_cff_index(index);
                let (evaluator, evaluator_timings) = EvaluatorStack::from_integrand_with_timings(
                    integrand,
                    param_builder,
                    parametric_integrands.integrands.numerators(),
                    representation,
                    (!settings.generation.requires_complete_orientation_sum())
                        .then_some((&orientations.raw, production_orientation_ids)),
                    dual_shape,
                    &settings.generation.evaluator,
                )
                .unwrap();
                timings += evaluator_timings;
                (*index, evaluator)
            })
            .collect();

        (evaluators, timings)
    }

    pub(crate) fn generic_compileable_evaluator_count(&self) -> usize {
        self.integrands
            .values()
            .map(LUCounterTermRepresentationEvaluators::generic_compileable_evaluator_count)
            .sum()
    }

    fn evaluate_residue_from_esurface<T: FloatLike>(
        &mut self,
        cut_group_id: CutGroupId,
        order: usize,
        pass_one_result: DualOrNot<Complex<F<T>>>,
        cut_esurface: &DualOrNot<F<T>>,
        evaluation_meta_data: &mut EvaluationMetaData,
    ) -> Complex<F<T>> {
        let mut params_for_pass_two = vec![];
        match pass_one_result {
            DualOrNot::Dual(dual_result) => {
                params_for_pass_two.extend_from_slice(&extract_t_derivatives_complex(dual_result));
            }
            DualOrNot::NonDual(non_dual_result) => {
                params_for_pass_two.push(non_dual_result);
            }
        }

        match cut_esurface {
            DualOrNot::Dual(dual_e_surface) => {
                extract_t_derivatives(dual_e_surface.clone())[1..]
                    .iter()
                    .for_each(|value| params_for_pass_two.push(Complex::new_re(value.clone())));
            }
            DualOrNot::NonDual(non_dual_e_surface) => {
                debug!("non dual esurface: {}", non_dual_e_surface);
                params_for_pass_two.push(Complex::new_re(non_dual_e_surface.clone()));
            }
        }

        debug!(
            "LU pass-two evaluator input: cut_group_id={}, lu_order={}, param_count={}",
            cut_group_id.0,
            order + 1,
            params_for_pass_two.len()
        );
        for (idx, value) in params_for_pass_two.iter().enumerate() {
            debug!(
                "LU pass-two evaluator param: cut_group_id={}, lu_order={}, index={}, value={}",
                cut_group_id.0,
                order + 1,
                idx,
                value
            );
        }

        evaluate_evaluator_single(
            &mut self.residue_from_e_surface_evaluators[order],
            &params_for_pass_two,
            evaluation_meta_data,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub fn from_atoms(
        counterterm_data: &LUCounterTermData,
        max_cut_order: usize,
        threshold_helpers: LUThresholdHelperEvaluators,
        threshold_multipliers: Option<ThresholdMultiplierEvaluatorCollection>,
        param_builder: &ParamBuilder,
        settings: &GlobalSettings,
        orientations: &TiVec<OrientationID, EdgeVec<Orientation>>,
        production_orientation_ids: &[OrientationID],
    ) -> (Self, crate::processes::GraphGenerationStats) {
        let mut stats = crate::processes::GraphGenerationStats::default();
        let mut integrands = BTreeMap::new();
        for (&representation, payload) in &counterterm_data.integrands {
            let started = std::time::Instant::now();
            let mut timings = EvaluatorBuildTimings::default();
            let left_thresholds_evaluator = payload
                .left_atoms
                .iter()
                .map(|parametric_integrands| {
                    let (evaluators, evaluator_timings) = Self::residue_evaluators(
                        parametric_integrands,
                        representation,
                        param_builder,
                        settings,
                        orientations,
                        production_orientation_ids,
                    );
                    timings += evaluator_timings;
                    evaluators
                })
                .collect();

            let right_thresholds_evaluator = payload
                .right_atoms
                .iter()
                .map(|parametric_integrands| {
                    let (evaluators, evaluator_timings) = Self::residue_evaluators(
                        parametric_integrands,
                        representation,
                        param_builder,
                        settings,
                        orientations,
                        production_orientation_ids,
                    );
                    timings += evaluator_timings;
                    evaluators
                })
                .collect();

            let iterated_timings = std::cell::Cell::new(EvaluatorBuildTimings::default());
            let iterated_evaluator = payload.iterated.map_ref(|parametric_integrands| {
                let (evaluators, evaluator_timings) = Self::residue_evaluators(
                    parametric_integrands,
                    representation,
                    param_builder,
                    settings,
                    orientations,
                    production_orientation_ids,
                );
                let mut timings = iterated_timings.get();
                timings += evaluator_timings;
                iterated_timings.set(timings);
                evaluators
            });
            timings += iterated_timings.get();

            let payload = LUCounterTermRepresentationEvaluators {
                left_thresholds_evaluator,
                right_thresholds_evaluator,
                iterated_evaluator,
            };
            let evaluator_count = payload.generic_compileable_evaluator_count();
            stats.record_evaluator_build(
                representation,
                timings,
                evaluator_count,
                started.elapsed(),
            );
            integrands.insert(representation, payload);
        }

        let symbolica_started = std::time::Instant::now();
        let pass_two_evaluator = (1..=max_cut_order)
            .map(|order| {
                build_derivative_structure(order as u8, -1, &settings.generation.evaluator)
            })
            .collect();

        stats.timings.evaluator_symbolica_time += symbolica_started.elapsed();

        if let Some(multipliers) = &threshold_multipliers {
            multipliers
                .validate(
                    counterterm_data.left_thresholds.len(),
                    counterterm_data.right_thresholds.len(),
                )
                .expect("invalid threshold-multiplier registry generated for LU counterterms");
        }

        let evaluators = LUCounterTermEvaluators {
            integrands,
            threshold_helpers,
            threshold_multipliers,
            residue_from_e_surface_evaluators: pass_two_evaluator,
        };
        stats.timings.evaluator_count = evaluators.generic_compileable_evaluator_count();
        (evaluators, stats)
    }

    pub(crate) fn compile(
        &mut self,
        path: impl AsRef<Path>,
        cut_group_id: CutGroupId,
        frozen_mode: &FrozenCompilationMode,
    ) -> color_eyre::Result<GraphGenerationStats> {
        let started = std::time::Instant::now();
        let mut stats = GraphGenerationStats::default();
        for (representation, payload) in &mut self.integrands {
            let mode_started = std::time::Instant::now();
            for (threshold_id, evaluators) in
                payload.left_thresholds_evaluator.iter_mut_enumerated()
            {
                for (index, evaluator) in evaluators.iter_mut() {
                    let name = format!(
                        "{representation}_cut_group_{}_left_threshold_{}_index_{}",
                        cut_group_id.0, threshold_id.0, index
                    );
                    evaluator.compile(&name, path.as_ref(), frozen_mode)?;
                }
            }

            for (threshold_id, evaluators) in
                payload.right_thresholds_evaluator.iter_mut_enumerated()
            {
                for (index, evaluator) in evaluators.iter_mut() {
                    let name = format!(
                        "{representation}_cut_group_{}_right_threshold_{}_index_{}",
                        cut_group_id.0, threshold_id.0, index
                    );
                    evaluator.compile(&name, path.as_ref(), frozen_mode)?;
                }
            }

            for (iterated_index, evaluators) in payload.iterated_evaluator.iter_mut().enumerate() {
                for (index, evaluator) in evaluators.iter_mut() {
                    let name = format!(
                        "{representation}_cut_group_{}_iterated_{}_index_{}",
                        cut_group_id.0, iterated_index, index
                    );
                    evaluator.compile(&name, path.as_ref(), frozen_mode)?;
                }
            }
            let elapsed = mode_started.elapsed();
            let mode_stats = stats.representation_mut(*representation);
            mode_stats.total_time += elapsed;
            mode_stats.evaluator_compile_time += elapsed;
        }

        for (order, pass_to_evaluator) in self
            .residue_from_e_surface_evaluators
            .iter_mut()
            .enumerate()
        {
            let name = format!("cut_group_{}_pass_two_{}", cut_group_id.0, order);
            pass_to_evaluator.compile_external(
                path.as_ref().join(&name).with_extension("cpp"),
                &name,
                path.as_ref().join(&name).with_extension("so"),
                frozen_mode,
            )?;
        }

        stats.timings.total_time = started.elapsed();
        stats.timings.evaluator_compile_time = stats.timings.total_time;
        Ok(stats)
    }

    pub(crate) fn for_each_generic_evaluator_mut(
        &mut self,
        mut f: impl FnMut(Option<RepresentationMode>, &mut GenericEvaluator) -> color_eyre::Result<()>,
    ) -> color_eyre::Result<()> {
        for (representation, payload) in &mut self.integrands {
            for evaluators in payload.left_thresholds_evaluator.iter_mut() {
                for evaluator in evaluators.values_mut() {
                    evaluator.for_each_generic_evaluator_mut(|evaluator| {
                        f(Some(*representation), evaluator)
                    })?;
                }
            }
            for evaluators in payload.right_thresholds_evaluator.iter_mut() {
                for evaluator in evaluators.values_mut() {
                    evaluator.for_each_generic_evaluator_mut(|evaluator| {
                        f(Some(*representation), evaluator)
                    })?;
                }
            }
            for evaluators in payload.iterated_evaluator.iter_mut() {
                for evaluator in evaluators.values_mut() {
                    evaluator.for_each_generic_evaluator_mut(|evaluator| {
                        f(Some(*representation), evaluator)
                    })?;
                }
            }
        }
        self.threshold_helpers
            .for_each_generic_evaluator_mut(|evaluator| f(None, evaluator))?;
        if let Some(multipliers) = &mut self.threshold_multipliers {
            multipliers.for_each_generic_evaluator_mut(|evaluator| f(None, evaluator))?;
        }
        for pass_to_evaluator in self.residue_from_e_surface_evaluators.iter_mut() {
            f(None, pass_to_evaluator)?;
        }

        Ok(())
    }
}

type CutThresholds = (
    TiVec<LeftThresholdId, Esurface>,
    TiVec<RightThresholdId, Esurface>,
);

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub(crate) struct LUVariantSubspaces {
    pub left_variant_ids: TiVec<LeftThresholdId, ThresholdCountertermVariantId>,
    pub right_variant_ids: TiVec<RightThresholdId, ThresholdCountertermVariantId>,
    pub left: TiVec<LeftThresholdId, SubspaceData>,
    pub right: TiVec<RightThresholdId, SubspaceData>,
}

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub(crate) struct LUCounterTerm {
    pub evaluators: TiVec<CutGroupId, LUCounterTermEvaluators>,
    pub thresholds: TiVec<CutGroupId, CutThresholds>,
    pub subspaces: TiVec<CutGroupId, (SubspaceData, SubspaceData)>,
    /// Present only when directives require per-variant projected E-surface instances.
    pub variant_subspaces: Option<TiVec<CutGroupId, LUVariantSubspaces>>,
    /// Stable graph-local static metadata. The absent/no-directive path retains no allocation.
    pub metadata_registry: Option<ThresholdCountertermMetadataRegistry>,
    pub active_cut_groups: TiVec<CutGroupId, bool>,
    pub active_left_thresholds: TiVec<CutGroupId, TiVec<LeftThresholdId, bool>>,
    pub active_right_thresholds: TiVec<CutGroupId, TiVec<RightThresholdId, bool>>,
    pub active_iterated_thresholds: TiVec<CutGroupId, IteratedCtCollection<bool>>,
    pub rstar_dependence_calculator: TiVec<CutGroupId, RstarTDependenceEvaluator>,
    /// Derived when a point first needs threshold geometry, from the thresholds, subspaces,
    /// activity flags, variant groups and evaluator orders above, together with the owning graph
    /// term's graph and momentum bases. Generation and loading fix all of these for the lifetime
    /// of the term, and no model parameter or runtime setting enters, so evaluation never
    /// invalidates the plan. It is not persisted, and every warm-up clears it with the other
    /// runtime caches. Code which replaces any of these inputs must warm up the term again
    /// before its next evaluation.
    pub threshold_plan: RuntimeCache<ThresholdPlan>,
    /// Derived by the first evaluation from the threshold helpers and the activity flags above,
    /// with the same lifetime as [`Self::threshold_plan`].
    pub damped_threshold_orders: RuntimeCache<TiVec<CutGroupId, DampedThresholdOrders>>,
}

/// One generation-active threshold with every property which no kinematic point can change.
#[derive(Clone, Debug)]
struct PlannedThreshold {
    record: GlobalOverlapRecord,
    group_id: Option<usize>,
    /// Rank of the complete solve group, ordered by variant group and constrained coordinates.
    solve_group: usize,
    prefactor_power: usize,
    existence: EsurfaceSubspacePlan,
}

/// The graph's active thresholds per cut group, left before right in local order. See
/// [`LUCounterTerm::threshold_plan`] for its lifetime.
#[derive(Clone, Debug)]
pub(crate) struct ThresholdPlan(TiVec<CutGroupId, Vec<PlannedThreshold>>);

/// Existing thresholds with their parent-basis samples, by complete solve group.
type ThresholdMembers<'a, T> = BTreeMap<usize, Vec<(&'a PlannedThreshold, MomentumSample<T>)>>;

pub(crate) struct LUCountertermEvaluation<T: FloatLike> {
    pub total: Complex<F<T>>,
    /// The same sum with a factor `(t - t*)`, `(t - t*)^2`, ... in every residue of a repeated cut, see
    /// [`observable_derivatives_are_needed`].
    pub derivatives: Vec<Complex<F<T>>>,
    pub components: Option<Vec<GenericThresholdCountertermComponentWeight<T>>>,
}

/// Whether the residues of repeated cuts are also needed with powers of `t - t*`.
///
/// The residue of a repeated cut is a derivative in the scale `t` of the loop momenta, and an observable `O(t)` inside it is
/// differentiated as well: the cut contributes `w_0 O(t*) + w_1 O'(t*) + w_2 O''(t*) / 2 + ...`. The coefficient `w_r` is
/// the residue with the additional factor `(t - t*)^r`. Total cross sections need `w_0` only.
pub(crate) fn observable_derivatives_are_needed<T: FloatLike>(settings: &RuntimeSettings) -> bool {
    T::RECORDING || settings.should_buffer_generated_events()
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct GlobalOverlapRecord {
    cut_group_id: CutGroupId,
    side: ThresholdCountertermSide,
    local_threshold_id: usize,
    variant_id: Option<ThresholdCountertermVariantId>,
}

/// One complete solve group. Every sample is expressed in `subspace`'s parent,
/// while its cut's fixed data remain independent. Raised derivative packets
/// stay on the cut's `LUCTKinematicPoint`, outside shared center geometry.
#[derive(Debug)]
struct ThresholdSolveGroup<T: FloatLike> {
    thresholds: EsurfaceCollection,
    subspace: SubspaceData,
    kinematics: Vec<MomentumSample<T>>,
    records: Vec<GlobalOverlapRecord>,
    overlap: OverlapStructure,
    prefactor_power: usize,
    /// Member validation of each center, filled when its first counterterm needs it. One group
    /// instance has fixed centers, native kinematics and probe frame, so the result is shared by
    /// every member and every cut which dispatches to that center.
    center_members: Vec<OnceLock<Vec<CenterMember<T>>>>,
    /// The centers belong to one side of one cut and are used in products only, see
    /// [`ProductMode`].
    products_only: bool,
}

/// One complete-group member evaluated at a center with its own solved-cut data.
#[derive(Debug)]
struct CenterMember<T: FloatLike> {
    surface_id: EsurfaceID,
    value: F<T>,
    is_inside: bool,
}

impl<T: FloatLike> Display for CenterMember<T> {
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "local={} value={:+16e} inside={}",
            self.surface_id.0, self.value, self.is_inside
        )
    }
}

impl<T: FloatLike> ThresholdSolveGroup<T> {
    fn new(
        thresholds: EsurfaceCollection,
        subspace: SubspaceData,
        kinematics: Vec<MomentumSample<T>>,
        records: Vec<GlobalOverlapRecord>,
        overlap: OverlapStructure,
        prefactor_power: usize,
    ) -> Self {
        let center_members = overlap
            .overlap_groups
            .iter()
            .map(|_| OnceLock::new())
            .collect();
        Self {
            thresholds,
            subspace,
            kinematics,
            records,
            overlap,
            prefactor_power,
            center_members,
            products_only: false,
        }
    }

    /// The same thresholds with other overlap groups, for products only.
    fn for_products(&self, overlap: OverlapStructure) -> Self {
        let mut group = Self::new(
            self.thresholds.clone(),
            self.subspace.clone(),
            self.kinematics.clone(),
            self.records.clone(),
            overlap,
            self.prefactor_power,
        );
        group.products_only = true;
        group
    }

    /// Validate every member with its own solved-cut data, including members
    /// whose counterterm is dispatched by another cut. `probe_rotation` is the
    /// frame in which this instance's kinematics were prepared.
    fn center_members(
        &self,
        center_index: usize,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        masses: &EdgeVec<F<T>>,
        probe_rotation: &Rotation,
        e_cm: &F<T>,
    ) -> &[CenterMember<T>] {
        self.center_members[center_index].get_or_init(|| {
            let lmb = self.subspace.get_lmb(all_lmbs);
            let center = &self.overlap.overlap_groups[center_index];
            let active_center = self
                .subspace
                .iter_lmb_indices()
                .map(|index| {
                    let momentum = center.center[index]
                        .map(&|value| F(T::from_f64_exact_binary(value.0)))
                        .rotate(probe_rotation);
                    (index, momentum)
                })
                .collect_vec();
            center
                .existing_esurfaces
                .iter()
                .map(|&id| {
                    let surface_id = self.overlap.existing_esurfaces[id];
                    let sample = &self.kinematics[surface_id.0];
                    let mut momenta = sample.loop_moms().clone();
                    for (index, momentum) in &active_center {
                        momenta[*index] = momentum.clone();
                    }
                    let value = self.thresholds[surface_id].compute_from_momenta(
                        lmb,
                        masses,
                        &momenta,
                        sample.external_moms(),
                    );
                    let is_inside = esurface_value_is_strictly_inside(&value, e_cm);
                    CenterMember {
                        surface_id,
                        value,
                        is_inside,
                    }
                })
                .collect()
        })
    }
}

#[derive(Clone, Debug)]
pub struct LUSharedOverlaps<T: FloatLike> {
    left: OverlapStructure,
    right: OverlapStructure,
    // Local CT dispatch refers back to the complete group and its center. In
    // particular, foreign-cut complements never disappear during projection.
    left_groups: Vec<(Arc<ThresholdSolveGroup<T>>, usize)>,
    right_groups: Vec<(Arc<ThresholdSolveGroup<T>>, usize)>,
}

/// Arithmetic which established the canonical geometry of one point.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CanonicalPrecision {
    /// A lower-precision pass which certifies that every decision and every `f64` rounding agrees
    /// with the full pass. Uncertain points use the full pass instead.
    Guarded,
    /// Unconditional canonical precision.
    #[default]
    Full,
}

/// Geometry which fixes the canonical overlap problem: the accepted cuts, the existing members of
/// every complete solve group and their solver input. Both canonical precisions produce this
/// same value before any center is chosen.
#[derive(Debug)]
pub(crate) struct CanonicalGeometry {
    accepted_cuts: TiVec<CutGroupId, bool>,
    /// Existing thresholds by solve-group rank, in each group's common parent basis.
    members: BTreeMap<usize, Vec<(GlobalOverlapRecord, OverlapKinematics)>>,
    edge_masses: EdgeVec<F<f64>>,
}

/// Center decisions of one complete solve group at the canonical point. Its existing members
/// identify it: the graph's static plan fixes their common coordinates and channel power.
#[derive(Clone, Debug)]
struct CanonicalSolveGroup {
    records: Vec<GlobalOverlapRecord>,
    overlap: OverlapStructure,
    /// Overlap groups of the thresholds of one side of one cut alone, for the products of
    /// counterterms, see [`ProductMode`]. Members are numbered like those of `overlap`.
    own: Vec<(CutGroupId, ThresholdCountertermSide, Vec<OverlapGroup>)>,
}

/// How the products of the counterterms on the two sides of a cut are evaluated (`GL_PRODUCT`).
///
/// The centers of a side can depend on the loop momentum of the other side, through the
/// thresholds of other cuts in the complete solve group. A counterterm integrates to zero only
/// around a fixed center. The product of two counterterms whose centers depend on each other's
/// loop momentum therefore has a finite integral.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ProductMode {
    /// Both factors use the centers of their complete solve groups.
    Shared,
    /// `L R` is replaced by `L' R + L R' - L' R'`. The centers of `L'` and `R'` belong to the
    /// thresholds of that side of the cut alone and depend on the cut momenta only, so every term
    /// integrates to zero.
    Exact,
    /// Only the difference of the two, `(L - L') (R - R')`, without any other term.
    Bias,
}

pub(crate) fn product_mode() -> ProductMode {
    static MODE: OnceLock<ProductMode> = OnceLock::new();
    *MODE.get_or_init(|| match std::env::var("GL_PRODUCT").as_deref() {
        Ok("exact") => ProductMode::Exact,
        Ok("bias") => ProductMode::Bias,
        _ => ProductMode::Shared,
    })
}

/// `GL_OWN_SHIFT=x` moves the centers of `L'` and `R'` by `x` GeV in a fixed direction. The
/// integral of [`ProductMode::Bias`] must not change.
fn own_center_shift() -> Option<f64> {
    static SHIFT: OnceLock<Option<f64>> = OnceLock::new();
    *SHIFT.get_or_init(|| std::env::var("GL_OWN_SHIFT").ok()?.parse().ok())
}

/// Physical overlap decisions made once in the canonical identity frame. Native
/// evaluation adopts them and rebuilds only each member's actual fixed data.
#[derive(Clone, Debug, Default)]
pub struct CanonicalOverlaps {
    accepted_cuts: TiVec<CutGroupId, bool>,
    groups: Vec<CanonicalSolveGroup>,
    precision: CanonicalPrecision,
}

/// One solve group of a point in terms of the lines of the graph.
pub(crate) struct SolveGroupLayout {
    /// loop index and line of every active coordinate
    pub(crate) active: Vec<(usize, usize)>,
    /// lines of the first member's threshold cut
    pub(crate) cut: Vec<usize>,
    /// lines of the existing thresholds
    pub(crate) thresholds: Vec<Vec<usize>>,
    /// thresholds of every overlap group and its center for every loop index
    pub(crate) overlaps: Vec<(Vec<usize>, Vec<[f64; 3]>)>,
}

impl CanonicalOverlaps {
    pub(crate) fn precision(&self) -> CanonicalPrecision {
        self.precision
    }

    /// Every discrete decision: accepted cuts, members of the solve groups, their overlap groups, and which center
    /// components are exactly zero.
    pub(crate) fn signature(&self) -> Vec<u32> {
        let mut out: Vec<u32> = self.accepted_cuts.iter().map(|x| *x as u32).collect();
        for group in &self.groups {
            out.push(u32::MAX);
            for record in &group.records {
                out.extend([
                    record.cut_group_id.0 as u32,
                    record.side as u32,
                    record.local_threshold_id as u32,
                    record.variant_id.as_ref().map_or(u32::MAX, |id| id.0 as u32),
                ]);
            }
            out.push(u32::MAX - 1);
            out.extend(group.overlap.existing_esurfaces.iter().map(|id| id.0 as u32));
            for center in &group.overlap.overlap_groups {
                out.push(u32::MAX - 2);
                out.extend(center.existing_esurfaces.iter().map(|id| usize::from(*id) as u32));
                out.push(u32::MAX - 3);
                out.extend(center.complement.iter().map(|id| usize::from(*id) as u32));
                let zeros = center
                    .center
                    .iter()
                    .flat_map(|p| [p.px.0, p.py.0, p.pz.0])
                    .fold(0_u32, |bits, x| bits << 1 | (x == 0.0) as u32);
                out.push(zeros);
            }
        }
        out
    }

    /// Center components of all overlap groups, in the order of [`Self::signature`].
    pub(crate) fn center_components(&self) -> Vec<f64> {
        self.groups
            .iter()
            .flat_map(|group| &group.overlap.overlap_groups)
            .flat_map(|center| center.center.iter().flat_map(|p| [p.px.0, p.py.0, p.pz.0]))
            .collect()
    }

    /// The same centers, with components that all differ, if need be in the last digits. A
    /// recorded evaluation identifies the components by their values, and centers of different
    /// groups can coincide.
    pub(crate) fn with_distinct_components(&self) -> Self {
        let mut distinct = self.clone();
        let mut seen = std::collections::HashSet::new();
        for p in distinct
            .groups
            .iter_mut()
            .flat_map(|group| &mut group.overlap.overlap_groups)
            .flat_map(|center| &mut center.center.0)
        {
            for x in [&mut p.px.0, &mut p.py.0, &mut p.pz.0] {
                while *x != 0.0 && !seen.insert(x.to_bits()) {
                    *x = x.next_up();
                }
            }
        }
        distinct
    }

    #[cfg(test)]
    pub(crate) fn reject_first_accepted_cut(&mut self) {
        *self
            .accepted_cuts
            .iter_mut()
            .find(|accepted| **accepted)
            .expect("the canonical point has an accepted cut") = false;
    }
}

struct PendingLUCountertermComponent<T: FloatLike> {
    component_id: usize,
    occurrence: ThresholdCountertermComponentOccurrence,
    multiplier_values: SmallVec<[F<T>; 2]>,
    effective_multiplier: F<T>,
    /// `None` is reserved for an exact-zero multiplier and avoids pass-one/helper/pass-two work.
    pass_one: Option<DualOrNot<Complex<F<T>>>>,
}

impl<T: FloatLike> PendingLUCountertermComponent<T> {
    fn finish(
        self,
        zero: &F<T>,
        evaluate_pass_two: impl FnOnce(DualOrNot<Complex<F<T>>>) -> Complex<F<T>>,
    ) -> (Complex<F<T>>, GenericThresholdCountertermComponentWeight<T>) {
        let Some(pass_one) = self.pass_one else {
            let weighted = Complex::new_re(zero.clone());
            return (
                weighted.clone(),
                GenericThresholdCountertermComponentWeight {
                    component_id: self.component_id,
                    occurrence: self.occurrence,
                    multiplier_values: self.multiplier_values,
                    effective_multiplier: self.effective_multiplier,
                    bare: None,
                    weighted,
                    evaluation_skipped: true,
                },
            );
        };

        let bare = evaluate_pass_two(pass_one);
        let weighted = &bare * &Complex::new_re(self.effective_multiplier.clone());
        (
            weighted.clone(),
            GenericThresholdCountertermComponentWeight {
                component_id: self.component_id,
                occurrence: self.occurrence,
                multiplier_values: self.multiplier_values,
                effective_multiplier: self.effective_multiplier,
                bare: Some(bare),
                weighted,
                evaluation_skipped: false,
            },
        )
    }
}

#[derive(Clone)]
pub struct LUCTKinematicPoint<T: FloatLike> {
    pub unrescaled_sample: MomentumSample<T>,
    pub dualized_momentum_sample_cache: Vec<MomentumSample<T>>,
    pub lu_cut_parameter_cache: Vec<LUParams<T>>,
    pub lu_cut_esurface_values: Vec<DualOrNot<F<T>>>,
}

impl<T: FloatLike> LUCTKinematicPoint<T> {
    pub fn unrescaled_sample(&self) -> &MomentumSample<T> {
        &self.unrescaled_sample
    }

    pub fn representative_sample(&self) -> &MomentumSample<T> {
        &self.dualized_momentum_sample_cache[0]
    }

    pub fn sample_for_order(&self, order: usize) -> &MomentumSample<T> {
        &self.dualized_momentum_sample_cache[order]
    }

    pub fn lmb_transform(&self, from: &LoopMomentumBasis, to: &LoopMomentumBasis) -> Self {
        let transformed_samples = self
            .dualized_momentum_sample_cache
            .iter()
            .map(|sample| sample.lmb_transform(from, to))
            .collect();

        Self {
            unrescaled_sample: self.unrescaled_sample.clone(),
            dualized_momentum_sample_cache: transformed_samples,
            lu_cut_parameter_cache: self.lu_cut_parameter_cache.clone(),
            lu_cut_esurface_values: self.lu_cut_esurface_values.clone(),
        }
    }

    pub fn non_dual_cut_params(&self) -> LUParams<T> {
        self.lu_cut_parameter_cache[0].clone()
    }

    pub fn cut_params_for_order(&self, order: usize) -> &LUParams<T> {
        &self.lu_cut_parameter_cache[order]
    }

    pub fn cut_params_for_cut_cff_index(&self, cut_cff_index: &CutCFFIndex) -> LUParams<T> {
        let lu_order = cut_cff_index
            .lu_cut_order
            .expect("LU cut parameter lookup requires lu_cut_order")
            - 1;
        let base_params = self.cut_params_for_order(lu_order).clone();
        let target_shape = shape_from_cut_cff_index(cut_cff_index).map(HyperDual::new);
        let t_variable = variable_indices_from_cut_cff_index(cut_cff_index).lu_cut;

        LUParams {
            tstar: embed_real_dual_or_not_in_target_shape(
                &base_params.tstar,
                &target_shape,
                t_variable,
            ),
            h_function: embed_real_dual_or_not_in_target_shape(
                &base_params.h_function,
                &target_shape,
                t_variable,
            ),
        }
    }

    pub fn cut_esurface_for_order(&self, order: usize) -> &DualOrNot<F<T>> {
        &self.lu_cut_esurface_values[order]
    }

    /// The first LU order whose cut derivatives cannot normalize a residue: one of them is not
    /// finite, or the leading one vanishes. The undifferentiated surface value is not used there.
    fn first_invalid_cut_packet(&self) -> Option<usize> {
        (0..self.lu_cut_parameter_cache.len()).find(|&order| {
            let derivatives = match self.cut_esurface_for_order(order) {
                DualOrNot::NonDual(derivative) => slice::from_ref(derivative),
                DualOrNot::Dual(surface) => &surface.values[1..],
            };
            derivatives[0].is_zero()
                || derivatives
                    .iter()
                    .any(|value| value.is_nan() || value.is_infinite())
        })
    }

    pub fn non_dual_cut_esurface_value(&self) -> F<T> {
        match self.cut_esurface_for_order(0) {
            DualOrNot::NonDual(value) => value.clone(),
            DualOrNot::Dual(_) => {
                unreachable!("representative LU cut e-surface value must be non-dual")
            }
        }
    }

    pub fn new(unrescaled_sample: MomentumSample<T>) -> Self {
        Self {
            unrescaled_sample,
            dualized_momentum_sample_cache: Vec::new(),
            lu_cut_parameter_cache: Vec::new(),
            lu_cut_esurface_values: Vec::new(),
        }
    }
}

impl LUCounterTerm {
    fn radial_root_identity(
        graph_name: &str,
        cut_group_id: CutGroupId,
        side: &str,
        overlap_group: usize,
        esurface_id: EsurfaceID,
        probe_rotation: &Rotation,
    ) -> RadialRootIdentity {
        RadialRootIdentity::new(format!(
            "LU graph '{graph_name}' cut group {} {side} overlap group {overlap_group} E-surface {} probe rotation {}",
            cut_group_id.0, esurface_id.0, probe_rotation.method,
        ))
    }

    pub(crate) fn cut_group_is_active(&self, cut_group_id: CutGroupId) -> bool {
        self.active_cut_groups[cut_group_id]
    }

    pub(crate) fn compile(
        &mut self,
        path: impl AsRef<Path>,
        frozen_mode: &FrozenCompilationMode,
    ) -> color_eyre::Result<GraphGenerationStats> {
        let mut stats = GraphGenerationStats::default();
        for (cut_group_id, evaluators) in self.evaluators.iter_mut_enumerated() {
            stats.merge_in_place(&evaluators.compile(path.as_ref(), cut_group_id, frozen_mode)?);
        }
        Ok(stats)
    }

    pub(crate) fn for_each_generic_evaluator_mut(
        &mut self,
        mut f: impl FnMut(Option<RepresentationMode>, &mut GenericEvaluator) -> color_eyre::Result<()>,
    ) -> color_eyre::Result<()> {
        for evaluators in self.evaluators.iter_mut() {
            evaluators.for_each_generic_evaluator_mut(&mut f)?;
        }
        Ok(())
    }

    fn ensure_active_cut_group(&self, cut_group_id: CutGroupId) -> Result<()> {
        if self.cut_group_is_active(cut_group_id) {
            return Ok(());
        }

        Err(eyre!(
            "Cut group {} was reached at runtime even though generation marked it inactive for the selected orientation subset",
            cut_group_id.0
        ))
    }

    fn ensure_active_left_threshold(
        &self,
        cut_group_id: CutGroupId,
        threshold_id: LeftThresholdId,
    ) -> Result<()> {
        if self.active_left_thresholds[cut_group_id][threshold_id] {
            return Ok(());
        }

        Err(eyre!(
            "Left threshold evaluator {} for cut group {} was reached at runtime even though generation marked it inactive for the selected orientation subset",
            threshold_id.0,
            cut_group_id.0
        ))
    }

    fn ensure_active_right_threshold(
        &self,
        cut_group_id: CutGroupId,
        threshold_id: RightThresholdId,
    ) -> Result<()> {
        if self.active_right_thresholds[cut_group_id][threshold_id] {
            return Ok(());
        }

        Err(eyre!(
            "Right threshold evaluator {} for cut group {} was reached at runtime even though generation marked it inactive for the selected orientation subset",
            threshold_id.0,
            cut_group_id.0
        ))
    }

    fn ensure_active_iterated_threshold(
        &self,
        cut_group_id: CutGroupId,
        iterated_index: (LeftThresholdId, RightThresholdId),
    ) -> Result<()> {
        if self.active_iterated_thresholds[cut_group_id][iterated_index] {
            return Ok(());
        }

        Err(eyre!(
            "Iterated threshold evaluator ({}, {}) for cut group {} was reached at runtime even though generation marked it inactive for the selected orientation subset",
            iterated_index.0.0,
            iterated_index.1.0,
            cut_group_id.0
        ))
    }

    /// Resolve each active threshold's solve group, channel power and existence topology.
    fn build_threshold_plan(
        &self,
        graph: &Graph,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
    ) -> ThresholdPlan {
        let active = self
            .thresholds
            .iter_enumerated()
            .flat_map(|(cut_group_id, (left, right))| {
                let active_left = &self.active_left_thresholds[cut_group_id];
                let active_right = &self.active_right_thresholds[cut_group_id];
                let left = (0..left.len())
                    .filter(|&id| active_left[LeftThresholdId::from(id)])
                    .map(|id| (ThresholdCountertermSide::Left, id));
                let right = (0..right.len())
                    .filter(|&id| active_right[RightThresholdId::from(id)])
                    .map(|id| (ThresholdCountertermSide::Right, id));
                left.chain(right)
                    .map(move |(side, id)| (cut_group_id, side, id))
            })
            .map(|(cut_group_id, side, local_threshold_id)| {
                let variant_id = self.variant_subspaces.as_ref().map(|data| match side {
                    ThresholdCountertermSide::Left => {
                        data[cut_group_id].left_variant_ids.raw[local_threshold_id]
                    }
                    ThresholdCountertermSide::Right => {
                        data[cut_group_id].right_variant_ids.raw[local_threshold_id]
                    }
                    ThresholdCountertermSide::Amplitude => unreachable!(),
                });
                let record = GlobalOverlapRecord {
                    cut_group_id,
                    side,
                    local_threshold_id,
                    variant_id,
                };
                let group_id = variant_id.and_then(|id| {
                    self.metadata_registry
                        .as_ref()
                        .and_then(|registry| registry.variants.get(id.0))
                        .and_then(|variant| variant.group_id)
                });
                let signature = self.threshold_subspace(&record).solve_signature(all_lmbs);
                (record, (group_id, signature))
            })
            .collect_vec();
        let solve_groups: BTreeSet<_> = active.iter().map(|(_, key)| key).collect();

        let mut plan = ti_vec![Vec::new(); self.thresholds.len()];
        for (record, key) in &active {
            let cut_group_id = record.cut_group_id;
            plan[cut_group_id].push(PlannedThreshold {
                group_id: key.0,
                solve_group: solve_groups
                    .iter()
                    .position(|group| *group == key)
                    .expect("every active threshold contributed its solve group"),
                prefactor_power: self.prefactor_power(record),
                existence: self.threshold_surface(record).subspace_plan(
                    self.threshold_subspace(record),
                    all_lmbs,
                    graph,
                ),
                record: record.clone(),
            });
        }
        ThresholdPlan(plan)
    }

    fn threshold_surface(&self, record: &GlobalOverlapRecord) -> &Esurface {
        let (left, right) = &self.thresholds[record.cut_group_id];
        match record.side {
            ThresholdCountertermSide::Left => {
                &left[LeftThresholdId::from(record.local_threshold_id)]
            }
            ThresholdCountertermSide::Right => {
                &right[RightThresholdId::from(record.local_threshold_id)]
            }
            ThresholdCountertermSide::Amplitude => unreachable!(),
        }
    }

    fn threshold_subspace(&self, record: &GlobalOverlapRecord) -> &SubspaceData {
        let variants = self
            .variant_subspaces
            .as_ref()
            .map(|data| &data[record.cut_group_id]);
        let (left, right) = &self.subspaces[record.cut_group_id];
        match record.side {
            ThresholdCountertermSide::Left => variants.map_or(left, |data| {
                &data.left[LeftThresholdId::from(record.local_threshold_id)]
            }),
            ThresholdCountertermSide::Right => variants.map_or(right, |data| {
                &data.right[RightThresholdId::from(record.local_threshold_id)]
            }),
            ThresholdCountertermSide::Amplitude => unreachable!(),
        }
    }

    /// An even power strictly above every pole order suppresses every
    /// omitted threshold, including the derivatives of raised residues.
    fn prefactor_power(&self, record: &GlobalOverlapRecord) -> usize {
        let helpers = &self.evaluators[record.cut_group_id].threshold_helpers;
        let num_right = self.thresholds[record.cut_group_id].1.len();
        let order_of = |index: &CutCFFIndex| match record.side {
            ThresholdCountertermSide::Left => index.left_threshold_order,
            ThresholdCountertermSide::Right => index.right_threshold_order,
            ThresholdCountertermSide::Amplitude => None,
        };
        let single = match record.side {
            ThresholdCountertermSide::Left => {
                &helpers.left_thresholds[LeftThresholdId::from(record.local_threshold_id)]
            }
            ThresholdCountertermSide::Right => {
                &helpers.right_thresholds[RightThresholdId::from(record.local_threshold_id)]
            }
            ThresholdCountertermSide::Amplitude => unreachable!(),
        };
        let iterated = helpers
            .iterated
            .iter()
            .enumerate()
            .filter(|(index, _)| match record.side {
                ThresholdCountertermSide::Left => index / num_right == record.local_threshold_id,
                ThresholdCountertermSide::Right => index % num_right == record.local_threshold_id,
                ThresholdCountertermSide::Amplitude => false,
            })
            .flat_map(|(_, evaluator)| evaluator.keys());
        let order = single
            .keys()
            .chain(iterated)
            .filter_map(order_of)
            .max()
            .unwrap_or(1);
        2 * (order / 2 + 1)
    }

    /// Derives [`Self::damped_threshold_orders`] of every cut group, unless already derived.
    fn ensure_damped_threshold_orders(&mut self) {
        if self.damped_threshold_orders.as_ref().is_none() {
            let orders = self
                .evaluators
                .iter_enumerated()
                .map(|(cut_group_id, evaluators)| {
                    evaluators.threshold_helpers.damped_threshold_orders(
                        &self.active_left_thresholds[cut_group_id],
                        &self.active_right_thresholds[cut_group_id],
                        &self.active_iterated_thresholds[cut_group_id],
                    )
                })
                .collect();
            self.damped_threshold_orders.set(orders);
        }
    }

    /// The highest threshold orders `(p_max^L, p_max^R)` whose raised poles cut group
    /// `cut_group_id` damps at LU cut order `lu_cut_order`, see
    /// [`LUThresholdHelperEvaluators::damped_threshold_orders`].
    fn damped_threshold_orders(
        &self,
        cut_group_id: CutGroupId,
        lu_cut_order: usize,
    ) -> (usize, usize) {
        self.damped_threshold_orders
            .as_ref()
            .expect("evaluation derives the damped threshold orders first")[cut_group_id]
            .at(lu_cut_order)
    }

    fn ensure_threshold_plan(
        &mut self,
        graph: &Graph,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
    ) {
        if self.threshold_plan.as_ref().is_none() {
            let plan = self.build_threshold_plan(graph, all_lmbs);
            self.threshold_plan.set(plan);
        }
    }

    fn planned_thresholds(&self, cut_group_id: CutGroupId) -> &[PlannedThreshold] {
        &self
            .threshold_plan
            .as_ref()
            .expect("threshold geometry prepares its static plan first")
            .0[cut_group_id]
    }

    /// Collect the existing thresholds of every solved cut by complete solve group, in the parent
    /// basis of each threshold's own subspace.
    fn existing_thresholds<T: FloatLike>(
        &self,
        cut_samples: &[(CutGroupId, &MomentumSample<T>)],
        graph: &Graph,
        masses: &EdgeVec<F<T>>,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        settings: &RuntimeSettings,
    ) -> Result<ThresholdMembers<'_, T>> {
        let e_cm = F::from_f64(settings.kinematics.e_cm);
        let existence_threshold = F::from_f64(settings.subtraction.esurface_existence_threshold);
        let mut members = BTreeMap::new();
        for &(cut_group_id, cut_sample) in cut_samples {
            let mut native_samples = BTreeMap::new();
            for planned in self.planned_thresholds(cut_group_id) {
                let parent = self.threshold_subspace(&planned.record).parent_lmb_index();
                let lmb = &all_lmbs[parent];
                let native = native_samples
                    .entry(parent)
                    .or_insert_with(|| cut_sample.lmb_transform(&graph.loop_momentum_basis, lmb));
                if planned
                    .existence
                    .classify(
                        self.threshold_surface(&planned.record),
                        native.loop_moms(),
                        native.external_moms(),
                        lmb,
                        masses,
                        &e_cm,
                        &existence_threshold,
                    )?
                    .is_existing()
                {
                    members
                        .entry(planned.solve_group)
                        .or_insert_with(Vec::new)
                        .push((planned, native.clone()));
                }
            }
        }
        Ok(members)
    }

    /// Classify every active threshold at full canonical precision and round the solver input.
    /// Only representative cut samples enter geometry preparation; the caller
    /// retains its raised LU packets for physical residue evaluation. Additional
    /// packets may carry different momenta and derivatives; none of those values
    /// may alter common centers or the foreign-cut data retained by a group.
    pub(crate) fn canonical_geometry(
        &mut self,
        cut_samples: &[(CutGroupId, &MomentumSample<ArbPrec>)],
        graph: &Graph,
        masses: &EdgeVec<F<ArbPrec>>,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        settings: &RuntimeSettings,
    ) -> Result<CanonicalGeometry> {
        self.ensure_threshold_plan(graph, all_lmbs);
        let members = self
            .existing_thresholds(cut_samples, graph, masses, all_lmbs, settings)?
            .into_iter()
            .map(|(solve_group, entries)| {
                let group_lmb = self
                    .threshold_subspace(&entries[0].0.record)
                    .get_lmb(all_lmbs);
                let entries = entries
                    .into_iter()
                    .map(|(planned, native)| {
                        let sample = native.lmb_transform(
                            self.threshold_subspace(&planned.record).get_lmb(all_lmbs),
                            group_lmb,
                        );
                        let kinematics = OverlapKinematics {
                            loop_moms: sample.loop_moms().iter().map(|p| p.to_f64()).collect(),
                            external_momenta: sample
                                .external_moms()
                                .iter()
                                .map(|p| p.to_f64())
                                .collect(),
                            edge_masses: None,
                        };
                        (planned.record.clone(), kinematics)
                    })
                    .collect();
                (solve_group, entries)
            })
            .collect();
        Ok(CanonicalGeometry {
            accepted_cuts: self.accepted_cuts(cut_samples.iter().map(|(cut, _)| *cut)),
            members,
            edge_masses: masses.iter().map(|(_, mass)| F(mass.to_f64())).collect(),
        })
    }

    /// The solve groups of a point, in the order of [`CanonicalOverlaps::center_components`].
    pub(crate) fn solve_group_layouts(
        &self,
        overlaps: &CanonicalOverlaps,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
    ) -> Vec<SolveGroupLayout> {
        let lines = |surface: &Esurface| surface.energies.iter().map(|e| usize::from(*e)).collect_vec();
        overlaps
            .groups
            .iter()
            .map(|group| {
                let subspace = self.threshold_subspace(&group.records[0]);
                let lmb = subspace.get_lmb(all_lmbs);
                SolveGroupLayout {
                    active: subspace
                        .iter_lmb_indices()
                        .map(|index| (usize::from(index), usize::from(lmb.loop_edges[index])))
                        .collect(),
                    cut: Vec::new(),
                    thresholds: group.records.iter().map(|r| lines(self.threshold_surface(r))).collect(),
                    overlaps: group
                        .overlap
                        .overlap_groups
                        .iter()
                        .map(|o| {
                            let members = o.existing_esurfaces.iter().map(|id| group.overlap.existing_esurfaces[*id].0);
                            (members.collect(), o.center.iter().map(|p| [p.px.0, p.py.0, p.pz.0]).collect())
                        })
                        .collect(),
                }
            })
            .collect()
    }

    /// Establish the same geometry as [`Self::canonical_geometry`] from represented cut samples
    /// with known errors. Returns `None` unless every existence decision and every rounded solver
    /// coordinate is the same over the complete error ball.
    ///
    /// `source_externals` and `source_masses` are the exact canonical values, which are only
    /// rounded and never combined with a cut solution.
    // Keeps canonical and lower-precision inputs distinct at the single `guarded_geometry` call site.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn guarded_canonical_geometry<T: FloatLike>(
        &mut self,
        cut_samples: &[(CutGroupId, MomentumSample<T>, KinematicErrorBall<T>)],
        source_externals: &ExternalFourMomenta<F<ArbPrec>>,
        source_masses: &EdgeVec<F<ArbPrec>>,
        graph: &Graph,
        masses: &EdgeVec<F<T>>,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        settings: &RuntimeSettings,
    ) -> Option<CanonicalGeometry> {
        self.ensure_threshold_plan(graph, all_lmbs);
        let e_cm = F::from_f64(settings.kinematics.e_cm);
        let existence_threshold = F::from_f64(settings.subtraction.esurface_existence_threshold);
        let external_momenta: ExternalFourMomenta<F<f64>> =
            source_externals.iter().map(|p| p.to_f64()).collect();
        let mut group_lmbs = BTreeMap::new();
        let mut members = BTreeMap::new();
        for (cut_group_id, cut_sample, cut_ball) in cut_samples {
            let terms = cut_sample.loop_moms().len() + cut_sample.external_moms().len();
            let native_ball = cut_ball.summed(terms);
            let rounding_error = native_ball.summed(terms).absolute_error();
            let mut native_samples = BTreeMap::new();
            for planned in self.planned_thresholds(*cut_group_id) {
                let parent = self.threshold_subspace(&planned.record).parent_lmb_index();
                let lmb = &all_lmbs[parent];
                let native = native_samples
                    .entry(parent)
                    .or_insert_with(|| cut_sample.lmb_transform(&graph.loop_momentum_basis, lmb));
                if !planned.existence.certified_existence(
                    self.threshold_surface(&planned.record),
                    native.loop_moms(),
                    native.external_moms(),
                    lmb,
                    masses,
                    &e_cm,
                    &existence_threshold,
                    &native_ball,
                )? {
                    continue;
                }
                let group_lmb = *group_lmbs.entry(planned.solve_group).or_insert(lmb);
                let loop_moms = native
                    .lmb_transform(lmb, group_lmb)
                    .loop_moms()
                    .iter()
                    .map(|p| {
                        Some(ThreeMomentum::new(
                            p.px.certified_f64(&rounding_error)?,
                            p.py.certified_f64(&rounding_error)?,
                            p.pz.certified_f64(&rounding_error)?,
                        ))
                    })
                    .collect::<Option<_>>()?;
                members
                    .entry(planned.solve_group)
                    .or_insert_with(Vec::new)
                    .push((
                        planned.record.clone(),
                        OverlapKinematics {
                            loop_moms,
                            external_momenta: external_momenta.clone(),
                            edge_masses: None,
                        },
                    ));
            }
        }
        Some(CanonicalGeometry {
            accepted_cuts: self.accepted_cuts(cut_samples.iter().map(|(cut, _, _)| *cut)),
            members,
            edge_masses: source_masses
                .iter()
                .map(|(_, mass)| F(mass.to_f64()))
                .collect(),
        })
    }

    fn accepted_cuts(&self, accepted: impl Iterator<Item = CutGroupId>) -> TiVec<CutGroupId, bool> {
        let mut cuts = ti_vec![false; self.thresholds.len()];
        for cut in accepted {
            cuts[cut] = true;
        }
        cuts
    }

    /// Choose identity-frame centers for every complete solve group, exactly once per point.
    pub(crate) fn solve_canonical_overlaps(
        &self,
        geometry: CanonicalGeometry,
        precision: CanonicalPrecision,
        graph: &Graph,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        settings: &RuntimeSettings,
        probe_rotation: &Rotation,
    ) -> Result<CanonicalOverlaps> {
        if !probe_rotation.is_identity() {
            return Err(eyre!(
                "physical overlap centers must be prepared in the canonical identity frame"
            ));
        }
        let CanonicalGeometry {
            accepted_cuts,
            members,
            edge_masses,
        } = geometry;
        // Cuts with existing thresholds on both sides have products of counterterms.
        let cuts_with = |side: ThresholdCountertermSide| {
            members
                .values()
                .flatten()
                .map(|(record, _)| record)
                .filter(|record| record.side == side)
                .map(|record| record.cut_group_id)
                .collect_vec()
        };
        let (left_cuts, right_cuts) = if product_mode() == ProductMode::Shared {
            Default::default()
        } else {
            (
                cuts_with(ThresholdCountertermSide::Left),
                cuts_with(ThresholdCountertermSide::Right),
            )
        };
        let groups = members
            .into_values()
            .map(|entries| {
                let (records, kinematics): (Vec<_>, Vec<_>) = entries.into_iter().unzip();
                let thresholds: EsurfaceCollection = records
                    .iter()
                    .map(|record| self.threshold_surface(record).clone())
                    .collect_vec()
                    .into();
                let existing: ExistingThresholds = thresholds.keys().collect();
                let input = OverlapInput {
                    graph,
                    settings,
                    subspace: self.threshold_subspace(&records[0]),
                    threshold_subspaces: None,
                    lmbs: all_lmbs,
                    thresholds: &thresholds,
                    edge_masses: edge_masses.clone(),
                    surface_kinematics: Some(&kinematics),
                };
                let first = &kinematics[0];
                let overlap = overlap_subspace::find_maximal_overlap(
                    &input,
                    &existing,
                    &first.loop_moms,
                    &first.external_momenta,
                    probe_rotation,
                )?;
                let mut own = Vec::new();
                for (cut, side) in records
                    .iter()
                    .map(|record| (record.cut_group_id, record.side))
                    .dedup()
                {
                    let ids = (0..records.len())
                        .filter(|&i| records[i].cut_group_id == cut && records[i].side == side)
                        .collect_vec();
                    if ids.len() == records.len()
                        || !left_cuts.contains(&cut)
                        || !right_cuts.contains(&cut)
                        || own.iter().any(|(c, s, _)| *c == cut && *s == side)
                    {
                        continue;
                    }
                    let alone = overlap_subspace::find_maximal_overlap(
                        &input,
                        &ids.iter().map(|&i| EsurfaceID::from(i)).collect(),
                        &first.loop_moms,
                        &first.external_momenta,
                        probe_rotation,
                    )?;
                    let in_complete_group = |members: &[ExistingEsurfaceId]| {
                        members
                            .iter()
                            .map(|&id| ExistingEsurfaceId::from(ids[usize::from(id)]))
                            .collect_vec()
                    };
                    let mut overlap_groups = Vec::with_capacity(alone.overlap_groups.len());
                    for group in alone.overlap_groups {
                        let mut center = group.center;
                        if let Some(shift) = own_center_shift() {
                            for index in self.threshold_subspace(&records[0]).iter_lmb_indices() {
                                let p = &center[index];
                                center[index] = ThreeMomentum::new(
                                    p.px + F(0.6 * shift),
                                    p.py - F(0.48 * shift),
                                    p.pz + F(0.64 * shift),
                                );
                            }
                        }
                        overlap_groups.push(OverlapGroup {
                            existing_esurfaces: in_complete_group(&group.existing_esurfaces),
                            complement: in_complete_group(&group.complement),
                            center,
                        });
                    }
                    own.push((cut, side, overlap_groups));
                }
                Ok(CanonicalSolveGroup {
                    records,
                    overlap,
                    own,
                })
            })
            .collect::<Result<_>>()?;
        Ok(CanonicalOverlaps {
            accepted_cuts,
            groups,
            precision,
        })
    }

    /// Collect all solved cuts before constructing independent physical-cycle groups.
    /// Local threshold IDs are retained only for residue dispatch; each center's
    /// multichannel complements continue to refer to the complete solve group.
    /// Only representative cut samples enter geometry preparation, as in
    /// [`Self::canonical_geometry`]. Canonical preparation chose the identity-frame
    /// centers once; native adoption retains those decisions and rebuilds only
    /// each member's actual fixed data.
    // Passes the borrowed graph, mass, LMB, settings, and canonical overlap authority directly.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn prepare_shared_overlaps<T: FloatLike>(
        &mut self,
        cut_samples: &[(CutGroupId, &MomentumSample<T>)],
        graph: &Graph,
        masses: &EdgeVec<F<T>>,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        settings: &RuntimeSettings,
        canonical: &CanonicalOverlaps,
    ) -> Result<TiVec<CutGroupId, Option<LUSharedOverlaps<T>>>> {
        self.ensure_threshold_plan(graph, all_lmbs);
        if canonical.accepted_cuts != self.accepted_cuts(cut_samples.iter().map(|(cut, _)| *cut)) {
            return Err(SamplingEvaluationError::UncertainGeometry {
                detail: format!(
                    "physical selector/cut membership differs from canonical graph '{}'",
                    graph.name
                ),
            }
            .into());
        }
        // The replay of a recorded evaluation compares the existing thresholds itself.
        let members = T::unguarded(|| {
            self.existing_thresholds(cut_samples, graph, masses, all_lmbs, settings)
        })?;
        // A group without centers cannot be dispatched, so it never counts as adoptable.
        let mut canonical_groups = canonical
            .groups
            .iter()
            .filter(|group| !group.overlap.overlap_groups.is_empty())
            .collect_vec();
        let mut groups = Vec::with_capacity(members.len());
        let mut own_groups = Vec::new();
        for entries in members.into_values() {
            let group_id = entries[0].0.group_id;
            let subspace = self.threshold_subspace(&entries[0].0.record).clone();
            let mut thresholds = EsurfaceCollection::new();
            let mut kinematics = Vec::with_capacity(entries.len());
            let mut records = Vec::with_capacity(entries.len());
            let mut prefactor_power = 2;
            for (planned, native) in entries {
                prefactor_power = prefactor_power.max(planned.prefactor_power);
                thresholds.push(self.threshold_surface(&planned.record).clone());
                kinematics.push(native.lmb_transform(
                    self.threshold_subspace(&planned.record).get_lmb(all_lmbs),
                    subspace.get_lmb(all_lmbs),
                ));
                records.push(planned.record.clone());
            }
            let index = canonical_groups
                .iter()
                .position(|group| group.records == records)
                .ok_or_else(|| SamplingEvaluationError::UncertainGeometry {
                    detail: format!(
                        "physical overlap membership differs from canonical graph '{}' group {:?}, records {:?}",
                        graph.name, group_id, records
                    ),
                })?;
            let canonical_group = canonical_groups.remove(index);
            let overlap = canonical_group.overlap.clone();
            crate::debug_tags!(#integration, #subtraction, #threshold, #inspect, #center;
                graph = %graph.name, group_id = ?group_id,
                canonical_precision = ?canonical.precision,
                file.solve_signature = ?subspace.solve_signature(all_lmbs),
                file.instances = ?records.iter().map(|record| (record.cut_group_id, record.side, record.local_threshold_id, record.variant_id)).collect_vec(),
                centers = overlap.overlap_groups.len(),
                "prepared complete threshold solve group"
            );
            let group = Arc::new(ThresholdSolveGroup::new(
                thresholds,
                subspace,
                kinematics,
                records,
                overlap,
                prefactor_power,
            ));
            for (cut, side, overlap_groups) in &canonical_group.own {
                let own = group.for_products(OverlapStructure {
                    overlap_groups: overlap_groups.clone(),
                    existing_esurfaces: group.overlap.existing_esurfaces.clone(),
                });
                own_groups.push((*cut, *side, Arc::new(own)));
            }
            groups.push(group);
        }
        if !canonical_groups.is_empty() {
            return Err(SamplingEvaluationError::UncertainGeometry {
                detail: format!(
                    "physical graph '{}' omitted a canonical threshold solve group",
                    graph.name
                ),
            }
            .into());
        }
        let mut result = ti_vec![None; self.thresholds.len()];
        for &(cut_group_id, _) in cut_samples {
            let mut local = LUSharedOverlaps {
                left: OverlapStructure::new_empty(),
                right: OverlapStructure::new_empty(),
                left_groups: Vec::new(),
                right_groups: Vec::new(),
            };
            for side in [
                ThresholdCountertermSide::Left,
                ThresholdCountertermSide::Right,
            ] {
                let (structure, contexts) = if side == ThresholdCountertermSide::Left {
                    (&mut local.left, &mut local.left_groups)
                } else {
                    (&mut local.right, &mut local.right_groups)
                };
                structure.existing_esurfaces = groups
                    .iter()
                    .flat_map(|group| &group.records)
                    .filter(|record| record.cut_group_id == cut_group_id && record.side == side)
                    .map(|record| EsurfaceID::from(record.local_threshold_id))
                    .sorted()
                    .collect();
                for group in &groups {
                    let local_id = |id: ExistingEsurfaceId| {
                        let record = &group.records[group.overlap.existing_esurfaces[id].0];
                        if record.cut_group_id != cut_group_id || record.side != side {
                            return None;
                        }
                        structure
                            .existing_esurfaces
                            .iter_enumerated()
                            .find_map(|(id, surface)| {
                                (surface.0 == record.local_threshold_id).then_some(id)
                            })
                    };
                    for (center_index, center) in group.overlap.overlap_groups.iter().enumerate() {
                        let members = center
                            .existing_esurfaces
                            .iter()
                            .filter_map(|&id| local_id(id))
                            .collect_vec();
                        if members.is_empty() {
                            continue;
                        }
                        let complement = center
                            .complement
                            .iter()
                            .filter_map(|&id| local_id(id))
                            .collect();
                        structure.overlap_groups.push(OverlapGroup {
                            existing_esurfaces: members,
                            complement,
                            center: center.center.clone(),
                        });
                        contexts.push((Arc::clone(group), center_index));
                    }
                }
            }
            Self::add_groups_for_products(cut_group_id, &mut local, &own_groups);
            // Some(empty) retains an accepted physical cut with no existing
            // thresholds; None denotes a cut excluded before overlap preparation.
            result[cut_group_id] = Some(local);
        }
        Ok(result)
    }

    /// Append the overlap groups for products behind those of the complete solve groups, if both
    /// sides of the cut have centers which can depend on the other side.
    fn add_groups_for_products<T: FloatLike>(
        cut_group_id: CutGroupId,
        local: &mut LUSharedOverlaps<T>,
        own_groups: &[(
            CutGroupId,
            ThresholdCountertermSide,
            Arc<ThresholdSolveGroup<T>>,
        )],
    ) {
        let own_of = |wanted: ThresholdCountertermSide| {
            own_groups
                .iter()
                .filter(|(cut, side, _)| *cut == cut_group_id && *side == wanted)
                .map(|(_, _, group)| group)
                .collect_vec()
        };
        let left = own_of(ThresholdCountertermSide::Left);
        let right = own_of(ThresholdCountertermSide::Right);
        if left.is_empty() || right.is_empty() {
            return;
        }
        for (own, structure, contexts) in [
            (left, &mut local.left, &mut local.left_groups),
            (right, &mut local.right, &mut local.right_groups),
        ] {
            // A solve group without thresholds of other cuts keeps its centers.
            for i in 0..contexts.len() {
                let (group, center_index) = contexts[i].clone();
                if own.iter().all(|own| own.records != group.records) {
                    let same = group.for_products(group.overlap.clone());
                    structure
                        .overlap_groups
                        .push(structure.overlap_groups[i].clone());
                    contexts.push((Arc::new(same), center_index));
                }
            }
            for group in own {
                let local_ids = |ids: &[ExistingEsurfaceId]| {
                    ids.iter()
                        .map(|&id| {
                            let surface = group.overlap.existing_esurfaces[id];
                            let local_id = group.records[surface.0].local_threshold_id;
                            structure
                                .existing_esurfaces
                                .iter_enumerated()
                                .find_map(|(id, surface)| (surface.0 == local_id).then_some(id))
                                .expect("a threshold of this side of the cut")
                        })
                        .collect_vec()
                };
                let centers = group
                    .overlap
                    .overlap_groups
                    .iter()
                    .map(|center| OverlapGroup {
                        existing_esurfaces: local_ids(&center.existing_esurfaces),
                        complement: local_ids(&center.complement),
                        center: center.center.clone(),
                    })
                    .collect_vec();
                for (center_index, center) in centers.into_iter().enumerate() {
                    structure.overlap_groups.push(center);
                    contexts.push((Arc::clone(group), center_index));
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn evaluate<T: FloatLike>(
        &mut self,
        kinematic_point: &LUCTKinematicPoint<T>,
        cut_group_id: CutGroupId,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        graph: &Graph,
        masses: &EdgeVec<F<T>>,
        probe_rotation: &Rotation,
        settings: &RuntimeSettings,
        representation: RepresentationMode,
        param_builder: &mut ParamBuilder<f64>,
        orientations: SingleOrAllOrientations<'_, OrientationID>,
        evaluation_meta_data: &mut EvaluationMetaData,
        record_components: bool,
        shared_overlaps: Option<&LUSharedOverlaps<T>>,
    ) -> Result<LUCountertermEvaluation<T>> {
        self.ensure_active_cut_group(cut_group_id)?;
        self.ensure_damped_threshold_orders();

        // Metadata alone does not request runtime allocations. Detailed storage is enabled only
        // for an accepted event whose caller explicitly asked for additional weights.
        let record_components = record_components && self.metadata_registry.is_some();
        let additional_params = settings.additional_params::<T>();

        let (left_thresholds_typed, right_thresholds_typed) = &self.thresholds[cut_group_id];

        let left_thresholds = TiVec::from_ref(&left_thresholds_typed.raw);
        let right_thresholds = TiVec::from_ref(&right_thresholds_typed.raw);

        if left_thresholds.is_empty() && right_thresholds.is_empty() {
            return Ok(LUCountertermEvaluation {
                total: Complex::new_re(kinematic_point.representative_sample().zero()),
                derivatives: Vec::new(),
                components: record_components.then(Vec::new),
            });
        }

        let (legacy_left_subspace, legacy_right_subspace) = &self.subspaces[cut_group_id];
        let variant_subspaces = self
            .variant_subspaces
            .as_ref()
            .map(|subspaces| &subspaces[cut_group_id]);
        let threshold_helper_outputs = if variant_subspaces.is_some() {
            LUThresholdHelperOutputs::Pieces
        } else if self.metadata_registry.is_some() {
            LUThresholdHelperOutputs::LegacyAndPieces
        } else {
            LUThresholdHelperOutputs::Legacy
        };
        let left_subspace = legacy_left_subspace;
        let right_subspace = legacy_right_subspace;
        let left_threshold_subspaces =
            variant_subspaces.map(|subspaces| subspaces.left.raw.as_slice());
        let right_threshold_subspaces =
            variant_subspaces.map(|subspaces| subspaces.right.raw.as_slice());
        let detailed_variant_ids = if record_components {
            let registry = self
                .metadata_registry
                .as_ref()
                .expect("record_components requires threshold metadata");
            let (left, right) = if let Some(subspaces) = variant_subspaces {
                (
                    subspaces.left_variant_ids.iter().copied().collect_vec(),
                    subspaces.right_variant_ids.iter().copied().collect_vec(),
                )
            } else {
                (
                    registry.lu_variant_ids(cut_group_id, ThresholdCountertermSide::Left)?,
                    registry.lu_variant_ids(cut_group_id, ThresholdCountertermSide::Right)?,
                )
            };
            if left.len() != left_thresholds.len() || right.len() != right_thresholds.len() {
                return Err(eyre!(
                    "graph '{}' cut group {} threshold metadata maps {} left/{} right variants onto {} left/{} right runtime thresholds",
                    graph.name,
                    cut_group_id.0,
                    left.len(),
                    right.len(),
                    left_thresholds.len(),
                    right_thresholds.len(),
                ));
            }
            Some((left, right))
        } else {
            None
        };
        let Some(shared) = shared_overlaps else {
            return Ok(LUCountertermEvaluation {
                total: Complex::new_re(kinematic_point.representative_sample().zero()),
                derivatives: Vec::new(),
                components: record_components.then(Vec::new),
            });
        };
        // Overlap groups for products only follow behind the others, on both sides or on none.
        let complete = |groups: &[(Arc<ThresholdSolveGroup<T>>, usize)]| {
            groups
                .iter()
                .filter(|(group, _)| !group.products_only)
                .count()
        };
        let left_complete = complete(&shared.left_groups);
        let right_complete = complete(&shared.right_groups);
        let has_own_centers = left_complete < shared.left_groups.len();
        let only_bias = product_mode() == ProductMode::Bias;
        if record_components && has_own_centers {
            return Err(eyre!("GL_PRODUCT does not work with weights of single components"));
        }
        if only_bias && !has_own_centers {
            return Ok(LUCountertermEvaluation {
                total: Complex::new_re(kinematic_point.representative_sample().zero()),
                derivatives: Vec::new(),
                components: record_components.then(Vec::new),
            });
        }
        let left_overlap = &shared.left;
        let right_overlap = &shared.right;
        debug!("left overlap structure: {}", left_overlap);
        debug!("right overlap structure: {}", right_overlap);
        let mut radial_root_failed = false;
        let left_counterterm_builder = CounterTermBuilder::new(
            graph,
            settings,
            left_thresholds,
            kinematic_point,
            left_overlap,
            masses,
            all_lmbs,
            left_subspace,
            left_threshold_subspaces,
            probe_rotation,
            cut_group_id,
            &shared.left_groups,
        );
        let left_overlap_builders = left_overlap
            .overlap_groups
            .iter()
            .enumerate()
            .map(|(group_index, group)| {
                group
                    .existing_esurfaces
                    .iter()
                    .map(|id| {
                        left_counterterm_builder
                            .new_overlap_builder(group_index, left_overlap.existing_esurfaces[*id])
                    })
                    .collect_vec()
            })
            .collect_vec();
        let mut left_overlap_solutions = Vec::with_capacity(left_overlap.overlap_groups.len());
        for (overlap_group_index, (group, builders)) in left_overlap
            .overlap_groups
            .iter()
            .zip(&left_overlap_builders)
            .enumerate()
        {
            let mut solutions = Vec::with_capacity(builders.len());
            for (&id, builder) in group.existing_esurfaces.iter().zip(builders) {
                let esurface_id = left_overlap.existing_esurfaces[id];
                let identity = Self::radial_root_identity(
                    &graph.name,
                    cut_group_id,
                    "left",
                    overlap_group_index,
                    esurface_id,
                    probe_rotation,
                );
                match builder.new_esurface_builder(id).solve_rstar(
                    &mut self.rstar_dependence_calculator[cut_group_id],
                    &identity,
                    evaluation_meta_data,
                ) {
                    Some(solution) => solutions.push(solution),
                    None => {
                        evaluation_meta_data.record_threshold_counterterm_error(format!(
                            "LU graph '{}' cut group {} left threshold {} center {} failed radial-root validation",
                            graph.name, cut_group_id.0, esurface_id.0, overlap_group_index));
                        radial_root_failed = true;
                    }
                }
            }
            left_overlap_solutions.push(solutions);
        }
        let right_counterterm_builder = CounterTermBuilder::new(
            graph,
            settings,
            right_thresholds,
            kinematic_point,
            right_overlap,
            masses,
            all_lmbs,
            right_subspace,
            right_threshold_subspaces,
            probe_rotation,
            cut_group_id,
            &shared.right_groups,
        );
        let right_overlap_builders = right_overlap
            .overlap_groups
            .iter()
            .enumerate()
            .map(|(group_index, group)| {
                group
                    .existing_esurfaces
                    .iter()
                    .map(|id| {
                        right_counterterm_builder
                            .new_overlap_builder(group_index, right_overlap.existing_esurfaces[*id])
                    })
                    .collect_vec()
            })
            .collect_vec();
        let mut right_overlap_solutions = Vec::with_capacity(right_overlap.overlap_groups.len());
        for (overlap_group_index, (group, builders)) in right_overlap
            .overlap_groups
            .iter()
            .zip(&right_overlap_builders)
            .enumerate()
        {
            let mut solutions = Vec::with_capacity(builders.len());
            for (&id, builder) in group.existing_esurfaces.iter().zip(builders) {
                let esurface_id = right_overlap.existing_esurfaces[id];
                let identity = Self::radial_root_identity(
                    &graph.name,
                    cut_group_id,
                    "right",
                    overlap_group_index,
                    esurface_id,
                    probe_rotation,
                );
                match builder.new_esurface_builder(id).solve_rstar(
                    &mut self.rstar_dependence_calculator[cut_group_id],
                    &identity,
                    evaluation_meta_data,
                ) {
                    Some(solution) => solutions.push(solution),
                    None => {
                        evaluation_meta_data.record_threshold_counterterm_error(format!(
                            "LU graph '{}' cut group {} right threshold {} center {} failed radial-root validation",
                            graph.name, cut_group_id.0, esurface_id.0, overlap_group_index));
                        radial_root_failed = true;
                    }
                }
            }
            right_overlap_solutions.push(solutions);
        }
        if radial_root_failed {
            return Ok(LUCountertermEvaluation {
                total: Complex::new_re(F::from_f64(f64::NAN)),
                derivatives: Vec::new(),
                components: None,
            });
        }

        let zero = kinematic_point.representative_sample().zero();
        let mut total_result = Complex::new_re(zero.clone());
        let orders = kinematic_point.lu_cut_parameter_cache.len();
        let mut derivatives = if observable_derivatives_are_needed::<T>(settings) {
            vec![Complex::new_re(zero.clone()); orders.saturating_sub(1)]
        } else {
            Vec::new()
        };
        let mut completed_components = record_components.then(Vec::new);
        let threshold_multipliers = self.evaluators[cut_group_id].threshold_multipliers.as_ref();
        if threshold_multipliers.is_some() && variant_subspaces.is_none() {
            return Err(eyre!(
                "graph '{}' cut group {} has threshold multipliers but no variant/subspace registry",
                graph.name,
                cut_group_id.0,
            ));
        }
        // An accepted cut without an existing threshold has a zero residue, unless its own LU
        // derivative packet is invalid. The residue would divide by that packet, so an invalid
        // one fails here as well instead of passing for an absent counterterm.
        if left_overlap_solutions.is_empty() && right_overlap_solutions.is_empty() {
            if let Some(order) = kinematic_point.first_invalid_cut_packet() {
                evaluation_meta_data.record_threshold_counterterm_error(format!(
                    "LU graph '{}' cut group {} has an invalid cut derivative packet at order {}",
                    graph.name,
                    cut_group_id.0,
                    order + 1,
                ));
                return Ok(LUCountertermEvaluation {
                    total: Complex::new_re(F::from_f64(f64::NAN)),
                    derivatives: Vec::new(),
                    components: None,
                });
            }
            return Ok(LUCountertermEvaluation {
                total: total_result,
                derivatives: Vec::new(),
                components: completed_components,
            });
        }
        let mut threshold_multiplier_workspace = threshold_multipliers.map(|collection| {
            ThresholdMultiplierInputWorkspace::new(collection.layout(), zero.clone())
        });

        for order in 0..kinematic_point.lu_cut_parameter_cache.len() {
            // Every threshold of a side at this LU order adds its counterterm to the same sum, so
            // all their dampers share the edge order of the highest threshold order whose raised
            // poles the side damps.
            let (left_max_threshold_order, right_max_threshold_order) =
                self.damped_threshold_orders(cut_group_id, order + 1);
            let mut pending_components = record_components.then(Vec::new);
            let mut left_evaluations = zero_dual_or_not_complex(order, &zero);

            for (overlap_group_index, solutions_group) in left_overlap_solutions
                .iter()
                .enumerate()
                .take(if only_bias { 0 } else { left_complete })
            {
                for solution in solutions_group {
                    let left_threshold_id =
                        LeftThresholdId::from(solution.esurface_id_for_order(order).0);
                    self.ensure_active_left_threshold(cut_group_id, left_threshold_id)?;

                    let matching_cut_indices = self.evaluators[cut_group_id].integrands
                        [&representation]
                        .left_thresholds_evaluator[left_threshold_id]
                        .keys()
                        .filter(|cut_cff_index| {
                            cut_cff_index.lu_cut_order == Some(order + 1)
                                && cut_cff_index.right_threshold_order.is_none()
                        })
                        .copied()
                        .collect_vec();

                    for cut_cff_index in matching_cut_indices {
                        let variable_indices = variable_indices_from_cut_cff_index(&cut_cff_index);
                        let lu_cut_params =
                            kinematic_point.cut_params_for_cut_cff_index(&cut_cff_index);
                        let sample = solution.rstar_sample_for_cut_cff_index(
                            &cut_cff_index,
                            variable_indices.left_threshold,
                            left_max_threshold_order,
                        );
                        debug!("left threshold parameters");

                        sample.debug_threshold_parameters();
                        let left_threshold_params = sample.threshold_parameters();
                        debug!(
                            "LU left evaluator input: cut_group_id={}, left_threshold_id={}, cut_cff_index={:?}, lu_order={}, r={}, rstar={}",
                            cut_group_id.0,
                            left_threshold_id.0,
                            cut_cff_index,
                            order + 1,
                            left_threshold_params.radius,
                            left_threshold_params.radius_star,
                        );
                        let inverse_transformed_sample = sample.get_inverse_transformed_sample();
                        let detailed_variant_id = detailed_variant_ids
                            .as_ref()
                            .map(|(left, _)| left[left_threshold_id.0]);
                        let multiplier_coefficients = if let Some(workspace) =
                            threshold_multiplier_workspace.as_mut()
                        {
                            let variant_id = variant_subspaces
                                .expect("multiplier registry requires variant subspaces")
                                .left_variant_ids[left_threshold_id];
                            let collection = self.evaluators[cut_group_id]
                                .threshold_multipliers
                                .as_mut()
                                .expect("multiplier workspace requires evaluator collection");
                            let (effective, star) = single_multiplier_context(
                                SingleMultiplierComponent::Local,
                                kinematic_point.representative_sample(),
                                &inverse_transformed_sample,
                            );
                            let local = evaluate_single_multiplier_context(
                                collection,
                                workspace,
                                variant_id,
                                &graph.loop_momentum_basis,
                                masses,
                                param_builder.model_values(),
                                &additional_params,
                                effective,
                                star,
                                evaluation_meta_data,
                            )
                            .with_context(|| {
                                format!(
                                    "Failed to evaluate local multiplier for graph '{}' cut group {} left variant {}",
                                    graph.name, cut_group_id.0, variant_id.0,
                                )
                            })?;
                            let (effective, star) = single_multiplier_context(
                                SingleMultiplierComponent::Integrated,
                                kinematic_point.representative_sample(),
                                &inverse_transformed_sample,
                            );
                            let integrated = evaluate_single_multiplier_context(
                                collection,
                                workspace,
                                variant_id,
                                &graph.loop_momentum_basis,
                                masses,
                                param_builder.model_values(),
                                &additional_params,
                                effective,
                                star,
                                evaluation_meta_data,
                            )
                            .with_context(|| {
                                format!(
                                    "Failed to evaluate integrated multiplier for graph '{}' cut group {} left variant {}",
                                    graph.name, cut_group_id.0, variant_id.0,
                                )
                            })?;
                            let coefficients = SingleMultiplierCoefficients { local, integrated };
                            Some(coefficients)
                        } else if record_components {
                            let one = kinematic_point.representative_sample().one();
                            Some(SingleMultiplierCoefficients {
                                local: one.clone(),
                                integrated: one,
                            })
                        } else {
                            None
                        };

                        if multiplier_coefficients
                            .as_ref()
                            .is_some_and(SingleMultiplierCoefficients::all_zero)
                        {
                            if let Some(pending) = pending_components.as_mut() {
                                let coefficients = multiplier_coefficients.as_ref().unwrap();
                                let variant_id = detailed_variant_id.expect(
                                    "detailed zero multiplier requires a stable left variant ID",
                                );
                                let registry = self.metadata_registry.as_ref().unwrap();
                                for (kind, coefficient) in [
                                    (
                                        ThresholdCountertermComponentKind::Local,
                                        &coefficients.local,
                                    ),
                                    (
                                        ThresholdCountertermComponentKind::Integrated,
                                        &coefficients.integrated,
                                    ),
                                ] {
                                    pending.push(PendingLUCountertermComponent {
                                        component_id: registry.component_id(
                                            Some(cut_group_id),
                                            kind,
                                            &[variant_id],
                                        )?,
                                        occurrence: ThresholdCountertermComponentOccurrence::LocalUnitarity {
                                            overlap_groups: SmallVec::from_slice(&[
                                                overlap_group_index,
                                            ]),
                                            left_threshold_order: cut_cff_index.left_threshold_order,
                                            right_threshold_order: None,
                                            lu_cut_order: cut_cff_index.lu_cut_order,
                                        },
                                        multiplier_values: smallvec![coefficient.clone()],
                                        effective_multiplier: coefficient.clone(),
                                        pass_one: None,
                                    });
                                }
                            }
                            continue;
                        }

                        let params = T::get_parameters(
                            param_builder,
                            (false, false),
                            graph,
                            &inverse_transformed_sample,
                            settings.kinematics.externals.get_helicities(),
                            &additional_params,
                            Some(left_threshold_params),
                            None,
                            Some(&lu_cut_params),
                        );

                        let result_of_this_ct = self.evaluators[cut_group_id]
                            .integrands
                            .get_mut(&representation)
                            .expect("validated generated representation")
                            .left_thresholds_evaluator[left_threshold_id]
                            .get_mut(&cut_cff_index)
                            .unwrap()
                            .evaluate(params, orientations, settings, evaluation_meta_data)
                            .unwrap()
                            .pop()
                            .unwrap();

                        // E-surface channel weights are part of the residue and
                        // retain radial derivatives. Opaque user multipliers are
                        // applied to the completed helper pieces below.
                        let result_of_this_ct = multiply_dual_or_not_complex(
                            result_of_this_ct,
                            &sample.projection.value_of_multi_channeling_factor,
                        );

                        debug!(
                            "result of left threshold evaluator {:?}: {}",
                            cut_cff_index, result_of_this_ct
                        );

                        let helper_evaluation = evaluate_threshold_helper_single(
                            ThresholdHelperEvaluationContext {
                                helper: self.evaluators[cut_group_id]
                                    .threshold_helpers
                                    .left_thresholds[left_threshold_id]
                                    .get_mut(&cut_cff_index)
                                    .unwrap(),
                                cut_cff_index: &cut_cff_index,
                                threshold_result: &result_of_this_ct,
                                outputs: threshold_helper_outputs,
                                evaluation_meta_data,
                            },
                            sample.helper_side(),
                        );
                        if let Some(pending) = pending_components.as_mut() {
                            let helper_completed_pieces = helper_evaluation.into_pieces();
                            let coefficients = multiplier_coefficients
                                .as_ref()
                                .expect("detailed components always materialize identity factors");
                            let variant_id = detailed_variant_id
                                .expect("detailed left component requires a stable variant ID");
                            let registry = self.metadata_registry.as_ref().unwrap();
                            for (kind, piece, coefficient) in [
                                (
                                    ThresholdCountertermComponentKind::Local,
                                    helper_completed_pieces.local,
                                    coefficients.local.clone(),
                                ),
                                (
                                    ThresholdCountertermComponentKind::Integrated,
                                    helper_completed_pieces.integrated,
                                    coefficients.integrated.clone(),
                                ),
                            ] {
                                let pass_one = (!coefficient.is_zero())
                                    .then(|| negate_dual_or_not_complex(piece));
                                pending.push(PendingLUCountertermComponent {
                                    component_id: registry.component_id(
                                        Some(cut_group_id),
                                        kind,
                                        &[variant_id],
                                    )?,
                                    occurrence:
                                        ThresholdCountertermComponentOccurrence::LocalUnitarity {
                                            overlap_groups: SmallVec::from_slice(&[
                                                overlap_group_index,
                                            ]),
                                            left_threshold_order: cut_cff_index
                                                .left_threshold_order,
                                            right_threshold_order: None,
                                            lu_cut_order: cut_cff_index.lu_cut_order,
                                        },
                                    multiplier_values: smallvec![coefficient.clone()],
                                    effective_multiplier: coefficient,
                                    pass_one,
                                });
                            }
                        } else {
                            let helper_completed_result = if let Some(coefficients) =
                                &multiplier_coefficients
                            {
                                weight_single_multiplier_pieces(
                                    helper_evaluation.into_pieces(),
                                    coefficients,
                                    order,
                                    &zero,
                                )
                            } else if threshold_helper_outputs == LUThresholdHelperOutputs::Pieces {
                                let helper_completed_pieces = helper_evaluation.into_pieces();
                                let mut result = helper_completed_pieces.local;
                                result += helper_completed_pieces.integrated;
                                result
                            } else {
                                helper_evaluation.into_legacy()
                            };
                            left_evaluations += helper_completed_result;
                        }
                    }
                }
            }

            let mut right_evaluations = zero_dual_or_not_complex(order, &zero);

            for (overlap_group_index, solutions_group) in right_overlap_solutions
                .iter()
                .enumerate()
                .take(if only_bias { 0 } else { right_complete })
            {
                for solution in solutions_group {
                    let right_threshold_id =
                        RightThresholdId::from(solution.esurface_id_for_order(order).0);
                    self.ensure_active_right_threshold(cut_group_id, right_threshold_id)?;

                    let matching_cut_indices = self.evaluators[cut_group_id].integrands
                        [&representation]
                        .right_thresholds_evaluator[right_threshold_id]
                        .keys()
                        .filter(|cut_cff_index| {
                            cut_cff_index.lu_cut_order == Some(order + 1)
                                && cut_cff_index.left_threshold_order.is_none()
                        })
                        .copied()
                        .collect_vec();

                    for cut_cff_index in matching_cut_indices {
                        let variable_indices = variable_indices_from_cut_cff_index(&cut_cff_index);
                        let lu_cut_params =
                            kinematic_point.cut_params_for_cut_cff_index(&cut_cff_index);
                        let sample = solution.rstar_sample_for_cut_cff_index(
                            &cut_cff_index,
                            variable_indices.right_threshold,
                            right_max_threshold_order,
                        );
                        debug!("right threshold parameters");
                        sample.debug_threshold_parameters();
                        let right_threshold_params = sample.threshold_parameters();
                        debug!(
                            "LU right evaluator input: cut_group_id={}, right_threshold_id={}, cut_cff_index={:?}, lu_order={}, r={}, rstar={}",
                            cut_group_id.0,
                            right_threshold_id.0,
                            cut_cff_index,
                            order + 1,
                            right_threshold_params.radius,
                            right_threshold_params.radius_star,
                        );
                        let inverse_transformed_sample = sample.get_inverse_transformed_sample();
                        let detailed_variant_id = detailed_variant_ids
                            .as_ref()
                            .map(|(_, right)| right[right_threshold_id.0]);
                        let multiplier_coefficients = if let Some(workspace) =
                            threshold_multiplier_workspace.as_mut()
                        {
                            let variant_id = variant_subspaces
                                .expect("multiplier registry requires variant subspaces")
                                .right_variant_ids[right_threshold_id];
                            let collection = self.evaluators[cut_group_id]
                                .threshold_multipliers
                                .as_mut()
                                .expect("multiplier workspace requires evaluator collection");
                            let (effective, star) = single_multiplier_context(
                                SingleMultiplierComponent::Local,
                                kinematic_point.representative_sample(),
                                &inverse_transformed_sample,
                            );
                            let local = evaluate_single_multiplier_context(
                                collection,
                                workspace,
                                variant_id,
                                &graph.loop_momentum_basis,
                                masses,
                                param_builder.model_values(),
                                &additional_params,
                                effective,
                                star,
                                evaluation_meta_data,
                            )
                            .with_context(|| {
                                format!(
                                    "Failed to evaluate local multiplier for graph '{}' cut group {} right variant {}",
                                    graph.name, cut_group_id.0, variant_id.0,
                                )
                            })?;
                            let (effective, star) = single_multiplier_context(
                                SingleMultiplierComponent::Integrated,
                                kinematic_point.representative_sample(),
                                &inverse_transformed_sample,
                            );
                            let integrated = evaluate_single_multiplier_context(
                                collection,
                                workspace,
                                variant_id,
                                &graph.loop_momentum_basis,
                                masses,
                                param_builder.model_values(),
                                &additional_params,
                                effective,
                                star,
                                evaluation_meta_data,
                            )
                            .with_context(|| {
                                format!(
                                    "Failed to evaluate integrated multiplier for graph '{}' cut group {} right variant {}",
                                    graph.name, cut_group_id.0, variant_id.0,
                                )
                            })?;
                            let coefficients = SingleMultiplierCoefficients { local, integrated };
                            Some(coefficients)
                        } else if record_components {
                            let one = kinematic_point.representative_sample().one();
                            Some(SingleMultiplierCoefficients {
                                local: one.clone(),
                                integrated: one,
                            })
                        } else {
                            None
                        };

                        if multiplier_coefficients
                            .as_ref()
                            .is_some_and(SingleMultiplierCoefficients::all_zero)
                        {
                            if let Some(pending) = pending_components.as_mut() {
                                let coefficients = multiplier_coefficients.as_ref().unwrap();
                                let variant_id = detailed_variant_id.expect(
                                    "detailed zero multiplier requires a stable right variant ID",
                                );
                                let registry = self.metadata_registry.as_ref().unwrap();
                                for (kind, coefficient) in [
                                    (
                                        ThresholdCountertermComponentKind::Local,
                                        &coefficients.local,
                                    ),
                                    (
                                        ThresholdCountertermComponentKind::Integrated,
                                        &coefficients.integrated,
                                    ),
                                ] {
                                    pending.push(PendingLUCountertermComponent {
                                        component_id: registry.component_id(
                                            Some(cut_group_id),
                                            kind,
                                            &[variant_id],
                                        )?,
                                        occurrence: ThresholdCountertermComponentOccurrence::LocalUnitarity {
                                            overlap_groups: SmallVec::from_slice(&[
                                                overlap_group_index,
                                            ]),
                                            left_threshold_order: None,
                                            right_threshold_order: cut_cff_index.right_threshold_order,
                                            lu_cut_order: cut_cff_index.lu_cut_order,
                                        },
                                        multiplier_values: smallvec![coefficient.clone()],
                                        effective_multiplier: coefficient.clone(),
                                        pass_one: None,
                                    });
                                }
                            }
                            continue;
                        }

                        let params = T::get_parameters(
                            param_builder,
                            (false, false),
                            graph,
                            &inverse_transformed_sample,
                            settings.kinematics.externals.get_helicities(),
                            &additional_params,
                            None,
                            Some(right_threshold_params),
                            Some(&lu_cut_params),
                        );

                        let result_of_this_ct = self.evaluators[cut_group_id]
                            .integrands
                            .get_mut(&representation)
                            .expect("validated generated representation")
                            .right_thresholds_evaluator[right_threshold_id]
                            .get_mut(&cut_cff_index)
                            .unwrap()
                            .evaluate(params, orientations, settings, evaluation_meta_data)
                            .unwrap()
                            .pop()
                            .unwrap();

                        // E-surface channel weights are part of the residue and
                        // retain radial derivatives. Opaque user multipliers are
                        // applied to the completed helper pieces below.
                        let result_of_this_ct = multiply_dual_or_not_complex(
                            result_of_this_ct,
                            &sample.projection.value_of_multi_channeling_factor,
                        );

                        debug!(
                            "result of right threshold evaluator {:?}: {}",
                            cut_cff_index, result_of_this_ct
                        );

                        let helper_evaluation = evaluate_threshold_helper_single(
                            ThresholdHelperEvaluationContext {
                                helper: self.evaluators[cut_group_id]
                                    .threshold_helpers
                                    .right_thresholds[right_threshold_id]
                                    .get_mut(&cut_cff_index)
                                    .unwrap(),
                                cut_cff_index: &cut_cff_index,
                                threshold_result: &result_of_this_ct,
                                outputs: threshold_helper_outputs,
                                evaluation_meta_data,
                            },
                            sample.helper_side(),
                        );
                        if let Some(pending) = pending_components.as_mut() {
                            let helper_completed_pieces = helper_evaluation.into_pieces();
                            let coefficients = multiplier_coefficients
                                .as_ref()
                                .expect("detailed components always materialize identity factors");
                            let variant_id = detailed_variant_id
                                .expect("detailed right component requires a stable variant ID");
                            let registry = self.metadata_registry.as_ref().unwrap();
                            for (kind, piece, coefficient) in [
                                (
                                    ThresholdCountertermComponentKind::Local,
                                    helper_completed_pieces.local,
                                    coefficients.local.clone(),
                                ),
                                (
                                    ThresholdCountertermComponentKind::Integrated,
                                    helper_completed_pieces.integrated,
                                    coefficients.integrated.clone(),
                                ),
                            ] {
                                let pass_one = (!coefficient.is_zero())
                                    .then(|| negate_dual_or_not_complex(piece));
                                pending.push(PendingLUCountertermComponent {
                                    component_id: registry.component_id(
                                        Some(cut_group_id),
                                        kind,
                                        &[variant_id],
                                    )?,
                                    occurrence:
                                        ThresholdCountertermComponentOccurrence::LocalUnitarity {
                                            overlap_groups: SmallVec::from_slice(&[
                                                overlap_group_index,
                                            ]),
                                            left_threshold_order: None,
                                            right_threshold_order: cut_cff_index
                                                .right_threshold_order,
                                            lu_cut_order: cut_cff_index.lu_cut_order,
                                        },
                                    multiplier_values: smallvec![coefficient.clone()],
                                    effective_multiplier: coefficient,
                                    pass_one,
                                });
                            }
                        } else {
                            let helper_completed_result = if let Some(coefficients) =
                                &multiplier_coefficients
                            {
                                weight_single_multiplier_pieces(
                                    helper_evaluation.into_pieces(),
                                    coefficients,
                                    order,
                                    &zero,
                                )
                            } else if threshold_helper_outputs == LUThresholdHelperOutputs::Pieces {
                                let helper_completed_pieces = helper_evaluation.into_pieces();
                                let mut result = helper_completed_pieces.local;
                                result += helper_completed_pieces.integrated;
                                result
                            } else {
                                helper_evaluation.into_legacy()
                            };
                            right_evaluations += helper_completed_result;
                        }
                    }
                }
            }

            let mut cartesian_product_result = zero_dual_or_not_complex(order, &zero);

            for (left_overlap_group_index, left_solutions_group) in
                left_overlap_solutions.iter().enumerate()
            {
                for left_solution in left_solutions_group {
                    let left_threshold_id =
                        LeftThresholdId::from(left_solution.esurface_id_for_order(order).0);
                    for (right_overlap_group_index, right_solutions_group) in
                        right_overlap_solutions.iter().enumerate()
                    {
                        // Signs of the products, see [`ProductMode`].
                        let own_factors = usize::from(left_overlap_group_index >= left_complete)
                            + usize::from(right_overlap_group_index >= right_complete);
                        let is_negative = match own_factors {
                            0 if has_own_centers && !only_bias => continue,
                            0 => false,
                            1 => only_bias,
                            _ => !only_bias,
                        };
                        for right_solution in right_solutions_group {
                            let iterated_index = (
                                left_threshold_id,
                                RightThresholdId::from(
                                    right_solution.esurface_id_for_order(order).0,
                                ),
                            );
                            self.ensure_active_iterated_threshold(cut_group_id, iterated_index)?;

                            let matching_cut_indices = self.evaluators[cut_group_id].integrands
                                [&representation]
                                .iterated_evaluator[iterated_index]
                                .keys()
                                .filter(|cut_cff_index| {
                                    cut_cff_index.lu_cut_order == Some(order + 1)
                                })
                                .copied()
                                .collect_vec();

                            for cut_cff_index in matching_cut_indices {
                                let variable_indices =
                                    variable_indices_from_cut_cff_index(&cut_cff_index);
                                let lu_cut_params =
                                    kinematic_point.cut_params_for_cut_cff_index(&cut_cff_index);
                                let sample_left = left_solution.rstar_sample_for_cut_cff_index(
                                    &cut_cff_index,
                                    variable_indices.left_threshold,
                                    left_max_threshold_order,
                                );
                                let sample_right = right_solution.rstar_sample_for_cut_cff_index(
                                    &cut_cff_index,
                                    variable_indices.right_threshold,
                                    right_max_threshold_order,
                                );

                                let left_threshold_params = sample_left.threshold_parameters();
                                let right_threshold_params = sample_right.threshold_parameters();
                                debug!(
                                    "LU iterated evaluator input: cut_group_id={}, left_threshold_id={}, right_threshold_id={}, cut_cff_index={:?}, lu_order={}, left_r={}, left_rstar={}, right_r={}, right_rstar={}",
                                    cut_group_id.0,
                                    iterated_index.0.0,
                                    iterated_index.1.0,
                                    cut_cff_index,
                                    order + 1,
                                    left_threshold_params.radius,
                                    left_threshold_params.radius_star,
                                    right_threshold_params.radius,
                                    right_threshold_params.radius_star,
                                );
                                let inverse_transformed_momentum_sample =
                                    merge_and_inverse_transform(
                                        &sample_left,
                                        &sample_right,
                                        &cut_cff_index,
                                    );
                                let detailed_pair_variant_ids =
                                    detailed_variant_ids.as_ref().map(|(left, right)| {
                                        (left[iterated_index.0.0], right[iterated_index.1.0])
                                    });
                                let multiplier_coefficients = if let Some(workspace) =
                                    threshold_multiplier_workspace.as_mut()
                                {
                                    let variant_subspaces = variant_subspaces
                                        .expect("multiplier registry requires variant subspaces");
                                    let left_variant_id =
                                        variant_subspaces.left_variant_ids[iterated_index.0];
                                    let right_variant_id =
                                        variant_subspaces.right_variant_ids[iterated_index.1];
                                    let left_root = sample_left.get_inverse_transformed_sample();
                                    let right_root = sample_right.get_inverse_transformed_sample();
                                    let collection = self.evaluators[cut_group_id]
                                        .threshold_multipliers
                                        .as_mut()
                                        .expect(
                                            "multiplier workspace requires evaluator collection",
                                        );

                                    let (effective, star) = iterated_multiplier_context(
                                        IteratedMultiplierComponent::LocalLocal,
                                        kinematic_point.representative_sample(),
                                        &left_root,
                                        &right_root,
                                        &inverse_transformed_momentum_sample,
                                    );
                                    let (left, right) = evaluate_pair_multiplier_context(
                                        collection,
                                        workspace,
                                        left_variant_id,
                                        right_variant_id,
                                        &graph.loop_momentum_basis,
                                        masses,
                                        param_builder.model_values(),
                                        &additional_params,
                                        effective,
                                        star,
                                        evaluation_meta_data,
                                    )
                                    .with_context(|| {
                                        format!(
                                            "Failed to evaluate LL multipliers for graph '{}' cut group {} variants ({}, {})",
                                            graph.name,
                                            cut_group_id.0,
                                            left_variant_id.0,
                                            right_variant_id.0,
                                        )
                                    })?;
                                    let local_local = PairMultiplierCoefficient { left, right };

                                    let (effective, star) = iterated_multiplier_context(
                                        IteratedMultiplierComponent::IntegratedLocal,
                                        kinematic_point.representative_sample(),
                                        &left_root,
                                        &right_root,
                                        &inverse_transformed_momentum_sample,
                                    );
                                    let (left, right) = evaluate_pair_multiplier_context(
                                        collection,
                                        workspace,
                                        left_variant_id,
                                        right_variant_id,
                                        &graph.loop_momentum_basis,
                                        masses,
                                        param_builder.model_values(),
                                        &additional_params,
                                        effective,
                                        star,
                                        evaluation_meta_data,
                                    )
                                    .with_context(|| {
                                        format!(
                                            "Failed to evaluate IL multipliers for graph '{}' cut group {} variants ({}, {})",
                                            graph.name,
                                            cut_group_id.0,
                                            left_variant_id.0,
                                            right_variant_id.0,
                                        )
                                    })?;
                                    let integrated_local =
                                        PairMultiplierCoefficient { left, right };

                                    let (effective, star) = iterated_multiplier_context(
                                        IteratedMultiplierComponent::LocalIntegrated,
                                        kinematic_point.representative_sample(),
                                        &left_root,
                                        &right_root,
                                        &inverse_transformed_momentum_sample,
                                    );
                                    let (left, right) = evaluate_pair_multiplier_context(
                                        collection,
                                        workspace,
                                        left_variant_id,
                                        right_variant_id,
                                        &graph.loop_momentum_basis,
                                        masses,
                                        param_builder.model_values(),
                                        &additional_params,
                                        effective,
                                        star,
                                        evaluation_meta_data,
                                    )
                                    .with_context(|| {
                                        format!(
                                            "Failed to evaluate LI multipliers for graph '{}' cut group {} variants ({}, {})",
                                            graph.name,
                                            cut_group_id.0,
                                            left_variant_id.0,
                                            right_variant_id.0,
                                        )
                                    })?;
                                    let local_integrated =
                                        PairMultiplierCoefficient { left, right };

                                    let (effective, star) = iterated_multiplier_context(
                                        IteratedMultiplierComponent::IntegratedIntegrated,
                                        kinematic_point.representative_sample(),
                                        &left_root,
                                        &right_root,
                                        &inverse_transformed_momentum_sample,
                                    );
                                    let (left, right) = evaluate_pair_multiplier_context(
                                        collection,
                                        workspace,
                                        left_variant_id,
                                        right_variant_id,
                                        &graph.loop_momentum_basis,
                                        masses,
                                        param_builder.model_values(),
                                        &additional_params,
                                        effective,
                                        star,
                                        evaluation_meta_data,
                                    )
                                    .with_context(|| {
                                        format!(
                                            "Failed to evaluate II multipliers for graph '{}' cut group {} variants ({}, {})",
                                            graph.name,
                                            cut_group_id.0,
                                            left_variant_id.0,
                                            right_variant_id.0,
                                        )
                                    })?;
                                    let integrated_integrated =
                                        PairMultiplierCoefficient { left, right };

                                    let coefficients = IteratedMultiplierCoefficients {
                                        local_local,
                                        local_integrated,
                                        integrated_local,
                                        integrated_integrated,
                                    };
                                    Some(coefficients)
                                } else if record_components {
                                    let one = kinematic_point.representative_sample().one();
                                    let identity = || PairMultiplierCoefficient {
                                        left: one.clone(),
                                        right: one.clone(),
                                    };
                                    Some(IteratedMultiplierCoefficients {
                                        local_local: identity(),
                                        local_integrated: identity(),
                                        integrated_local: identity(),
                                        integrated_integrated: identity(),
                                    })
                                } else {
                                    None
                                };

                                if multiplier_coefficients
                                    .as_ref()
                                    .is_some_and(IteratedMultiplierCoefficients::all_zero)
                                {
                                    if let Some(pending) = pending_components.as_mut() {
                                        let coefficients =
                                            multiplier_coefficients.as_ref().unwrap();
                                        let (left_variant_id, right_variant_id) =
                                            detailed_pair_variant_ids.expect(
                                                "detailed zero multipliers require stable pair variant IDs",
                                            );
                                        let registry = self.metadata_registry.as_ref().unwrap();
                                        for (kind, coefficient) in [
                                            (
                                                ThresholdCountertermComponentKind::LocalLocal,
                                                &coefficients.local_local,
                                            ),
                                            (
                                                ThresholdCountertermComponentKind::LocalIntegrated,
                                                &coefficients.local_integrated,
                                            ),
                                            (
                                                ThresholdCountertermComponentKind::IntegratedLocal,
                                                &coefficients.integrated_local,
                                            ),
                                            (
                                                ThresholdCountertermComponentKind::IntegratedIntegrated,
                                                &coefficients.integrated_integrated,
                                            ),
                                        ] {
                                            pending.push(PendingLUCountertermComponent {
                                                component_id: registry.component_id(
                                                    Some(cut_group_id),
                                                    kind,
                                                    &[left_variant_id, right_variant_id],
                                                )?,
                                                occurrence: ThresholdCountertermComponentOccurrence::LocalUnitarity {
                                                    overlap_groups: SmallVec::from_slice(&[
                                                        left_overlap_group_index,
                                                        right_overlap_group_index,
                                                    ]),
                                                    left_threshold_order: cut_cff_index.left_threshold_order,
                                                    right_threshold_order: cut_cff_index.right_threshold_order,
                                                    lu_cut_order: cut_cff_index.lu_cut_order,
                                                },
                                                multiplier_values: smallvec![
                                                    coefficient.left.clone(),
                                                    coefficient.right.clone(),
                                                ],
                                                effective_multiplier: coefficient.effective(),
                                                pass_one: None,
                                            });
                                        }
                                    }
                                    continue;
                                }

                                let multi_channeling_factor = multiply_dual_or_not_complex(
                                    sample_left
                                        .projection
                                        .value_of_multi_channeling_factor
                                        .clone(),
                                    &sample_right.projection.value_of_multi_channeling_factor,
                                );

                                let params = T::get_parameters(
                                    param_builder,
                                    (false, false),
                                    graph,
                                    &inverse_transformed_momentum_sample,
                                    settings.kinematics.externals.get_helicities(),
                                    &additional_params,
                                    Some(left_threshold_params),
                                    Some(right_threshold_params),
                                    Some(&lu_cut_params),
                                );

                                let result_of_this_ct = self.evaluators[cut_group_id]
                                    .integrands
                                    .get_mut(&representation)
                                    .expect("validated generated representation")
                                    .iterated_evaluator[iterated_index]
                                    .get_mut(&cut_cff_index)
                                    .unwrap()
                                    .evaluate(params, orientations, settings, evaluation_meta_data)
                                    .unwrap()
                                    .pop()
                                    .unwrap();

                                let result_of_this_ct = multiply_dual_or_not_complex(
                                    result_of_this_ct,
                                    &multi_channeling_factor,
                                );
                                let helper_evaluation = evaluate_threshold_helper_iterated(
                                    ThresholdHelperEvaluationContext {
                                        helper: self.evaluators[cut_group_id]
                                            .threshold_helpers
                                            .iterated[iterated_index]
                                            .get_mut(&cut_cff_index)
                                            .unwrap(),
                                        cut_cff_index: &cut_cff_index,
                                        threshold_result: &result_of_this_ct,
                                        outputs: threshold_helper_outputs,
                                        evaluation_meta_data,
                                    },
                                    sample_left.helper_side(),
                                    sample_right.helper_side(),
                                );
                                if let Some(pending) = pending_components.as_mut() {
                                    let helper_completed_pieces = helper_evaluation.into_pieces();
                                    let coefficients = multiplier_coefficients.as_ref().expect(
                                        "detailed components always materialize identity factors",
                                    );
                                    let (left_variant_id, right_variant_id) =
                                        detailed_pair_variant_ids.expect(
                                            "detailed pair component requires stable variant IDs",
                                        );
                                    let registry = self.metadata_registry.as_ref().unwrap();
                                    for (kind, piece, coefficient) in [
                                        (
                                            ThresholdCountertermComponentKind::LocalLocal,
                                            helper_completed_pieces.local_local,
                                            &coefficients.local_local,
                                        ),
                                        (
                                            ThresholdCountertermComponentKind::LocalIntegrated,
                                            helper_completed_pieces.local_integrated,
                                            &coefficients.local_integrated,
                                        ),
                                        (
                                            ThresholdCountertermComponentKind::IntegratedLocal,
                                            helper_completed_pieces.integrated_local,
                                            &coefficients.integrated_local,
                                        ),
                                        (
                                            ThresholdCountertermComponentKind::IntegratedIntegrated,
                                            helper_completed_pieces.integrated_integrated,
                                            &coefficients.integrated_integrated,
                                        ),
                                    ] {
                                        let pass_one = (!coefficient.is_zero()).then_some(piece);
                                        pending.push(PendingLUCountertermComponent {
                                            component_id: registry.component_id(
                                                Some(cut_group_id),
                                                kind,
                                                &[left_variant_id, right_variant_id],
                                            )?,
                                            occurrence: ThresholdCountertermComponentOccurrence::LocalUnitarity {
                                                overlap_groups: SmallVec::from_slice(&[
                                                    left_overlap_group_index,
                                                    right_overlap_group_index,
                                                ]),
                                                left_threshold_order: cut_cff_index.left_threshold_order,
                                                right_threshold_order: cut_cff_index.right_threshold_order,
                                                lu_cut_order: cut_cff_index.lu_cut_order,
                                            },
                                            multiplier_values: smallvec![
                                                coefficient.left.clone(),
                                                coefficient.right.clone(),
                                            ],
                                            effective_multiplier: coefficient.effective(),
                                            pass_one,
                                        });
                                    }
                                } else {
                                    let helper_completed_result =
                                        if let Some(coefficients) = &multiplier_coefficients {
                                            weight_iterated_multiplier_pieces(
                                                helper_evaluation.into_pieces(),
                                                coefficients,
                                                order,
                                                &zero,
                                            )
                                        } else if threshold_helper_outputs
                                            == LUThresholdHelperOutputs::Pieces
                                        {
                                            let helper_completed_pieces =
                                                helper_evaluation.into_pieces();
                                            let mut result = helper_completed_pieces.local_local;
                                            result += helper_completed_pieces.local_integrated;
                                            result += helper_completed_pieces.integrated_local;
                                            result += helper_completed_pieces.integrated_integrated;
                                            result
                                        } else {
                                            helper_evaluation.into_legacy()
                                        };

                                    cartesian_product_result += if is_negative {
                                        negate_dual_or_not_complex(helper_completed_result)
                                    } else {
                                        helper_completed_result
                                    };
                                }
                            }
                        }
                    }
                }
            }

            let cut_esurface = kinematic_point.cut_esurface_for_order(order);
            if let Some(pending_components) = pending_components {
                let completed_components = completed_components
                    .as_mut()
                    .expect("detailed pending components require completed storage");
                for component in pending_components {
                    if let Some(DualOrNot::Dual(pass_one)) = &component.pass_one {
                        let multiplier = Complex::new_re(component.effective_multiplier.clone());
                        for power in 1..=order.min(derivatives.len()) {
                            let residue = self.evaluators[cut_group_id]
                                .evaluate_residue_from_esurface(
                                    cut_group_id,
                                    order,
                                    DualOrNot::Dual(times_power_of_t(pass_one, power)),
                                    cut_esurface,
                                    evaluation_meta_data,
                                );
                            derivatives[power - 1] += residue * &multiplier;
                        }
                    }
                    let (weighted, completed) = component.finish(&zero, |pass_one| {
                        self.evaluators[cut_group_id].evaluate_residue_from_esurface(
                            cut_group_id,
                            order,
                            pass_one,
                            cut_esurface,
                            evaluation_meta_data,
                        )
                    });
                    total_result += weighted;
                    completed_components.push(completed);
                }
            } else {
                let mut pass_one_result = left_evaluations;
                pass_one_result += right_evaluations;
                pass_one_result += negate_dual_or_not_complex(cartesian_product_result);
                let pass_one_result = negate_dual_or_not_complex(pass_one_result);
                if let DualOrNot::Dual(pass_one) = &pass_one_result {
                    for power in 1..=order.min(derivatives.len()) {
                        derivatives[power - 1] += self.evaluators[cut_group_id]
                            .evaluate_residue_from_esurface(
                                cut_group_id,
                                order,
                                DualOrNot::Dual(times_power_of_t(pass_one, power)),
                                cut_esurface,
                                evaluation_meta_data,
                            );
                    }
                }
                total_result += self.evaluators[cut_group_id].evaluate_residue_from_esurface(
                    cut_group_id,
                    order,
                    pass_one_result,
                    cut_esurface,
                    evaluation_meta_data,
                );
            }
        }

        Ok(LUCountertermEvaluation {
            total: total_result,
            derivatives,
            components: completed_components,
        })
    }
}

struct CounterTermBuilder<'a, T: FloatLike> {
    overlap_structure: &'a OverlapStructure,
    real_mass_vector: &'a EdgeVec<F<T>>,
    e_cm: F<T>,
    graph: &'a Graph,
    subspace: &'a SubspaceData,
    threshold_subspaces: Option<&'a [SubspaceData]>,
    all_lmbs: &'a TiVec<LmbIndex, LoopMomentumBasis>,
    settings: &'a RuntimeSettings,
    esurface_collection: &'a EsurfaceCollection,
    /// The solved cut in each parent basis used by an existing threshold of this side.
    transformed_kinematic_points: BTreeMap<LmbIndex, LUCTKinematicPoint<T>>,
    probe_rotation: &'a Rotation,
    cut_group_id: CutGroupId,
    shared_groups: &'a [(Arc<ThresholdSolveGroup<T>>, usize)],
}

impl<'a, T: FloatLike> CounterTermBuilder<'a, T> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        graph: &'a Graph,
        settings: &'a RuntimeSettings,
        esurface_collection: &'a EsurfaceCollection,
        kinematic_point: &LUCTKinematicPoint<T>,
        overlap_structure: &'a OverlapStructure,
        masses: &'a EdgeVec<F<T>>,
        all_lmbs: &'a TiVec<LmbIndex, LoopMomentumBasis>,
        subspace: &'a SubspaceData,
        threshold_subspaces: Option<&'a [SubspaceData]>,
        probe_rotation: &'a Rotation,
        cut_group_id: CutGroupId,
        shared_groups: &'a [(Arc<ThresholdSolveGroup<T>>, usize)],
    ) -> Self {
        let mut transformed_kinematic_points = BTreeMap::new();
        for &surface in &overlap_structure.existing_esurfaces {
            let parent = threshold_subspaces
                .map_or(subspace, |subspaces| &subspaces[surface.0])
                .parent_lmb_index();
            transformed_kinematic_points
                .entry(parent)
                .or_insert_with(|| {
                    kinematic_point.lmb_transform(&graph.loop_momentum_basis, &all_lmbs[parent])
                });
        }
        Self {
            real_mass_vector: masses,
            e_cm: F::from_f64(settings.kinematics.e_cm),
            graph,
            settings,
            esurface_collection,
            overlap_structure,
            transformed_kinematic_points,
            all_lmbs,
            subspace,
            threshold_subspaces,
            probe_rotation,
            cut_group_id,
            shared_groups,
        }
    }

    fn threshold_subspace(&self, esurface_id: EsurfaceID) -> &SubspaceData {
        self.threshold_subspaces
            .map_or(self.subspace, |subspaces| &subspaces[esurface_id.0])
    }

    fn new_overlap_builder(
        &'a self,
        group_index: usize,
        selected_esurface: EsurfaceID,
    ) -> OverlapBuilder<'a, T> {
        let subspace = self.threshold_subspace(selected_esurface);
        let (shared_group, shared_center) = &self.shared_groups[group_index];
        let transformed_kinematic_point = self
            .transformed_kinematic_points
            .get(&subspace.parent_lmb_index())
            .expect("every existing threshold prepared its parent-basis kinematics");
        // A center has only active coordinates. Copy by defining edge instead of
        // transforming its artificial zero complement as a physical sample.
        let mut center = transformed_kinematic_point
            .representative_sample()
            .loop_moms()
            .clone();
        for momentum in center.0.iter_mut() {
            *momentum = ThreeMomentum::new(self.e_cm.zero(), self.e_cm.zero(), self.e_cm.zero());
        }
        let shared_lmb = shared_group.subspace.get_lmb(self.all_lmbs);
        for target_index in subspace.iter_lmb_indices() {
            let edge = subspace.get_lmb(self.all_lmbs).loop_edges[target_index];
            let source_index = shared_lmb
                .loop_edges
                .iter_enumerated()
                .find_map(|(index, &candidate)| (candidate == edge).then_some(index))
                .expect("compatible solve group has the same defining edges");
            center[target_index] = shared_group.overlap.overlap_groups[*shared_center].center
                [source_index]
                .map(&|value| F(T::from_f64_exact_binary(value.0)))
                .rotate(self.probe_rotation);
        }
        let shifted_loop_momenta = transformed_kinematic_point
            .representative_sample()
            .loop_moms()
            - &center;
        let radius = shifted_loop_momenta
            .hyper_radius_squared(subspace.as_subspace_simple())
            .sqrt();
        OverlapBuilder {
            counterterm_builder: self,
            subspace,
            center,
            shifted_loop_momenta,
            radius,
            transformed_kinematic_point,
            shared_group,
            shared_center: *shared_center,
        }
    }
}

struct OverlapBuilder<'a, T: FloatLike> {
    counterterm_builder: &'a CounterTermBuilder<'a, T>,
    subspace: &'a SubspaceData,
    /// Canonical identity-frame centers are promoted exactly and rotated natively
    /// once; only active coordinates move to this threshold's native parent LMB.
    center: LoopMomenta<F<T>>,
    shifted_loop_momenta: LoopMomenta<F<T>>,
    radius: F<T>,
    transformed_kinematic_point: &'a LUCTKinematicPoint<T>,
    shared_group: &'a ThresholdSolveGroup<T>,
    shared_center: usize,
}

impl<'a, T: FloatLike> OverlapBuilder<'a, T> {
    fn new_esurface_builder(
        &'a self,
        existing_esurface_id: ExistingEsurfaceId,
    ) -> EsurfaceCTBuilder<'a, T> {
        let esurface_id = self
            .counterterm_builder
            .overlap_structure
            .existing_esurfaces[existing_esurface_id];

        EsurfaceCTBuilder {
            overlap_builder: self,
            _existing_esurface_id: existing_esurface_id,
            esurface: &self.counterterm_builder.esurface_collection[esurface_id],
            esurface_id,
        }
    }
}

const MAX_ITERATIONS: usize = 40;

struct EsurfaceCTBuilder<'a, T: FloatLike> {
    overlap_builder: &'a OverlapBuilder<'a, T>,
    _existing_esurface_id: ExistingEsurfaceId,
    esurface: &'a Esurface,
    esurface_id: EsurfaceID,
}

impl<'a, T: FloatLike> EsurfaceCTBuilder<'a, T> {
    fn solve_rstar(
        self,
        rstar_t_dependence_evaluator: &mut RstarTDependenceEvaluator,
        radial_root_identity: &RadialRootIdentity,
        evaluation_metadata: &mut EvaluationMetaData,
    ) -> Option<RstarSolution<'a, T>> {
        let subspace = self.overlap_builder.subspace;
        let graph = self.overlap_builder.counterterm_builder.graph;
        let lmbs = self.overlap_builder.counterterm_builder.all_lmbs;
        let masses = self.overlap_builder.counterterm_builder.real_mass_vector;

        debug!("subspace: {:?}", subspace);

        let radius = &self.overlap_builder.radius;
        if radius.is_nan() || radius.is_infinite() || radius <= &radius.zero() {
            warn!(%radius, "threshold projection requires a finite positive active displacement");
            return None;
        }
        let representative_sample = self
            .overlap_builder
            .transformed_kinematic_point
            .representative_sample();
        let center_with_fixed_complement = || {
            let mut center = representative_sample.loop_moms().clone();
            for loop_index in subspace.iter_lmb_indices() {
                center[loop_index] = self.overlap_builder.center[loop_index].clone();
            }
            center
        };

        let center_members = self.overlap_builder.shared_group.center_members(
            self.overlap_builder.shared_center,
            lmbs,
            masses,
            self.overlap_builder.counterterm_builder.probe_rotation,
            &self.overlap_builder.counterterm_builder.e_cm,
        );
        let all_center_values_valid = center_members.iter().all(|member| member.is_inside);

        crate::debug_tags!(#integration, #subtraction, #threshold, #inspect, #center;
            stage = "lu_threshold_center_values",
            graph = %graph.name,
            selected_esurface_id = self.esurface_id.0,
            rotation_id = %self.overlap_builder.counterterm_builder.probe_rotation.method,
            center_provenance = "canonical_identity_center_promoted_and_rotated_natively",
            subspace_loop_indices = ?subspace.iter_lmb_indices().collect_vec(),
            file.active_center = %format!("{}", self.overlap_builder.center),
            file.center_with_fixed_complement = %format!("{}", center_with_fixed_complement()),
            file.surface_values = %center_members.iter().join("\n"),
            "LU threshold center values"
        );

        if !all_center_values_valid {
            warn!(
                graph = %graph.name,
                selected_esurface_id = self.esurface_id.0,
                rotation_id = %self.overlap_builder.counterterm_builder.probe_rotation.method,
                center_provenance = "canonical_identity_center_promoted_and_rotated_natively",
                center = %center_with_fixed_complement(),
                surface_values = %center_members.iter().join("; "),
                "refusing to evaluate an LU threshold counterterm with an invalid probe-frame overlap center"
            );
            return None;
        }

        let (raw_alpha_guess, _) = self.esurface.get_radius_guess_subspace(
            &self.overlap_builder.shifted_loop_momenta,
            self.overlap_builder
                .transformed_kinematic_point
                .representative_sample()
                .external_moms(),
            subspace,
            lmbs,
            graph,
            masses,
        );

        let ray = self.esurface.subspace_ray(
            &self.overlap_builder.shifted_loop_momenta,
            &self.overlap_builder.center,
            representative_sample.external_moms(),
            masses,
            subspace,
            lmbs,
            graph,
        );

        let zero = raw_alpha_guess.zero();
        let mut alpha_guess = raw_alpha_guess.clone();
        if alpha_guess.is_nan() || alpha_guess.is_infinite() || alpha_guess <= zero {
            // The existing ray guess now uses the unnormalized displacement,
            // so its root coordinate and this fallback are dimensionless.
            alpha_guess = zero.one();
        }

        debug!("initial alpha guess: {:?}", alpha_guess);

        // Some residual is expected when Newton stagnates at the representable value nearest the
        // root. Direct convergence uses the active precision; the shared diagnostics may also
        // certify a residual-limited higher-precision result against the preceding precision.
        // The routed momenta can exceed `e_cm` by orders of magnitude, so the ray also states the
        // scale of its roundoff.
        let tolerance = F::from_f64(
            self.overlap_builder
                .counterterm_builder
                .settings
                .subtraction
                .radial_root_residual_tolerance,
        );
        let mut solution = match evaluation_metadata
            .radial_root_diagnostics
            .solve_with_magnitude(
                radial_root_identity,
                &zero,
                &alpha_guess,
                |alpha| ray.evaluate(alpha),
                |alpha| ray.summed_magnitude(alpha),
                &tolerance,
                MAX_ITERATIONS,
                64,
                &self.overlap_builder.counterterm_builder.e_cm,
            ) {
            Ok(solution) => solution,
            Err(error) => {
                warn!(
                    graph = %graph.name,
                    esurface_id = self.esurface_id.0,
                    rotation_id = %self.overlap_builder.counterterm_builder.probe_rotation.method,
                    center_provenance = "canonical_identity_center_promoted_and_rotated_natively",
                    raw_alpha_guess = %raw_alpha_guess,
                    alpha_guess = %alpha_guess,
                    error = %error,
                    "refusing to evaluate a threshold counterterm with an invalid alpha solution"
                );
                return None;
            }
        };

        debug!("alpha solution: {:?}", solution);
        let alpha = solution.solution.clone();
        // Diagnostics retain the dimensionless solve and its energy residual.
        // Physical residue interfaces still consume r* and d eta / d r.
        solution.solution *= radius;
        solution.derivative_at_solution /= radius;
        if [&solution.solution, &solution.derivative_at_solution]
            .iter()
            .any(|value| value.is_nan() || value.is_infinite() || **value <= zero)
        {
            warn!(%alpha, %radius, "threshold radial solution is not representable");
            return None;
        }

        let alpha_t_dependence = if rstar_t_dependence_evaluator.supports_t_derivatives() {
            let t_star = match &self
                .overlap_builder
                .transformed_kinematic_point
                .non_dual_cut_params()
                .tstar
            {
                DualOrNot::NonDual(t_star) => t_star.clone(),
                DualOrNot::Dual(_) => {
                    unreachable!("representative LU cut parameters must stay non-dual")
                }
            };

            Some(
                rstar_t_dependence_evaluator.evaluate_alpha(
                    RstarTDependenceInput {
                        t_star: &t_star,
                        alpha: &alpha,
                        overlap_center: &self.overlap_builder.center,
                        subspace,
                        unrescaled_momentum_sample: self
                            .overlap_builder
                            .transformed_kinematic_point
                            .unrescaled_sample(),
                        representative_sample,
                        masses,
                        threshold_esurface: self.esurface,
                        lmb: &self
                            .overlap_builder
                            .counterterm_builder
                            .graph
                            .loop_momentum_basis,
                        all_lmbs: lmbs,
                    },
                    evaluation_metadata,
                ),
            )
        } else {
            None
        };

        Some(RstarSolution {
            esurface_ct_builder: self,
            solution,
            alpha,
            alpha_t_dependence,
            leading_star: OnceCell::new(),
        })
    }
}

struct RstarSolution<'a, T: FloatLike> {
    esurface_ct_builder: EsurfaceCTBuilder<'a, T>,
    solution: NewtonIterationResult<T>,
    /// Authoritative dimensionless projection; physical radii are derived from it.
    alpha: F<T>,
    alpha_t_dependence: Option<HyperDual<F<T>>>,
    /// The order-zero star without threshold derivatives. Every iterated partner reuses it.
    leading_star: OnceCell<RstarProjection<T>>,
}

struct DualRstarGeometry<T: FloatLike> {
    radius: HyperDual<F<T>>,
    radius_star: HyperDual<F<T>>,
    esurface_derivative: HyperDual<F<T>>,
    rstar_loop_momenta: LoopMomenta<HyperDual<F<T>>>,
    external_moms: ExternalFourMomenta<HyperDual<F<T>>>,
}

impl<'a, T: FloatLike> RstarSolution<'a, T> {
    fn subspace(&self) -> &SubspaceData {
        self.esurface_ct_builder.overlap_builder.subspace
    }

    fn max_supported_order(&self) -> usize {
        self.alpha_t_dependence
            .as_ref()
            .map(|dual| dual.values.len().saturating_sub(1))
            .unwrap_or(0)
    }

    fn base_rstar_loop_momenta(&self) -> LoopMomenta<F<T>> {
        let subspace = self.subspace();

        &self
            .esurface_ct_builder
            .overlap_builder
            .shifted_loop_momenta
            .rescale(&self.alpha, subspace.as_subspace_simple())
            + &self.esurface_ct_builder.overlap_builder.center
    }

    fn truncated_alpha_solution(&self, order: usize) -> HyperDual<F<T>> {
        let dual_solution = self
            .alpha_t_dependence
            .as_ref()
            .expect("higher-order LU threshold evaluation requires cached alpha(t)");
        HyperDual::from_values(
            simple_n_deriv_shape(order),
            dual_solution.values[..=order].to_vec(),
        )
    }

    fn embedded_truncated_alpha_solution(&self, cut_cff_index: &CutCFFIndex) -> HyperDual<F<T>> {
        let lu_order = cut_cff_index
            .lu_cut_order
            .expect("mixed LU geometry requires lu_cut_order")
            - 1;
        let target_shape = shape_from_cut_cff_index(cut_cff_index)
            .map(HyperDual::new)
            .expect("mixed LU geometry requires a dual shape");
        let t_variable = variable_indices_from_cut_cff_index(cut_cff_index).lu_cut;
        let t_dual = if lu_order == 0 {
            HyperDual::from_values(simple_n_deriv_shape(0), vec![self.alpha.clone()])
        } else {
            self.truncated_alpha_solution(lu_order)
        };

        embed_t_dual_in_target_shape(&t_dual, &target_shape, t_variable)
    }

    /// Require the cached root and momentum derivatives consumed at this LU order.
    fn derivative_source_for_order(
        &self,
        order: usize,
    ) -> (&MomentumSample<T>, &LoopMomenta<HyperDual<F<T>>>) {
        assert!(
            order <= self.max_supported_order(),
            "requested LU threshold derivative order {} but only {} orders are cached",
            order,
            self.max_supported_order()
        );
        let source_sample = self
            .esurface_ct_builder
            .overlap_builder
            .transformed_kinematic_point
            .sample_for_order(order);
        let dual_loop_momenta = source_sample
            .sample
            .dual_loop_moms
            .as_ref()
            .expect("higher-order LU threshold evaluation requires dual loop momenta");
        (source_sample, dual_loop_momenta)
    }

    /// Identify this threshold for an LU order whose derivative data are available.
    fn esurface_id_for_order(&self, order: usize) -> EsurfaceID {
        if order > 0 {
            self.derivative_source_for_order(order);
        }
        self.esurface_ct_builder.esurface_id
    }

    fn dual_geometry_for_order(&self, order: usize) -> DualRstarGeometry<T> {
        let (source_sample, dual_loop_momenta) = self.derivative_source_for_order(order);

        self.dual_geometry(
            dual_loop_momenta.clone(),
            self.truncated_alpha_solution(order),
            source_sample.external_moms(),
            None,
            (order > 0).then_some(0),
        )
    }

    fn dual_geometry_for_cut_cff_index(
        &self,
        cut_cff_index: &CutCFFIndex,
        threshold_variable: Option<usize>,
    ) -> DualRstarGeometry<T> {
        let lu_order = cut_cff_index
            .lu_cut_order
            .expect("mixed LU geometry requires lu_cut_order")
            - 1;
        let source_sample = self
            .esurface_ct_builder
            .overlap_builder
            .transformed_kinematic_point
            .sample_for_order(lu_order);
        let target_shape = shape_from_cut_cff_index(cut_cff_index)
            .map(HyperDual::new)
            .expect("mixed LU geometry requires a dual shape");
        let t_variable = variable_indices_from_cut_cff_index(cut_cff_index).lu_cut;
        let dual_loop_momenta = embedded_dual_loop_momenta_for_cut_cff_index(
            source_sample,
            &Some(target_shape.clone()),
            t_variable,
        )
        .expect("mixed LU geometry requires dual loop momenta");

        self.dual_geometry(
            dual_loop_momenta,
            self.embedded_truncated_alpha_solution(cut_cff_index),
            source_sample.external_moms(),
            threshold_variable,
            if lu_order > 0 { t_variable } else { None },
        )
    }

    fn dual_geometry(
        &self,
        mut dual_loop_momenta: LoopMomenta<HyperDual<F<T>>>,
        mut alpha: HyperDual<F<T>>,
        source_externals: &ExternalFourMomenta<F<T>>,
        threshold_variable: Option<usize>,
        t_variable: Option<usize>,
    ) -> DualRstarGeometry<T> {
        let representative = self
            .esurface_ct_builder
            .overlap_builder
            .transformed_kinematic_point
            .representative_sample();
        // Higher-order packets retain their derivatives at the exact physical
        // base already used by the alpha solve and implicit-function evaluator.
        for (momentum, base) in dual_loop_momenta
            .0
            .iter_mut()
            .zip(representative.loop_moms().iter())
        {
            momentum.px.values[0] = base.px.clone();
            momentum.py.values[0] = base.py.clone();
            momentum.pz.values[0] = base.pz.clone();
        }
        let mut center =
            dualize_loop_momenta(&alpha, &self.esurface_ct_builder.overlap_builder.center);
        if t_variable.is_some() && super::center_scales_with_t() {
            let t_star = match &self
                .esurface_ct_builder
                .overlap_builder
                .transformed_kinematic_point
                .non_dual_cut_params()
                .tstar
            {
                DualOrNot::NonDual(t_star) => t_star.clone(),
                DualOrNot::Dual(_) => {
                    unreachable!("representative LU cut parameters must stay non-dual")
                }
            };
            // t/t* = 1 + (t - t*)/t* in the target shape
            let mut scale = new_constant(&alpha, &self.alpha.zero());
            activate_threshold_variable_in_target_shape(&mut scale, t_variable);
            scale = scale / new_constant(&alpha, &t_star)
                + new_constant(&alpha, &self.alpha.one());
            center = match LuFlow::get() {
                Some(flow) => {
                    let builder = self.esurface_ct_builder.overlap_builder;
                    let counterterms = &builder.counterterm_builder;
                    let generation = &counterterms.graph.loop_momentum_basis;
                    let raw = builder.transformed_kinematic_point.unrescaled_sample();
                    LuFlow::moved_center(
                        &builder.center,
                        &super::center_shares(
                            flow,
                            self.subspace(),
                            counterterms.all_lmbs,
                            generation,
                        ),
                        &flow.first(raw.loop_moms()),
                        &scale,
                    )
                }
                None => center.iter().map(|momentum| momentum * &scale).collect(),
            };
        }
        let external_moms = dualize_external_momenta(&alpha, source_externals);
        let shifted_momenta = dual_loop_momenta
            .iter()
            .zip(center.iter())
            .map(|(momentum, center)| momentum.clone() - center.clone())
            .collect::<LoopMomenta<_>>();
        let radius = dual_shifted_radius(&shifted_momenta, self.subspace());
        let mut radius_star = alpha.clone() * &radius;
        // Threshold derivatives remain derivatives in physical r*, not alpha.
        // This zero-based variation preserves the authoritative projection base.
        if threshold_variable.is_some() {
            let mut radial_variation = new_constant(&alpha, &self.alpha.zero());
            activate_threshold_variable_in_target_shape(&mut radial_variation, threshold_variable);
            radius_star += &radial_variation;
            alpha += radial_variation / &radius;
        }
        let rstar_loop_momenta = shifted_momenta
            .rescale(&alpha, self.subspace().as_subspace_simple())
            .iter()
            .zip(center.iter())
            .map(|(momentum, center)| momentum.clone() + center.clone())
            .collect();
        let (_, alpha_derivative) = compute_self_and_r_derivative_subspace_dual(
            self.esurface_ct_builder.esurface,
            &alpha,
            &shifted_momenta,
            &center,
            &external_moms,
            self.esurface_ct_builder
                .overlap_builder
                .counterterm_builder
                .real_mass_vector,
            self.subspace(),
            self.esurface_ct_builder
                .overlap_builder
                .counterterm_builder
                .all_lmbs,
            self.esurface_ct_builder
                .overlap_builder
                .counterterm_builder
                .graph,
        );
        let esurface_derivative = alpha_derivative / &radius;

        DualRstarGeometry {
            radius,
            radius_star,
            esurface_derivative,
            rstar_loop_momenta,
            external_moms,
        }
    }

    fn non_dual_multichanneling_factor(&self, rstar_sample: &MomentumSample<T>) -> Complex<F<T>> {
        let builder = self.esurface_ct_builder.overlap_builder;
        let group = builder.shared_group;
        let native_lmb = self
            .subspace()
            .get_lmb(builder.counterterm_builder.all_lmbs);
        let group_lmb = group.subspace.get_lmb(builder.counterterm_builder.all_lmbs);
        let active_sample = rstar_sample.lmb_transform(native_lmb, group_lmb);
        let values: Vec<_> = group
            .thresholds
            .iter_enumerated()
            .map(|(id, surface)| {
                let mut momenta = group.kinematics[id.0].loop_moms().clone();
                for index in group.subspace.iter_lmb_indices() {
                    momenta[index] = active_sample.loop_moms()[index].clone();
                }
                surface
                    .compute_from_momenta(
                        group_lmb,
                        builder.counterterm_builder.real_mass_vector,
                        &momenta,
                        group.kinematics[id.0].external_moms(),
                    )
            })
            .collect();
        // The start points cover different numbers of thresholds: only values relative to their quadratic mean make
        // products with different numbers of factors comparable. With values in GeV the start point that covers the
        // fewest thresholds wins almost everywhere and the poles it does not cover are cut off far too late.
        let mean_square = crate::subtraction::scale_free_weights().then(|| {
            values
                .iter()
                .fold(rstar_sample.zero(), |sum, value| sum + value * value)
                / rstar_sample.one().from_usize(values.len())
        });
        let values: Vec<_> = values
            .into_iter()
            .map(|value| match &mean_square {
                Some(mean) => (&value * &value / mean).powi(group.prefactor_power as i32 / 2),
                None => value.powi(group.prefactor_power as i32),
            })
            .collect();
        let weights = group
            .overlap
            .overlap_groups
            .iter()
            .map(|center| {
                center
                    .complement
                    .iter()
                    .map(|id| &values[group.overlap.existing_esurfaces[*id].0])
                    .fold(rstar_sample.one(), |weight, value| weight * value)
            })
            .collect_vec();
        let denominator = weights
            .iter()
            .fold(rstar_sample.zero(), |sum, value| sum + value);
        Complex::new_re(weights[builder.shared_center].clone() / denominator)
    }

    fn dual_multichanneling_factor(&self, geometry: &DualRstarGeometry<T>) -> HyperDual<F<T>> {
        let builder = self.esurface_ct_builder.overlap_builder;
        let group = builder.shared_group;
        let native_lmb = self
            .subspace()
            .get_lmb(builder.counterterm_builder.all_lmbs);
        let group_lmb = group.subspace.get_lmb(builder.counterterm_builder.all_lmbs);
        let external_spatial = geometry
            .external_moms
            .iter()
            .map(|p| p.spatial.clone())
            .collect();
        let current =
            geometry
                .rstar_loop_momenta
                .lmb_transform(native_lmb, group_lmb, &external_spatial);
        let values = group
            .thresholds
            .iter_enumerated()
            .map(|(id, surface)| {
                let sample = &group.kinematics[id.0];
                // The target cut's complement carries its live LU-t derivatives.
                // Other cuts' already-solved data are constants for this residue;
                // their threshold-r dependence enters through the shared coordinates.
                let (mut momenta, externals) = if group.records[id.0].cut_group_id
                    == builder.counterterm_builder.cut_group_id
                {
                    (current.clone(), geometry.external_moms.clone())
                } else {
                    (
                        dualize_loop_momenta(&geometry.radius, sample.loop_moms()),
                        dualize_external_momenta(&geometry.radius, sample.external_moms()),
                    )
                };
                for index in group.subspace.iter_lmb_indices() {
                    momenta[index] = current[index].clone();
                }
                surface.compute_from_dual_momenta(
                    group_lmb,
                    builder.counterterm_builder.real_mass_vector,
                    &momenta,
                    &externals,
                )
            })
            .collect_vec();
        let one = new_constant(&geometry.radius, &geometry.radius.values[0].one());
        let zero = new_constant(&geometry.radius, &geometry.radius.values[0].zero());
        // Relative to their quadratic mean, as in `non_dual_multichanneling_factor`.
        let mean_square = crate::subtraction::scale_free_weights().then(|| {
            let count = geometry.radius.values[0].from_usize(values.len());
            values
                .iter()
                .fold(zero.clone(), |sum, value| sum + value.clone() * value)
                / new_constant(&geometry.radius, &count)
        });
        let values = values
            .into_iter()
            .map(|value| {
                let (factor, count) = match &mean_square {
                    Some(mean) => (value.clone() * &value / mean, group.prefactor_power / 2),
                    None => (value, group.prefactor_power),
                };
                (0..count).fold(one.clone(), |product, _| product * &factor)
            })
            .collect_vec();
        let weights = group
            .overlap
            .overlap_groups
            .iter()
            .map(|center| {
                center
                    .complement
                    .iter()
                    .map(|id| &values[group.overlap.existing_esurfaces[*id].0])
                    .fold(one.clone(), |weight, value| weight * value)
            })
            .collect_vec();
        let denominator = weights.iter().fold(zero, |sum, value| sum + value);
        weights[builder.shared_center].clone() / denominator
    }

    /// The settings-dependent damper profile of this solution's projections at LU derivative order
    /// `lu_derivative_order`, sharing the highest threshold order `max_threshold_order` whose
    /// raised poles its side damps, see [`LUThresholdHelperEvaluators::damped_threshold_orders`].
    fn damper_profile(
        &self,
        lu_derivative_order: usize,
        max_threshold_order: usize,
    ) -> ThresholdDamperProfile<'a> {
        ThresholdDamperProfile::new(
            &self
                .esurface_ct_builder
                .overlap_builder
                .counterterm_builder
                .settings
                .subtraction
                .local_ct_settings
                .uv_localisation,
            lu_derivative_order,
            max_threshold_order,
        )
    }

    fn leading_star(&self, max_threshold_order: usize) -> RstarProjection<T> {
        let mut rstar_sample = self
            .esurface_ct_builder
            .overlap_builder
            .transformed_kinematic_point
            .representative_sample()
            .clone();
        rstar_sample.sample.loop_moms = self.base_rstar_loop_momenta();
        rstar_sample.sample.dual_loop_moms = None;

        let radius = self.esurface_ct_builder.overlap_builder.radius.clone();
        let radius_star = self.solution.solution.clone();
        let esurface_derivative = self.solution.derivative_at_solution.clone();
        let e_cm = &self
            .esurface_ct_builder
            .overlap_builder
            .counterterm_builder
            .e_cm;
        let damper_profile = self.damper_profile(0, max_threshold_order);

        let threshold_params = ThresholdParams {
            radius: DualOrNot::NonDual(radius.clone()),
            radius_star: DualOrNot::NonDual(radius_star.clone()),
            esurface_derivative: DualOrNot::NonDual(esurface_derivative.clone()),
            uv_damp_plus: DualOrNot::NonDual(damper_profile.simple_pole_damper(
                &radius,
                &radius_star,
                e_cm,
            )),
            uv_damp_minus: DualOrNot::NonDual(damper_profile.simple_pole_damper(
                &-radius.clone(),
                &radius_star,
                e_cm,
            )),
            h_function: DualOrNot::NonDual(evaluate_integrated_ct_normalisation(
                &radius,
                &radius_star,
                e_cm,
                &self
                    .esurface_ct_builder
                    .overlap_builder
                    .counterterm_builder
                    .settings
                    .subtraction
                    .integrated_ct_settings,
            )),
        };

        let value_of_multi_channeling_factor =
            DualOrNot::NonDual(self.non_dual_multichanneling_factor(&rstar_sample));

        RstarProjection {
            rstar_sample,
            threshold_params,
            raised_pole_dampers: OnceCell::new(),
            lu_derivative_order: 0,
            max_threshold_order,
            value_of_multi_channeling_factor,
        }
    }

    /// The projection at LU derivative order `order`, whose dampers share the highest threshold
    /// order `max_threshold_order` of its side.
    fn rstar_sample_for_order<'solution>(
        &'solution self,
        order: usize,
        max_threshold_order: usize,
    ) -> RstarSample<'solution, 'a, T> {
        if order == 0 {
            let leading_star = self
                .leading_star
                .get_or_init(|| self.leading_star(max_threshold_order));
            // A solution belongs to one side of one cut group, whose highest threshold order at
            // the leading LU order is fixed, so the cached projection always matches.
            let projection = if leading_star.max_threshold_order == max_threshold_order {
                Cow::Borrowed(leading_star)
            } else {
                Cow::Owned(self.leading_star(max_threshold_order))
            };
            return RstarSample {
                rstar_solution: self,
                projection,
            };
        }

        let base_rstar_loop_momenta = self.base_rstar_loop_momenta();
        let geometry = self.dual_geometry_for_order(order);
        let mut rstar_sample = self
            .esurface_ct_builder
            .overlap_builder
            .transformed_kinematic_point
            .sample_for_order(order)
            .clone();
        rstar_sample.sample.loop_moms = base_rstar_loop_momenta;
        rstar_sample.sample.dual_loop_moms = Some(geometry.rstar_loop_momenta.clone());

        let e_cm = &self
            .esurface_ct_builder
            .overlap_builder
            .counterterm_builder
            .e_cm;
        let damper_profile = self.damper_profile(order, max_threshold_order);

        let threshold_params = ThresholdParams {
            radius: DualOrNot::Dual(geometry.radius.clone()),
            radius_star: DualOrNot::Dual(geometry.radius_star.clone()),
            esurface_derivative: DualOrNot::Dual(geometry.esurface_derivative.clone()),
            uv_damp_plus: DualOrNot::Dual(damper_profile.simple_pole_damper(
                &geometry.radius,
                &geometry.radius_star,
                e_cm,
            )),
            uv_damp_minus: DualOrNot::Dual(damper_profile.simple_pole_damper(
                &-geometry.radius.clone(),
                &geometry.radius_star,
                e_cm,
            )),
            h_function: DualOrNot::Dual(evaluate_integrated_ct_normalisation_dual(
                &geometry.radius,
                &geometry.radius_star,
                e_cm,
                &self
                    .esurface_ct_builder
                    .overlap_builder
                    .counterterm_builder
                    .settings
                    .subtraction
                    .integrated_ct_settings,
            )),
        };

        let value_of_multi_channeling_factor = DualOrNot::Dual(real_dual_to_complex(
            self.dual_multichanneling_factor(&geometry),
        ));

        RstarSample {
            rstar_solution: self,
            projection: Cow::Owned(RstarProjection {
                rstar_sample,
                threshold_params,
                raised_pole_dampers: OnceCell::new(),
                lu_derivative_order: order,
                max_threshold_order,
                value_of_multi_channeling_factor,
            }),
        }
    }

    /// The projection of the helper of `cut_cff_index`, whose dampers share the highest threshold
    /// order `max_threshold_order` whose raised poles its side damps, see
    /// [`LUThresholdHelperEvaluators::damped_threshold_orders`].
    fn rstar_sample_for_cut_cff_index<'solution>(
        &'solution self,
        cut_cff_index: &CutCFFIndex,
        threshold_variable: Option<usize>,
        max_threshold_order: usize,
    ) -> RstarSample<'solution, 'a, T> {
        let lu_order = cut_cff_index
            .lu_cut_order
            .expect("LU threshold sampling requires lu_cut_order")
            - 1;

        if shape_from_cut_cff_index(cut_cff_index).is_none() {
            return self.rstar_sample_for_order(lu_order, max_threshold_order);
        }

        let base_rstar_loop_momenta = self.base_rstar_loop_momenta();
        let geometry = self.dual_geometry_for_cut_cff_index(cut_cff_index, threshold_variable);
        let mut rstar_sample = self
            .esurface_ct_builder
            .overlap_builder
            .transformed_kinematic_point
            .sample_for_order(lu_order)
            .clone();
        rstar_sample.sample.loop_moms = base_rstar_loop_momenta;
        rstar_sample.sample.dual_loop_moms = Some(geometry.rstar_loop_momenta.clone());

        let e_cm = &self
            .esurface_ct_builder
            .overlap_builder
            .counterterm_builder
            .e_cm;
        let damper_profile = self.damper_profile(lu_order, max_threshold_order);

        let threshold_params = ThresholdParams {
            radius: DualOrNot::Dual(geometry.radius.clone()),
            radius_star: DualOrNot::Dual(geometry.radius_star.clone()),
            esurface_derivative: DualOrNot::Dual(geometry.esurface_derivative.clone()),
            uv_damp_plus: DualOrNot::Dual(damper_profile.simple_pole_damper(
                &geometry.radius,
                &geometry.radius_star,
                e_cm,
            )),
            uv_damp_minus: DualOrNot::Dual(damper_profile.simple_pole_damper(
                &-geometry.radius.clone(),
                &geometry.radius_star,
                e_cm,
            )),
            h_function: DualOrNot::Dual(evaluate_integrated_ct_normalisation_dual(
                &geometry.radius,
                &geometry.radius_star,
                e_cm,
                &self
                    .esurface_ct_builder
                    .overlap_builder
                    .counterterm_builder
                    .settings
                    .subtraction
                    .integrated_ct_settings,
            )),
        };

        let value_of_multi_channeling_factor = DualOrNot::Dual(real_dual_to_complex(
            self.dual_multichanneling_factor(&geometry),
        ));

        RstarSample {
            rstar_solution: self,
            projection: Cow::Owned(RstarProjection {
                rstar_sample,
                threshold_params,
                raised_pole_dampers: OnceCell::new(),
                lu_derivative_order: lu_order,
                max_threshold_order,
                value_of_multi_channeling_factor,
            }),
        }
    }
}

/// A completed threshold projection, independent of the solution which produced it.
#[derive(Clone)]
struct RstarProjection<T: FloatLike> {
    rstar_sample: MomentumSample<T>,
    threshold_params: ThresholdParams<T>,
    /// The raised-pole inputs, evaluated on first use: helpers without raised poles never read
    /// them.
    raised_pole_dampers: OnceCell<RaisedPoleDampers<T>>,
    /// The number of LU derivatives the dual radii and dampers carry.
    lu_derivative_order: usize,
    /// The highest threshold order of the side whose counterterms the dampers of this projection
    /// share, see [`ThresholdDamperProfile`].
    max_threshold_order: usize,
    value_of_multi_channeling_factor: DualOrNot<Complex<F<T>>>,
}

struct RstarSample<'solution, 'a, T: FloatLike> {
    rstar_solution: &'solution RstarSolution<'a, T>,
    projection: Cow<'solution, RstarProjection<T>>,
}

impl<'solution, 'a, T: FloatLike> RstarSample<'solution, 'a, T> {
    /// The inputs this projection contributes to an LU threshold helper.
    fn helper_side(&self) -> ThresholdHelperSide<'_, T> {
        let counterterm_builder = self
            .rstar_solution
            .esurface_ct_builder
            .overlap_builder
            .counterterm_builder;
        ThresholdHelperSide {
            params: &self.projection.threshold_params,
            raised_pole_dampers: &self.projection.raised_pole_dampers,
            e_cm: &counterterm_builder.e_cm,
            damper_profile: self.rstar_solution.damper_profile(
                self.projection.lu_derivative_order,
                self.projection.max_threshold_order,
            ),
        }
    }

    fn threshold_parameters(&self) -> &ThresholdParams<T> {
        &self.projection.threshold_params
    }

    fn debug_threshold_parameters(&self) {
        let builder = &self.rstar_solution.esurface_ct_builder;
        let params = self.threshold_parameters();
        debug!("esurface_id: {}", builder.esurface_id.0);
        debug!(
            "edges in esurface: {:?}",
            builder
                .esurface
                .energies
                .iter()
                .map(|&edge| &builder.overlap_builder.counterterm_builder.graph[edge].name)
                .collect_vec()
        );
        debug!("radius: {}", params.radius);
        debug!("radius_star: {}", params.radius_star);
        debug!("esurface_derivative: {}", params.esurface_derivative);
        debug!("uv_damp_plus: {}", params.uv_damp_plus);
        debug!("uv_damp_minus: {}", params.uv_damp_minus);
        debug!("h_function: {}", params.h_function);
        debug!(
            "value of multi-channeling factor: {}",
            self.projection.value_of_multi_channeling_factor
        );
    }

    fn get_inverse_transformed_sample(&self) -> MomentumSample<T> {
        let subspace = self.rstar_solution.subspace();
        let current_lmb = subspace.get_lmb(
            self.rstar_solution
                .esurface_ct_builder
                .overlap_builder
                .counterterm_builder
                .all_lmbs,
        );
        let target_lmb = &self
            .rstar_solution
            .esurface_ct_builder
            .overlap_builder
            .counterterm_builder
            .graph
            .loop_momentum_basis;

        self.projection
            .rstar_sample
            .lmb_transform(current_lmb, target_lmb)
    }
}

fn merge_and_inverse_transform<T: FloatLike>(
    left_sample: &RstarSample<'_, '_, T>,
    right_sample: &RstarSample<'_, '_, T>,
    cut_cff_index: &CutCFFIndex,
) -> MomentumSample<T> {
    let left_builder = left_sample
        .rstar_solution
        .esurface_ct_builder
        .overlap_builder;
    let lmbs = left_builder.counterterm_builder.all_lmbs;
    let left_subspace = left_sample.rstar_solution.subspace();
    let right_subspace = right_sample.rstar_solution.subspace();
    assert!(
        left_subspace.is_mergable_with(right_subspace, lmbs),
        "incompatible physical subspaces for merging samples"
    );
    let graph_lmb = &left_builder.counterterm_builder.graph.loop_momentum_basis;
    let mut merged = left_sample.get_inverse_transformed_sample();
    let right = right_sample.get_inverse_transformed_sample();
    let base = left_builder
        .transformed_kinematic_point
        .representative_sample()
        .lmb_transform(left_subspace.get_lmb(lmbs), graph_lmb);
    // Add the two physical displacements to their common solved-cut sample.
    // This is the same Cartesian projection even when native parent slots differ.
    for index in (0..merged.loop_moms().0.len()).map(LoopIndex::from) {
        merged.sample.loop_moms[index] +=
            &right.sample.loop_moms[index] - &base.sample.loop_moms[index];
    }
    match (
        merged.sample.dual_loop_moms.as_mut(),
        right.sample.dual_loop_moms.as_ref(),
    ) {
        (Some(merged_duals), Some(right_duals)) => {
            let source = left_builder.transformed_kinematic_point;
            let order = cut_cff_index.lu_cut_order.expect("iterated LU order") - 1;
            let base_sample = source.sample_for_order(order);
            let target_shape = shape_from_cut_cff_index(cut_cff_index).map(HyperDual::new);
            let native_base = embedded_dual_loop_momenta_for_cut_cff_index(
                base_sample,
                &target_shape,
                variable_indices_from_cut_cff_index(cut_cff_index).lu_cut,
            )
            .expect("iterated dual base matches the residue shape");
            let external = dualize_external_momenta(
                &merged_duals[LoopIndex::from(0)].px,
                base_sample.external_moms(),
            );
            let base_duals = native_base.lmb_transform(
                left_subspace.get_lmb(lmbs),
                graph_lmb,
                &external.iter().map(|p| p.spatial.clone()).collect(),
            );
            for index in (0..merged_duals.0.len()).map(LoopIndex::from) {
                merged_duals[index] = merged_duals[index].clone() + right_duals[index].clone()
                    - base_duals[index].clone();
            }
        }
        (None, None) => {}
        _ => unreachable!("iterated LU samples must carry matching dual shapes"),
    }
    merged
}

#[cfg(test)]
#[path = "lu_counterterm_group_tests.rs"]
mod group_tests;

#[cfg(test)]
mod tests {
    use super::{
        IteratedMultiplierCoefficients, IteratedMultiplierComponent, LUCounterTerm,
        PairMultiplierCoefficient, PendingLUCountertermComponent, SingleMultiplierCoefficients,
        SingleMultiplierComponent, extend_extracted_eta_params,
        extract_zero_threshold_coefficient_t_dual, iterated_multiplier_context,
        single_multiplier_context, weight_iterated_multiplier_pieces,
        weight_single_multiplier_pieces,
    };
    use crate::cff::CutCFFIndex;
    use crate::observables::events::ThresholdCountertermComponentOccurrence;
    use crate::processes::{CutGroupId, IteratedThresholdPieces, SingleThresholdPieces};
    use crate::utils::{
        ArbPrec, F, FloatLike, RuntimeCache, f128,
        hyperdual_utils::{DualOrNot, new_from_values, shape_from_cut_cff_index},
    };
    use spenso::algebra::complex::Complex;
    use symbolica::domains::dual::HyperDual;
    use typed_index_collections::{TiVec, ti_vec};

    #[test]
    fn inactive_cut_group_guard_reports_runtime_access() {
        let counterterm = LUCounterTerm {
            evaluators: TiVec::new(),
            thresholds: TiVec::new(),
            subspaces: TiVec::new(),
            variant_subspaces: None,
            metadata_registry: None,
            rstar_dependence_calculator: TiVec::new(),
            threshold_plan: RuntimeCache::default(),
            damped_threshold_orders: RuntimeCache::default(),
            active_cut_groups: ti_vec![false],
            active_left_thresholds: ti_vec![TiVec::new()],
            active_right_thresholds: ti_vec![TiVec::new()],
            active_iterated_thresholds: TiVec::new(),
        };

        let error = counterterm
            .ensure_active_cut_group(CutGroupId(0))
            .unwrap_err();
        assert!(error.to_string().contains("generation marked it inactive"));
    }

    #[test]
    fn zero_threshold_coefficient_lookup_is_explicit() {
        let shape = HyperDual::new(
            shape_from_cut_cff_index(&CutCFFIndex {
                left_threshold_order: Some(2),
                right_threshold_order: Some(2),
                lu_cut_order: Some(2),
            })
            .unwrap(),
        );
        let mixed_dual = new_from_values(
            &shape,
            &[
                F(10.0_f64),
                F(11.0_f64),
                F(20.0_f64),
                F(30.0_f64),
                F(40.0_f64),
                F(21.0_f64),
                F(31.0_f64),
                F(41.0_f64),
            ],
        );

        let zero_threshold = extract_zero_threshold_coefficient_t_dual(&mixed_dual, 0);

        assert_eq!(zero_threshold.values, vec![F(10.0_f64), F(11.0_f64)]);
    }

    #[test]
    fn iterated_eta_parameters_project_onto_their_own_threshold_axis() {
        let cut_cff_index = CutCFFIndex {
            left_threshold_order: Some(1),
            right_threshold_order: Some(2),
            lu_cut_order: Some(1),
        };
        let shape = HyperDual::new(shape_from_cut_cff_index(&cut_cff_index).unwrap());
        let mixed_eta = DualOrNot::Dual(new_from_values(&shape, &[F(10.0_f64), F(20.0_f64)]));

        let mut left_params = Vec::new();
        extend_extracted_eta_params(&mut left_params, &mixed_eta, None, None);
        assert_eq!(
            left_params,
            vec![Complex::new_re(F(10.0_f64))],
            "an order-one left eta must take the zero coefficient of the right threshold axis",
        );

        let mut right_params = Vec::new();
        extend_extracted_eta_params(&mut right_params, &mixed_eta, None, Some(0));
        assert_eq!(
            right_params,
            vec![Complex::new_re(F(10.0_f64)), Complex::new_re(F(20.0_f64)),],
            "the right eta must retain derivatives along its own threshold axis",
        );
    }

    #[test]
    fn multiplier_contexts_follow_expanded_term_semantics() {
        let base = "base";
        let left_root = "left_root";
        let right_root = "right_root";
        let merged_root = "merged_root";

        assert_eq!(
            single_multiplier_context(SingleMultiplierComponent::Local, &base, &left_root),
            (&base, &left_root),
        );
        assert_eq!(
            single_multiplier_context(SingleMultiplierComponent::Integrated, &base, &left_root),
            (&left_root, &left_root),
        );
        assert_eq!(
            iterated_multiplier_context(
                IteratedMultiplierComponent::LocalLocal,
                &base,
                &left_root,
                &right_root,
                &merged_root,
            ),
            (&base, &merged_root),
        );
        assert_eq!(
            iterated_multiplier_context(
                IteratedMultiplierComponent::IntegratedLocal,
                &base,
                &left_root,
                &right_root,
                &merged_root,
            ),
            (&left_root, &merged_root),
        );
        assert_eq!(
            iterated_multiplier_context(
                IteratedMultiplierComponent::LocalIntegrated,
                &base,
                &left_root,
                &right_root,
                &merged_root,
            ),
            (&right_root, &merged_root),
        );
        assert_eq!(
            iterated_multiplier_context(
                IteratedMultiplierComponent::IntegratedIntegrated,
                &base,
                &left_root,
                &right_root,
                &merged_root,
            ),
            (&merged_root, &merged_root),
        );

        // One original term, two single-sided (local/integrated) terms on each side, and four
        // paired terms exhaust the 3x3 expansion used by the GL638 two-sided regression.
        let left_only_terms = 2;
        let right_only_terms = 2;
        let paired_terms = 4;
        assert_eq!(1 + left_only_terms + right_only_terms + paired_terms, 9);
        assert_eq!((1 + left_only_terms) * (1 + right_only_terms), 9);
    }

    #[test]
    fn zero_multiplier_coefficients_skip_unused_pieces() {
        let zero = F(0.0_f64);
        let single = weight_single_multiplier_pieces(
            SingleThresholdPieces {
                local: DualOrNot::NonDual(Complex::new_re(F(f64::NAN))),
                integrated: DualOrNot::NonDual(Complex::new_re(F(3.0))),
            },
            &SingleMultiplierCoefficients {
                local: F(0.0),
                integrated: F(5.0),
            },
            0,
            &zero,
        )
        .unwrap_real();
        assert_eq!(single, Complex::new_re(F(15.0)));

        let iterated = weight_iterated_multiplier_pieces(
            IteratedThresholdPieces {
                local_local: DualOrNot::NonDual(Complex::new_re(F(1.0))),
                local_integrated: DualOrNot::NonDual(Complex::new_re(F(f64::NAN))),
                integrated_local: DualOrNot::NonDual(Complex::new_re(F(100.0))),
                integrated_integrated: DualOrNot::NonDual(Complex::new_re(F(1000.0))),
            },
            &IteratedMultiplierCoefficients {
                local_local: PairMultiplierCoefficient {
                    left: F(2.0),
                    right: F(1.0),
                },
                local_integrated: PairMultiplierCoefficient {
                    left: F(0.0),
                    right: F(1.0),
                },
                integrated_local: PairMultiplierCoefficient {
                    left: F(5.0),
                    right: F(1.0),
                },
                integrated_integrated: PairMultiplierCoefficient {
                    left: F(7.0),
                    right: F(1.0),
                },
            },
            0,
            &zero,
        )
        .unwrap_real();
        assert_eq!(iterated, Complex::new_re(F(7502.0)));

        assert!(
            SingleMultiplierCoefficients {
                local: zero,
                integrated: zero,
            }
            .all_zero()
        );
        assert!(
            IteratedMultiplierCoefficients {
                local_local: PairMultiplierCoefficient {
                    left: zero,
                    right: F(1.0),
                },
                local_integrated: PairMultiplierCoefficient {
                    left: zero,
                    right: F(1.0),
                },
                integrated_local: PairMultiplierCoefficient {
                    left: zero,
                    right: F(1.0),
                },
                integrated_integrated: PairMultiplierCoefficient {
                    left: zero,
                    right: F(1.0),
                },
            }
            .all_zero()
        );
    }

    #[test]
    fn detailed_component_finishing_skips_exact_zero_and_reconciles_weights() {
        let occurrence = ThresholdCountertermComponentOccurrence::LocalUnitarity {
            overlap_groups: smallvec::smallvec![2],
            left_threshold_order: Some(1),
            right_threshold_order: None,
            lu_cut_order: Some(2),
        };
        let nonzero = PendingLUCountertermComponent {
            component_id: 4,
            occurrence: occurrence.clone(),
            multiplier_values: smallvec::smallvec![F(2.0_f64)],
            effective_multiplier: F(2.0),
            // Single-sided signs are already carried by the pass-one component.
            pass_one: Some(DualOrNot::NonDual(Complex::new_re(F(-3.0)))),
        };
        let mut pass_two_calls = 0;
        let (weighted, completed) = nonzero.finish(&F(0.0), |pass_one| {
            pass_two_calls += 1;
            pass_one.unwrap_real() * Complex::new_re(F(4.0))
        });
        assert_eq!(pass_two_calls, 1);
        assert_eq!(completed.bare, Some(Complex::new_re(F(-12.0))));
        assert_eq!(weighted, Complex::new_re(F(-24.0)));
        assert_eq!(completed.weighted, weighted);

        let skipped = PendingLUCountertermComponent {
            component_id: 5,
            occurrence,
            multiplier_values: smallvec::smallvec![F(0.0_f64)],
            effective_multiplier: F(0.0),
            pass_one: None,
        };
        let (skipped_weight, skipped) = skipped.finish(&F(0.0), |_| {
            panic!("exact-zero component must not reach pass two")
        });
        assert!(skipped.evaluation_skipped);
        assert!(skipped.bare.is_none());
        assert_eq!(skipped_weight, Complex::new_re(F(0.0)));

        let decomposition = crate::observables::events::GenericThresholdCountertermEventInfo {
            original: Complex::new_re(F(30.0)),
            components: vec![completed, skipped],
        };
        assert_eq!(decomposition.total(), Complex::new_re(F(6.0)));
    }

    fn assert_detailed_component_precision<T: FloatLike>() {
        let value = |value| F(T::from_f64(value));
        let component = PendingLUCountertermComponent {
            component_id: 0,
            occurrence: ThresholdCountertermComponentOccurrence::LocalUnitarity {
                overlap_groups: smallvec::smallvec![0],
                left_threshold_order: Some(1),
                right_threshold_order: None,
                lu_cut_order: Some(1),
            },
            multiplier_values: smallvec::smallvec![value(2.0)],
            effective_multiplier: value(2.0),
            pass_one: Some(DualOrNot::NonDual(Complex::new_re(value(-3.0)))),
        };
        let (_, completed) = component.finish(&value(0.0), |pass_one| {
            pass_one.unwrap_real() * Complex::new_re(value(4.0))
        });

        assert_eq!(completed.bare.unwrap().re.0.into_f64(), -12.0);
        assert_eq!(completed.weighted.re.0.into_f64(), -24.0);
        assert_eq!(completed.effective_multiplier.0.into_f64(), 2.0);
    }

    #[test]
    fn detailed_components_preserve_all_runtime_precision_lanes() {
        assert_detailed_component_precision::<f64>();
        assert_detailed_component_precision::<f128>();
        assert_detailed_component_precision::<ArbPrec>();
    }

    mod helper_arity {
        use spenso::algebra::complex::Complex;
        use symbolica::atom::{Atom, AtomCore};
        use symbolica::domains::dual::HyperDual;
        use symbolica::evaluate::{FunctionMap, OptimizationSettings};

        use std::cell::OnceCell;

        use std::collections::BTreeMap;
        use typed_index_collections::TiVec;

        use super::super::{
            LUThresholdHelperEvaluators, ThresholdHelperEvaluationContext, ThresholdHelperSide,
            evaluate_threshold_helper_single,
        };
        use crate::cff::CutCFFIndex;
        use crate::initialisation::test_initialise;
        use crate::integrands::evaluation::EvaluationMetaData;
        use crate::integrands::process::evaluators::GenericEvaluatorFloat;
        use crate::integrands::process::{GenericEvaluator, ThresholdParams};
        use crate::processes::cross_section::{
            CrossSectionGraph, IteratedCtCollection, LUThresholdHelperKind, LUThresholdHelperLayout,
        };
        use crate::processes::{EvaluatorSettings, LUThresholdHelperOutputs};
        use crate::settings::runtime::UVLocalisationSettings;
        use crate::subtraction::ThresholdDamperProfile;
        use crate::utils::F;
        use crate::utils::hyperdual_utils::{DualOrNot, new_from_values, shape_from_cut_cff_index};

        fn helper(expression: Atom, params: &[Atom]) -> GenericEvaluator {
            GenericEvaluator::new_from_raw_params(
                [expression],
                params,
                &FunctionMap::new(),
                vec![],
                OptimizationSettings::default(),
                None,
                &EvaluatorSettings::default(),
            )
            .unwrap()
            .into_eager_only()
        }

        /// An order-two LU threshold helper saved before the raised-pole inputs existed reads
        /// the original inputs alone and leaves its raised pole undamped. The runtime path must hand
        /// it exactly those, and a current helper its raised-pole inputs as well.
        #[test]
        fn raised_threshold_helpers_saved_without_raised_inputs_still_evaluate() {
            test_initialise().unwrap();
            let order = 2;
            let cut_cff_index = CutCFFIndex {
                left_threshold_order: Some(2),
                right_threshold_order: None,
                lu_cut_order: Some(1),
            };
            let (pieces, _) =
                CrossSectionGraph::single_th_prefactor_helper_atoms(order, 1, false, false);
            let params = CrossSectionGraph::single_th_prefactor_helper_params(order, false);
            let raised = CrossSectionGraph::raised_pole_damper_params(order, false);
            let legacy_params = &params[..params.len() - raised.len()];
            let legacy_expression = raised
                .iter()
                .fold(pieces.local.clone(), |expression, damper| {
                    expression.replace(damper.clone()).with(Atom::num(1))
                });
            let mut legacy = helper(legacy_expression, legacy_params);
            let mut current = helper(pieces.local, &params);
            assert_eq!(legacy.input_len(), legacy_params.len());
            assert_eq!(current.input_len(), params.len());

            let shape = shape_from_cut_cff_index(&cut_cff_index).unwrap();
            let threshold_result = DualOrNot::Dual(new_from_values(
                &HyperDual::<Complex<F<f64>>>::new(shape.clone()),
                &[Complex::new_re(F(2.0)), Complex::new_re(F(7.0))],
            ));
            let (radius, radius_star, e_cm) = (F(1.2), F(1.0), F(1.0));
            let threshold_params = ThresholdParams {
                radius: DualOrNot::NonDual(radius),
                radius_star: DualOrNot::NonDual(radius_star),
                esurface_derivative: DualOrNot::Dual(new_from_values(
                    &HyperDual::<F<f64>>::new(shape),
                    &[F(2.0), F(3.0)],
                )),
                uv_damp_plus: DualOrNot::NonDual(F(0.5)),
                uv_damp_minus: DualOrNot::NonDual(F(0.25)),
                h_function: DualOrNot::NonDual(F(0.0)),
            };
            let settings = UVLocalisationSettings {
                sliver_width: 1.5,
                gaussian_width: 1.5,
                ..Default::default()
            };
            let profile = ThresholdDamperProfile::new(&settings, 0, 2);
            let raised_pole_dampers = OnceCell::new();
            let mut evaluation_meta_data = EvaluationMetaData::new_empty();
            let mut evaluate = |helper: &mut GenericEvaluator| {
                evaluate_threshold_helper_single(
                    ThresholdHelperEvaluationContext {
                        helper,
                        cut_cff_index: &cut_cff_index,
                        threshold_result: &threshold_result,
                        outputs: LUThresholdHelperOutputs::Legacy,
                        evaluation_meta_data: &mut evaluation_meta_data,
                    },
                    ThresholdHelperSide {
                        params: &threshold_params,
                        raised_pole_dampers: &raised_pole_dampers,
                        e_cm: &e_cm,
                        damper_profile: profile,
                    },
                )
                .into_legacy()
                .unwrap_real()
            };
            let legacy_value = evaluate(&mut legacy);
            let current_value = evaluate(&mut current);

            let mut inputs = [2.0, 7.0, 2.0, 3.0, radius.0, radius_star.0, 0.5, 0.25, 0.0]
                .map(|value| Complex::new_re(F(value)))
                .to_vec();
            assert_eq!(
                legacy_value,
                f64::get_evaluator_single(&mut legacy)(&inputs)
            );
            let [plus, minus] = [radius, -radius].map(|radius| {
                profile
                    .raised_pole_dampers(&radius, &radius_star, &e_cm)
                    .remove(0)
            });
            inputs.extend([plus, minus].map(Complex::new_re));
            assert_eq!(
                current_value,
                f64::get_evaluator_single(&mut current)(&inputs)
            );
            assert_ne!(legacy_value, current_value);
        }

        /// The dampers of one side share the highest threshold order whose raised poles the
        /// helpers of its active thresholds damp, single and iterated, at one LU cut order, and
        /// of no other side or order. Helpers of inactive thresholds, which orientation masking
        /// keeps although evaluation never reaches them, and helpers without raised-pole inputs
        /// leave it alone.
        #[test]
        fn damped_threshold_orders_scope_active_damping_helpers_of_one_side_and_order() {
            test_initialise().unwrap();
            let index = |left, right, lu_cut_order| CutCFFIndex {
                left_threshold_order: left,
                right_threshold_order: right,
                lu_cut_order: Some(lu_cut_order),
            };
            let current = LUThresholdHelperLayout::DividedDifferenceRaisedDampers;
            let original = LUThresholdHelperLayout::Original;
            let helpers = |kind, entries: &[(CutCFFIndex, LUThresholdHelperLayout)]| {
                entries
                    .iter()
                    .map(|(index, layout)| {
                        let params = layout.helper_parameters(kind, index).unwrap();
                        (*index, helper(Atom::num(0), &params))
                    })
                    .collect::<BTreeMap<_, _>>()
            };
            let (left, right, iterated) = (
                LUThresholdHelperKind::Left,
                LUThresholdHelperKind::Right,
                LUThresholdHelperKind::Iterated,
            );
            let evaluators = LUThresholdHelperEvaluators {
                left_thresholds: TiVec::from(vec![
                    helpers(
                        left,
                        &[
                            (index(Some(2), None, 1), current),
                            (index(Some(1), None, 2), current),
                        ],
                    ),
                    helpers(
                        left,
                        &[
                            (index(Some(1), None, 1), current),
                            (index(Some(3), None, 2), current),
                            (index(Some(5), None, 3), original),
                        ],
                    ),
                    helpers(
                        left,
                        &[
                            (index(Some(4), None, 1), current),
                            (index(Some(4), None, 2), current),
                        ],
                    ),
                ]),
                right_thresholds: TiVec::from(vec![
                    helpers(right, &[(index(None, Some(1), 1), current)]),
                    helpers(right, &[(index(None, Some(2), 2), current)]),
                ]),
                iterated: IteratedCtCollection::new(
                    vec![
                        helpers(iterated, &[(index(Some(1), Some(2), 1), current)]),
                        helpers(iterated, &[(index(Some(2), Some(4), 2), current)]),
                        helpers(iterated, &[(index(Some(1), Some(1), 2), current)]),
                        BTreeMap::new(),
                        helpers(iterated, &[(index(Some(3), Some(3), 3), current)]),
                        BTreeMap::new(),
                    ],
                    3,
                    2,
                ),
            };
            // The third left and the second right thresholds are inactive.
            let active_left = TiVec::from(vec![true, true, false]);
            let active_right = TiVec::from(vec![true, false]);
            let active_iterated =
                IteratedCtCollection::new(vec![true, false, true, false, false, false], 3, 2);
            let orders =
                evaluators.damped_threshold_orders(&active_left, &active_right, &active_iterated);
            assert_eq!(orders.at(1), (2, 2));
            // The inactive order-two right helper leaves the simple poles of the active right
            // threshold at p_max = 1, as the inactive order-four left helpers and iterated helper
            // leave the left side at the active order three.
            assert_eq!(orders.at(2), (3, 1));
            // The original-layout helper reads no raised-pole dampers.
            assert_eq!(orders.at(3), (1, 1));
            assert_eq!(orders.at(4), (1, 1));

            let all_active = evaluators.damped_threshold_orders(
                &TiVec::from(vec![true; 3]),
                &TiVec::from(vec![true; 2]),
                &IteratedCtCollection::new(vec![true; 6], 3, 2),
            );
            assert_eq!(all_active.at(2), (4, 4));
            assert_eq!(all_active.at(3), (3, 3));
        }
    }

    mod helper_taylor_inputs {
        use spenso::algebra::complex::Complex;
        use symbolica::domains::dual::HyperDual;
        use symbolica::evaluate::{FunctionMap, OptimizationSettings};

        use std::cell::{OnceCell, RefCell};

        use super::super::{
            ThresholdHelperEvaluationContext, ThresholdHelperSide, evaluate_threshold_helper_single,
        };
        use crate::cff::CutCFFIndex;
        use crate::initialisation::test_initialise;
        use crate::integrands::evaluation::EvaluationMetaData;
        use crate::integrands::process::{GenericEvaluator, ThresholdParams};
        use crate::processes::cross_section::CrossSectionGraph;
        use crate::processes::{EvaluatorSettings, LUThresholdHelperOutputs};
        use crate::settings::runtime::UVLocalisationSettings;
        use crate::subtraction::ThresholdDamperProfile;
        use crate::subtraction::tests::{Q, lu_rescaled_finite_parts, q};
        use crate::utils::F;
        use crate::utils::hyperdual_utils::{
            DualOrNot, dualize_dual_t_to_dual_r_t, extract_t_derivatives, mixed_derivative_shape,
            new_constant, new_from_values, shape_from_cut_cff_index, simple_n_deriv_shape,
            variable_indices_from_cut_cff_index,
        };

        /// The `t`-Taylor coefficients of `r(t)² H(t)`, for the generated left helper `H` of LU
        /// order `lu_cut_order` and threshold order `f_jets.len() ≤ 2`, evaluated through the
        /// runtime parameter assembly at the `t`-duals `radius` and `radius_star` with the dampers
        /// of `profile`. The subtracted pole `f/η^p` has `η = r - r*` and the derivatives
        /// `f_jets` of `f` at `r*`, and `r²` cancels the helper's measure ratio.
        fn measured_helper(
            helper: &mut GenericEvaluator,
            lu_cut_order: usize,
            f_jets: &[F<Q>],
            radius: &HyperDual<F<Q>>,
            radius_star: &HyperDual<F<Q>>,
            e_cm: &F<Q>,
            profile: ThresholdDamperProfile<'_>,
        ) -> HyperDual<F<Q>> {
            let cut_cff_index = CutCFFIndex {
                left_threshold_order: Some(f_jets.len()),
                right_threshold_order: None,
                lu_cut_order: Some(lu_cut_order),
            };
            // The runtime radii carry the threshold axis as well, see
            // `RstarSolution::embedded_truncated_alpha_solution`.
            let mixed_shape = shape_from_cut_cff_index(&cut_cff_index).unwrap();
            let mixed = HyperDual::<F<Q>>::new(mixed_shape.clone());
            let embed = |t_dual: &HyperDual<F<Q>>| {
                dualize_dual_t_to_dual_r_t(t_dual.clone(), mixed.clone(), 0)
            };
            let (mixed_radius, mixed_radius_star) = (embed(radius), embed(radius_star));
            let [uv_damp_plus, uv_damp_minus] =
                [mixed_radius.clone(), -mixed_radius.clone()].map(|radius| {
                    DualOrNot::Dual(profile.simple_pole_damper(&radius, &mixed_radius_star, e_cm))
                });
            let threshold_params = ThresholdParams {
                radius: DualOrNot::Dual(mixed_radius),
                radius_star: DualOrNot::Dual(mixed_radius_star),
                esurface_derivative: DualOrNot::Dual(new_constant(&mixed, &q(1.0))),
                uv_damp_plus,
                uv_damp_minus,
                h_function: DualOrNot::Dual(new_constant(&mixed, &q(0.0))),
            };
            // The threshold coefficients of f: its value, then its first derivative along the
            // threshold axis, where the Taylor coefficient is the derivative.
            let mut threshold_result = new_constant(
                &HyperDual::<Complex<F<Q>>>::new(mixed_shape.clone()),
                &Complex::new_re(f_jets[0]),
            );
            if let Some(threshold_variable) =
                variable_indices_from_cut_cff_index(&cut_cff_index).left_threshold
            {
                let slot = mixed_shape
                    .iter()
                    .position(|orders| {
                        orders.iter().enumerate().all(|(variable, order)| {
                            *order == usize::from(variable == threshold_variable)
                        })
                    })
                    .expect("the threshold axis has a first derivative");
                threshold_result.values[slot] = Complex::new_re(f_jets[1]);
            }
            let threshold_result = DualOrNot::Dual(threshold_result);
            let raised_pole_dampers = OnceCell::new();
            let mut evaluation_meta_data = EvaluationMetaData::new_empty();
            let output = evaluate_threshold_helper_single(
                ThresholdHelperEvaluationContext {
                    helper,
                    cut_cff_index: &cut_cff_index,
                    threshold_result: &threshold_result,
                    outputs: LUThresholdHelperOutputs::Legacy,
                    evaluation_meta_data: &mut evaluation_meta_data,
                },
                ThresholdHelperSide {
                    params: &threshold_params,
                    raised_pole_dampers: &raised_pole_dampers,
                    e_cm,
                    damper_profile: profile,
                },
            )
            .into_legacy();
            let DualOrNot::Dual(output) = output else {
                panic!("the helper of LU order {lu_cut_order} is dual")
            };
            let output = new_from_values(
                radius,
                &output
                    .values
                    .iter()
                    .map(|value| value.re)
                    .collect::<Vec<_>>(),
            );
            output * radius * radius
        }

        /// The `t`-vectorized LU threshold helpers evaluate in Taylor arithmetic, so the runtime
        /// assembly hands them the `t`-Taylor coefficients `f^(j)/j!` of every input, which
        /// differ from the derivatives `f^(j)` from LU order 3 on.
        ///
        /// With `r* = 2`, a hard sliver of width `W = 1`, an edge ratio `R = W/σ → 0` and
        /// `r(t) = t r`, an order-two pole of LU derivative order `n` takes the profile
        /// `φ = b̃_(n+1) = (1-Δ²)^(n+1)` with `Δ = r - r*`, so the damped unit raised pole is
        /// `h_{-2}/Δ² = (φ - Δφ')/Δ² = (1-Δ²)^n (1 + (2n+1)Δ²)/Δ²` inside the sliver. Its mirrored
        /// partner lies beyond `-r - r* < -W`. The `j`-th `t`-derivative of `r(t)² H` is then
        /// `r^j ∂_Δ^j (h_{-2}/Δ²)`, and the radial finite part of every Taylor coefficient vanishes.
        #[test]
        fn lu_threshold_helpers_read_the_taylor_coefficients_of_their_runtime_inputs() {
            test_initialise().unwrap();
            let radius_star = q(2.0);
            let e_cm = q(1.0);
            let settings = UVLocalisationSettings {
                sliver_width: 1.0,
                gaussian_width: 2.0_f64.powi(30),
                ..Default::default()
            };
            // The terms `c Δ^p` of `h_{-2}/Δ²` at LU derivative orders 1 and 2.
            let laurent_terms: [&[(f64, i32)]; 2] = [
                &[(1.0, -2), (2.0, 0), (-3.0, 2)],
                &[(1.0, -2), (3.0, 0), (-9.0, 2), (5.0, 4)],
            ];
            for (lu_cut_order, terms) in [2, 3].into_iter().zip(laurent_terms) {
                let lu_derivative_order = lu_cut_order - 1;
                let shape = simple_n_deriv_shape(lu_derivative_order);
                let (pieces, _) =
                    CrossSectionGraph::single_th_prefactor_helper_atoms(2, 1, false, false);
                let helper = RefCell::new(
                    GenericEvaluator::new_from_raw_params(
                        [pieces.local],
                        &CrossSectionGraph::single_th_prefactor_helper_params(2, false),
                        &FunctionMap::new(),
                        vec![],
                        OptimizationSettings::default(),
                        Some((shape.clone(), Vec::new())),
                        &EvaluatorSettings::default(),
                    )
                    .unwrap()
                    .into_eager_only(),
                );
                let profile = ThresholdDamperProfile::new(&settings, lu_derivative_order, 2);
                let measured = |radius: &HyperDual<F<Q>>, radius_star: &HyperDual<F<Q>>| {
                    measured_helper(
                        &mut helper.borrow_mut(),
                        lu_cut_order,
                        &[q(1.0), q(0.0)],
                        radius,
                        radius_star,
                        &e_cm,
                        profile,
                    )
                };

                let (radius, delta): (f64, f64) = (2.5, 0.5);
                let mut radius_coefficients = vec![q(0.0); lu_derivative_order + 1];
                radius_coefficients[..2].fill(q(radius));
                let t_radius = new_from_values(&HyperDual::new(shape), &radius_coefficients);
                let derivatives = extract_t_derivatives(measured(
                    &t_radius,
                    &new_constant(&t_radius, &radius_star),
                ));
                for (j, derivative) in derivatives.into_iter().enumerate() {
                    let expected: f64 = terms
                        .iter()
                        .map(|&(coefficient, power)| {
                            let falling: f64 =
                                (0..j as i32).map(|i| f64::from(power - i)).product();
                            coefficient
                                * falling
                                * delta.powi(power - j as i32)
                                * radius.powi(j as i32)
                        })
                        .sum();
                    let derivative = derivative.into_ff64().0;
                    assert!(
                        (derivative - expected).abs() < 1.0e-12 * expected.abs(),
                        "LU order {lu_cut_order}: t-derivative {j} is {derivative}, not {expected}"
                    );
                }

                let finite_parts = lu_rescaled_finite_parts(
                    2,
                    lu_derivative_order,
                    radius_star,
                    q(settings.sliver_width) * e_cm,
                    q(settings.sliver_width) * e_cm,
                    |radius, radius_star| {
                        let delta = radius.clone() - radius_star;
                        measured(radius, radius_star) * &delta * &delta
                    },
                );
                for (j, [finite_part, scale]) in finite_parts.into_iter().enumerate() {
                    assert!(
                        finite_part.abs() < 1.0e-12 * scale,
                        "LU order {lu_cut_order}: coefficient {j} has finite part {finite_part} \
                         of scale {scale}"
                    );
                }
            }
        }
        /// The generated helpers of the threshold `a` of order two and `b` of order one of
        /// `1/((r-a)² (r-b))`, evaluated through the runtime parameter assembly with the dampers of
        /// one profile, `N = n + 1` at LU derivative order `n`, add up to the confluent divided
        /// difference over `a, a, b` of the mirrored kernel
        /// `K(x) = h_{-1}(r, x)/(r-x) + h_{-1}(-r, x)/(-r-x)`. In every `t`-derivative to LU cut
        /// order 3, on hard and smooth slivers with a fixed and a dynamic width, and at
        /// `|a-b| = 1e-3` and `1e-6`, the sum matches its regular limit `[ε²] K(a+ε)` to `O(|a-b|)`,
        /// while each helper grows like `|a-b|^(-2)`. On a hard sliver, the profile of the simple
        /// pole of `b` alone, `N = n`, leaves a spurious pole in `a - b`.
        #[test]
        fn coalescing_lu_threshold_helpers_cancel_their_spurious_poles() {
            test_initialise().unwrap();
            let e_cm = q(1.0);
            let a = q(1.3);
            for lu_cut_order in [2, 3] {
                let lu_derivative_order = lu_cut_order - 1;
                let shape = simple_n_deriv_shape(lu_derivative_order);
                let build = |order: u8| {
                    let (pieces, _) =
                        CrossSectionGraph::single_th_prefactor_helper_atoms(order, 1, false, false);
                    RefCell::new(
                        GenericEvaluator::new_from_raw_params(
                            [pieces.local],
                            &CrossSectionGraph::single_th_prefactor_helper_params(order, false),
                            &FunctionMap::new(),
                            vec![],
                            OptimizationSettings::default(),
                            Some((shape.clone(), Vec::new())),
                            &EvaluatorSettings::default(),
                        )
                        .unwrap()
                        .into_eager_only(),
                    )
                };
                let (raised, simple) = (build(2), build(1));
                for (smooth_sliver, dynamic_width) in
                    [(false, false), (false, true), (true, false), (true, true)]
                {
                    let settings = UVLocalisationSettings {
                        sliver_width: 1.5,
                        gaussian_width: 1.0,
                        smooth_sliver,
                        dynamic_width,
                        ..Default::default()
                    };
                    let shared = ThresholdDamperProfile::new(&settings, lu_derivative_order, 2);
                    let own = ThresholdDamperProfile::new(&settings, lu_derivative_order, 1);
                    let width = q(1.5) * if dynamic_width { a } else { e_cm };
                    for separation in [1.0e-3, 1.0e-6] {
                        let b = a + q(separation);
                        let mut largest_mismatch = 0.0_f64;
                        for u in [-0.6, -0.3, 0.3, 0.7] {
                            let radius_value = a + q(u) * width;
                            let mut coefficients = vec![q(0.0); lu_derivative_order + 1];
                            coefficients[..2].fill(radius_value);
                            let radius =
                                new_from_values(&HyperDual::new(shape.clone()), &coefficients);
                            let at = |threshold: F<Q>| new_constant(&radius, &threshold);
                            let sum_and_tolerance = |profile_b: ThresholdDamperProfile<'_>| {
                                let helpers = [
                                    measured_helper(
                                        &mut raised.borrow_mut(),
                                        lu_cut_order,
                                        &[q(1.0) / (a - b), -q(1.0) / ((a - b) * (a - b))],
                                        &radius,
                                        &at(a),
                                        &e_cm,
                                        shared,
                                    ),
                                    measured_helper(
                                        &mut simple.borrow_mut(),
                                        lu_cut_order,
                                        &[q(1.0) / ((b - a) * (b - a))],
                                        &radius,
                                        &at(b),
                                        &e_cm,
                                        profile_b,
                                    ),
                                ];
                                (0..=lu_derivative_order)
                                    .map(|j| {
                                        let [first, second] = [&helpers[0], &helpers[1]]
                                            .map(|helper| helper.values[j]);
                                        (first + second, first.abs() + second.abs())
                                    })
                                    .collect::<Vec<_>>()
                            };

                            // [ε²] and [ε³] of K(a+ε) at r(t), each as its t-coefficients.
                            let reference_shape = mixed_derivative_shape(&[lu_derivative_order, 3]);
                            let unit = HyperDual::from_values(
                                reference_shape.clone(),
                                vec![q(0.0); reference_shape.len()],
                            );
                            let rescaled =
                                unit.variable(0, q(1.0)) * new_constant(&unit, &radius_value);
                            let moving = unit.variable(1, a);
                            let kernel = [rescaled.clone(), -rescaled].into_iter().fold(
                                new_constant(&unit, &q(0.0)),
                                |kernel, radius| {
                                    kernel
                                        + shared.simple_pole_damper(&radius, &moving, &e_cm)
                                            / (radius - moving.clone())
                                },
                            );
                            let coefficient = |j: usize, power: usize| {
                                let index = reference_shape
                                    .iter()
                                    .position(|orders| orders[..] == [j, power])
                                    .expect("the rectangular shape has every coefficient");
                                kernel.values[index]
                            };
                            let tolerance = |j: usize, magnitude: F<Q>| {
                                q(4.0 * separation)
                                    * (coefficient(j, 2).abs() + coefficient(j, 3).abs())
                                    + q(1.0e3) * e_cm.epsilon() * magnitude
                            };

                            for (j, (sum, magnitude)) in
                                sum_and_tolerance(shared).into_iter().enumerate()
                            {
                                let expected = coefficient(j, 2);
                                assert!(
                                    (sum - expected).abs() <= tolerance(j, magnitude),
                                    "LU order {lu_cut_order}, {settings:?}, |a-b| = \
                                     {separation}, u = {u}: coefficient {j} is {sum}, not \
                                     {expected}"
                                );
                            }
                            if !smooth_sliver {
                                let (sum, magnitude) = sum_and_tolerance(own)[0];
                                let mismatch = ((sum - coefficient(0, 2)).abs()
                                    / tolerance(0, magnitude))
                                .into_ff64()
                                .0;
                                largest_mismatch = largest_mismatch.max(mismatch);
                            }
                        }
                        if !smooth_sliver {
                            assert!(
                                largest_mismatch > 1.0e3,
                                "LU order {lu_cut_order}, {settings:?}, |a-b| = {separation}: \
                                 the profile of b alone only misses by {largest_mismatch} \
                                 tolerances"
                            );
                        }
                    }
                }
            }
        }
    }
}
