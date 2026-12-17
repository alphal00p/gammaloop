use std::{collections::BTreeMap, path::Path, sync::Arc};

use crate::cff::{Esurface, EsurfaceID, OrientationID};
use crate::settings::runtime::SoftPinchDampingSettings;
use bincode_trait_derive::{Decode, Encode};
use color_eyre::Result;
use eyre::{Context, eyre};
use itertools::Itertools;
use linnet::half_edge::involution::{EdgeIndex, EdgeVec, Orientation};
use smallvec::{SmallVec, smallvec};
use spenso::algebra::{algebraic_traits::IsZero, complex::Complex};
use symbolica::domains::{
    dual::{DualNumberStructure, HyperDual},
    float::{Real, RealLike},
};
use tracing::{debug, warn};
use typed_index_collections::{TiVec, ti_vec};

use crate::{
    GammaLoopContext,
    cff::{
        CutCFFIndex,
        esurface::{
            EsurfaceCollection, ExistingEsurfaceId, ExistingThresholds,
            esurface_value_is_strictly_inside,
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
    },
    settings::{
        GlobalSettings, RuntimeSettings,
        global::{FrozenCompilationMode, RepresentationMode},
    },
    subtraction::{
        RstarTDependenceEvaluator, RstarTDependenceInput, evaluate_integrated_ct_normalisation,
        evaluate_integrated_ct_normalisation_dual, evaluate_local_ct_envelopes,
        evaluate_local_ct_envelopes_dual,
        overlap_subspace::{self, OverlapGroup, OverlapInput, OverlapKinematics, OverlapStructure},
    },
    utils::{
        ArbPrec, F, FloatLike,
        hyperdual_utils::{
            CutCFFVariableIndices, DualOrNot, MonomialOrder, dualize_dual_t_to_dual_r_t,
            extract_coefficient_t_duals, extract_t_derivatives, extract_t_derivatives_complex,
            new_constant, shape_from_cut_cff_index, simple_n_deriv_shape,
            variable_indices_from_cut_cff_index,
        },
        newton_solver::{NewtonIterationResult, RadialRootIdentity},
    },
    uv::forest::ParametricIntegrands,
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

/// The pass-one jet of a single threshold helper evaluation, with any user multipliers
/// applied to its local and integrated pieces.
fn complete_single_helper<T: FloatLike>(
    evaluation: SingleThresholdHelperEvaluation<T>,
    coefficients: Option<&SingleMultiplierCoefficients<T>>,
    outputs: LUThresholdHelperOutputs,
    order: usize,
    zero: &F<T>,
) -> ThresholdHelperValue<T> {
    if let Some(coefficients) = coefficients {
        weight_single_multiplier_pieces(evaluation.into_pieces(), coefficients, order, zero)
    } else if outputs == LUThresholdHelperOutputs::Pieces {
        let pieces = evaluation.into_pieces();
        let mut result = pieces.local;
        result += pieces.integrated;
        result
    } else {
        evaluation.into_legacy()
    }
}

/// The pass-one jet of an iterated threshold helper evaluation, with any user
/// multipliers applied to its four pieces.
fn complete_iterated_helper<T: FloatLike>(
    evaluation: IteratedThresholdHelperEvaluation<T>,
    coefficients: Option<&IteratedMultiplierCoefficients<T>>,
    outputs: LUThresholdHelperOutputs,
    order: usize,
    zero: &F<T>,
) -> ThresholdHelperValue<T> {
    if let Some(coefficients) = coefficients {
        weight_iterated_multiplier_pieces(evaluation.into_pieces(), coefficients, order, zero)
    } else if outputs == LUThresholdHelperOutputs::Pieces {
        let pieces = evaluation.into_pieces();
        let mut result = pieces.local_local;
        result += pieces.local_integrated;
        result += pieces.integrated_local;
        result += pieces.integrated_integrated;
        result
    } else {
        evaluation.into_legacy()
    }
}

/// The contributions `(r, H[u_r f])` of the non-constant unit monomials of the
/// residue jet `f` with variables `axes`, where `complete` evaluates and completes
/// the threshold helper `H` of a pass-one jet. See [`LUThresholdPieceTotal`].
fn monomial_contributions<T: FloatLike>(
    f: &ThresholdHelperValue<T>,
    axes: CutCFFVariableIndices,
    mut complete: impl FnMut(&ThresholdHelperValue<T>) -> ThresholdHelperValue<T>,
) -> Vec<(MonomialOrder, ThresholdHelperValue<T>)> {
    unit_monomials(f, axes)
        .into_iter()
        .map(|(monomial, unit)| {
            (
                monomial,
                complete(&multiply_dual_or_not_complex(f.clone(), &unit)),
            )
        })
        .collect()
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

fn extend_plain_helper_real_params<T: FloatLike>(
    params: &mut Vec<Complex<F<T>>>,
    value: &DualOrNot<F<T>>,
    t_variable: Option<usize>,
) {
    match value {
        DualOrNot::Dual(dual) => {
            if let Some(t_variable) = t_variable {
                params.extend(
                    extract_t_derivatives(extract_zero_threshold_coefficient_t_dual(
                        dual, t_variable,
                    ))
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
                    params.extend(extract_t_derivatives_complex(coefficient_dual));
                }
            } else {
                params.extend(dual.values.iter().cloned());
            }
        }
        DualOrNot::NonDual(value) => params.push(value.clone()),
    }
}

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
                    params.extend(
                        extract_t_derivatives(coefficient_dual)
                            .into_iter()
                            .map(Complex::new_re),
                    );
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
    threshold_params: &ThresholdParams<T>,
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
        &threshold_params.esurface_derivative,
        t_variable,
        variable_indices
            .left_threshold
            .or(variable_indices.right_threshold),
    );
    extend_plain_helper_real_params(&mut helper_params, &threshold_params.radius, t_variable);
    extend_plain_helper_real_params(
        &mut helper_params,
        &threshold_params.radius_star,
        t_variable,
    );
    extend_plain_helper_real_params(
        &mut helper_params,
        &threshold_params.uv_damp_plus,
        t_variable,
    );
    extend_plain_helper_real_params(
        &mut helper_params,
        &threshold_params.uv_damp_minus,
        t_variable,
    );
    extend_plain_helper_real_params(&mut helper_params, &threshold_params.h_function, t_variable);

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
    left_threshold_params: &ThresholdParams<T>,
    right_threshold_params: &ThresholdParams<T>,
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
        &left_threshold_params.esurface_derivative,
        t_variable,
        variable_indices.left_threshold,
    );
    extend_extracted_eta_params(
        &mut helper_params,
        &right_threshold_params.esurface_derivative,
        t_variable,
        variable_indices.right_threshold,
    );

    extend_plain_helper_real_params(
        &mut helper_params,
        &left_threshold_params.radius,
        t_variable,
    );
    extend_plain_helper_real_params(
        &mut helper_params,
        &left_threshold_params.radius_star,
        t_variable,
    );
    extend_plain_helper_real_params(
        &mut helper_params,
        &left_threshold_params.uv_damp_plus,
        t_variable,
    );
    extend_plain_helper_real_params(
        &mut helper_params,
        &left_threshold_params.uv_damp_minus,
        t_variable,
    );
    extend_plain_helper_real_params(
        &mut helper_params,
        &left_threshold_params.h_function,
        t_variable,
    );

    extend_plain_helper_real_params(
        &mut helper_params,
        &right_threshold_params.radius,
        t_variable,
    );
    extend_plain_helper_real_params(
        &mut helper_params,
        &right_threshold_params.radius_star,
        t_variable,
    );
    extend_plain_helper_real_params(
        &mut helper_params,
        &right_threshold_params.uv_damp_plus,
        t_variable,
    );
    extend_plain_helper_real_params(
        &mut helper_params,
        &right_threshold_params.uv_damp_minus,
        t_variable,
    );
    extend_plain_helper_real_params(
        &mut helper_params,
        &right_threshold_params.h_function,
        t_variable,
    );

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
        .does_not_contain(&esurface.energies, graph)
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
        .contains(&esurface.energies, graph)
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

pub(crate) type CutSoftPinchEdges = (
    TiVec<LeftThresholdId, Vec<EdgeIndex>>,
    TiVec<RightThresholdId, Vec<EdgeIndex>>,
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
    /// Massless edges whose soft limit pinches each threshold; empty when it cannot become pinched.
    pub soft_pinch_edges: TiVec<CutGroupId, CutSoftPinchEdges>,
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
}

pub(crate) struct LUCountertermEvaluation<T: FloatLike> {
    pub total: Complex<F<T>>,
    pub components: Option<Vec<GenericThresholdCountertermComponentWeight<T>>>,
}

/// Identity of one projected counterterm point, shared by all its LU orders.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum LUThresholdPieceKey {
    Left {
        overlap_group: usize,
        threshold: LeftThresholdId,
    },
    Right {
        overlap_group: usize,
        threshold: RightThresholdId,
    },
    Iterated {
        left_overlap_group: usize,
        left: LeftThresholdId,
        right_overlap_group: usize,
        right: RightThresholdId,
    },
}

/// One threshold of a projected counterterm point and its radial projection.
#[derive(Clone, Debug)]
pub(crate) struct LUThresholdSide {
    /// Sorted energy edges of the threshold E-surface.
    pub(crate) energies: Vec<EdgeIndex>,
    /// The threshold's own parent LMB.
    pub(crate) parent_lmb: LmbIndex,
    /// Active loop indices of the projection in that LMB.
    pub(crate) active: Vec<LoopIndex>,
    /// Canonical identity-frame centre of each active loop momentum.
    pub(crate) center: Vec<ThreeMomentum<F<f64>>>,
}

/// The subtracted total of one projected counterterm point, summed over its LU
/// orders after pass two. Pass two is linear, so the totals of all points sum
/// to the ordinary counterterm, and each can be weighted by a constant scalar.
///
/// A raised residue differentiates a weight that varies along its counterterm map.
/// Since the threshold helper and pass two are linear in the pass-one jet `f`, the
/// weighted total is `sum_r W^(r) C_r`, where `C_r` completes `u_r f` for the unit
/// monomial `u_r` of the jet shape and `W^(r)` is the Taylor coefficient of the
/// weight at the projected point.
#[derive(Clone, Debug)]
pub(crate) struct LUThresholdPieceTotal<T: FloatLike> {
    pub(crate) key: LUThresholdPieceKey,
    /// One side for a single threshold; left and right for an iterated one.
    pub(crate) sides: SmallVec<[LUThresholdSide; 2]>,
    /// Real projected point in the graph LMB and the probe-rotated frame.
    pub(crate) projected_point: MomentumSample<T>,
    /// Largest threshold pole order among the contributing pieces.
    pub(crate) max_threshold_order: usize,
    /// Largest LU cut order among the contributing pieces.
    pub(crate) max_lu_order: usize,
    pub(crate) total: Complex<F<T>>,
    /// `C_r` of each canonical monomial `r` of the contributing jet shapes. The
    /// constant monomial carries `total`.
    pub(crate) basis_totals: SmallVec<[(MonomialOrder, Complex<F<T>>); 4]>,
    /// Jets of the projected loop momenta of the contributing raised residues, one per
    /// jet shape that no other retained shape contains.
    pub(crate) dual_projected_loop_moms: SmallVec<[DualProjectedMomenta<T>; 1]>,
}

/// The jet of a projected counterterm point in the variables of one residue shape,
/// in the graph LMB and the probe-rotated frame.
#[derive(Clone, Debug)]
pub(crate) struct DualProjectedMomenta<T: FloatLike> {
    /// The variables of the jets.
    pub(crate) axes: CutCFFVariableIndices,
    /// The largest monomial of the jets.
    pub(crate) max_order: MonomialOrder,
    pub(crate) loop_moms: LoopMomenta<HyperDual<F<T>>>,
}

/// Pass-one jets of one projected point, per canonical monomial.
type MonomialPassOne<T> = SmallVec<[(MonomialOrder, DualOrNot<Complex<F<T>>>); 4]>;

/// How [`LUThresholdPieceCollector`] should collect a threshold counterterm piece.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum SmoothPieceCollection {
    /// The piece's smooth weight is identically zero; skip collecting it.
    Skip,
    /// Scalar weighting suffices; record only the constant monomial total.
    ScalarOnly,
    /// Raised pole needs dual-jet basis contraction; collect all unit monomials and
    /// projected momentum jets.
    WithMonomials,
}

/// Per-piece collection filter passed into [`LUThresholdPieceCollector::with_filter`].
pub(crate) type SmoothPieceFilter<'a> =
    &'a dyn Fn(&[LUThresholdSide], usize, usize) -> SmoothPieceCollection;

/// Collects [`LUThresholdPieceTotal`]s during [`LUCounterTerm::evaluate`].
pub(crate) struct LUThresholdPieceCollector<'a, T: FloatLike> {
    pub(crate) pieces: Vec<LUThresholdPieceTotal<T>>,
    /// Pass-one sums of the current LU order of each point, per canonical monomial.
    pass_one: Vec<MonomialPassOne<T>>,
    /// Optional per-piece collection policy; when absent, every piece collects all monomials.
    filter: Option<SmoothPieceFilter<'a>>,
}

impl<T: FloatLike> std::fmt::Debug for LUThresholdPieceCollector<'_, T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("LUThresholdPieceCollector")
            .field("pieces", &self.pieces)
            .field("pass_one", &self.pass_one)
            .field("has_filter", &self.filter.is_some())
            .finish()
    }
}

impl<T: FloatLike> Default for LUThresholdPieceCollector<'_, T> {
    fn default() -> Self {
        Self {
            pieces: Vec::new(),
            pass_one: Vec::new(),
            filter: None,
        }
    }
}

impl<'a, T: FloatLike> LUThresholdPieceCollector<'a, T> {
    /// Collect pieces using `filter` to skip zero-weight pieces and avoid extra
    /// per-monomial helper/pass-two evaluations when scalar weighting suffices.
    pub(crate) fn with_filter(filter: SmoothPieceFilter<'a>) -> Self {
        Self {
            pieces: Vec::new(),
            pass_one: Vec::new(),
            filter: Some(filter),
        }
    }

    fn collection_mode(
        &self,
        key: LUThresholdPieceKey,
        sides: &[LUThresholdSide],
        cut_cff_index: &CutCFFIndex,
    ) -> SmoothPieceCollection {
        let Some(filter) = self.filter else {
            return SmoothPieceCollection::WithMonomials;
        };
        let threshold_order = cut_cff_index
            .left_threshold_order
            .into_iter()
            .chain(cut_cff_index.right_threshold_order)
            .max()
            .unwrap_or(1);
        let lu_order = cut_cff_index.lu_cut_order.unwrap_or(1);
        let (max_threshold_order, max_lu_order) = self
            .pieces
            .iter()
            .find(|piece| piece.key == key)
            .map_or((threshold_order, lu_order), |piece| {
                (
                    piece.max_threshold_order.max(threshold_order),
                    piece.max_lu_order.max(lu_order),
                )
            });
        filter(sides, max_threshold_order, max_lu_order)
    }

    /// Add the pass-one contributions `(r, u_r f)` of one residue of the current LU
    /// order to its point `projected`, starting with the constant monomial.
    fn add(
        &mut self,
        key: LUThresholdPieceKey,
        sides: SmallVec<[LUThresholdSide; 2]>,
        projected: &MomentumSample<T>,
        cut_cff_index: &CutCFFIndex,
        collect_dual_momenta: bool,
        contributions: impl IntoIterator<Item = (MonomialOrder, DualOrNot<Complex<F<T>>>)>,
    ) {
        let index = match self.pieces.iter().position(|piece| piece.key == key) {
            Some(index) => index,
            None => {
                let mut projected_point = projected.clone();
                projected_point.sample.dual_loop_moms = None;
                let zero = projected_point.zero();
                self.pieces.push(LUThresholdPieceTotal {
                    key,
                    sides,
                    projected_point,
                    max_threshold_order: 0,
                    max_lu_order: 0,
                    total: Complex::new_re(zero),
                    basis_totals: SmallVec::new(),
                    dual_projected_loop_moms: SmallVec::new(),
                });
                self.pass_one.push(SmallVec::new());
                self.pieces.len() - 1
            }
        };
        let piece = &mut self.pieces[index];
        let threshold_order = cut_cff_index
            .left_threshold_order
            .into_iter()
            .chain(cut_cff_index.right_threshold_order)
            .max()
            .unwrap_or(1);
        piece.max_threshold_order = piece.max_threshold_order.max(threshold_order);
        piece.max_lu_order = piece
            .max_lu_order
            .max(cut_cff_index.lu_cut_order.unwrap_or(1));
        if collect_dual_momenta {
            let max_order = MonomialOrder::max_of(cut_cff_index);
            if let Some(loop_moms) = projected.sample.dual_loop_moms.as_ref()
                && !piece
                    .dual_projected_loop_moms
                    .iter()
                    .any(|retained| max_order.divides(retained.max_order))
            {
                piece
                    .dual_projected_loop_moms
                    .retain(|retained| !retained.max_order.divides(max_order));
                piece.dual_projected_loop_moms.push(DualProjectedMomenta {
                    axes: variable_indices_from_cut_cff_index(cut_cff_index),
                    max_order,
                    loop_moms: loop_moms.clone(),
                });
            }
        }
        let slots = &mut self.pass_one[index];
        for (monomial, pass_one) in contributions {
            match slots.iter_mut().find(|(slot, _)| *slot == monomial) {
                Some((_, sum)) => *sum += pass_one,
                None => slots.push((monomial, pass_one)),
            }
        }
    }

    /// Complete the current LU order of every point and monomial through pass two.
    fn finish_order(&mut self, mut residue: impl FnMut(DualOrNot<Complex<F<T>>>) -> Complex<F<T>>) {
        for (piece, slots) in self.pieces.iter_mut().zip(&mut self.pass_one) {
            for (monomial, pass_one) in slots.drain(..) {
                let completed = residue(pass_one);
                if monomial == MonomialOrder::CONSTANT {
                    piece.total += completed.clone();
                }
                match piece
                    .basis_totals
                    .iter_mut()
                    .find(|(slot, _)| *slot == monomial)
                {
                    Some((_, total)) => *total += completed,
                    None => piece.basis_totals.push((monomial, completed)),
                }
            }
        }
    }
}

/// The unit monomials `u_r` of the shape of a raised pass-one jet other than the
/// constant, each with its canonical monomial, see [`LUThresholdPieceTotal`]. A
/// simple residue has none.
pub(crate) fn unit_monomials<T: FloatLike>(
    jet: &DualOrNot<Complex<F<T>>>,
    axes: CutCFFVariableIndices,
) -> Vec<(MonomialOrder, DualOrNot<Complex<F<T>>>)> {
    let DualOrNot::Dual(jet) = jet else {
        return Vec::new();
    };
    let zero = jet.values[0].re.zero();
    jet.get_shape()
        .into_iter()
        .enumerate()
        .skip(1)
        .map(|(position, entry)| {
            let mut unit = new_constant(jet, &Complex::new_re(zero.clone()));
            unit.values[position] = Complex::new_re(zero.one());
            (MonomialOrder::of_entry(entry, axes), DualOrNot::Dual(unit))
        })
        .collect()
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

    /// Collect all solved cuts before constructing independent physical-cycle groups.
    /// Local threshold IDs are retained only for residue dispatch; each center's
    /// multichannel complements continue to refer to the complete solve group.
    /// Only representative cut samples enter geometry preparation; the caller
    /// retains its raised LU packets for physical residue evaluation. Additional
    /// packets may carry different momenta and derivatives; none of those values
    /// may alter common centers or the foreign-cut data retained by a group.
    /// Canonical preparation chooses identity-frame centers once; native adoption
    /// retains those decisions and rebuilds only each member's actual fixed data.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn prepare_shared_overlaps<T: FloatLike>(
        &self,
        cut_samples: &[(CutGroupId, &MomentumSample<T>)],
        graph: &Graph,
        masses: &EdgeVec<F<T>>,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        settings: &RuntimeSettings,
        probe_rotation: &Rotation,
        canonical: Option<&TiVec<CutGroupId, Option<LUSharedOverlaps<ArbPrec>>>>,
    ) -> Result<TiVec<CutGroupId, Option<LUSharedOverlaps<T>>>> {
        if canonical.is_none() && !probe_rotation.is_identity() {
            return Err(eyre!(
                "physical overlap centers must be prepared in the canonical identity frame"
            ));
        }
        // Local dispatch can refer to one complete group more than once. Retain
        // its canonical occurrence identity, never compare or hash center values.
        let mut canonical_groups = canonical.map(|locals| {
            locals
                .iter()
                .flatten()
                .flat_map(|local| local.left_groups.iter().chain(&local.right_groups))
                .map(|(group, _)| group)
                .unique_by(|group| Arc::as_ptr(group))
                .collect_vec()
        });
        if let Some(canonical) = canonical
            && (canonical.len() != self.thresholds.len()
                || canonical.iter_enumerated().any(|(cut, overlap)| {
                    overlap.is_some() != cut_samples.iter().any(|(id, _)| *id == cut)
                }))
        {
            return Err(SamplingEvaluationError::UncertainGeometry {
                detail: format!(
                    "physical selector/cut membership differs from canonical graph '{}'",
                    graph.name
                ),
            }
            .into());
        }
        let mut partitions = BTreeMap::new();
        let e_cm = F::from_f64(settings.kinematics.e_cm);
        let existence_threshold = F::from_f64(settings.subtraction.esurface_existence_threshold);
        for &(cut_group_id, cut_sample) in cut_samples {
            let variants = self
                .variant_subspaces
                .as_ref()
                .map(|data| &data[cut_group_id]);
            for side in [
                ThresholdCountertermSide::Left,
                ThresholdCountertermSide::Right,
            ] {
                let (thresholds, legacy, subspaces, variant_ids, active) = match side {
                    ThresholdCountertermSide::Left => (
                        self.thresholds[cut_group_id]
                            .0
                            .iter()
                            .cloned()
                            .collect_vec(),
                        &self.subspaces[cut_group_id].0,
                        variants.map(|data| data.left.raw.as_slice()),
                        variants.map(|data| data.left_variant_ids.raw.as_slice()),
                        self.active_left_thresholds[cut_group_id].raw.as_slice(),
                    ),
                    ThresholdCountertermSide::Right => (
                        self.thresholds[cut_group_id]
                            .1
                            .iter()
                            .cloned()
                            .collect_vec(),
                        &self.subspaces[cut_group_id].1,
                        variants.map(|data| data.right.raw.as_slice()),
                        variants.map(|data| data.right_variant_ids.raw.as_slice()),
                        self.active_right_thresholds[cut_group_id].raw.as_slice(),
                    ),
                    ThresholdCountertermSide::Amplitude => unreachable!(),
                };
                for (local_id, surface) in thresholds.into_iter().enumerate() {
                    if !active[local_id] {
                        continue;
                    }
                    let subspace = subspaces.map_or(legacy, |data| &data[local_id]);
                    let native = cut_sample
                        .lmb_transform(&graph.loop_momentum_basis, subspace.get_lmb(all_lmbs));
                    if !surface
                        .classify_existence_subspace(
                            native.loop_moms(),
                            native.external_moms(),
                            subspace,
                            all_lmbs,
                            graph,
                            masses,
                            &e_cm,
                            &existence_threshold,
                        )?
                        .is_existing()
                    {
                        continue;
                    }
                    let variant_id = variant_ids.map(|ids| ids[local_id]);
                    let group_id = variant_id.and_then(|id| {
                        self.metadata_registry
                            .as_ref()
                            .and_then(|registry| registry.variants.get(id.0))
                            .and_then(|variant| variant.group_id)
                    });
                    let record = GlobalOverlapRecord {
                        cut_group_id,
                        side,
                        local_threshold_id: local_id,
                        variant_id,
                    };
                    partitions
                        .entry((group_id, subspace.solve_signature(all_lmbs)))
                        .or_insert_with(Vec::new)
                        .push((record, surface, subspace.clone(), native));
                }
            }
        }
        let mut groups = Vec::new();
        for ((group_id, signature), entries) in partitions {
            let subspace = entries[0].2.clone();
            let mut thresholds = EsurfaceCollection::new();
            let mut kinematics = Vec::new();
            let mut records = Vec::new();
            let mut prefactor_power = 2;
            for (record, surface, native_subspace, native) in entries {
                let order = match record.side {
                    ThresholdCountertermSide::Left => self.evaluators[record.cut_group_id]
                        .threshold_helpers
                        .left_thresholds[LeftThresholdId::from(record.local_threshold_id)]
                    .keys()
                    .filter_map(|index| index.left_threshold_order)
                    .max()
                    .unwrap_or(1),
                    ThresholdCountertermSide::Right => self.evaluators[record.cut_group_id]
                        .threshold_helpers
                        .right_thresholds[RightThresholdId::from(record.local_threshold_id)]
                    .keys()
                    .filter_map(|index| index.right_threshold_order)
                    .max()
                    .unwrap_or(1),
                    ThresholdCountertermSide::Amplitude => unreachable!(),
                };
                let num_right = self.thresholds[record.cut_group_id].1.len();
                let iterated_order = self.evaluators[record.cut_group_id]
                    .threshold_helpers
                    .iterated
                    .iter()
                    .enumerate()
                    .filter(|(index, _)| match record.side {
                        ThresholdCountertermSide::Left => {
                            index / num_right == record.local_threshold_id
                        }
                        ThresholdCountertermSide::Right => {
                            index % num_right == record.local_threshold_id
                        }
                        ThresholdCountertermSide::Amplitude => false,
                    })
                    .flat_map(|(_, evaluator)| evaluator.keys())
                    .filter_map(|index| match record.side {
                        ThresholdCountertermSide::Left => index.left_threshold_order,
                        ThresholdCountertermSide::Right => index.right_threshold_order,
                        ThresholdCountertermSide::Amplitude => None,
                    })
                    .max()
                    .unwrap_or(1);
                let order = order.max(iterated_order);
                // An even power strictly above every pole order suppresses every
                // omitted threshold, including the derivatives of raised residues.
                prefactor_power = prefactor_power.max(2 * (order / 2 + 1));
                thresholds.push(surface);
                kinematics.push(native.lmb_transform(
                    native_subspace.get_lmb(all_lmbs),
                    subspace.get_lmb(all_lmbs),
                ));
                records.push(record);
            }
            let overlap = if let Some(groups) = &mut canonical_groups {
                let index = groups.iter().position(|group| {
                    group.records == records
                        && group.subspace.solve_signature(all_lmbs) == signature
                        && group.subspace.get_lmb(all_lmbs).loop_edges
                            == subspace.get_lmb(all_lmbs).loop_edges
                        && group.prefactor_power == prefactor_power
                }).ok_or_else(|| SamplingEvaluationError::UncertainGeometry {
                    detail: format!("physical overlap membership differs from canonical graph '{}' group {:?}, records {:?}", graph.name, group_id, records),
                })?;
                groups.remove(index).overlap.clone()
            } else {
                let solver_kinematics = kinematics
                    .iter()
                    .map(|sample| OverlapKinematics {
                        loop_moms: sample.loop_moms().iter().map(|p| p.to_f64()).collect(),
                        external_momenta: sample
                            .external_moms()
                            .iter()
                            .map(|p| p.to_f64())
                            .collect(),
                        edge_masses: None,
                    })
                    .collect_vec();
                let existing: ExistingThresholds = thresholds.keys().collect();
                // The solver sees rounded kinematics. A surface through a candidate center can
                // round to either side of it, so certify every center in the native precision,
                // exactly as `solve_rstar` does when it adopts the center.
                let exact_center_validator =
                    |surfaces: &ExistingThresholds, center: &LoopMomenta<F<f64>>| {
                        surfaces.iter().all(|&surface_id| {
                            let value = threshold_value_at_canonical_center(
                                &thresholds[surface_id],
                                &kinematics[surface_id.0],
                                center,
                                &subspace,
                                all_lmbs,
                                masses,
                                probe_rotation,
                            );
                            esurface_value_is_strictly_inside(&value, &e_cm)
                        })
                    };
                let input = OverlapInput {
                    graph,
                    settings,
                    subspace: &subspace,
                    threshold_subspaces: None,
                    lmbs: all_lmbs,
                    thresholds: &thresholds,
                    edge_masses: masses.iter().map(|(_, mass)| F(mass.to_f64())).collect(),
                    surface_kinematics: Some(&solver_kinematics),
                    exact_center_validator: Some(&exact_center_validator),
                };
                let first = &solver_kinematics[0];
                overlap_subspace::find_maximal_overlap(
                    &input,
                    &existing,
                    &first.loop_moms,
                    &first.external_momenta,
                    probe_rotation,
                )?
            };
            crate::debug_tags!(#integration, #subtraction, #threshold, #inspect, #center;
                graph = %graph.name, group_id = ?group_id,
                file.solve_signature = ?signature,
                file.instances = ?records.iter().map(|record| (record.cut_group_id, record.side, record.local_threshold_id, record.variant_id)).collect_vec(),
                centers = overlap.overlap_groups.len(),
                "prepared complete threshold solve group"
            );
            groups.push(Arc::new(ThresholdSolveGroup {
                thresholds,
                subspace,
                kinematics,
                records,
                overlap,
                prefactor_power,
            }));
        }
        if canonical_groups
            .as_ref()
            .is_some_and(|groups| !groups.is_empty())
        {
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
            // Some(empty) retains an accepted physical cut with no existing
            // thresholds; None denotes a cut excluded before overlap preparation.
            result[cut_group_id] = Some(local);
        }
        Ok(result)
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
        mut pieces: Option<&mut LUThresholdPieceCollector<'_, T>>,
    ) -> Result<LUCountertermEvaluation<T>> {
        self.ensure_active_cut_group(cut_group_id)?;

        // Metadata alone does not request runtime allocations. Detailed storage is enabled only
        // for an accepted event whose caller explicitly asked for additional weights.
        // Collected points replace the detailed decomposition.
        let record_components =
            record_components && pieces.is_none() && self.metadata_registry.is_some();
        let additional_params = settings.additional_params::<T>();

        let (left_thresholds_typed, right_thresholds_typed) = &self.thresholds[cut_group_id];
        let (left_soft_pinch_edges, right_soft_pinch_edges) = &self.soft_pinch_edges[cut_group_id];

        let left_thresholds = TiVec::from_ref(&left_thresholds_typed.raw);
        let right_thresholds = TiVec::from_ref(&right_thresholds_typed.raw);

        if left_thresholds.is_empty() && right_thresholds.is_empty() {
            return Ok(LUCountertermEvaluation {
                total: Complex::new_re(kinematic_point.representative_sample().zero()),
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
                components: record_components.then(Vec::new),
            });
        };
        let left_overlap = &shared.left;
        let right_overlap = &shared.right;
        debug!("left overlap structure: {}", left_overlap);
        debug!("right overlap structure: {}", right_overlap);
        let mut radial_root_failed = false;
        let left_counterterm_builder = CounterTermBuilder::new(
            graph,
            settings,
            left_thresholds,
            kinematic_point.clone(),
            left_overlap,
            masses,
            all_lmbs,
            left_subspace,
            left_threshold_subspaces,
            &left_soft_pinch_edges.raw,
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
            kinematic_point.clone(),
            right_overlap,
            masses,
            all_lmbs,
            right_subspace,
            right_threshold_subspaces,
            &right_soft_pinch_edges.raw,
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
                components: None,
            });
        }

        let zero = kinematic_point.representative_sample().zero();
        let mut total_result = Complex::new_re(zero.clone());
        let mut completed_components = record_components.then(Vec::new);
        let mut threshold_multiplier_workspace = self.evaluators[cut_group_id]
            .threshold_multipliers
            .as_ref()
            .map(|collection| {
                ThresholdMultiplierInputWorkspace::new(collection.layout(), zero.clone())
            });
        if threshold_multiplier_workspace.is_some() && variant_subspaces.is_none() {
            return Err(eyre!(
                "graph '{}' cut group {} has threshold multipliers but no variant/subspace registry",
                graph.name,
                cut_group_id.0,
            ));
        }

        for order in 0..kinematic_point.lu_cut_parameter_cache.len() {
            let mut pending_components = record_components.then(Vec::new);
            let mut left_evaluations = zero_dual_or_not_complex(order, &zero);

            for (overlap_group_index, solutions_group) in left_overlap_solutions.iter().enumerate()
            {
                for solution in solutions_group {
                    let representative_sample = solution.rstar_sample_for_order(order);
                    let left_threshold_id =
                        LeftThresholdId::from(representative_sample.get_esurface_id().0);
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
                        );
                        debug!("left threshold parameters");

                        let left_threshold_params: ThresholdParams<T> =
                            sample.extract_threshold_parameters(true);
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
                            Some(&left_threshold_params),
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
                            &sample.value_of_multi_channeling_factor,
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
                            &left_threshold_params,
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
                            let helper_completed_result = complete_single_helper(
                                helper_evaluation,
                                multiplier_coefficients.as_ref(),
                                threshold_helper_outputs,
                                order,
                                &zero,
                            );
                            if let Some(pieces) = pieces.as_deref_mut() {
                                let key = LUThresholdPieceKey::Left {
                                    overlap_group: overlap_group_index,
                                    threshold: left_threshold_id,
                                };
                                let sides: SmallVec<[LUThresholdSide; 2]> =
                                    smallvec![solution.threshold_side()];
                                let mode = pieces.collection_mode(key, &sides, &cut_cff_index);
                                if mode != SmoothPieceCollection::Skip {
                                    let collect_monomials =
                                        mode == SmoothPieceCollection::WithMonomials;
                                    let raised = if collect_monomials {
                                        monomial_contributions(
                                            &result_of_this_ct,
                                            variable_indices,
                                            |threshold_result| {
                                                let evaluation = evaluate_threshold_helper_single(
                                                    ThresholdHelperEvaluationContext {
                                                        helper: self.evaluators[cut_group_id]
                                                            .threshold_helpers
                                                            .left_thresholds[left_threshold_id]
                                                            .get_mut(&cut_cff_index)
                                                            .unwrap(),
                                                        cut_cff_index: &cut_cff_index,
                                                        threshold_result,
                                                        outputs: threshold_helper_outputs,
                                                        evaluation_meta_data,
                                                    },
                                                    &left_threshold_params,
                                                );
                                                complete_single_helper(
                                                    evaluation,
                                                    multiplier_coefficients.as_ref(),
                                                    threshold_helper_outputs,
                                                    order,
                                                    &zero,
                                                )
                                            },
                                        )
                                    } else {
                                        Vec::new()
                                    };
                                    pieces.add(
                                        key,
                                        sides,
                                        &inverse_transformed_sample,
                                        &cut_cff_index,
                                        collect_monomials,
                                        [(
                                            MonomialOrder::CONSTANT,
                                            helper_completed_result.clone(),
                                        )]
                                        .into_iter()
                                        .chain(raised)
                                        .map(
                                            |(monomial, pass_one)| {
                                                (monomial, negate_dual_or_not_complex(pass_one))
                                            },
                                        ),
                                    );
                                }
                            }
                            left_evaluations += helper_completed_result;
                        }
                    }
                }
            }

            let mut right_evaluations = zero_dual_or_not_complex(order, &zero);

            for (overlap_group_index, solutions_group) in right_overlap_solutions.iter().enumerate()
            {
                for solution in solutions_group {
                    let representative_sample = solution.rstar_sample_for_order(order);
                    let right_threshold_id =
                        RightThresholdId::from(representative_sample.get_esurface_id().0);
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
                        );
                        debug!("right threshold parameters");
                        let right_threshold_params: ThresholdParams<T> =
                            sample.extract_threshold_parameters(true);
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
                            Some(&right_threshold_params),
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
                            &sample.value_of_multi_channeling_factor,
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
                            &right_threshold_params,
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
                            let helper_completed_result = complete_single_helper(
                                helper_evaluation,
                                multiplier_coefficients.as_ref(),
                                threshold_helper_outputs,
                                order,
                                &zero,
                            );
                            if let Some(pieces) = pieces.as_deref_mut() {
                                let key = LUThresholdPieceKey::Right {
                                    overlap_group: overlap_group_index,
                                    threshold: right_threshold_id,
                                };
                                let sides: SmallVec<[LUThresholdSide; 2]> =
                                    smallvec![solution.threshold_side()];
                                let mode = pieces.collection_mode(key, &sides, &cut_cff_index);
                                if mode != SmoothPieceCollection::Skip {
                                    let collect_monomials =
                                        mode == SmoothPieceCollection::WithMonomials;
                                    let raised = if collect_monomials {
                                        monomial_contributions(
                                            &result_of_this_ct,
                                            variable_indices,
                                            |threshold_result| {
                                                let evaluation = evaluate_threshold_helper_single(
                                                    ThresholdHelperEvaluationContext {
                                                        helper: self.evaluators[cut_group_id]
                                                            .threshold_helpers
                                                            .right_thresholds[right_threshold_id]
                                                            .get_mut(&cut_cff_index)
                                                            .unwrap(),
                                                        cut_cff_index: &cut_cff_index,
                                                        threshold_result,
                                                        outputs: threshold_helper_outputs,
                                                        evaluation_meta_data,
                                                    },
                                                    &right_threshold_params,
                                                );
                                                complete_single_helper(
                                                    evaluation,
                                                    multiplier_coefficients.as_ref(),
                                                    threshold_helper_outputs,
                                                    order,
                                                    &zero,
                                                )
                                            },
                                        )
                                    } else {
                                        Vec::new()
                                    };
                                    pieces.add(
                                        key,
                                        sides,
                                        &inverse_transformed_sample,
                                        &cut_cff_index,
                                        collect_monomials,
                                        [(
                                            MonomialOrder::CONSTANT,
                                            helper_completed_result.clone(),
                                        )]
                                        .into_iter()
                                        .chain(raised)
                                        .map(
                                            |(monomial, pass_one)| {
                                                (monomial, negate_dual_or_not_complex(pass_one))
                                            },
                                        ),
                                    );
                                }
                            }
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
                    let left_sample_representative = left_solution.rstar_sample_for_order(order);
                    for (right_overlap_group_index, right_solutions_group) in
                        right_overlap_solutions.iter().enumerate()
                    {
                        for right_solution in right_solutions_group {
                            let right_sample_representative =
                                right_solution.rstar_sample_for_order(order);
                            let iterated_index = (
                                LeftThresholdId::from(
                                    left_sample_representative.get_esurface_id().0,
                                ),
                                RightThresholdId::from(
                                    right_sample_representative.get_esurface_id().0,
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
                                );
                                let sample_right = right_solution.rstar_sample_for_cut_cff_index(
                                    &cut_cff_index,
                                    variable_indices.right_threshold,
                                );

                                let left_threshold_params: ThresholdParams<T> =
                                    sample_left.extract_threshold_parameters(false);
                                let right_threshold_params: ThresholdParams<T> =
                                    sample_right.extract_threshold_parameters(false);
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
                                    sample_left.value_of_multi_channeling_factor.clone(),
                                    &sample_right.value_of_multi_channeling_factor,
                                );

                                let params = T::get_parameters(
                                    param_builder,
                                    (false, false),
                                    graph,
                                    &inverse_transformed_momentum_sample,
                                    settings.kinematics.externals.get_helicities(),
                                    &additional_params,
                                    Some(&left_threshold_params),
                                    Some(&right_threshold_params),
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
                                    &left_threshold_params,
                                    &right_threshold_params,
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
                                    let helper_completed_result = complete_iterated_helper(
                                        helper_evaluation,
                                        multiplier_coefficients.as_ref(),
                                        threshold_helper_outputs,
                                        order,
                                        &zero,
                                    );

                                    if let Some(pieces) = pieces.as_deref_mut() {
                                        let key = LUThresholdPieceKey::Iterated {
                                            left_overlap_group: left_overlap_group_index,
                                            left: iterated_index.0,
                                            right_overlap_group: right_overlap_group_index,
                                            right: iterated_index.1,
                                        };
                                        let sides: SmallVec<[LUThresholdSide; 2]> = smallvec![
                                            left_solution.threshold_side(),
                                            right_solution.threshold_side(),
                                        ];
                                        let mode =
                                            pieces.collection_mode(key, &sides, &cut_cff_index);
                                        if mode != SmoothPieceCollection::Skip {
                                            let collect_monomials =
                                                mode == SmoothPieceCollection::WithMonomials;
                                            let raised = if collect_monomials {
                                                monomial_contributions(
                                                    &result_of_this_ct,
                                                    variable_indices,
                                                    |threshold_result| {
                                                        let evaluation =
                                                            evaluate_threshold_helper_iterated(
                                                                ThresholdHelperEvaluationContext {
                                                                    helper: self.evaluators
                                                                        [cut_group_id]
                                                                        .threshold_helpers
                                                                        .iterated[iterated_index]
                                                                        .get_mut(&cut_cff_index)
                                                                        .unwrap(),
                                                                    cut_cff_index: &cut_cff_index,
                                                                    threshold_result,
                                                                    outputs:
                                                                        threshold_helper_outputs,
                                                                    evaluation_meta_data,
                                                                },
                                                                &left_threshold_params,
                                                                &right_threshold_params,
                                                            );
                                                        complete_iterated_helper(
                                                            evaluation,
                                                            multiplier_coefficients.as_ref(),
                                                            threshold_helper_outputs,
                                                            order,
                                                            &zero,
                                                        )
                                                    },
                                                )
                                            } else {
                                                Vec::new()
                                            };
                                            pieces.add(
                                                key,
                                                sides,
                                                &inverse_transformed_momentum_sample,
                                                &cut_cff_index,
                                                collect_monomials,
                                                [(
                                                    MonomialOrder::CONSTANT,
                                                    helper_completed_result.clone(),
                                                )]
                                                .into_iter()
                                                .chain(raised),
                                            );
                                        }
                                    }
                                    cartesian_product_result += helper_completed_result;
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
                total_result += self.evaluators[cut_group_id].evaluate_residue_from_esurface(
                    cut_group_id,
                    order,
                    pass_one_result,
                    cut_esurface,
                    evaluation_meta_data,
                );
                if let Some(pieces) = pieces.as_deref_mut() {
                    let evaluator = &mut self.evaluators[cut_group_id];
                    pieces.finish_order(|pass_one| {
                        evaluator.evaluate_residue_from_esurface(
                            cut_group_id,
                            order,
                            pass_one,
                            cut_esurface,
                            evaluation_meta_data,
                        )
                    });
                }
            }
        }

        Ok(LUCountertermEvaluation {
            total: total_result,
            components: completed_components,
        })
    }
}

/// Value of a threshold at a canonical identity-frame center. The center's bits are promoted
/// exactly and rotated natively, while the complementary coordinates stay at `sample`.
fn threshold_value_at_canonical_center<T: FloatLike>(
    surface: &Esurface,
    sample: &MomentumSample<T>,
    center: &LoopMomenta<F<f64>>,
    subspace: &SubspaceData,
    all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
    masses: &EdgeVec<F<T>>,
    probe_rotation: &Rotation,
) -> F<T> {
    let mut momenta = sample.loop_moms().clone();
    for index in subspace.iter_lmb_indices() {
        momenta[index] = center[index]
            .map(&|value| F(T::from_f64_exact_binary(value.0)))
            .rotate(probe_rotation);
    }
    surface.compute_from_momenta(
        subspace.get_lmb(all_lmbs),
        masses,
        &momenta,
        sample.external_moms(),
    )
}

struct CounterTermBuilder<'a, T: FloatLike> {
    overlap_structure: &'a OverlapStructure,
    real_mass_vector: &'a EdgeVec<F<T>>,
    e_cm: F<T>,
    graph: &'a Graph,
    subspace: &'a SubspaceData,
    threshold_subspaces: Option<&'a [SubspaceData]>,
    /// Soft-pinch edges of each threshold, indexed like `esurface_collection`.
    soft_pinch_edges: &'a [Vec<EdgeIndex>],
    all_lmbs: &'a TiVec<LmbIndex, LoopMomentumBasis>,
    settings: &'a RuntimeSettings,
    esurface_collection: &'a EsurfaceCollection,
    kinematic_point: LUCTKinematicPoint<T>,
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
        kinematic_point: LUCTKinematicPoint<T>,
        overlap_structure: &'a OverlapStructure,
        masses: &'a EdgeVec<F<T>>,
        all_lmbs: &'a TiVec<LmbIndex, LoopMomentumBasis>,
        subspace: &'a SubspaceData,
        threshold_subspaces: Option<&'a [SubspaceData]>,
        soft_pinch_edges: &'a [Vec<EdgeIndex>],
        probe_rotation: &'a Rotation,
        cut_group_id: CutGroupId,
        shared_groups: &'a [(Arc<ThresholdSolveGroup<T>>, usize)],
    ) -> Self {
        Self {
            real_mass_vector: masses,
            e_cm: F::from_f64(settings.kinematics.e_cm),
            graph,
            settings,
            esurface_collection,
            overlap_structure,
            kinematic_point,
            all_lmbs,
            subspace,
            threshold_subspaces,
            soft_pinch_edges,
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
        let transformed_kinematic_point = self.kinematic_point.lmb_transform(
            &self.graph.loop_momentum_basis,
            subspace.get_lmb(self.all_lmbs),
        );
        // A center has only active coordinates. Copy by defining edge instead of
        // transforming its artificial zero complement as a physical sample.
        let mut center = transformed_kinematic_point
            .representative_sample()
            .loop_moms()
            .clone();
        for momentum in center.0.iter_mut() {
            *momentum = ThreeMomentum::new(self.e_cm.zero(), self.e_cm.zero(), self.e_cm.zero());
        }
        let mut canonical_center = Vec::with_capacity(subspace.loopcount());
        let shared_lmb = shared_group.subspace.get_lmb(self.all_lmbs);
        for target_index in subspace.iter_lmb_indices() {
            let edge = subspace.get_lmb(self.all_lmbs).loop_edges[target_index];
            let source_index = shared_lmb
                .loop_edges
                .iter_enumerated()
                .find_map(|(index, &candidate)| (candidate == edge).then_some(index))
                .expect("compatible solve group has the same defining edges");
            canonical_center
                .push(shared_group.overlap.overlap_groups[*shared_center].center[source_index]);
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
            canonical_center,
            shifted_loop_momenta,
            radius,
            transformed_kinematic_point,
            overlap_group: &self.overlap_structure.overlap_groups[group_index],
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
    /// The canonical identity-frame centre of each active coordinate.
    canonical_center: Vec<ThreeMomentum<F<f64>>>,
    shifted_loop_momenta: LoopMomenta<F<T>>,
    radius: F<T>,
    transformed_kinematic_point: LUCTKinematicPoint<T>,
    /// Thresholds of this cut side that are projected about the same center.
    overlap_group: &'a OverlapGroup,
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
        let mut center_with_fixed_complement = representative_sample.loop_moms().clone();
        for loop_index in subspace.iter_lmb_indices() {
            center_with_fixed_complement[loop_index] =
                self.overlap_builder.center[loop_index].clone();
        }

        let shared = self.overlap_builder.shared_group;
        let shared_center = &shared.overlap.overlap_groups[self.overlap_builder.shared_center];
        // Validate every member with its own solved-cut data, including members
        // whose counterterm is dispatched by another cut.
        let center_surface_values = shared_center
            .existing_esurfaces
            .iter()
            .map(|&id| {
                let surface_id = shared.overlap.existing_esurfaces[id];
                let value = threshold_value_at_canonical_center(
                    &shared.thresholds[surface_id],
                    &shared.kinematics[surface_id.0],
                    &shared_center.center,
                    &shared.subspace,
                    lmbs,
                    masses,
                    self.overlap_builder.counterterm_builder.probe_rotation,
                );
                let valid = esurface_value_is_strictly_inside(
                    &value,
                    &self.overlap_builder.counterterm_builder.e_cm,
                );
                (surface_id, value, valid)
            })
            .collect_vec();
        let all_center_values_valid = center_surface_values
            .iter()
            .all(|(_, _, is_valid)| *is_valid);

        crate::debug_tags!(#integration, #subtraction, #threshold, #inspect, #center;
            stage = "lu_threshold_center_values",
            graph = %graph.name,
            selected_esurface_id = self.esurface_id.0,
            rotation_id = %self.overlap_builder.counterterm_builder.probe_rotation.method,
            center_provenance = "canonical_identity_center_promoted_and_rotated_natively",
            subspace_loop_indices = ?subspace.iter_lmb_indices().collect_vec(),
            file.active_center = %format!("{}", self.overlap_builder.center),
            file.center_with_fixed_complement = %format!("{}", center_with_fixed_complement),
            file.surface_values = %center_surface_values
                .iter()
                .map(|(esurface_id, value, is_valid)| format!(
                    "local={} value={:+16e} inside={}",
                    esurface_id.0,
                    value,
                    is_valid,
                ))
                .join("\n"),
            "LU threshold center values"
        );

        if !all_center_values_valid {
            warn!(
                graph = %graph.name,
                selected_esurface_id = self.esurface_id.0,
                rotation_id = %self.overlap_builder.counterterm_builder.probe_rotation.method,
                center_provenance = "canonical_identity_center_promoted_and_rotated_natively",
                center = %center_with_fixed_complement,
                surface_values = %center_surface_values
                    .iter()
                    .map(|(esurface_id, value, is_valid)| format!(
                        "local={} value={:+16e} inside={}",
                        esurface_id.0,
                        value,
                        is_valid,
                    ))
                    .join("; "),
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

        let function = |alpha: &_| {
            self.esurface.compute_self_and_r_derivative_subspace(
                alpha,
                &self.overlap_builder.shifted_loop_momenta,
                &self.overlap_builder.center,
                self.overlap_builder
                    .transformed_kinematic_point
                    .representative_sample()
                    .external_moms(),
                self.overlap_builder.counterterm_builder.real_mass_vector,
                subspace,
                lmbs,
                graph,
            )
        };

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
        let tolerance = F::from_f64(
            self.overlap_builder
                .counterterm_builder
                .settings
                .subtraction
                .radial_root_residual_tolerance,
        );
        let mut solution = match evaluation_metadata.radial_root_diagnostics.solve(
            radial_root_identity,
            &zero,
            &alpha_guess,
            function,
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
        })
    }
}

/// Energies of an overlap group's soft-pinch edges at one threshold's non-dual radial root.
#[derive(Clone, Debug, PartialEq)]
struct SoftPinchEdgeEnergies<T: FloatLike> {
    sum: F<T>,
    /// The smallest energy equals `sum` for a single edge. Any NaN propagates.
    minimum: F<T>,
}

impl<T: FloatLike> SoftPinchEdgeEnergies<T> {
    /// Both scales vanish without edges, as for thresholds that cannot become pinched.
    fn new(zero: F<T>, energies: impl IntoIterator<Item = F<T>>) -> Self {
        let mut sum = zero.clone();
        let mut minimum: Option<F<T>> = None;
        for energy in energies {
            if minimum
                .as_ref()
                .is_none_or(|minimum| !minimum.is_nan() && (energy.is_nan() || energy < *minimum))
            {
                minimum = Some(energy.clone());
            }
            sum += energy;
        }
        Self {
            sum,
            minimum: minimum.unwrap_or(zero),
        }
    }

    /// The soft scale `a` of the soft-pinch damper selected by `settings`.
    fn damping_scale(self, settings: &SoftPinchDampingSettings) -> F<T> {
        if settings.minimum_edge_energy {
            self.minimum
        } else {
            self.sum
        }
    }
}

struct RstarSolution<'a, T: FloatLike> {
    esurface_ct_builder: EsurfaceCTBuilder<'a, T>,
    solution: NewtonIterationResult<T>,
    /// Authoritative dimensionless projection; physical radii are derived from it.
    alpha: F<T>,
    alpha_t_dependence: Option<HyperDual<F<T>>>,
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

    fn threshold_side(&self) -> LUThresholdSide {
        let mut energies = self.esurface_ct_builder.esurface.energies.clone();
        energies.sort();
        LUThresholdSide {
            energies,
            parent_lmb: self.subspace().parent_lmb_index(),
            active: self.subspace().iter_lmb_indices().collect(),
            center: self
                .esurface_ct_builder
                .overlap_builder
                .canonical_center
                .clone(),
        }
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

    /// Damping scale from the soft-pinch edge energies at the non-dual radial root.
    ///
    /// Thresholds of one overlap group cancel each other's residue poles where their roots
    /// merge. Every member therefore uses the smallest per-threshold damping scale across
    /// the members of the group that have soft-pinch edges (including members with none of
    /// their own): all members evaluate the same globally Lipschitz function of the root
    /// momenta, so simple poles still cancel where roots merge while any member whose own
    /// soft-pinch edges vanish damps the group.
    ///
    /// The root depends only on the radial direction, so the scale is constant along the
    /// radial line. Freezing it also for dual geometries keeps every damped envelope even.
    fn soft_pinch_scale(&self) -> Option<F<T>> {
        let builder = self.esurface_ct_builder.overlap_builder.counterterm_builder;
        let soft_pinch_damping = &builder
            .settings
            .subtraction
            .local_ct_settings
            .soft_pinch_damping;
        if !soft_pinch_damping.enabled {
            return None;
        }
        let group_esurfaces = &self
            .esurface_ct_builder
            .overlap_builder
            .overlap_group
            .existing_esurfaces;
        if !group_esurfaces.iter().any(|&id| {
            let esurface_id = builder.overlap_structure.existing_esurfaces[id];
            !builder.soft_pinch_edges[esurface_id.0].is_empty()
        }) {
            return None;
        }
        let lmb = self.subspace().get_lmb(builder.all_lmbs);
        let loop_moms = self.base_rstar_loop_momenta();
        let external_moms = self
            .esurface_ct_builder
            .overlap_builder
            .transformed_kinematic_point
            .representative_sample()
            .external_moms();
        let mut minimum_scale: Option<F<T>> = None;
        for &id in group_esurfaces {
            let esurface_id = builder.overlap_structure.existing_esurfaces[id];
            let edges = &builder.soft_pinch_edges[esurface_id.0];
            if edges.is_empty() {
                continue;
            }
            let energies = SoftPinchEdgeEnergies::new(
                builder.e_cm.zero(),
                edges.iter().map(|edge| {
                    lmb.edge_signatures[*edge]
                        .compute_three_momentum_from_four(&loop_moms, external_moms)
                        .norm()
                }),
            );
            let scale = energies.damping_scale(soft_pinch_damping);
            if minimum_scale
                .as_ref()
                .is_none_or(|current| !current.is_nan() && (scale.is_nan() || scale < *current))
            {
                minimum_scale = Some(scale);
            }
        }
        minimum_scale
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

    fn dual_geometry_for_order(&self, order: usize) -> DualRstarGeometry<T> {
        let source_sample = self
            .esurface_ct_builder
            .overlap_builder
            .transformed_kinematic_point
            .sample_for_order(order);
        let dual_loop_momenta = source_sample
            .sample
            .dual_loop_moms
            .as_ref()
            .expect("higher-order LU threshold evaluation requires dual loop momenta")
            .clone();

        self.dual_geometry(
            dual_loop_momenta,
            self.truncated_alpha_solution(order),
            source_sample.external_moms(),
            None,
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
        )
    }

    fn dual_geometry(
        &self,
        mut dual_loop_momenta: LoopMomenta<HyperDual<F<T>>>,
        mut alpha: HyperDual<F<T>>,
        source_externals: &ExternalFourMomenta<F<T>>,
        threshold_variable: Option<usize>,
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
        let center = dualize_loop_momenta(&alpha, &self.esurface_ct_builder.overlap_builder.center);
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
                    .powi(group.prefactor_power as i32)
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
                let value = surface.compute_from_dual_momenta(
                    group_lmb,
                    builder.counterterm_builder.real_mass_vector,
                    &momenta,
                    &externals,
                );
                (0..group.prefactor_power).fold(
                    new_constant(&value, &value.values[0].one()),
                    |product, _| product * &value,
                )
            })
            .collect_vec();
        let one = new_constant(&geometry.radius, &geometry.radius.values[0].one());
        let zero = new_constant(&geometry.radius, &geometry.radius.values[0].zero());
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

    fn rstar_sample_for_order<'solution>(
        &'solution self,
        order: usize,
    ) -> RstarSample<'solution, 'a, T> {
        let base_rstar_loop_momenta = self.base_rstar_loop_momenta();

        if order == 0 {
            let mut rstar_sample = self
                .esurface_ct_builder
                .overlap_builder
                .transformed_kinematic_point
                .representative_sample()
                .clone();
            rstar_sample.sample.loop_moms = base_rstar_loop_momenta;
            rstar_sample.sample.dual_loop_moms = None;

            let radius = self.esurface_ct_builder.overlap_builder.radius.clone();
            let radius_star = self.solution.solution.clone();
            let esurface_derivative = self.solution.derivative_at_solution.clone();
            let e_cm = &self
                .esurface_ct_builder
                .overlap_builder
                .counterterm_builder
                .e_cm;
            let (uv_damp_plus, uv_damp_minus) = evaluate_local_ct_envelopes(
                &radius,
                &radius_star,
                e_cm,
                &self
                    .esurface_ct_builder
                    .overlap_builder
                    .counterterm_builder
                    .settings
                    .subtraction
                    .local_ct_settings,
                self.soft_pinch_scale().as_ref(),
            );

            let threshold_params = ThresholdParams {
                radius: DualOrNot::NonDual(radius.clone()),
                radius_star: DualOrNot::NonDual(radius_star.clone()),
                esurface_derivative: DualOrNot::NonDual(esurface_derivative.clone()),
                uv_damp_plus: DualOrNot::NonDual(uv_damp_plus),
                uv_damp_minus: DualOrNot::NonDual(uv_damp_minus),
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

            return RstarSample {
                rstar_solution: self,
                rstar_sample,
                threshold_params,
                value_of_multi_channeling_factor,
            };
        }

        assert!(
            order <= self.max_supported_order(),
            "requested LU threshold derivative order {} but only {} orders are cached",
            order,
            self.max_supported_order()
        );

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
        let (uv_damp_plus, uv_damp_minus) = evaluate_local_ct_envelopes_dual(
            &geometry.radius,
            &geometry.radius_star,
            e_cm,
            &self
                .esurface_ct_builder
                .overlap_builder
                .counterterm_builder
                .settings
                .subtraction
                .local_ct_settings,
            self.soft_pinch_scale().as_ref(),
        );

        let threshold_params = ThresholdParams {
            radius: DualOrNot::Dual(geometry.radius.clone()),
            radius_star: DualOrNot::Dual(geometry.radius_star.clone()),
            esurface_derivative: DualOrNot::Dual(geometry.esurface_derivative.clone()),
            uv_damp_plus: DualOrNot::Dual(uv_damp_plus),
            uv_damp_minus: DualOrNot::Dual(uv_damp_minus),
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
            rstar_sample,
            threshold_params,
            value_of_multi_channeling_factor,
        }
    }

    fn rstar_sample_for_cut_cff_index<'solution>(
        &'solution self,
        cut_cff_index: &CutCFFIndex,
        threshold_variable: Option<usize>,
    ) -> RstarSample<'solution, 'a, T> {
        let lu_order = cut_cff_index
            .lu_cut_order
            .expect("LU threshold sampling requires lu_cut_order")
            - 1;

        if shape_from_cut_cff_index(cut_cff_index).is_none() {
            return self.rstar_sample_for_order(lu_order);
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
        let (uv_damp_plus, uv_damp_minus) = evaluate_local_ct_envelopes_dual(
            &geometry.radius,
            &geometry.radius_star,
            e_cm,
            &self
                .esurface_ct_builder
                .overlap_builder
                .counterterm_builder
                .settings
                .subtraction
                .local_ct_settings,
            self.soft_pinch_scale().as_ref(),
        );

        let threshold_params = ThresholdParams {
            radius: DualOrNot::Dual(geometry.radius.clone()),
            radius_star: DualOrNot::Dual(geometry.radius_star.clone()),
            esurface_derivative: DualOrNot::Dual(geometry.esurface_derivative.clone()),
            uv_damp_plus: DualOrNot::Dual(uv_damp_plus),
            uv_damp_minus: DualOrNot::Dual(uv_damp_minus),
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
            rstar_sample,
            threshold_params,
            value_of_multi_channeling_factor,
        }
    }
}

struct RstarSample<'solution, 'a, T: FloatLike> {
    rstar_solution: &'solution RstarSolution<'a, T>,
    rstar_sample: MomentumSample<T>,
    threshold_params: ThresholdParams<T>,
    value_of_multi_channeling_factor: DualOrNot<Complex<F<T>>>,
}

impl<'solution, 'a, T: FloatLike> RstarSample<'solution, 'a, T> {
    fn extract_threshold_parameters(&self, is_first_call: bool) -> ThresholdParams<T> {
        if is_first_call {
            let edges_in_esurface = self
                .rstar_solution
                .esurface_ct_builder
                .esurface
                .energies
                .iter()
                .map(|i| {
                    self.rstar_solution
                        .esurface_ct_builder
                        .overlap_builder
                        .counterterm_builder
                        .graph[i]
                        .0
                        .name
                        .clone()
                })
                .collect_vec();

            debug!("esurface_id: {}", self.get_esurface_id().0);
            debug!("edges in esurface: {:?}", edges_in_esurface);
            debug!("radius: {}", self.threshold_params.radius);
            debug!("radius_star: {}", self.threshold_params.radius_star);
            debug!(
                "esurface_derivative: {}",
                self.threshold_params.esurface_derivative
            );
            debug!("uv_damp_plus: {}", self.threshold_params.uv_damp_plus);
            debug!("uv_damp_minus: {}", self.threshold_params.uv_damp_minus);
            debug!("h_function: {}", self.threshold_params.h_function);
            debug!(
                "value of multi-channeling factor: {}",
                self.value_of_multi_channeling_factor
            );
        }

        self.threshold_params.clone()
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

        self.rstar_sample.lmb_transform(current_lmb, target_lmb)
    }

    fn get_esurface_id(&self) -> EsurfaceID {
        self.rstar_solution.esurface_ct_builder.esurface_id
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
            let source = &left_builder.transformed_kinematic_point;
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
        SingleMultiplierComponent, SoftPinchEdgeEnergies, extend_extracted_eta_params,
        extract_zero_threshold_coefficient_t_dual, iterated_multiplier_context,
        single_multiplier_context, weight_iterated_multiplier_pieces,
        weight_single_multiplier_pieces,
    };
    use crate::cff::CutCFFIndex;
    use crate::observables::events::ThresholdCountertermComponentOccurrence;
    use crate::processes::{CutGroupId, IteratedThresholdPieces, SingleThresholdPieces};
    use crate::settings::runtime::SoftPinchDampingSettings;
    use crate::utils::{
        ArbPrec, F, FloatLike, f128,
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
            soft_pinch_edges: TiVec::new(),
            subspaces: TiVec::new(),
            variant_subspaces: None,
            metadata_registry: None,
            rstar_dependence_calculator: TiVec::new(),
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

    fn soft_pinch_edge_energies(values: &[f64]) -> SoftPinchEdgeEnergies<f64> {
        SoftPinchEdgeEnergies::new(F(0.0), values.iter().copied().map(F))
    }

    #[test]
    fn soft_pinch_damping_scale_is_the_sum_unless_the_minimum_is_requested() {
        let summed = SoftPinchDampingSettings {
            enabled: true,
            ..Default::default()
        };
        let minimum = SoftPinchDampingSettings {
            minimum_edge_energy: true,
            ..summed.clone()
        };
        let scales = |values: &[f64]| {
            let energies = soft_pinch_edge_energies(values);
            (
                energies.clone().damping_scale(&summed),
                energies.damping_scale(&minimum),
            )
        };

        // Thresholds without soft-pinch edges keep a vanishing scale in both modes.
        assert_eq!(scales(&[]), (F(0.0), F(0.0)));
        // A single edge has no smaller partner, so both modes agree exactly.
        assert_eq!(scales(&[0.25]), (F(0.25), F(0.25)));
        // Fully soft: both scales vanish with the edges and the minimum is the softer one.
        assert_eq!(scales(&[3.0e-6, 1.0e-6]), (F(3.0e-6 + 1.0e-6), F(1.0e-6)));
        // One soft and one hard edge: only the minimum follows the soft edge to zero.
        assert_eq!(scales(&[40.0, 1.0e-6]), (F(40.0 + 1.0e-6), F(1.0e-6)));
        assert_eq!(scales(&[1.0e-6, 40.0]), (F(1.0e-6 + 40.0), F(1.0e-6)));
    }

    #[test]
    fn soft_pinch_minimum_edge_energy_keeps_a_nan_energy() {
        for values in [[f64::NAN, 1.0], [1.0, f64::NAN]] {
            let energies = soft_pinch_edge_energies(&values);
            assert!(energies.minimum.is_nan(), "{values:?}");
            assert!(energies.sum.is_nan(), "{values:?}");
        }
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
}
