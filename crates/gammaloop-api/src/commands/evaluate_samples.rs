use color_eyre::Result;
use eyre::eyre;
use gammalooprs::integrands::evaluation::{
    BatchSampleEvaluationResult, EvaluationResult, PreciseBatchSampleEvaluationResult,
    PreciseSampleEvaluationResult, PreciseSingleSampleEvaluationResult,
    SingleSampleEvaluationResult, StatisticsCounter,
};
use gammalooprs::integrands::process::{
    MomentumSpaceEvaluationInput, ProcessIntegrand, ResolvedDiscreteSelection,
};
use gammalooprs::integrands::HasIntegrand;
use gammalooprs::model::Model;
use gammalooprs::momentum::ThreeMomentum;
use gammalooprs::observables::ObservableBatchDelta;
use gammalooprs::utils::F;
use ndarray::{ArrayView1, ArrayView2};
use spenso::algebra::complex::Complex;
use symbolica::numerical_integration::Sample;

use crate::state::{ProcessRef, State};

/// Evaluation records accompanied by independently mergeable observable statistics.
/// See [`EvaluateSamples::run_with_observables`] for the sample and weighting contract.
#[derive(Debug, Clone)]
pub struct ObservableBatchEvaluationResult {
    pub evaluation: BatchSampleEvaluationResult,
    pub observables: ObservableBatchDelta,
}

/// Evaluate one or more integrand inputs through the ordinary `f64` result boundary.
///
/// Each row of [`Self::points`] has one of two layouts:
///
/// - with [`Self::momentum_space`] set to `false`, the row contains integration-space
///   coordinates and must have the dimension selected by the integrand and
///   [`Self::discrete_dims`];
/// - with [`Self::momentum_space`] set to `true`, the row contains exactly one
///   `(px, py, pz)` triplet per independent loop momentum. The flattened order is
///   `[k1x, k1y, k1z, k2x, k2y, k2z, ...]`. Energies and external momenta are not
///   inputs to this interface.
///
/// A momentum-space row whose length is not a multiple of three is rejected before
/// evaluation. The selected integrand, graph, or graph group determines the required
/// number of loop momenta and rejects the wrong number of complete triplets.
/// Momentum-space components must be finite; NaN and infinity are rejected before
/// point-dependent preparation or evaluation.
/// Integration-space rows containing NaN, infinity, or invalid discrete selections are errors.
/// Otherwise, any finite coordinate outside the open interval `(0, 1)` returns zero with
/// an explicit zero absolute contribution and empty event groups, skipping mapping
/// and numerical evaluation. Batch order and sample weights are preserved; explicit
/// accumulation still counts these samples.
///
/// [`Self::use_arb_prec`] forces arbitrary-precision internal evaluation, using the
/// configured Arb stability level when one exists and a default Arb level otherwise.
/// It does not change this type's `f64` output contract. Use [`EvaluateSamplesPrecise`]
/// when the caller must retain an `f64`, `f128`, or arbitrary-precision result.
///
/// The [GammaLoop sample-evaluation contract](https://alphal00p.github.io/gammaloop/products/gammaloop/latest/reference/interfaces/#sample-evaluation-contract)
/// connects this request to the CLI and Python interfaces and to the maintained
/// checked example.
///
/// # Example
///
/// ```rust
/// use gammaloop_api::commands::evaluate_samples::EvaluateSamples;
/// use ndarray::arr2;
///
/// let loop_momenta = arr2(&[[
///     0.11, -0.07, 0.19, // k1 = (px, py, pz)
///     -0.13, 0.05, 0.29, // k2 = (px, py, pz)
/// ]]);
/// let request = EvaluateSamples {
///     process_id: Some(0),
///     integrand_name: None,
///     use_arb_prec: true,
///     minimal_output: true,
///     return_generated_events: None,
///     momentum_space: true,
///     points: loop_momenta.view(),
///     integrator_weights: None,
///     discrete_dims: None,
///     graph_names: None,
///     orientations: None,
/// };
///
/// assert_eq!(request.points.ncols(), 2 * 3);
/// assert!(request.momentum_space);
/// ```
#[derive(Debug, Clone)]
pub struct EvaluateSamples<'a> {
    /// Process containing the integrand; required when process selection is ambiguous.
    pub process_id: Option<usize>,
    /// Integrand to evaluate; required when the selected process has multiple candidates.
    pub integrand_name: Option<String>,
    /// Force Arb internal evaluation instead of the configured stability ladder.
    pub use_arb_prec: bool,
    /// Omit optional evaluation metadata from each returned sample.
    pub minimal_output: bool,
    /// Temporary event-generation override restored after this evaluation.
    pub return_generated_events: Option<bool>,
    /// Interpret rows as consecutive spatial loop-momentum `(px, py, pz)` triplets.
    pub momentum_space: bool,
    /// Two-dimensional inputs with one integration or momentum-space sample per row.
    pub points: ArrayView2<'a, f64>,
    /// Optional weight for each sample row; omitted weights default to one.
    pub integrator_weights: Option<ArrayView1<'a, f64>>,
    /// Optional discrete integration coordinates with one row per sample.
    pub discrete_dims: Option<ArrayView2<'a, usize>>,
    /// Optional momentum-space graph selection for each sample.
    pub graph_names: Option<Vec<Option<String>>>,
    /// Optional momentum-space orientation selection for each sample.
    pub orientations: Option<Vec<Option<usize>>>,
}

impl<'a> EvaluateSamples<'a> {
    /// Return only sparse observable statistics, without constructing a batch of
    /// evaluation records or a dense observable bundle. Each sample's transient
    /// events are consumed and dropped before evaluating the next sample.
    ///
    /// All rows, including domain-zero and zero-weight rows, count as attempts.
    /// Integration weights are included. Integrand-owned moments are unchanged.
    /// `minimal_output` has no effect. Event buffers are never returned.
    /// Use one row to evaluate a single sample.
    ///
    /// ```ignore
    /// let delta = request.run_observables(&mut state)?;
    /// receiver.merge_delta(&delta)?;
    /// ```
    ///
    /// # Errors
    /// Rejects `return_generated_events = Some(true)` and propagates input,
    /// evaluation, definition and observable accumulation errors.
    pub fn run_observables(&self, state: &mut State) -> Result<ObservableBatchDelta> {
        if self.return_generated_events == Some(true) {
            return Err(eyre!(
                "Delta-only evaluation cannot return generated events."
            ));
        }
        let process = self.process_id.map(ProcessRef::Id);
        let (process_id, name) =
            state.find_integrand_ref(process.as_ref(), self.integrand_name.as_ref())?;
        with_warmed_integrand(
            state,
            process_id,
            &name,
            self.return_generated_events,
            |integrand, model| {
                let mut worker = integrand.new_observable_accumulator()?;
                self.for_each_warmed(integrand, model, |sample| {
                    Ok(sample.accumulate_observables(&mut worker, &sample.integrator_weight)?)
                })?;
                Ok(worker.take_delta())
            },
        )
    }

    /// Evaluate into a sparse observable batch without changing integrand-owned
    /// statistics. All rows, including domain-zero results, count as attempts.
    /// Returned event buffers are cleared unless explicitly requested with
    /// `return_generated_events = Some(true)`; quantity evaluation has already
    /// consumed them. Weights include each row's complete outer integration weight.
    ///
    /// Use `ObservableBundleRequest::instantiate` and `merge_delta` to combine
    /// independently evaluated batches. The ordinary [`Self::run`] stays unchanged.
    ///
    /// # Errors
    /// Propagates input, evaluation, definition and observable accumulation errors.
    pub fn run_with_observables(
        &self,
        state: &mut State,
    ) -> Result<ObservableBatchEvaluationResult> {
        let process = self.process_id.map(ProcessRef::Id);
        let (process_id, name) =
            state.find_integrand_ref(process.as_ref(), self.integrand_name.as_ref())?;
        with_warmed_integrand(
            state,
            process_id,
            &name,
            self.return_generated_events,
            |integrand, model| {
                let mut worker = integrand.new_observable_accumulator()?;
                let evaluation = self.run_warmed_processing(integrand, model, |sample| {
                    sample.accumulate_observables(&mut worker, &sample.integrator_weight)?;
                    if self.return_generated_events != Some(true) {
                        sample.clear_events();
                    }
                    Ok(())
                })?;
                Ok(ObservableBatchEvaluationResult {
                    evaluation,
                    observables: worker.take_delta(),
                })
            },
        )
    }

    pub fn run(&self, state: &mut State) -> Result<BatchSampleEvaluationResult> {
        let process_ref = self.process_id.map(ProcessRef::Id);
        let (process_id, integrand_name) =
            state.find_integrand_ref(process_ref.as_ref(), self.integrand_name.as_ref())?;
        with_warmed_integrand(
            state,
            process_id,
            &integrand_name,
            self.return_generated_events,
            |integrand, model| self.run_warmed(integrand, model),
        )
    }

    /// Evaluate with an integrand already warmed up for `model` by
    /// [`with_warmed_integrand`], which also applies [`Self::return_generated_events`].
    pub(crate) fn run_warmed(
        &self,
        integrand: &mut ProcessIntegrand,
        model: &Model,
    ) -> Result<BatchSampleEvaluationResult> {
        self.run_warmed_processing(integrand, model, |_| Ok(()))
    }

    fn run_warmed_processing(
        &self,
        integrand: &mut ProcessIntegrand,
        model: &Model,
        mut process: impl FnMut(&mut EvaluationResult) -> Result<()>,
    ) -> Result<BatchSampleEvaluationResult> {
        let mut samples = Vec::with_capacity(self.points.nrows());
        self.for_each_warmed(integrand, model, |mut sample| {
            process(&mut sample)?;
            samples.push(sample);
            Ok(())
        })?;
        let numerical_stability = if self.minimal_output {
            None
        } else {
            Some(
                StatisticsCounter::from_evaluation_results(&samples)?
                    .numerical_stability_snapshot(),
            )
        };
        Ok(BatchSampleEvaluationResult {
            samples: samples
                .into_iter()
                .map(|evaluation| evaluation.into_sample(self.minimal_output))
                .collect(),
            numerical_stability,
        })
    }

    fn for_each_warmed(
        &self,
        integrand: &mut ProcessIntegrand,
        model: &Model,
        mut consume: impl FnMut(EvaluationResult) -> Result<()>,
    ) -> Result<()> {
        let batch_len = self.points.nrows();
        let integrator_weights =
            normalize_integrator_weights(self.integrator_weights.as_ref(), batch_len)?;
        let graph_names =
            normalize_optional_per_sample(self.graph_names.as_ref(), batch_len, "graph_names")?;
        let orientations =
            normalize_optional_per_sample(self.orientations.as_ref(), batch_len, "orientations")?;

        if !self.momentum_space
            && (graph_names.iter().any(Option::is_some) || orientations.iter().any(Option::is_some))
        {
            return Err(eyre!(
                "Graph and orientation selection are only supported in momentum-space evaluation."
            ));
        }

        if let Some(discrete_dims) = &self.discrete_dims {
            if discrete_dims.nrows() != batch_len {
                return Err(eyre!(
                    "Expected {} rows in discrete_dims, got {}.",
                    batch_len,
                    discrete_dims.nrows()
                ));
            }
        }

        if self.momentum_space {
            let inputs = build_momentum_inputs(
                integrand,
                &self.points,
                &integrator_weights,
                self.discrete_dims.as_ref(),
                &graph_names,
                &orientations,
            )?;
            if let Some(results) =
                integrand.evaluate_momentum_configurations_in_blocks(model, &inputs, self.use_arb_prec)
            {
                for result in results {
                    consume(result?)?;
                }
                return Ok(());
            }
            for input in &inputs {
                consume(integrand.evaluate_momentum_configuration(
                    model,
                    input,
                    self.use_arb_prec,
                )?)?;
            }
        } else {
            let samples = build_havana_samples(
                integrand,
                &self.points,
                &integrator_weights,
                self.discrete_dims.as_ref(),
            )?;
            for sample in &samples {
                consume(integrand.evaluate_sample(
                    sample,
                    model,
                    sample.get_weight(),
                    1,
                    self.use_arb_prec,
                    Complex::new_zero(),
                )?)?;
            }
        }
        Ok(())
    }
}

/// Evaluate inputs while preserving the numeric type used by the final stability level.
///
/// Coordinate layouts and validation are identical to [`EvaluateSamples`]. With
/// [`Self::use_arb_prec`] set to `false`, the configured stability ladder may return
/// an `f64`, `f128`, or arbitrary-precision result. Setting it to `true` forces Arb,
/// using the configured Arb level when available and a default Arb level otherwise.
/// Unlike [`EvaluateSamples`], this request retains that active result type.
#[derive(Debug, Clone)]
pub struct EvaluateSamplesPrecise<'a> {
    /// Process containing the integrand; required when process selection is ambiguous.
    pub process_id: Option<usize>,
    /// Integrand to evaluate; required when the selected process has multiple candidates.
    pub integrand_name: Option<String>,
    /// Force Arb evaluation instead of the configured stability ladder.
    pub use_arb_prec: bool,
    /// Omit optional evaluation metadata from each returned sample.
    pub minimal_output: bool,
    /// Temporary event-generation override restored after this evaluation.
    pub return_generated_events: Option<bool>,
    /// Interpret rows as consecutive spatial loop-momentum `(px, py, pz)` triplets.
    pub momentum_space: bool,
    /// Two-dimensional inputs with one integration or momentum-space sample per row.
    pub points: ArrayView2<'a, f64>,
    /// Optional weight for each sample row; omitted weights default to one.
    pub integrator_weights: Option<ArrayView1<'a, f64>>,
    /// Optional discrete integration coordinates with one row per sample.
    pub discrete_dims: Option<ArrayView2<'a, usize>>,
    /// Optional momentum-space graph selection for each sample.
    pub graph_names: Option<Vec<Option<String>>>,
    /// Optional momentum-space orientation selection for each sample.
    pub orientations: Option<Vec<Option<usize>>>,
}

impl<'a> EvaluateSamplesPrecise<'a> {
    pub fn run(&self, state: &mut State) -> Result<PreciseBatchSampleEvaluationResult> {
        let process_ref = self.process_id.map(ProcessRef::Id);
        let (process_id, integrand_name) =
            state.find_integrand_ref(process_ref.as_ref(), self.integrand_name.as_ref())?;
        let raw_samples = with_warmed_integrand(
            state,
            process_id,
            &integrand_name,
            self.return_generated_events,
            |integrand, model| {
                let batch_len = self.points.nrows();
                let integrator_weights =
                    normalize_integrator_weights(self.integrator_weights.as_ref(), batch_len)?;
                let graph_names = normalize_optional_per_sample(
                    self.graph_names.as_ref(),
                    batch_len,
                    "graph_names",
                )?;
                let orientations = normalize_optional_per_sample(
                    self.orientations.as_ref(),
                    batch_len,
                    "orientations",
                )?;

                if !self.momentum_space
                    && (graph_names.iter().any(Option::is_some)
                        || orientations.iter().any(Option::is_some))
                {
                    return Err(eyre!(
                        "Graph and orientation selection are only supported in momentum-space evaluation."
                    ));
                }

                if let Some(discrete_dims) = &self.discrete_dims {
                    if discrete_dims.nrows() != batch_len {
                        return Err(eyre!(
                            "Expected {} rows in discrete_dims, got {}.",
                            batch_len,
                            discrete_dims.nrows()
                        ));
                    }
                }

                let raw_samples = if self.momentum_space {
                    let inputs = build_momentum_inputs(
                        integrand,
                        &self.points,
                        &integrator_weights,
                        self.discrete_dims.as_ref(),
                        &graph_names,
                        &orientations,
                    )?;
                    integrand
                        .evaluate_momentum_configurations_precise_raw(
                            model,
                            &inputs,
                            self.use_arb_prec,
                        )?
                        .samples
                } else {
                    let samples = build_havana_samples(
                        integrand,
                        &self.points,
                        &integrator_weights,
                        self.discrete_dims.as_ref(),
                    )?;
                    integrand
                        .evaluate_samples_precise_raw(
                            model,
                            &samples,
                            self.use_arb_prec,
                            Complex::new_zero(),
                        )?
                        .samples
                };

                Ok(raw_samples)
            },
        )?;

        Ok(PreciseBatchSampleEvaluationResult {
            samples: raw_samples
                .into_iter()
                .map(|evaluation| PreciseSampleEvaluationResult {
                    evaluation: evaluation.into_output(self.minimal_output),
                })
                .collect(),
        })
    }
}

/// Evaluate a batch while retaining each sample's active numeric result type.
///
/// See [`EvaluateSamplesPrecise`] for the coordinate, validation, and precision contract.
pub fn evaluate_samples_precise<'a>(
    state: &mut State,
    request: &EvaluateSamplesPrecise<'a>,
) -> Result<PreciseBatchSampleEvaluationResult> {
    request.run(state)
}

/// Evaluate exactly one sample while retaining its active numeric result type.
///
/// This rejects requests whose [`EvaluateSamplesPrecise::points`] view does not have
/// exactly one row. See [`EvaluateSamplesPrecise`] for the remaining contract.
pub fn evaluate_sample_precise<'a>(
    state: &mut State,
    request: &EvaluateSamplesPrecise<'a>,
) -> Result<PreciseSingleSampleEvaluationResult> {
    let mut results = request.run(state)?;
    if results.samples.len() != 1 {
        return Err(eyre!(
            "evaluate_sample_precise expects exactly one sample, got {}.",
            results.samples.len()
        ));
    }
    Ok(PreciseSingleSampleEvaluationResult {
        sample: results.samples.remove(0),
    })
}

/// Evaluate a batch through the ordinary `f64` result boundary.
///
/// See [`EvaluateSamples`] for the coordinate, validation, and precision contract.
pub fn evaluate_samples<'a>(
    state: &mut State,
    request: &EvaluateSamples<'a>,
) -> Result<BatchSampleEvaluationResult> {
    request.run(state)
}

/// Evaluate exactly one sample through the ordinary `f64` result boundary.
///
/// This rejects requests whose [`EvaluateSamples::points`] view does not have exactly
/// one row. See [`EvaluateSamples`] for the remaining contract.
pub fn evaluate_sample<'a>(
    state: &mut State,
    request: &EvaluateSamples<'a>,
) -> Result<SingleSampleEvaluationResult> {
    let mut results = request.run(state)?;
    if results.samples.len() != 1 {
        return Err(eyre!(
            "evaluate_sample expects exactly one sample, got {}.",
            results.samples.len()
        ));
    }
    Ok(SingleSampleEvaluationResult {
        sample: results.samples.remove(0),
    })
}

/// Resolve the integrand's model, warm it up once and run `evaluate` under the
/// optional event-generation override. Repeated evaluations, such as `bench`
/// batches, share this preparation instead of repeating it per batch.
pub(crate) fn with_warmed_integrand<R>(
    state: &mut State,
    process_id: usize,
    integrand_name: &str,
    return_generated_events: Option<bool>,
    evaluate: impl FnOnce(&mut ProcessIntegrand, &Model) -> Result<R>,
) -> Result<R> {
    let model = state.resolve_model_for_integrand(process_id, integrand_name)?;
    let integrand = state
        .process_list
        .get_integrand_mut(process_id, integrand_name)?;
    with_return_generated_events_override(integrand, return_generated_events, |integrand| {
        integrand.warm_up(&model)?;
        evaluate(integrand, &model)
    })
}

fn with_return_generated_events_override<R>(
    integrand: &mut ProcessIntegrand,
    return_generated_events: Option<bool>,
    run: impl FnOnce(&mut ProcessIntegrand) -> Result<R>,
) -> Result<R> {
    let previous_generate_events = integrand.get_settings().general.generate_events;
    if let Some(return_generated_events) = return_generated_events {
        integrand.set_generate_events(return_generated_events);
    }
    let result = run(integrand);
    if integrand.get_settings().general.generate_events != previous_generate_events {
        integrand.set_generate_events(previous_generate_events);
    }
    result
}

fn normalize_optional_per_sample<T: Clone>(
    values: Option<&Vec<Option<T>>>,
    batch_len: usize,
    label: &str,
) -> Result<Vec<Option<T>>> {
    match values {
        Some(values) => {
            if values.len() != batch_len {
                return Err(eyre!(
                    "Expected {} entries in {}, got {}.",
                    batch_len,
                    label,
                    values.len()
                ));
            }
            Ok(values.clone())
        }
        None => Ok(vec![None; batch_len]),
    }
}

fn normalize_integrator_weights(
    integrator_weights: Option<&ArrayView1<'_, f64>>,
    batch_len: usize,
) -> Result<Vec<f64>> {
    match integrator_weights {
        Some(weights) => {
            if weights.len() != batch_len {
                return Err(eyre!(
                    "Expected {} entries in integrator_weights, got {}.",
                    batch_len,
                    weights.len()
                ));
            }
            if weights.iter().any(|weight| !weight.is_finite()) {
                return Err(eyre!("integrator_weights must be finite"));
            }
            Ok(weights.iter().copied().collect())
        }
        None => Ok(vec![1.0; batch_len]),
    }
}

pub(crate) fn build_havana_sample(
    integrand: &gammalooprs::integrands::process::ProcessIntegrand,
    point: &[f64],
    discrete_dim: &[usize],
    integrator_weight: f64,
) -> Result<Sample<F<f64>>> {
    let expected_dimension = integrand.expected_x_space_dimension(discrete_dim)?;
    if point.len() != expected_dimension {
        return Err(eyre!(
            "Expected {} x-space coordinates for this integrand selection, got {}.",
            expected_dimension,
            point.len()
        ));
    }

    Ok(havana_sample(
        point.iter().map(|&x| F(x)).collect::<Vec<F<f64>>>(),
        discrete_dim,
        F(integrator_weight),
    ))
}

fn build_havana_samples(
    integrand: &gammalooprs::integrands::process::ProcessIntegrand,
    points: &ArrayView2<'_, f64>,
    integrator_weights: &[f64],
    discrete_dims: Option<&ArrayView2<'_, usize>>,
) -> Result<Vec<Sample<F<f64>>>> {
    (0..points.nrows())
        .map(|sample_index| {
            let discrete_dim: Vec<usize> = discrete_dims
                .as_ref()
                .map(|dims| dims.row(sample_index).iter().copied().collect())
                .unwrap_or_default();
            build_havana_sample(
                integrand,
                points
                    .row(sample_index)
                    .as_slice()
                    .expect("point rows are contiguous"),
                &discrete_dim,
                integrator_weights[sample_index],
            )
        })
        .collect()
}

pub(crate) fn build_momentum_input(
    integrand: &gammalooprs::integrands::process::ProcessIntegrand,
    point: &[f64],
    integrator_weight: f64,
    discrete_dim: &[usize],
    graph_name: Option<&str>,
    orientation: Option<usize>,
) -> Result<MomentumSpaceEvaluationInput> {
    if !point.len().is_multiple_of(3) {
        return Err(eyre!(
            "Momentum-space evaluation expects flattened (px, py, pz) triplets, so the coordinate count must be a multiple of 3; got {}.",
            point.len()
        ));
    }

    let loop_momenta = point
        .as_chunks::<3>()
        .0
        .iter()
        .map(|coords| ThreeMomentum {
            px: F(coords[0]),
            py: F(coords[1]),
            pz: F(coords[2]),
        })
        .collect();

    match &integrand.get_settings().sampling {
        gammalooprs::settings::runtime::SamplingSettings::Default(_)
        | gammalooprs::settings::runtime::SamplingSettings::MultiChanneling(_) => {
            if !discrete_dim.is_empty() {
                return Err(eyre!(
                    "This integrand does not use discrete graph sampling; expected no discrete dimensions, got {:?}.",
                    discrete_dim
                ));
            }

            if orientation.is_some() && graph_name.is_none() {
                return Err(eyre!(
                    "A specific orientation requires a specific graph in momentum-space evaluation."
                ));
            }

            let graph_id = graph_name
                .map(|graph_name| {
                    integrand.find_graph_id_by_name(graph_name).ok_or_else(|| {
                        eyre!(
                            "Unknown graph '{}' in momentum-space evaluation.",
                            graph_name
                        )
                    })
                })
                .transpose()?;

            if let (Some(graph_id), Some(orientation)) = (graph_id, orientation) {
                let orientation_count =
                    integrand.graph_orientation_count(graph_id).ok_or_else(|| {
                        eyre!(
                            "Graph id {} is invalid for momentum-space evaluation.",
                            graph_id
                        )
                    })?;
                if orientation >= orientation_count {
                    return Err(eyre!(
                        "Orientation {} is out of range for graph '{}'; the graph has {} orientations.",
                        orientation,
                        graph_name.expect("graph name should exist when graph_id exists"),
                        orientation_count
                    ));
                }
            }

            Ok(MomentumSpaceEvaluationInput {
                loop_momenta,
                integrator_weight: F(integrator_weight),
                graph_id,
                group_id: None,
                orientation,
                channel_id: None,
            })
        }
        gammalooprs::settings::runtime::SamplingSettings::DiscreteGraphs(settings) => {
            if !discrete_dim.is_empty() && (graph_name.is_some() || orientation.is_some()) {
                return Err(eyre!(
                    "Discrete dimensions are mutually exclusive with explicit graph/orientation selection in momentum-space evaluation."
                ));
            }

            if let Some(graph_name) = graph_name {
                let graph_id = integrand.find_graph_id_by_name(graph_name).ok_or_else(|| {
                    eyre!(
                        "Unknown graph '{}' in momentum-space evaluation.",
                        graph_name
                    )
                })?;

                if let Some(orientation) = orientation {
                    let orientation_count =
                        integrand.graph_orientation_count(graph_id).ok_or_else(|| {
                            eyre!(
                                "Graph id {} is invalid for momentum-space evaluation.",
                                graph_id
                            )
                        })?;
                    if orientation >= orientation_count {
                        return Err(eyre!(
                            "Orientation {} is out of range for graph '{}'; the graph has {} orientations.",
                            orientation,
                            graph_name,
                            orientation_count
                        ));
                    }
                }

                return Ok(MomentumSpaceEvaluationInput {
                    loop_momenta,
                    integrator_weight: F(integrator_weight),
                    graph_id: Some(graph_id),
                    group_id: None,
                    orientation,
                    channel_id: None,
                });
            }

            let ResolvedDiscreteSelection {
                group_id: group_from_dims,
                orientation_id: orientation_from_dims,
                channel_id,
            } = if discrete_dim.is_empty() {
                ResolvedDiscreteSelection::default()
            } else {
                integrand.resolve_discrete_selection(discrete_dim)?
            };

            let group_from_name = graph_name
                .map(|graph_name| integrand.resolve_group_id_by_master_name(graph_name))
                .transpose()?;

            let group_id = match (group_from_dims, group_from_name) {
                (Some(group_id), Some(group_from_name)) if group_id != group_from_name => {
                    return Err(eyre!(
                        "Discrete dimensions select graph group {}, but graph '{}' resolves to group {}.",
                        group_id.0,
                        graph_name.expect("graph name must exist"),
                        group_from_name.0
                    ));
                }
                (Some(group_id), _) => Some(group_id),
                (None, Some(group_id)) => Some(group_id),
                (None, None) => None,
            };

            let orientation = match (orientation_from_dims, orientation) {
                (Some(from_dims), Some(from_arg)) if from_dims != from_arg => {
                    return Err(eyre!(
                        "Discrete dimensions select orientation {}, but the explicit momentum-space orientation is {}.",
                        from_dims,
                        from_arg
                    ));
                }
                (Some(from_dims), _) => Some(from_dims),
                (None, from_arg) => from_arg,
            };

            if group_id.is_none() && orientation.is_some() {
                return Err(eyre!(
                    "A specific orientation requires a specific graph group in momentum-space evaluation."
                ));
            }

            if settings.sample_orientations && group_id.is_some() && orientation.is_none() {
                return Err(eyre!(
                    "Momentum-space evaluation for this integrand requires an orientation selection."
                ));
            }

            Ok(MomentumSpaceEvaluationInput {
                loop_momenta,
                integrator_weight: F(integrator_weight),
                graph_id: None,
                group_id,
                orientation,
                channel_id,
            })
        }
    }
}

fn build_momentum_inputs(
    integrand: &gammalooprs::integrands::process::ProcessIntegrand,
    points: &ArrayView2<'_, f64>,
    integrator_weights: &[f64],
    discrete_dims: Option<&ArrayView2<'_, usize>>,
    graph_names: &[Option<String>],
    orientations: &[Option<usize>],
) -> Result<Vec<MomentumSpaceEvaluationInput>> {
    (0..points.nrows())
        .map(|sample_index| {
            let discrete_dim: Vec<usize> = discrete_dims
                .as_ref()
                .map(|dims| dims.row(sample_index).iter().copied().collect())
                .unwrap_or_default();
            build_momentum_input(
                integrand,
                points
                    .row(sample_index)
                    .as_slice()
                    .expect("point rows are contiguous"),
                integrator_weights[sample_index],
                &discrete_dim,
                graph_names[sample_index].as_deref(),
                orientations[sample_index],
            )
        })
        .collect()
}

fn set_top_level_sample_weight(sample: &mut Sample<F<f64>>, integrator_weight: F<f64>) {
    match sample {
        Sample::Continuous(weight, _)
        | Sample::Discrete(weight, _, _)
        | Sample::Uniform(weight, _, _) => *weight = integrator_weight,
    }
}

fn havana_sample(
    cont: Vec<F<f64>>,
    discrete_dimensions: &[usize],
    integrator_weight: F<f64>,
) -> Sample<F<f64>> {
    let mut sample = Sample::Continuous(F(1.0), cont);

    for &discrete_dimension in discrete_dimensions.iter().rev() {
        sample = Sample::Discrete(F(1.0), discrete_dimension, Some(Box::new(sample)));
    }

    set_top_level_sample_weight(&mut sample, integrator_weight);
    sample
}
