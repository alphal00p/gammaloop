use std::collections::BTreeMap;
use std::fmt::Display;
use std::result::Result as StdResult;
use std::time::Duration;

use bincode::{Decode, Encode};
use colored::Colorize;
use feynkit_observables::ContinuousHistogramConfig;
use serde::de::Error as DeserializeError;
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use spenso::algebra::complex::Complex;
use tabled::builder::Builder;
use tabled::settings::object::{Columns, Object, Rows};
use tabled::settings::style::{HorizontalLine, On, VerticalLine};
use tabled::settings::themes::BorderCorrection;
use tabled::settings::{Alignment, Modify, Panel, Style};
use tabled::{Table, Tabled};
use three_dimensional_reps::RepresentationMode;

use crate::integrands::process::sampling::context::SamplingProposalPolicies;
use crate::integrands::process::sampling::reference::ReferenceMoments;
use crate::observables::events::{
    format_complex_generic, format_optional_real_generic, format_real_generic,
};
use crate::observables::{
    AdditionalWeightKey, EventGroupList, EventProcessingRuntime, GenericEventGroupList,
    HistogramAccumulatorState, HistogramMedianPosition, HistogramSnapshot, NativeObservableInputs,
    ObservableAccumulationError, ObservableAccumulatorBundle, ObservableError, ObservablePhase,
    ObservableSample, ObservableSnapshotBundle, ObservableValueTransform, RetainNativeObservables,
    SmoothObservableBins,
};
use crate::settings::runtime::{IntegrationStatisticsSnapshot, Precision};
use crate::utils::newton_solver::RadialRootDiagnostics;
use crate::utils::{
    ArbPrec, F, FloatLike, duration_from_secs_f64_saturating, f128, format_evaluation_time,
    normalize_tabled_separator_rows,
};

#[derive(Clone, Debug)]
pub struct GraphEvaluationResult<T: FloatLike> {
    pub integrand_result: Complex<F<T>>,
    /// Componentwise absolute values after physical cancellation at each point,
    /// summed over distinct sampling-channel points of the same outer draw.
    pub absolute_integrand_result: Option<Complex<F<T>>>,
    /// Private amplitude stability monitor: sum of complex norms at distinct
    /// channel points, after common-point physical cancellation. Unlike the
    /// componentwise absolute report, it is invariant under helicity phases.
    pub(crate) channel_norm_sum: Option<F<T>>,
    pub reference_moments: Option<ReferenceMoments<T>>,
    pub event_groups: GenericEventGroupList<T>,
    /// Per-bin integrand of the smooth-reference observable, at the same
    /// normalization as `integrand_result`.
    pub(crate) smooth_bins: Option<SmoothObservableBins<T>>,
    /// Private stability monitor for `smooth_bins`: per bin, the componentwise
    /// sum of `|Re|` and `|Im|` over distinct `(channel, loop-rotation image)`
    /// contributions, each taken after its own physical cancellation and at
    /// the same normalization as `smooth_bins`. It is the uncancelled scale of
    /// a bin whose images cancel by symmetry. Present only when at least two
    /// distinct contributions fill the bins; never serialized.
    pub(crate) smooth_bins_image_scale: Option<Vec<Complex<F<T>>>>,
    pub event_processing_time: Duration,
    pub generated_event_count: usize,
    pub accepted_event_count: usize,
}

impl<T: FloatLike> GraphEvaluationResult<T> {
    pub fn zero(zero: F<T>) -> Self {
        Self {
            integrand_result: Complex::new_re(zero),
            absolute_integrand_result: None,
            channel_norm_sum: None,
            reference_moments: None,
            event_groups: GenericEventGroupList::default(),
            smooth_bins: None,
            smooth_bins_image_scale: None,
            event_processing_time: Duration::ZERO,
            generated_event_count: 0,
            accepted_event_count: 0,
        }
    }

    pub fn merge_in_place(&mut self, mut other: Self) {
        self.integrand_result += other.integrand_result;
        if let Some(absolute) = other.absolute_integrand_result {
            if let Some(current) = &mut self.absolute_integrand_result {
                *current += absolute;
            } else {
                self.absolute_integrand_result = Some(absolute);
            }
        }
        if let Some(norm) = other.channel_norm_sum {
            if let Some(current) = &mut self.channel_norm_sum {
                *current += norm;
            } else {
                self.channel_norm_sum = Some(norm);
            }
        }
        if let Some(moments) = other.reference_moments {
            if let Some(current) = &mut self.reference_moments {
                current.merge_in_place(moments);
            } else {
                self.reference_moments = Some(moments);
            }
        }
        // An image scale is meaningful only if it covers every merged bin
        // contribution; partial coverage drops it, so the stability check
        // falls back to its E_cm scale alone.
        self.smooth_bins_image_scale = match (
            self.smooth_bins_image_scale.take(),
            other.smooth_bins_image_scale.take(),
        ) {
            (Some(mut current), Some(scale)) if current.len() == scale.len() => {
                for (current, scale) in current.iter_mut().zip(scale) {
                    *current += scale;
                }
                Some(current)
            }
            (None, Some(scale)) if self.smooth_bins.is_none() => Some(scale),
            (Some(current), None) if other.smooth_bins.is_none() => Some(current),
            _ => None,
        };
        if let Some(bins) = other.smooth_bins {
            if let Some(current) = &mut self.smooth_bins {
                current.merge_in_place(bins);
            } else {
                self.smooth_bins = Some(bins);
            }
        }
        self.event_groups.append(&mut other.event_groups);
        self.event_processing_time += other.event_processing_time;
        self.generated_event_count += other.generated_event_count;
        self.accepted_event_count += other.accepted_event_count;
    }

    /// Apply one sampling factor to the physical value/events or reference
    /// value/moments at the same boundary. Channel sums must not reweight a
    /// moment reconstructed from just one representative momentum point.
    pub(crate) fn apply_sampling_factor(&mut self, factor: F<T>) {
        if let Some(absolute) = &mut self.absolute_integrand_result {
            *absolute *= factor.abs();
        }
        if let Some(norm) = &mut self.channel_norm_sum {
            *norm *= factor.abs();
        }
        if let Some(moments) = &mut self.reference_moments {
            moments.rescale(&factor);
        }
        if let Some(scale) = &mut self.smooth_bins_image_scale {
            let magnitude = factor.abs();
            for bin in scale {
                bin.re *= &magnitude;
                bin.im *= &magnitude;
            }
        }
        let factor = Complex::new_re(factor);
        self.integrand_result *= &factor;
        if let Some(bins) = &mut self.smooth_bins {
            bins.scale(&factor);
        }
        crate::integrands::process::apply_full_event_multiplicative_factor_precise(
            &mut self.event_groups,
            &factor,
        );
    }
}

/// The result of an evaluation of the integrand
#[derive(Clone, Serialize, Debug)]
pub struct EvaluationResult {
    /// Native map/partition/physics contribution, including its Jacobian.
    /// The separately reported unapplied top-level Jacobian is unity. Summed
    /// sampling channels likewise include their individual
    /// map Jacobians and partition factors and report a unit top-level Jacobian.
    pub integrand_result: Complex<F<f64>>,
    /// Unweighted by the outer grid. Distinct channel points contribute their
    /// absolute physical values before summing, preserving their covariance.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub absolute_integrand_result: Option<Complex<F<f64>>>,
    pub parameterization_jacobian: Option<F<f64>>,
    /// Monte Carlo sample weight supplied by the integrator/grid, excluding the parameterization Jacobian.
    pub integrator_weight: F<f64>,
    /// All correlated event groups for this input, before the outer integrator weight.
    pub event_groups: EventGroupList,
    /// Per-bin integrand of the smooth-reference observable, before the outer
    /// integrator weight. It fills that observable instead of the events.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub smooth_bins: Option<SmoothObservableBins<f64>>,
    pub evaluation_metadata: EvaluationMetaData,
    /// Quad or Arb observable inputs, summed at that precision; see
    /// [`Self::prepare_observable_sample`].
    #[serde(skip)]
    pub(crate) native_observables: Option<NativeObservableInputs>,
}

#[derive(Clone, Serialize, Debug)]
pub struct EvaluationResultOutput {
    pub integrand_result: Complex<F<f64>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub absolute_integrand_result: Option<Complex<F<f64>>>,
    pub parameterization_jacobian: Option<F<f64>>,
    pub integrator_weight: F<f64>,
    /// All correlated event groups for this input, before the outer integrator weight.
    pub event_groups: EventGroupList,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub smooth_bins: Option<SmoothObservableBins<f64>>,
    pub evaluation_metadata: Option<EvaluationMetaData>,
}

#[derive(Clone, Debug)]
pub struct GenericEvaluationResult<T: FloatLike> {
    /// Runtime-only acceptance data, retained until the selected native precision
    /// has passed both value and moment checks. Physical output schemas omit it.
    pub(crate) reference_moments: Option<ReferenceMoments<T>>,
    pub integrand_result: Complex<F<T>>,
    pub absolute_integrand_result: Option<Complex<F<T>>>,
    pub parameterization_jacobian: Option<F<T>>,
    pub integrator_weight: F<T>,
    pub event_groups: GenericEventGroupList<T>,
    pub(crate) smooth_bins: Option<SmoothObservableBins<T>>,
    pub evaluation_metadata: EvaluationMetaData,
}

#[derive(Clone, Debug)]
pub struct GenericEvaluationResultOutput<T: FloatLike> {
    pub integrand_result: Complex<F<T>>,
    pub absolute_integrand_result: Option<Complex<F<T>>>,
    pub parameterization_jacobian: Option<F<T>>,
    pub integrator_weight: F<T>,
    pub event_groups: GenericEventGroupList<T>,
    pub evaluation_metadata: Option<EvaluationMetaData>,
}

impl<T: FloatLike> GenericEvaluationResult<T> {
    /// Narrow only the final native map/partition/physics contribution at the
    /// ordinary integration/reporting boundary. Precise APIs retain this value.
    pub(crate) fn try_into_f64(self) -> eyre::Result<EvaluationResult> {
        Ok(self.split_f64()?.0)
    }

    /// Narrow like [`Self::try_into_f64`], and keep Quad or Arb observable
    /// inputs so that histograms sum at their native precision.
    pub(crate) fn try_into_f64_retaining_observables(self) -> eyre::Result<EvaluationResult>
    where
        T: RetainNativeObservables,
    {
        let (mut report, event_groups, smooth_bins) = self.split_f64()?;
        report.native_observables = T::retain(event_groups, smooth_bins);
        Ok(report)
    }

    /// The binary64 report and the native observable inputs it rounds.
    #[allow(clippy::type_complexity)]
    fn split_f64(
        self,
    ) -> eyre::Result<(
        EvaluationResult,
        GenericEventGroupList<T>,
        Option<SmoothObservableBins<T>>,
    )> {
        use eyre::WrapErr;

        let one = self.integrator_weight.one();
        let remaining_factor =
            self.parameterization_jacobian.as_ref().unwrap_or(&one) * &self.integrator_weight;
        eyre::ensure!(
            remaining_factor.0.is_finite(),
            "nonfinite remaining native integration factor {remaining_factor}"
        );
        // Ordinary final rounding may yield zero. A small intermediate must still
        // be retained if any unapplied factor can promote its contribution.
        // None keeps the strict policy for separately stored factors and auxiliary
        // entries whose complete remaining multiplier is unavailable.
        let check = |value: &F<T>, remaining: Option<&F<T>>| -> eyre::Result<()> {
            let reported = value.into_f64();
            if value.0.is_finite() {
                if !reported.is_finite() {
                    return Err(eyre::eyre!(
                        "native value {value} overflows the f64 integration/reporting boundary"
                    ));
                }
                if reported == 0.0 && value != &value.zero() {
                    let complete = remaining.map(|factor| value * factor);
                    if complete.as_ref().is_none_or(|weighted| {
                        // A completed contribution below binary64's normal
                        // range is an exponentially suppressed tail and may
                        // be rounded to zero at the reporting boundary.  A
                        // remaining factor that promotes it into the normal
                        // range must still be preserved and therefore fails.
                        !weighted.0.is_finite()
                            || weighted.abs() >= F::<T>::from_f64(f64::MIN_POSITIVE)
                    }) {
                        return Err(eyre::eyre!(
                            "native value {value} rounds to zero before remaining factor {}; complete contribution {} cannot be preserved at the f64 integration/reporting boundary",
                            remaining.map_or_else(
                                || "separately stored factorized component".to_owned(),
                                ToString::to_string
                            ),
                            complete
                                .as_ref()
                                .map_or_else(|| "not combined".to_owned(), ToString::to_string)
                        ));
                    }
                }
            }
            Ok(())
        };
        // These factors remain separate in ordinary output. Each must survive
        // conversion even when their complete native product rounds to zero.
        check(&self.integrator_weight, None).wrap_err("integrator_weight")?;
        if let Some(jacobian) = &self.parameterization_jacobian {
            check(jacobian, None).wrap_err("parameterization_jacobian")?;
        }
        for (field, weight) in std::iter::once(("integrand_result", &self.integrand_result)).chain(
            self.absolute_integrand_result
                .iter()
                .map(|weight| ("absolute_integrand_result", weight)),
        ) {
            for (component, value) in [("re", &weight.re), ("im", &weight.im)] {
                check(value, Some(&remaining_factor))
                    .wrap_err_with(|| format!("{field}.{component}"))?;
            }
        }
        for (group_index, group) in self.event_groups.iter().enumerate() {
            for (event_index, event) in group.iter().enumerate() {
                // Event totals retain native factors; the outer sampler weight is still unapplied.
                for (component, value) in [("re", &event.weight.re), ("im", &event.weight.im)] {
                    check(value, Some(&self.integrator_weight)).wrap_err_with(|| {
                        format!("event_groups[{group_index}][{event_index}].weight.{component}")
                    })?;
                }
                // Auxiliary components remain factorized, but their complete
                // multiplier is known. Bound each component's possible contribution
                // to BOTH final phases before allowing an underflowed tail to round
                // to zero; a complex factor may promote real weight into imaginary.
                let component_factor = event
                    .additional_weights
                    .weights
                    .get(&AdditionalWeightKey::FullMultiplicativeFactor)
                    .filter(|factor| factor.re.0.is_finite() && factor.im.0.is_finite())
                    .map(|factor| {
                        let real = factor.re.abs();
                        let imag = factor.im.abs();
                        let magnitude = if real > imag { real } else { imag };
                        magnitude * self.integrator_weight.abs()
                    });
                for (key, weight) in &event.additional_weights.weights {
                    let remaining = if *key == AdditionalWeightKey::FullMultiplicativeFactor {
                        None
                    } else {
                        component_factor.as_ref()
                    };
                    for (component, value) in [("re", &weight.re), ("im", &weight.im)] {
                        check(value, remaining).wrap_err_with(|| {
                            format!("event_groups[{group_index}][{event_index}].additional_weights[{key:?}].{component}")
                        })?;
                    }
                }
            }
        }
        if let Some(smooth_bins) = &self.smooth_bins {
            for (index, bin) in smooth_bins.bins.iter().enumerate() {
                for (component, value) in [("re", &bin.re), ("im", &bin.im)] {
                    check(value, Some(&self.integrator_weight))
                        .wrap_err_with(|| format!("smooth_bins[{index}].{component}"))?;
                }
            }
        }
        let report = EvaluationResult {
            integrand_result: Complex::new(
                self.integrand_result.re.into_ff64(),
                self.integrand_result.im.into_ff64(),
            ),
            absolute_integrand_result: self
                .absolute_integrand_result
                .map(|value| Complex::new(value.re.into_ff64(), value.im.into_ff64())),
            parameterization_jacobian: self
                .parameterization_jacobian
                .map(|value| value.into_ff64()),
            integrator_weight: self.integrator_weight.into_ff64(),
            event_groups: self.event_groups.to_f64(),
            smooth_bins: self.smooth_bins.as_ref().map(SmoothObservableBins::to_f64),
            evaluation_metadata: self.evaluation_metadata,
            native_observables: None,
        };
        Ok((report, self.event_groups, self.smooth_bins))
    }

    pub fn into_output(self, minimal_output: bool) -> GenericEvaluationResultOutput<T> {
        GenericEvaluationResultOutput {
            integrand_result: self.integrand_result,
            absolute_integrand_result: self.absolute_integrand_result,
            parameterization_jacobian: self.parameterization_jacobian,
            integrator_weight: self.integrator_weight,
            event_groups: self.event_groups,
            evaluation_metadata: (!minimal_output).then_some(self.evaluation_metadata),
        }
    }
}

#[derive(Clone, Debug)]
pub enum PreciseEvaluationResultOutput {
    Double(GenericEvaluationResultOutput<f64>),
    Quad(GenericEvaluationResultOutput<f128>),
    Arb(GenericEvaluationResultOutput<ArbPrec>),
}

#[derive(Clone, Debug)]
pub enum PreciseEvaluationResult {
    Double(GenericEvaluationResult<f64>),
    Quad(GenericEvaluationResult<f128>),
    Arb(GenericEvaluationResult<ArbPrec>),
}

impl PreciseEvaluationResult {
    pub(crate) fn try_into_f64(self) -> eyre::Result<EvaluationResult> {
        match self {
            Self::Double(result) => result.try_into_f64(),
            Self::Quad(result) => result.try_into_f64(),
            Self::Arb(result) => result.try_into_f64(),
        }
    }

    /// Narrow like [`Self::try_into_f64`], keeping native observable inputs.
    pub(crate) fn try_into_f64_retaining_observables(self) -> eyre::Result<EvaluationResult> {
        match self {
            Self::Double(result) => result.try_into_f64_retaining_observables(),
            Self::Quad(result) => result.try_into_f64_retaining_observables(),
            Self::Arb(result) => result.try_into_f64_retaining_observables(),
        }
    }

    pub fn into_output(self, minimal_output: bool) -> PreciseEvaluationResultOutput {
        match self {
            PreciseEvaluationResult::Double(result) => {
                PreciseEvaluationResultOutput::Double(result.into_output(minimal_output))
            }
            PreciseEvaluationResult::Quad(result) => {
                PreciseEvaluationResultOutput::Quad(result.into_output(minimal_output))
            }
            PreciseEvaluationResult::Arb(result) => {
                PreciseEvaluationResultOutput::Arb(result.into_output(minimal_output))
            }
        }
    }
}

impl PreciseEvaluationResultOutput {
    pub fn precision(&self) -> Precision {
        match self {
            PreciseEvaluationResultOutput::Double(_) => Precision::Double,
            PreciseEvaluationResultOutput::Quad(_) => Precision::Quad,
            PreciseEvaluationResultOutput::Arb(_) => Precision::Arb,
        }
    }

    pub fn evaluation_metadata(&self) -> Option<&EvaluationMetaData> {
        match self {
            PreciseEvaluationResultOutput::Double(result) => result.evaluation_metadata.as_ref(),
            PreciseEvaluationResultOutput::Quad(result) => result.evaluation_metadata.as_ref(),
            PreciseEvaluationResultOutput::Arb(result) => result.evaluation_metadata.as_ref(),
        }
    }
}

impl EvaluationResult {
    pub fn zero() -> Self {
        Self {
            integrand_result: Complex::new_zero(),
            absolute_integrand_result: None,
            parameterization_jacobian: None,
            integrator_weight: F(0.0),
            event_groups: EventGroupList::default(),
            smooth_bins: None,
            evaluation_metadata: EvaluationMetaData::new_empty(),
            native_observables: None,
        }
    }

    pub fn into_output(self, minimal_output: bool) -> EvaluationResultOutput {
        EvaluationResultOutput {
            integrand_result: self.integrand_result,
            absolute_integrand_result: self.absolute_integrand_result,
            parameterization_jacobian: self.parameterization_jacobian,
            integrator_weight: self.integrator_weight,
            event_groups: self.event_groups,
            smooth_bins: self.smooth_bins,
            evaluation_metadata: (!minimal_output).then_some(self.evaluation_metadata),
        }
    }

    /// Keep native observable inputs beside the output; see
    /// [`SampleEvaluationResult::prepare_observable_sample`].
    pub fn into_sample(mut self, minimal_output: bool) -> SampleEvaluationResult {
        let native_observables = self.native_observables.take();
        SampleEvaluationResult {
            evaluation: self.into_output(minimal_output),
            native_observables,
        }
    }

    /// Prepare this draw's observable contribution with the outer `coefficient`.
    /// Quad and Arb evaluations sum their events and smooth bins at that
    /// precision. The smooth-reference observable takes its bins from
    /// `smooth_bins` instead of the events, so nothing is weighted twice.
    /// Prefer this over passing `event_groups` to the runtime directly.
    ///
    /// ```
    /// use gammalooprs::integrands::evaluation::EvaluationResult;
    /// use gammalooprs::observables::EventProcessingRuntime;
    /// use gammalooprs::utils::F;
    /// let mut worker = EventProcessingRuntime::default();
    /// let sample = EvaluationResult::zero().prepare_observable_sample(&mut worker, &F(1.0))?;
    /// assert!(sample.histograms().is_empty());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Rejects nonfinite coefficients, events changed after a native
    /// evaluation, and invalid observable contributions.
    pub fn prepare_observable_sample(
        &self,
        runtime: &mut EventProcessingRuntime,
        coefficient: &F<f64>,
    ) -> StdResult<ObservableSample, ObservableAccumulationError> {
        prepare_observable_sample(
            runtime,
            &self.event_groups,
            self.smooth_bins.as_ref(),
            self.native_observables.as_ref(),
            coefficient,
        )
    }

    /// Drop the retained events and their native observable inputs once they
    /// have been accumulated. Smooth bins remain part of the report.
    pub fn clear_events(&mut self) {
        self.event_groups.clear();
        self.native_observables = None;
    }

    /// Accumulate the draw prepared by [`Self::prepare_observable_sample`].
    ///
    /// # Errors
    /// Propagates preparation and accumulation errors.
    pub fn accumulate_observables(
        &self,
        runtime: &mut EventProcessingRuntime,
        coefficient: &F<f64>,
    ) -> StdResult<(), ObservableAccumulationError> {
        let sample = self.prepare_observable_sample(runtime, coefficient)?;
        Ok(runtime.accumulate_contribution(&sample)?)
    }
}

#[allow(clippy::too_many_arguments)]
fn fmt_evaluation_result_output<T: FloatLike>(
    f: &mut std::fmt::Formatter<'_>,
    precision: Option<Precision>,
    integrand_result: &Complex<F<T>>,
    absolute_integrand_result: Option<&Complex<F<T>>>,
    parameterization_jacobian: Option<&F<T>>,
    integrator_weight: &F<T>,
    event_groups: &GenericEventGroupList<T>,
    evaluation_metadata: Option<&EvaluationMetaData>,
) -> std::fmt::Result {
    let mut summary_rows = Vec::with_capacity(5);
    if let Some(precision) = precision {
        summary_rows.push(EvaluationSummaryRow {
            field: "precision".to_string(),
            value: precision.to_string(),
        });
    }
    summary_rows.extend([
        EvaluationSummaryRow {
            field: "integrand result".to_string(),
            value: format_complex_generic(integrand_result),
        },
        EvaluationSummaryRow {
            field: "parameterization jacobian".to_string(),
            value: format_optional_real_generic(parameterization_jacobian),
        },
        EvaluationSummaryRow {
            field: "integrator weight".to_string(),
            value: format_real_generic(integrator_weight),
        },
        EvaluationSummaryRow {
            field: "event groups".to_string(),
            value: format_count(event_groups.len()),
        },
    ]);

    if let Some(absolute) = absolute_integrand_result {
        summary_rows.push(EvaluationSummaryRow {
            field: "absolute physical contribution (|Re|, |Im|)".to_string(),
            value: format!(
                "({}, {})",
                format_real_generic(&absolute.re),
                format_real_generic(&absolute.im)
            ),
        });
    }
    writeln!(f, "{}", "Evaluation result".bold().bright_green())?;
    writeln!(f, "{}", Table::new(summary_rows).with(Style::rounded()))?;
    if let Some(metadata) = evaluation_metadata {
        writeln!(f)?;
        write!(f, "{metadata}")?;
    }

    if !event_groups.is_empty() {
        writeln!(f)?;
        writeln!(
            f,
            "{}",
            format!(
                "Generated {} event group(s)",
                format_count(event_groups.len())
            )
            .bold()
            .bright_cyan()
        )?;
        write!(f, "{event_groups}")?;
    }

    Ok(())
}

fn fmt_batch_result<D: Display>(
    f: &mut std::fmt::Formatter<'_>,
    samples: &[D],
    numerical_stability: Option<&NumericalStabilityHistograms>,
) -> std::fmt::Result {
    let summary_rows = [EvaluationSummaryRow {
        field: "samples".to_string(),
        value: format_count(samples.len()),
    }];

    writeln!(f, "{}", "Batch evaluation result".bold().bright_green())?;
    writeln!(f, "{}", Table::new(summary_rows).with(Style::rounded()))?;

    if let Some(stability_table) = numerical_stability.and_then(summarize_numerical_stability) {
        writeln!(f)?;
        writeln!(f, "{}", "Numerical stability".bold().bright_magenta())?;
        writeln!(f, "{stability_table}")?;
    }

    for (sample_index, sample) in samples.iter().enumerate() {
        writeln!(f)?;
        if sample_index > 0 {
            writeln!(f)?;
        }
        writeln!(
            f,
            "{}",
            format!("Sample {sample_index}").bold().bright_cyan()
        )?;
        write!(f, "{sample}")?;
    }

    Ok(())
}

impl Display for EvaluationResultOutput {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        fmt_evaluation_result_output(
            f,
            None,
            &self.integrand_result,
            self.absolute_integrand_result.as_ref(),
            self.parameterization_jacobian.as_ref(),
            &self.integrator_weight,
            &self.event_groups,
            self.evaluation_metadata.as_ref(),
        )
    }
}

impl<T: FloatLike> Display for GenericEvaluationResultOutput<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        fmt_evaluation_result_output(
            f,
            None,
            &self.integrand_result,
            self.absolute_integrand_result.as_ref(),
            self.parameterization_jacobian.as_ref(),
            &self.integrator_weight,
            &self.event_groups,
            self.evaluation_metadata.as_ref(),
        )
    }
}

impl Display for PreciseEvaluationResultOutput {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            PreciseEvaluationResultOutput::Double(result) => fmt_evaluation_result_output(
                f,
                Some(Precision::Double),
                &result.integrand_result,
                result.absolute_integrand_result.as_ref(),
                result.parameterization_jacobian.as_ref(),
                &result.integrator_weight,
                &result.event_groups,
                result.evaluation_metadata.as_ref(),
            ),
            PreciseEvaluationResultOutput::Quad(result) => fmt_evaluation_result_output(
                f,
                Some(Precision::Quad),
                &result.integrand_result,
                result.absolute_integrand_result.as_ref(),
                result.parameterization_jacobian.as_ref(),
                &result.integrator_weight,
                &result.event_groups,
                result.evaluation_metadata.as_ref(),
            ),
            PreciseEvaluationResultOutput::Arb(result) => fmt_evaluation_result_output(
                f,
                Some(Precision::Arb),
                &result.integrand_result,
                result.absolute_integrand_result.as_ref(),
                result.parameterization_jacobian.as_ref(),
                &result.integrator_weight,
                &result.event_groups,
                result.evaluation_metadata.as_ref(),
            ),
        }
    }
}

impl Display for SampleEvaluationResult {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.evaluation)
    }
}

#[derive(Clone, Serialize, Debug)]
pub struct SampleEvaluationResult {
    pub evaluation: EvaluationResultOutput,
    #[serde(skip)]
    pub(crate) native_observables: Option<NativeObservableInputs>,
}

impl SampleEvaluationResult {
    /// Prepare this draw's observable contribution at its evaluation precision;
    /// see [`EvaluationResult::prepare_observable_sample`].
    ///
    /// # Errors
    /// Rejects nonfinite coefficients, events changed after a native
    /// evaluation, and invalid observable contributions.
    pub fn prepare_observable_sample(
        &self,
        runtime: &mut EventProcessingRuntime,
        coefficient: &F<f64>,
    ) -> StdResult<ObservableSample, ObservableAccumulationError> {
        prepare_observable_sample(
            runtime,
            &self.evaluation.event_groups,
            self.evaluation.smooth_bins.as_ref(),
            self.native_observables.as_ref(),
            coefficient,
        )
    }
}

fn prepare_observable_sample(
    runtime: &mut EventProcessingRuntime,
    event_groups: &EventGroupList,
    smooth_bins: Option<&SmoothObservableBins<f64>>,
    native: Option<&NativeObservableInputs>,
    coefficient: &F<f64>,
) -> StdResult<ObservableSample, ObservableAccumulationError> {
    match native {
        Some(native) => native.prepare(runtime, event_groups, smooth_bins, coefficient),
        None => runtime.prepare_sample_with_smooth_bins(event_groups, smooth_bins, coefficient),
    }
}

#[derive(Clone, Debug)]
pub struct PreciseSampleEvaluationResult {
    pub evaluation: PreciseEvaluationResultOutput,
}

#[derive(Clone, Serialize, Debug)]
pub struct SingleSampleEvaluationResult {
    /// Evaluation record for the requested f64 sample.
    pub sample: SampleEvaluationResult,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Serialize, Deserialize, Hash)]
pub enum NumericalStabilityLevel {
    Double,
    Quad,
    ArbPrec,
}

impl NumericalStabilityLevel {
    pub fn all() -> [Self; 3] {
        [Self::Double, Self::Quad, Self::ArbPrec]
    }

    pub fn key(self) -> &'static str {
        match self {
            Self::Double => "Double",
            Self::Quad => "Quad",
            Self::ArbPrec => "ArbPrec",
        }
    }

    pub fn short_label(self) -> &'static str {
        match self {
            Self::Double => "f64",
            Self::Quad => "f128",
            Self::ArbPrec => "arb",
        }
    }

    fn from_precision(precision: Precision) -> Self {
        match precision {
            Precision::Double => Self::Double,
            Precision::Quad => Self::Quad,
            Precision::Arb => Self::ArbPrec,
        }
    }

    fn histogram_range(self) -> (f64, f64, usize) {
        match self {
            Self::Double => (-1.0, 17.0, 72),
            Self::Quad => (-1.0, 34.0, 140),
            Self::ArbPrec => (-1.0, 1000.0, 100),
        }
    }
}

impl Display for NumericalStabilityLevel {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.key())
    }
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct NumericalStabilityHistograms {
    pub histograms: BTreeMap<String, HistogramSnapshot>,
}

impl NumericalStabilityHistograms {
    pub fn as_observable_snapshot_bundle(&self) -> ObservableSnapshotBundle {
        ObservableSnapshotBundle {
            definition: None,
            histograms: self.histograms.clone(),
        }
    }

    pub fn processed_sample_count(&self, level: NumericalStabilityLevel) -> usize {
        self.histograms
            .get(level.key())
            .map(|histogram| histogram.sample_count)
            .unwrap_or_default()
    }

    pub fn median(&self, level: NumericalStabilityLevel) -> Option<NumericalStabilityMedian> {
        let histogram = self.histograms.get(level.key())?;
        NumericalStabilityMedian::from_histogram(histogram)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NumericalStabilityMedian {
    Underflow { log10_lower_bound: f64 },
    InRange { log10_relative_accuracy: f64 },
    Overflow { log10_upper_bound: f64 },
}

impl NumericalStabilityMedian {
    fn from_histogram(histogram: &HistogramSnapshot) -> Option<Self> {
        Self::from_position(
            histogram.approximate_weighted_median_position()?,
            histogram.x_min,
            histogram.x_max,
        )
    }

    fn from_position(
        position: HistogramMedianPosition,
        min: Option<f64>,
        max: Option<f64>,
    ) -> Option<Self> {
        match position {
            HistogramMedianPosition::Underflow => Some(Self::Underflow {
                log10_lower_bound: -min?,
            }),
            HistogramMedianPosition::InRange(log_accuracy) => Some(Self::InRange {
                log10_relative_accuracy: -log_accuracy,
            }),
            HistogramMedianPosition::Overflow => Some(Self::Overflow {
                log10_upper_bound: -max?,
            }),
        }
    }

    pub fn formatted_relative_accuracy(self) -> String {
        match self {
            Self::Underflow { log10_lower_bound } => {
                format!(">{}", format_stability_scientific(log10_lower_bound))
            }
            Self::InRange {
                log10_relative_accuracy,
            } => format_stability_scientific(log10_relative_accuracy),
            Self::Overflow { log10_upper_bound } => {
                format!("<={}", format_stability_scientific(log10_upper_bound))
            }
        }
    }
}

fn format_stability_scientific(log10_value: f64) -> String {
    if !log10_value.is_finite() {
        return "N/A".to_string();
    }
    // Keep the exponent separate so Arb histogram values never underflow through f64.
    let mut exponent = log10_value.floor();
    let mut mantissa = (10.0_f64.powf(log10_value - exponent) * 10.0).round() / 10.0;
    if mantissa >= 10.0 {
        mantissa = 1.0;
        exponent += 1.0;
    }
    format!("{mantissa:.1}e{exponent:.0}")
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct NumericalStabilityHistogramAccumulator {
    #[serde(
        rename = "histograms",
        serialize_with = "NumericalStabilityHistogramAccumulator::serialize_histograms",
        deserialize_with = "NumericalStabilityHistogramAccumulator::deserialize_histograms"
    )]
    bundle: ObservableAccumulatorBundle,
}

impl Default for NumericalStabilityHistogramAccumulator {
    fn default() -> Self {
        Self::new_empty()
    }
}

impl NumericalStabilityHistogramAccumulator {
    fn serialize_histograms<Output: Serializer>(
        bundle: &ObservableAccumulatorBundle,
        serializer: Output,
    ) -> Result<Output::Ok, Output::Error> {
        bundle.histograms.serialize(serializer)
    }

    fn deserialize_histograms<'de, Input: Deserializer<'de>>(
        deserializer: Input,
    ) -> Result<ObservableAccumulatorBundle, Input::Error> {
        let bundle = ObservableAccumulatorBundle {
            definition: None,
            histograms: BTreeMap::deserialize(deserializer)?,
        };
        let mut expected = Self::new_empty();
        if bundle.histograms.len() != expected.bundle.histograms.len()
            || expected.bundle.histograms.iter().any(|(name, histogram)| {
                bundle
                    .histograms
                    .get(name)
                    .is_none_or(|decoded| !histogram.has_compatible_layout(decoded))
            })
        {
            return Err(Input::Error::custom(
                "invalid numerical stability histogram layout",
            ));
        }
        drop(
            expected
                .bundle
                .prepare_merge_accumulator(&bundle)
                .map_err(Input::Error::custom)?,
        );
        Ok(bundle)
    }

    fn new_empty() -> Self {
        let histograms = NumericalStabilityLevel::all()
            .into_iter()
            .map(|level| {
                let (x_min, x_max, n_bins) = level.histogram_range();
                (
                    level.key().to_string(),
                    HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
                        title: format!("Numerical stability {}", level.key()),
                        type_description: "-log10(relative accuracy)".to_string(),
                        phase: ObservablePhase::Real,
                        value_transform: ObservableValueTransform::Identity,
                        x_min,
                        x_max,
                        include_upper_edge: false,
                        log_x_axis: false,
                        log_y_axis: false,
                        n_bins,
                    }).expect("fixed stability histogram ranges have finite ordered bounds and nonzero bins"),
                )
            })
            .collect();
        Self {
            bundle: ObservableAccumulatorBundle {
                definition: None,
                histograms,
            },
        }
    }

    fn fill_from_stability_results(
        &mut self,
        stability_results: &[StabilityResult],
    ) -> Result<(), ObservableAccumulationError> {
        for result in stability_results {
            let level = NumericalStabilityLevel::from_precision(result.precision);
            let histogram = self.bundle.histograms.get_mut(level.key()).ok_or_else(|| {
                ObservableError::IncompatibleState(format!(
                    "missing numerical stability histogram {}",
                    level.key()
                ))
            })?;
            let value = match (
                result.estimated_decimal_digits,
                result.estimated_relative_accuracy,
            ) {
                (Some(digits), _) if digits.0.is_finite() => digits.0,
                (None, Some(accuracy)) if accuracy.0 == 0.0 => {
                    let (_, x_max, _) = level.histogram_range();
                    x_max + 1.0
                }
                _ => continue,
            };
            histogram.fill_continuous_sample(&[(value, 1.0)])?;
        }
        Ok(())
    }

    fn merge_in_place(&mut self, other: &Self) -> Result<(), ObservableError> {
        self.bundle
            .prepare_merge_accumulator(&other.bundle)?
            .commit();
        Ok(())
    }

    pub(crate) fn processed_sample_count(&self, level: NumericalStabilityLevel) -> usize {
        self.bundle
            .histograms
            .get(level.key())
            .map_or(0, HistogramAccumulatorState::total_sample_count)
    }

    pub(crate) fn median(
        &self,
        level: NumericalStabilityLevel,
    ) -> Option<NumericalStabilityMedian> {
        let histogram = self.bundle.histograms.get(level.key())?;
        NumericalStabilityMedian::from_position(
            histogram.approximate_weighted_median_position()?,
            Some(histogram.x_min()),
            Some(histogram.x_max()),
        )
    }

    pub(crate) fn bundle(&self) -> &ObservableAccumulatorBundle {
        &self.bundle
    }

    pub(crate) fn snapshot(&self) -> NumericalStabilityHistograms {
        NumericalStabilityHistograms {
            histograms: self
                .bundle
                .histograms
                .iter()
                .map(|(name, histogram)| (name.clone(), histogram.snapshot()))
                .collect(),
        }
    }
}

#[derive(Clone, Serialize, Debug)]
pub struct BatchSampleEvaluationResult {
    /// Evaluation records in the same order as the requested f64 samples.
    pub samples: Vec<SampleEvaluationResult>,
    /// Numerical-stability histograms for this batch, when collected.
    pub numerical_stability: Option<NumericalStabilityHistograms>,
}

#[derive(Clone, Debug)]
pub struct RawBatchEvaluationResult {
    pub samples: Vec<EvaluationResult>,
    pub statistics: StatisticsCounter,
}

#[derive(Clone, Debug)]
pub struct PreciseSingleSampleEvaluationResult {
    /// Evaluation record retaining the numerical precision selected for the sample.
    pub sample: PreciseSampleEvaluationResult,
}

#[derive(Clone, Debug)]
pub struct PreciseBatchSampleEvaluationResult {
    /// Precision-preserving evaluation records in requested sample order.
    pub samples: Vec<PreciseSampleEvaluationResult>,
}

#[derive(Clone, Debug)]
pub struct RawPreciseBatchEvaluationResult {
    pub samples: Vec<PreciseEvaluationResult>,
}

impl Display for PreciseSampleEvaluationResult {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.evaluation)
    }
}

impl Display for SingleSampleEvaluationResult {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.sample.evaluation)
    }
}

impl Display for BatchSampleEvaluationResult {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        fmt_batch_result(f, &self.samples, self.numerical_stability.as_ref())
    }
}

impl Display for PreciseSingleSampleEvaluationResult {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.sample.evaluation)
    }
}

impl Display for PreciseBatchSampleEvaluationResult {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        fmt_batch_result(f, &self.samples, None)
    }
}

#[derive(Tabled)]
struct EvaluationSummaryRow {
    field: String,
    value: String,
}

#[derive(Tabled)]
struct StabilitySummaryRow {
    level: String,
    relative_accuracy: String,
    time: String,
    status: String,
}

#[derive(Tabled)]
struct NumericalStabilitySummaryRow {
    level: String,
    median: String,
    samples: String,
    range: String,
    overflow: String,
}

fn format_duration(duration: Duration) -> String {
    format_evaluation_time(duration)
}

fn format_count(value: usize) -> String {
    if value < 1_000 {
        return value.to_string();
    }

    let value = value as f64;
    for (scale, suffix) in [
        (1_000_000_000_f64, "B"),
        (1_000_000_f64, "M"),
        (1_000_f64, "K"),
    ] {
        if value >= scale {
            let scaled = value / scale;
            let precision = if scaled >= 100.0 {
                0
            } else if scaled >= 10.0 {
                1
            } else {
                2
            };
            return format!("{scaled:.precision$}{suffix}");
        }
    }

    value.round().to_string()
}

fn format_percentage(value: f64, significant_digits: usize) -> String {
    if !value.is_finite() {
        return "None".red().to_string();
    }

    if value == 0.0 {
        let decimals = significant_digits.saturating_sub(1);
        return format!("{:.*}%", decimals, 0.0);
    }

    let abs_value = value.abs();
    let exponent = abs_value.log10().floor() as i32;
    if exponent < -2 || exponent >= significant_digits as i32 {
        return format!("{:.*e}%", significant_digits.saturating_sub(1), value);
    }

    let decimals = (significant_digits as i32 - exponent - 1).max(0) as usize;
    format!("{value:.decimals$}%")
}

fn format_status_header(label: &str) -> String {
    format!("{label:<7}").blue().bold().to_string()
}

fn format_status_key(label: &str) -> String {
    format!("{label} :  ")
}

fn pad_status_value(value: impl Display, width: usize) -> String {
    format!("{value:<width$}")
}

fn status_group_separator() -> VerticalLine<On, On, ()> {
    VerticalLine::new('│').top('┬').bottom('┴')
}

fn summarize_numerical_stability(stability: &NumericalStabilityHistograms) -> Option<String> {
    if stability.histograms.is_empty() {
        return None;
    }

    let rows = NumericalStabilityLevel::all()
        .into_iter()
        .filter_map(|level| {
            let histogram = stability.histograms.get(level.key())?;
            Some(NumericalStabilitySummaryRow {
                level: level.key().to_string(),
                median: stability
                    .median(level)
                    .map(NumericalStabilityMedian::formatted_relative_accuracy)
                    .unwrap_or_else(|| "N/A".to_string()),
                samples: format_count(histogram.sample_count),
                range: format!(
                    "[{:+.0}, {:+.0}]",
                    histogram.x_min.unwrap_or_default(),
                    histogram.x_max.unwrap_or_default()
                ),
                overflow: format_count(histogram.overflow_bin.entry_count),
            })
        })
        .collect::<Vec<_>>();

    Some(Table::new(rows).with(Style::rounded()).to_string())
}

/// Per-precision evaluation details produced during stability checks.
#[derive(Clone, Copy, Debug, Serialize, PartialEq, Eq)]
pub enum StabilityFailureReason {
    ErrorThreshold,
    ZeroError,
    WeightThreshold,
}

#[derive(Clone, Debug, Serialize)]
pub struct RotatedEvaluation {
    pub rotation: String,
    pub result: Complex<F<f64>>,
}

#[derive(Clone, Debug, Serialize)]
pub struct StabilityResult {
    pub precision: Precision,
    /// Generated representation actually evaluated at this attempt.
    #[serde(rename = "three_dimensional_representation")]
    pub representation: RepresentationMode,
    pub estimated_relative_accuracy: Option<F<f64>>,
    /// -log10 of the nonzero relative estimate, computed before narrowing to f64.
    /// None denotes missing/nonfinite data or an exact zero, which has no finite logarithm.
    pub estimated_decimal_digits: Option<F<f64>>,
    pub status: StabilityStatus,
    pub total_time: Duration,
}

#[derive(Clone, Debug, Serialize, PartialEq, Eq)]
pub enum StabilityStatus {
    Unknown,
    Stable(usize),
    Unstable(usize),
}

impl StabilityStatus {
    pub fn from_sample_count(sample_count: usize, accepted_as_stable: bool) -> Self {
        if sample_count <= 1 {
            Self::Unknown
        } else if accepted_as_stable {
            Self::Stable(sample_count)
        } else {
            Self::Unstable(sample_count)
        }
    }

    pub fn sample_count(&self) -> usize {
        match self {
            Self::Unknown => 1,
            Self::Stable(sample_count) | Self::Unstable(sample_count) => *sample_count,
        }
    }

    fn styled_label(&self) -> String {
        let label = self.to_string();
        match self {
            Self::Unknown => label.yellow().to_string(),
            Self::Stable(_) => label.green().to_string(),
            Self::Unstable(_) => label.red().to_string(),
        }
    }
}

impl Display for StabilityStatus {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Unknown => write!(f, "Unknown(1 sample)"),
            Self::Stable(sample_count) => write!(f, "Stable({sample_count} samples)"),
            Self::Unstable(sample_count) => write!(f, "Unstable({sample_count} samples)"),
        }
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct LoopMomentaEscalationMetrics {
    pub sum_norm: f64,
    pub threshold: f64,
}

/// Useful metadata generated during the evaluation, this may be expanded in the future to include more information
#[derive(Clone, Serialize, Debug)]
pub struct EvaluationMetaData {
    pub total_timing: Duration,
    /// All actual target calls across native attempts and rotations; includes
    /// evaluator/event work and excludes separately timed sampling maps and
    /// host-adoption certificates, even when these run inside a target body.
    pub integrand_evaluation_time: Duration,
    /// Subset of physical time: one canonical representative-cut/overlap prepass.
    /// Report separately while native primal roots are still solved again, so
    /// repeated preparation cannot inflate the sampling-budget denominator.
    pub canonical_physical_preparation_time: Duration,
    /// All actual evaluator calls across attempts and rotations, including work
    /// performed before a target fails; a subset of integrand_evaluation_time.
    pub evaluator_evaluation_time: Duration,
    /// Source/map/partition work across all attempts and replays. Canonical
    /// policy preparation is inclusive and charged once, never again per child.
    /// Host-only adoption work is included here and excluded from physical time.
    pub parameterization_time: Duration,
    /// Subset of sampling time: the one canonical source/map/partition preparation,
    /// including failed preparation. Native materialization and adoption remain
    /// in the remaining parameterization time.
    pub canonical_sampling_preparation_time: Duration,
    pub event_processing_time: Duration,
    pub generated_event_count: usize,
    pub accepted_event_count: usize,
    pub relative_instability_error: Complex<F<f64>>,
    pub is_nan: bool,
    pub loop_momenta_escalation: Option<LoopMomentaEscalationMetrics>,
    pub stability_results: Vec<StabilityResult>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) threshold_counterterm_error: Option<String>,
    #[serde(skip)]
    pub(crate) radial_root_diagnostics: RadialRootDiagnostics,
    #[serde(skip)]
    pub(crate) sampling_proposal_policies: SamplingProposalPolicies,
}

impl Display for EvaluationMetaData {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let rows = vec![
            EvaluationSummaryRow {
                field: "nan".to_string(),
                value: self.is_nan.to_string(),
            },
            EvaluationSummaryRow {
                field: "generated events".to_string(),
                value: format_count(self.generated_event_count),
            },
            EvaluationSummaryRow {
                field: "accepted events".to_string(),
                value: format_count(self.accepted_event_count),
            },
            EvaluationSummaryRow {
                field: "parameterization time".to_string(),
                value: format_duration(self.parameterization_time),
            },
            EvaluationSummaryRow {
                field: "canonical sampling (included)".to_string(),
                value: format_duration(self.canonical_sampling_preparation_time),
            },
            EvaluationSummaryRow {
                field: "integrand evaluation time".to_string(),
                value: format_duration(self.integrand_evaluation_time),
            },
            EvaluationSummaryRow {
                field: "canonical physical (included)".to_string(),
                value: format_duration(self.canonical_physical_preparation_time),
            },
            EvaluationSummaryRow {
                field: "evaluator evaluation time".to_string(),
                value: format_duration(self.evaluator_evaluation_time),
            },
            EvaluationSummaryRow {
                field: "event processing time".to_string(),
                value: format_duration(self.event_processing_time),
            },
            EvaluationSummaryRow {
                field: "total evaluation time".to_string(),
                value: format_duration(self.total_timing),
            },
        ];
        writeln!(f, "{}", "Evaluation metadata".bold().bright_yellow())?;
        writeln!(f, "{}", Table::new(rows).with(Style::rounded()))?;

        if !self.stability_results.is_empty() {
            let stability_rows = self
                .stability_results
                .iter()
                .map(|result| StabilitySummaryRow {
                    level: format!("{} / {}", result.precision, result.representation),
                    relative_accuracy: format_optional_real_generic(
                        result.estimated_relative_accuracy.as_ref(),
                    ),
                    time: format_duration(result.total_time),
                    status: result.status.styled_label(),
                })
                .collect::<Vec<_>>();
            writeln!(f)?;
            writeln!(f, "{}", "Stability results".bold().bright_magenta())?;
            write!(f, "{}", Table::new(stability_rows).with(Style::rounded()))?;
        }

        Ok(())
    }
}

impl EvaluationMetaData {
    pub(crate) fn new_empty() -> Self {
        Self {
            total_timing: Duration::ZERO,
            integrand_evaluation_time: Duration::ZERO,
            canonical_physical_preparation_time: Duration::ZERO,
            evaluator_evaluation_time: Duration::ZERO,
            parameterization_time: Duration::ZERO,
            canonical_sampling_preparation_time: Duration::ZERO,
            event_processing_time: Duration::ZERO,
            generated_event_count: 0,
            accepted_event_count: 0,
            relative_instability_error: Complex::new_zero(),
            is_nan: false,
            loop_momenta_escalation: None,
            stability_results: Vec::new(),
            threshold_counterterm_error: None,
            radial_root_diagnostics: RadialRootDiagnostics::default(),
            sampling_proposal_policies: SamplingProposalPolicies::default(),
        }
    }

    pub(crate) fn clear_threshold_counterterm_error(&mut self) {
        self.threshold_counterterm_error = None;
    }

    pub(crate) fn record_threshold_counterterm_error(&mut self, error: impl Into<String>) {
        if self.threshold_counterterm_error.is_none() {
            self.threshold_counterterm_error = Some(error.into());
        }
    }

    pub(crate) fn final_precision(&self) -> Option<Precision> {
        self.stability_results.last().map(|result| result.precision)
    }
}

/// This struct merges the evaluation metadata of many evaluations into a single struct
#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode)]
pub struct StatisticsCounter {
    pub num_evals: usize,
    num_sample_points: usize,
    sum_integrand_evaluation_time: Duration,
    sum_evaluator_evaluation_time: Duration,
    sum_parameterization_time: Duration,
    sum_event_time: Duration,
    sum_integrator_overhead_time: Duration,
    sum_total_evaluation_time: Duration,
    sum_relative_instability_error: (F<f64>, F<f64>),
    num_double_precision_evals: usize,
    num_quadruple_precision_evals: usize,
    num_arb_precision_evals: usize,
    num_nan_evals: usize,
    num_nan_or_unstable_evals: usize,
    sum_generated_event_count: usize,
    sum_accepted_event_count: usize,
    #[bincode(with_serde)]
    numerical_stability: NumericalStabilityHistogramAccumulator,
}

impl StatisticsCounter {
    /// Aggregate evaluation diagnostics without retaining the sample records.
    ///
    /// # Errors
    /// Returns an error when diagnostic histogram moments or counters cannot be accumulated.
    ///
    /// ```
    /// use gammalooprs::integrands::evaluation::StatisticsCounter;
    /// assert_eq!(StatisticsCounter::from_evaluation_results(&[])?.num_evals, 0);
    /// # Ok::<(), feynkit_observables::ObservableAccumulationError>(())
    /// ```
    pub fn from_evaluation_results(
        data: &[EvaluationResult],
    ) -> Result<Self, ObservableAccumulationError> {
        data.iter().try_fold(
            StatisticsCounter::new_empty(),
            |mut accumulator, data_entry| {
                accumulator.sum_integrand_evaluation_time = accumulator
                    .sum_integrand_evaluation_time
                    .checked_add(data_entry.evaluation_metadata.integrand_evaluation_time)
                    .ok_or(ObservableError::InvalidCount)?;
                accumulator.sum_evaluator_evaluation_time = accumulator
                    .sum_evaluator_evaluation_time
                    .checked_add(data_entry.evaluation_metadata.evaluator_evaluation_time)
                    .ok_or(ObservableError::InvalidCount)?;
                accumulator.sum_parameterization_time = accumulator
                    .sum_parameterization_time
                    .checked_add(data_entry.evaluation_metadata.parameterization_time)
                    .ok_or(ObservableError::InvalidCount)?;
                accumulator.sum_event_time = accumulator
                    .sum_event_time
                    .checked_add(data_entry.evaluation_metadata.event_processing_time)
                    .ok_or(ObservableError::InvalidCount)?;
                accumulator.sum_relative_instability_error.0 +=
                    data_entry.evaluation_metadata.relative_instability_error.re;
                accumulator.sum_relative_instability_error.1 +=
                    data_entry.evaluation_metadata.relative_instability_error.im;
                accumulator.sum_total_evaluation_time = accumulator
                    .sum_total_evaluation_time
                    .checked_add(data_entry.evaluation_metadata.total_timing)
                    .ok_or(ObservableError::InvalidCount)?;
                accumulator.sum_generated_event_count = accumulator
                    .sum_generated_event_count
                    .checked_add(data_entry.evaluation_metadata.generated_event_count)
                    .ok_or(ObservableError::InvalidCount)?;
                accumulator.sum_accepted_event_count = accumulator
                    .sum_accepted_event_count
                    .checked_add(data_entry.evaluation_metadata.accepted_event_count)
                    .ok_or(ObservableError::InvalidCount)?;
                accumulator
                    .numerical_stability
                    .fill_from_stability_results(
                        &data_entry.evaluation_metadata.stability_results,
                    )?;

                accumulator.num_evals += 1;
                match data_entry
                    .evaluation_metadata
                    .final_precision()
                    .unwrap_or(Precision::Double)
                {
                    Precision::Double => accumulator.num_double_precision_evals += 1,
                    Precision::Quad => accumulator.num_quadruple_precision_evals += 1,
                    Precision::Arb => accumulator.num_arb_precision_evals += 1,
                    // _ => (),
                }

                if data_entry.evaluation_metadata.is_nan {
                    accumulator.num_nan_evals += 1;
                }
                if data_entry.evaluation_metadata.is_nan
                    || data_entry
                        .evaluation_metadata
                        .stability_results
                        .last()
                        .map(|result| matches!(result.status, StabilityStatus::Unstable(_)))
                        .unwrap_or(false)
                {
                    accumulator.num_nan_or_unstable_evals += 1;
                }

                Ok(accumulator)
            },
        )
    }

    /// Merge two statistics counters into a single one, but keeping the original ones unchanged
    #[cfg(test)]
    pub(crate) fn merged(&self, other: &Self) -> Self {
        let mut merged = self.clone();
        merged.merge_in_place(other).unwrap();
        merged
    }

    pub(crate) fn merge_in_place(&mut self, other: &Self) -> Result<(), ObservableError> {
        let counts = [
            (self.num_evals, other.num_evals),
            (self.num_sample_points, other.num_sample_points),
            (
                self.num_double_precision_evals,
                other.num_double_precision_evals,
            ),
            (
                self.num_quadruple_precision_evals,
                other.num_quadruple_precision_evals,
            ),
            (self.num_arb_precision_evals, other.num_arb_precision_evals),
            (self.num_nan_evals, other.num_nan_evals),
            (
                self.num_nan_or_unstable_evals,
                other.num_nan_or_unstable_evals,
            ),
            (
                self.sum_generated_event_count,
                other.sum_generated_event_count,
            ),
            (
                self.sum_accepted_event_count,
                other.sum_accepted_event_count,
            ),
        ];
        for (current, incoming) in counts {
            current
                .checked_add(incoming)
                .ok_or(ObservableError::InvalidCount)?;
        }
        let durations = [
            (
                self.sum_integrand_evaluation_time,
                other.sum_integrand_evaluation_time,
            ),
            (
                self.sum_evaluator_evaluation_time,
                other.sum_evaluator_evaluation_time,
            ),
            (
                self.sum_parameterization_time,
                other.sum_parameterization_time,
            ),
            (
                self.sum_integrator_overhead_time,
                other.sum_integrator_overhead_time,
            ),
            (
                self.sum_total_evaluation_time,
                other.sum_total_evaluation_time,
            ),
            (self.sum_event_time, other.sum_event_time),
        ];
        for (current, incoming) in durations {
            current
                .checked_add(incoming)
                .ok_or(ObservableError::InvalidCount)?;
        }
        self.numerical_stability
            .merge_in_place(&other.numerical_stability)?;
        self.sum_integrand_evaluation_time += other.sum_integrand_evaluation_time;
        self.sum_evaluator_evaluation_time += other.sum_evaluator_evaluation_time;
        self.sum_parameterization_time += other.sum_parameterization_time;
        self.sum_integrator_overhead_time += other.sum_integrator_overhead_time;
        self.sum_relative_instability_error.0 += other.sum_relative_instability_error.0;
        self.sum_relative_instability_error.1 += other.sum_relative_instability_error.1;
        self.num_evals += other.num_evals;
        self.num_sample_points += other.num_sample_points;
        self.num_double_precision_evals += other.num_double_precision_evals;
        self.num_quadruple_precision_evals += other.num_quadruple_precision_evals;
        self.num_arb_precision_evals += other.num_arb_precision_evals;
        self.sum_total_evaluation_time += other.sum_total_evaluation_time;
        self.num_nan_evals += other.num_nan_evals;
        self.num_nan_or_unstable_evals += other.num_nan_or_unstable_evals;
        self.sum_event_time += other.sum_event_time;
        self.sum_generated_event_count += other.sum_generated_event_count;
        self.sum_accepted_event_count += other.sum_accepted_event_count;
        Ok(())
    }

    pub(crate) fn new_empty() -> Self {
        Self {
            sum_integrand_evaluation_time: Duration::ZERO,
            sum_evaluator_evaluation_time: Duration::ZERO,
            sum_parameterization_time: Duration::ZERO,
            sum_event_time: Duration::ZERO,
            sum_integrator_overhead_time: Duration::ZERO,
            sum_relative_instability_error: (F(0.0), F(0.0)),
            sum_total_evaluation_time: Duration::ZERO,
            num_evals: 0,
            num_sample_points: 0,
            num_double_precision_evals: 0,
            num_quadruple_precision_evals: 0,
            num_arb_precision_evals: 0,
            num_nan_evals: 0,
            num_nan_or_unstable_evals: 0,
            sum_generated_event_count: 0,
            sum_accepted_event_count: 0,
            numerical_stability: NumericalStabilityHistogramAccumulator::new_empty(),
        }
    }

    fn avg_duration(sum: Duration, count: usize) -> Duration {
        if count == 0 {
            return Duration::ZERO;
        }

        duration_from_secs_f64_saturating(sum.as_secs_f64() / count as f64)
    }

    fn eval_percentage(&self, count: usize) -> f64 {
        if self.num_evals == 0 {
            0.0
        } else {
            count as f64 / self.num_evals as f64 * 100.0
        }
    }

    pub(crate) fn add_integrator_overhead(&mut self, duration: Duration, sample_points: usize) {
        self.sum_integrator_overhead_time += duration;
        self.num_sample_points += sample_points;
    }

    /// Compute the average time spent in the evaluate_sample function.
    pub(crate) fn get_avg_total_timing(&self) -> Duration {
        Self::avg_duration(self.sum_total_evaluation_time, self.num_evals)
    }

    /// Compute the average physical time across all attempts and rotations.
    pub(crate) fn get_avg_integrand_timing(&self) -> Duration {
        Self::avg_duration(self.sum_integrand_evaluation_time, self.num_evals)
    }

    /// Compute the average time spent inside Symbolica evaluator function calls.
    pub(crate) fn get_avg_evaluator_timing(&self) -> Duration {
        Self::avg_duration(self.sum_evaluator_evaluation_time, self.num_evals)
    }

    /// Compute the average time spent in the parameterization of the integrand. Especaially useful for monitoring the performance of tropical sampling.
    pub(crate) fn get_avg_param_timing(&self) -> Duration {
        Self::avg_duration(self.sum_parameterization_time, self.num_evals)
    }

    pub(crate) fn get_avg_event_timing(&self) -> Duration {
        Self::avg_duration(self.sum_event_time, self.num_evals)
    }

    pub(crate) fn get_avg_integrator_overhead_timing(&self) -> Duration {
        Self::avg_duration(self.sum_integrator_overhead_time, self.num_sample_points)
    }

    /// Get the average relative error computed during instability checks
    #[allow(dead_code)]
    pub(crate) fn get_avg_instabillity_error(&self) -> (F<f64>, F<f64>) {
        if self.num_evals == 0 {
            return (
                self.sum_relative_instability_error.0.zero(),
                self.sum_relative_instability_error.1.zero(),
            );
        }

        (
            self.sum_relative_instability_error.0
                / self
                    .sum_relative_instability_error
                    .0
                    .from_usize(self.num_evals),
            self.sum_relative_instability_error.1
                / self
                    .sum_relative_instability_error
                    .1
                    .from_usize(self.num_evals),
        )
    }

    /// Get the percentage of evaluations that were done in double precision and were stable.
    pub(crate) fn get_percentage_f64(&self) -> f64 {
        self.eval_percentage(self.num_double_precision_evals)
    }

    /// Get the percentage of evaluations that went to quadruple precision and were stable.
    pub(crate) fn get_percentage_f128(&self) -> f64 {
        self.eval_percentage(self.num_quadruple_precision_evals)
    }

    pub(crate) fn get_percentage_arb(&self) -> f64 {
        self.eval_percentage(self.num_arb_precision_evals)
    }

    pub(crate) fn get_percentage_nan(&self) -> f64 {
        self.eval_percentage(self.num_nan_evals)
    }

    pub(crate) fn get_percentage_nan_or_unstable(&self) -> f64 {
        self.eval_percentage(self.num_nan_or_unstable_evals)
    }

    pub(crate) fn selection_efficiency_percentage(&self) -> Option<f64> {
        if self.sum_generated_event_count == 0 {
            None
        } else {
            Some(
                self.sum_accepted_event_count as f64 / self.sum_generated_event_count as f64
                    * 100.0,
            )
        }
    }

    pub fn numerical_stability_snapshot(&self) -> NumericalStabilityHistograms {
        self.numerical_stability.snapshot()
    }

    pub(crate) fn numerical_stability(&self) -> &NumericalStabilityHistogramAccumulator {
        &self.numerical_stability
    }

    pub(crate) fn snapshot(&self) -> IntegrationStatisticsSnapshot {
        IntegrationStatisticsSnapshot {
            num_evals: self.num_evals,
            average_total_time_seconds: self.get_avg_total_timing().as_secs_f64(),
            average_parameterization_time_seconds: self.get_avg_param_timing().as_secs_f64(),
            average_integrand_time_seconds: self.get_avg_integrand_timing().as_secs_f64(),
            average_evaluator_time_seconds: self.get_avg_evaluator_timing().as_secs_f64(),
            average_observable_time_seconds: self.get_avg_event_timing().as_secs_f64(),
            average_integrator_time_seconds: self
                .get_avg_integrator_overhead_timing()
                .as_secs_f64(),
            f64_percentage: self.get_percentage_f64(),
            f128_percentage: self.get_percentage_f128(),
            arb_percentage: self.get_percentage_arb(),
            nan_percentage: self.get_percentage_nan(),
            nan_or_unstable_percentage: self.get_percentage_nan_or_unstable(),
            generated_event_count: self.sum_generated_event_count,
            accepted_event_count: self.sum_accepted_event_count,
            selection_efficiency_percentage: self.selection_efficiency_percentage(),
        }
    }

    pub(crate) fn build_status_table(&self) -> Table {
        let time_integrand_formatted = format_evaluation_time(self.get_avg_integrand_timing());
        let time_evaluators_formatted = format_evaluation_time(self.get_avg_evaluator_timing());
        let param_time_formatted = format_evaluation_time(self.get_avg_param_timing());
        let event_time_formatted = format_evaluation_time(self.get_avg_event_timing());
        let integrator_time_formatted =
            format_evaluation_time(self.get_avg_integrator_overhead_timing());
        let total_time = format_evaluation_time(self.get_avg_total_timing());
        let selection_efficiency = self.selection_efficiency_percentage();
        let selection_efficiency_display = selection_efficiency
            .map(|value| {
                pad_status_value(format_percentage(value, 3), 9)
                    .green()
                    .to_string()
            })
            .unwrap_or_else(|| pad_status_value("N/A", 9));
        let nan_or_unstable = self.get_percentage_nan_or_unstable();
        let nan_or_unstable_display = if nan_or_unstable > 0.0 {
            pad_status_value(format_percentage(nan_or_unstable, 2), 9)
                .red()
                .to_string()
        } else {
            pad_status_value(format_percentage(nan_or_unstable, 2), 9)
                .green()
                .to_string()
        };
        let mut table = Builder::new();
        table.push_record([
            format_status_header("timing"),
            format_status_key("total"),
            pad_status_value(total_time, 9).green().to_string(),
            format_status_key("param"),
            pad_status_value(param_time_formatted, 9)
                .green()
                .to_string(),
            format_status_key("itg"),
            pad_status_value(time_integrand_formatted, 9)
                .green()
                .to_string(),
            format_status_key("evaluators"),
            pad_status_value(time_evaluators_formatted, 9)
                .green()
                .to_string(),
        ]);
        table.push_record([
            format_status_header("evals"),
            format_status_key("f64"),
            pad_status_value(format!("{:.2}%", self.get_percentage_f64()), 9)
                .green()
                .to_string(),
            format_status_key("f128"),
            pad_status_value(format!("{:.2}%", self.get_percentage_f128()), 9)
                .green()
                .to_string(),
            format_status_key("arb"),
            pad_status_value(format!("{:.2}%", self.get_percentage_arb()), 9)
                .green()
                .to_string(),
            format_status_key("nans+unstable"),
            nan_or_unstable_display.clone(),
        ]);
        table.push_record([
            format_status_header("events"),
            format_status_key("evts #"),
            pad_status_value(format_count(self.sum_generated_event_count), 9)
                .green()
                .to_string(),
            format_status_key("sel. %"),
            selection_efficiency_display,
            format_status_key("obs"),
            pad_status_value(event_time_formatted, 9)
                .green()
                .to_string(),
            format_status_key("integrator"),
            pad_status_value(integrator_time_formatted, 9)
                .green()
                .to_string(),
        ]);

        let mut table = table.build();
        table.with(Panel::header(
            "Integration statistics".bold().green().to_string(),
        ));
        table.with(
            Style::rounded()
                .remove_horizontals()
                .verticals([
                    (1, status_group_separator()),
                    (3, status_group_separator()),
                    (5, status_group_separator()),
                    (7, status_group_separator()),
                ])
                .horizontals([(
                    1,
                    HorizontalLine::new('─')
                        .intersection('┬')
                        .left('├')
                        .right('┤'),
                )])
                .remove_vertical(),
        );
        table.with(BorderCorrection::span());
        table.with(Modify::new(Rows::new(0..1)).with(Alignment::center()));
        table.with(Modify::new(Rows::new(1..)).with(Alignment::left()));
        for column in [1usize, 3, 5, 7] {
            table.with(
                Modify::new(Rows::new(1..).intersect(Columns::one(column)))
                    .with(Alignment::right()),
            );
        }
        table
    }

    pub(crate) fn render_status_table(&self) -> String {
        normalize_tabled_separator_rows(&self.build_status_table().to_string())
    }
}

#[cfg(test)]
mod tests {
    use crate::observables::{
        HistogramAccumulatorState, ObservableAccumulationError, ObservableError,
    };
    use bincode::config;
    use bincode::serde as bincode_serde;
    use serde::{Deserialize, Serialize};
    use std::collections::BTreeMap;
    use std::time::Duration;

    use crate::settings::runtime::Precision;

    use super::{
        BatchSampleEvaluationResult, EvaluationMetaData, EvaluationResult,
        NumericalStabilityHistogramAccumulator, NumericalStabilityLevel, NumericalStabilityMedian,
        RepresentationMode, StabilityResult, StabilityStatus, StatisticsCounter,
    };

    #[derive(Serialize, Deserialize)]
    struct StabilityCheckpoint {
        histograms: BTreeMap<String, HistogramAccumulatorState>,
    }

    #[test]
    fn numerical_stability_checkpoint_rejects_invalid_keys_layouts_and_moments() {
        let valid =
            serde_json::to_value(NumericalStabilityHistogramAccumulator::new_empty()).unwrap();
        let mut missing = valid.clone();
        missing["histograms"]
            .as_object_mut()
            .unwrap()
            .remove("Double");
        let mut unexpected = valid.clone();
        unexpected["histograms"]["Unexpected"] = valid["histograms"]["Double"].clone();
        let mut incompatible = valid.clone();
        incompatible["histograms"]["Double"]["x_max"] = 18.0.into();
        let mut invalid_moments = valid;
        invalid_moments["histograms"]["Double"]["bins"][0]["sum_weights_squared"] = (-1.0).into();
        for malformed in [missing, unexpected, incompatible, invalid_moments] {
            assert!(
                serde_json::from_value::<NumericalStabilityHistogramAccumulator>(malformed)
                    .is_err()
            );
        }
    }

    #[test]
    fn numerical_stability_merge_failure_preserves_all_statistics() {
        let mut target = StatisticsCounter::new_empty();
        let mut incoming = StatisticsCounter::new_empty();
        incoming.num_evals = 1;
        incoming.sum_total_evaluation_time = Duration::from_secs(1);
        let incompatible = incoming.numerical_stability.bundle.histograms["Quad"].clone();
        incoming
            .numerical_stability
            .bundle
            .histograms
            .insert("Double".into(), incompatible);
        let before = bincode::encode_to_vec(&target, config::standard()).unwrap();
        assert!(target.merge_in_place(&incoming).is_err());
        assert_eq!(
            bincode::encode_to_vec(&target, config::standard()).unwrap(),
            before
        );
    }

    #[test]
    fn numerical_stability_counter_overflow_preserves_all_statistics() {
        let mut target = StatisticsCounter::new_empty();
        target.num_evals = usize::MAX;
        let mut incoming = StatisticsCounter::new_empty();
        incoming.num_evals = 1;
        let before = bincode::encode_to_vec(&target, config::standard()).unwrap();
        assert!(matches!(
            target.merge_in_place(&incoming),
            Err(ObservableError::InvalidCount)
        ));
        assert_eq!(
            bincode::encode_to_vec(&target, config::standard()).unwrap(),
            before
        );
    }

    #[test]
    fn evaluation_statistics_reject_event_counter_overflow() {
        let mut first = EvaluationResult::zero();
        first.evaluation_metadata.generated_event_count = usize::MAX;
        let mut second = EvaluationResult::zero();
        second.evaluation_metadata.generated_event_count = 1;
        assert!(matches!(
            StatisticsCounter::from_evaluation_results(&[first, second]),
            Err(ObservableAccumulationError::Processing {
                source: ObservableError::InvalidCount
            })
        ));
    }

    #[test]
    fn numerical_stability_direct_merges_preserve_checkpoint_bytes_and_live_summaries() {
        let mut counter = StatisticsCounter::new_empty();
        let mut expected = NumericalStabilityHistogramAccumulator::new_empty().snapshot();
        for digits in [-3.0, 0.0, 8.0, 32.0, 800.0] {
            let mut result = EvaluationResult::zero();
            result.evaluation_metadata.stability_results =
                [Precision::Double, Precision::Quad, Precision::Arb]
                    .map(|precision| StabilityResult {
                        representation: RepresentationMode::Cff,
                        precision,
                        estimated_relative_accuracy: None,
                        estimated_decimal_digits: Some(digits.into()),
                        status: StabilityStatus::Stable(3),
                        total_time: Duration::from_micros(17),
                    })
                    .to_vec();
            let incoming = StatisticsCounter::from_evaluation_results(&[result]).unwrap();
            let source = incoming.numerical_stability_snapshot();
            for (name, histogram) in &mut expected.histograms {
                histogram.merge_in_place(&source.histograms[name]).unwrap();
            }
            let before_source = serde_json::to_value(&incoming).unwrap();
            counter.merge_in_place(&incoming).unwrap();
            assert_eq!(serde_json::to_value(&incoming).unwrap(), before_source);
            assert_eq!(counter.numerical_stability_snapshot(), expected);
            for level in NumericalStabilityLevel::all() {
                assert_eq!(
                    counter.numerical_stability().processed_sample_count(level),
                    expected.processed_sample_count(level)
                );
                assert_eq!(
                    counter.numerical_stability().median(level),
                    expected.median(level)
                );
            }
        }
        let checkpoint = StabilityCheckpoint {
            histograms: counter.numerical_stability.bundle.histograms.clone(),
        };
        let bytes = bincode_serde::encode_to_vec(&checkpoint, config::standard()).unwrap();
        assert_eq!(
            bytes,
            bincode_serde::encode_to_vec(&counter.numerical_stability, config::standard()).unwrap()
        );
        let (restored, consumed): (NumericalStabilityHistogramAccumulator, _) =
            bincode_serde::decode_from_slice(&bytes, config::standard()).unwrap();
        assert_eq!(consumed, bytes.len());
        assert_eq!(restored.snapshot(), expected);
        assert_eq!(
            serde_json::to_value(&checkpoint).unwrap(),
            serde_json::to_value(&restored).unwrap()
        );
        let encoded = bincode::encode_to_vec(&counter, config::standard()).unwrap();
        let (mut resumed, consumed): (StatisticsCounter, _) =
            bincode::decode_from_slice(&encoded, config::standard()).unwrap();
        assert_eq!(consumed, encoded.len());
        resumed.merge_in_place(&counter).unwrap();
        assert_eq!(resumed.num_evals, 2 * counter.num_evals);
        assert_eq!(counter.num_evals, 5);
    }

    #[test]
    fn status_table_renders_three_rows_without_header() {
        let stats = StatisticsCounter {
            num_evals: 10,
            num_sample_points: 10,
            sum_integrand_evaluation_time: Duration::from_micros(414),
            sum_evaluator_evaluation_time: Duration::from_micros(279),
            sum_parameterization_time: Duration::from_nanos(5_800),
            sum_event_time: Duration::ZERO,
            sum_integrator_overhead_time: Duration::from_micros(110),
            sum_total_evaluation_time: Duration::from_micros(462),
            sum_relative_instability_error: (0.0.into(), 0.0.into()),
            num_double_precision_evals: 10,
            num_quadruple_precision_evals: 0,
            num_arb_precision_evals: 0,
            num_nan_evals: 0,
            num_nan_or_unstable_evals: 0,
            sum_generated_event_count: 0,
            sum_accepted_event_count: 0,
            numerical_stability: NumericalStabilityHistogramAccumulator::new_empty(),
        };

        let rendered = stats.render_status_table();
        let lines = rendered.lines().collect::<Vec<_>>();

        assert!(
            rendered.starts_with('╭') && rendered.ends_with('╯'),
            "{rendered}"
        );
        assert_eq!(lines.len(), 7, "{rendered}");
        assert!(rendered.contains("Integration statistics"), "{rendered}");
        assert!(lines[2].contains('┬'), "{rendered}");
        assert!(lines[6].contains('┴'), "{rendered}");
        assert_eq!(lines[3].matches('│').count(), 6, "{rendered}");
        assert_eq!(lines[4].matches('│').count(), 6, "{rendered}");
        assert_eq!(lines[5].matches('│').count(), 6, "{rendered}");
        assert!(rendered.contains("timing"), "{rendered}");
        assert!(rendered.contains("evals"), "{rendered}");
        assert!(rendered.contains("events"), "{rendered}");
        assert!(rendered.contains("nans+unstable :"), "{rendered}");
        assert!(rendered.contains("integrator :"), "{rendered}");
    }

    #[test]
    fn statistics_snapshot_reports_selection_efficiency_from_event_counts() {
        let stats = StatisticsCounter {
            num_evals: 2,
            num_sample_points: 2,
            sum_integrand_evaluation_time: Duration::ZERO,
            sum_evaluator_evaluation_time: Duration::ZERO,
            sum_parameterization_time: Duration::ZERO,
            sum_event_time: Duration::ZERO,
            sum_integrator_overhead_time: Duration::ZERO,
            sum_total_evaluation_time: Duration::ZERO,
            sum_relative_instability_error: (0.0.into(), 0.0.into()),
            num_double_precision_evals: 2,
            num_quadruple_precision_evals: 0,
            num_arb_precision_evals: 0,
            num_nan_evals: 0,
            num_nan_or_unstable_evals: 0,
            sum_generated_event_count: 10,
            sum_accepted_event_count: 4,
            numerical_stability: NumericalStabilityHistogramAccumulator::new_empty(),
        };

        let snapshot = stats.snapshot();

        assert_eq!(snapshot.generated_event_count, 10);
        assert_eq!(snapshot.accepted_event_count, 4);
        assert_eq!(snapshot.selection_efficiency_percentage, Some(40.0));

        let rendered = stats.render_status_table();
        assert!(rendered.contains("sel. % :     40.0%"), "{rendered}");
    }

    #[test]
    fn evaluation_metadata_renders_stability_status_with_sample_counts() {
        let metadata = EvaluationMetaData {
            stability_results: vec![
                StabilityResult {
                    representation: RepresentationMode::Cff,
                    precision: Precision::Double,
                    estimated_relative_accuracy: Some(1.0e-5.into()),
                    estimated_decimal_digits: Some(5.0.into()),
                    status: StabilityStatus::Stable(3),
                    total_time: Duration::from_micros(120),
                },
                StabilityResult {
                    representation: RepresentationMode::Cff,
                    precision: Precision::Quad,
                    estimated_relative_accuracy: None,
                    estimated_decimal_digits: None,
                    status: StabilityStatus::Unknown,
                    total_time: Duration::from_micros(240),
                },
            ],
            ..EvaluationMetaData::new_empty()
        };

        let rendered = metadata.to_string();
        assert!(rendered.contains("Stable(3 samples)"), "{rendered}");
        assert!(rendered.contains("Unknown(1 sample)"), "{rendered}");
        assert!(rendered.contains("None"), "{rendered}");
        let encoded = serde_json::to_value(&metadata.stability_results[0]).unwrap();
        assert_eq!(encoded["three_dimensional_representation"], "cff");
        assert!(encoded.get("3drep").is_none());
    }

    #[test]
    fn numerical_stability_histograms_aggregate_stability_results() {
        let mut first = EvaluationResult::zero();
        first.evaluation_metadata.stability_results = vec![
            StabilityResult {
                representation: RepresentationMode::Cff,
                precision: Precision::Double,
                estimated_relative_accuracy: Some(1.0e-8.into()),
                estimated_decimal_digits: Some(8.0.into()),
                status: StabilityStatus::Stable(3),
                total_time: Duration::ZERO,
            },
            StabilityResult {
                representation: RepresentationMode::Cff,
                precision: Precision::Quad,
                estimated_relative_accuracy: Some(0.0.into()),
                estimated_decimal_digits: None,
                status: StabilityStatus::Stable(3),
                total_time: Duration::ZERO,
            },
        ];

        let stats = StatisticsCounter::from_evaluation_results(&[first]).unwrap();
        let stability = stats.numerical_stability_snapshot();
        let double_histogram = stability
            .histograms
            .get(NumericalStabilityLevel::Double.key())
            .expect("double histogram");
        let quad_histogram = stability
            .histograms
            .get(NumericalStabilityLevel::Quad.key())
            .expect("quad histogram");

        assert_eq!(double_histogram.sample_count, 1);
        assert_eq!(double_histogram.statistics.in_range_entry_count, 1);
        assert_eq!(quad_histogram.sample_count, 1);
        assert_eq!(quad_histogram.overflow_bin.entry_count, 1);
        let Some(NumericalStabilityMedian::InRange {
            log10_relative_accuracy,
        }) = stability.median(NumericalStabilityLevel::Double)
        else {
            panic!("double median should be populated in range");
        };
        assert!((-9.0..-7.0).contains(&log10_relative_accuracy));
        assert_eq!(
            stability
                .median(NumericalStabilityLevel::Quad)
                .map(|median| median.formatted_relative_accuracy()),
            Some("<=1.0e-34".to_string())
        );
        assert_eq!(stability.median(NumericalStabilityLevel::ArbPrec), None);
    }

    #[test]
    fn arb_stability_median_renders_unrepresentable_relative_accuracy() {
        for accuracy in [0.0_f64, 1.0e-320] {
            let mut result = EvaluationResult::zero();
            result
                .evaluation_metadata
                .stability_results
                .push(StabilityResult {
                    representation: RepresentationMode::Cff,
                    precision: Precision::Arb,
                    estimated_relative_accuracy: Some(accuracy.into()),
                    estimated_decimal_digits: (accuracy != 0.0).then(|| (-accuracy.log10()).into()),
                    status: StabilityStatus::Stable(1),
                    total_time: Duration::ZERO,
                });
            let statistics = StatisticsCounter::from_evaluation_results(&[result]).unwrap();
            let rendered = statistics
                .numerical_stability_snapshot()
                .median(NumericalStabilityLevel::ArbPrec)
                .unwrap()
                .formatted_relative_accuracy();
            if accuracy == 0.0 {
                assert_eq!(rendered, "<=1.0e-1000");
            } else {
                let (mantissa, exponent) = rendered.split_once('e').unwrap();
                assert!(mantissa.parse::<f64>().unwrap() > 0.0, "{rendered}");
                assert!(
                    (-330..=-310).contains(&exponent.parse::<i32>().unwrap()),
                    "{rendered}"
                );
            }
        }
    }

    #[test]
    fn numerical_stability_overflow_includes_exact_upper_boundary() {
        for (precision, level, digits, expected) in [
            (
                Precision::Double,
                NumericalStabilityLevel::Double,
                17,
                "<=1.0e-17",
            ),
            (
                Precision::Quad,
                NumericalStabilityLevel::Quad,
                34,
                "<=1.0e-34",
            ),
            (
                Precision::Arb,
                NumericalStabilityLevel::ArbPrec,
                1000,
                "<=1.0e-1000",
            ),
        ] {
            let mut result = EvaluationResult::zero();
            result
                .evaluation_metadata
                .stability_results
                .push(StabilityResult {
                    representation: RepresentationMode::Cff,
                    precision,
                    estimated_relative_accuracy: Some(10.0_f64.powi(-digits).into()),
                    estimated_decimal_digits: Some(f64::from(digits).into()),
                    status: StabilityStatus::Stable(2),
                    total_time: Duration::ZERO,
                });
            let statistics = StatisticsCounter::from_evaluation_results(&[result]).unwrap();
            let rendered = statistics
                .numerical_stability_snapshot()
                .median(level)
                .unwrap()
                .formatted_relative_accuracy();
            assert_eq!(rendered, expected);
        }
    }

    #[test]
    fn batch_result_omits_numerical_stability_when_minimal() {
        let rendered = BatchSampleEvaluationResult {
            samples: Vec::new(),
            numerical_stability: None,
        }
        .to_string();

        assert!(!rendered.contains("Numerical stability"), "{rendered}");
    }

    #[test]
    fn zero_eval_statistics_snapshot_and_render_are_sanitized() {
        let stats = StatisticsCounter::new_empty();
        let snapshot = stats.snapshot();

        assert_eq!(snapshot.num_evals, 0);
        assert_eq!(snapshot.average_total_time_seconds, 0.0);
        assert_eq!(snapshot.average_parameterization_time_seconds, 0.0);
        assert_eq!(snapshot.average_integrand_time_seconds, 0.0);
        assert_eq!(snapshot.average_evaluator_time_seconds, 0.0);
        assert_eq!(snapshot.average_observable_time_seconds, 0.0);
        assert_eq!(snapshot.average_integrator_time_seconds, 0.0);
        assert_eq!(snapshot.f64_percentage, 0.0);
        assert_eq!(snapshot.f128_percentage, 0.0);
        assert_eq!(snapshot.arb_percentage, 0.0);
        assert_eq!(snapshot.nan_percentage, 0.0);
        assert_eq!(snapshot.nan_or_unstable_percentage, 0.0);
        assert_eq!(snapshot.selection_efficiency_percentage, None);

        let rendered = stats.render_status_table();
        assert!(rendered.contains("sel. % :     N/A"), "{rendered}");
        assert!(rendered.contains("f64 :     0.00%"), "{rendered}");
        assert!(rendered.contains("nans+unstable :     0.0%"), "{rendered}");
        assert!(rendered.contains("integrator :     0.00 µs"), "{rendered}");
    }
}
