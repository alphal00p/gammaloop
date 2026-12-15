//! Observable inputs retained at their evaluation precision.
//!
//! Quad and Arb evaluations report binary64 events, but their observables are
//! summed at evaluation precision and rounded once per bin and draw. Smooth
//! reference subtraction fills its observable from per-bin integrands instead
//! of events, so that no contribution is weighted twice.

use super::{
    EventProcessingRuntime, GenericEventGroup, GenericEventGroupList, HistogramBinPosition,
    ObservableAccumulationError, ObservableError, ObservableSample,
};
use crate::utils::{ArbPrec, F, FloatLike, f128};
use feynkit_observables::DirectHistogramFill;
use serde::Serialize;
use spenso::algebra::algebraic_traits::IsZero;
use spenso::algebra::complex::Complex;
use std::result::Result as StdResult;
use std::sync::Arc;

/// Per-bin integrand of the smooth-reference observable for one sample, before
/// the outer integrator weight. Bins follow the canonical order: in-range
/// indices, then underflow and overflow.
///
/// ```
/// use gammalooprs::observables::SmoothObservableBins;
/// use gammalooprs::utils::F;
/// use spenso::algebra::complex::Complex;
/// let bins = SmoothObservableBins::<f64> {
///     observable: "moments".to_owned(),
///     bins: vec![Complex::new(F(1.0), F(0.0)); 5],
/// };
/// assert_eq!(bins.in_range_bin_count(), 3);
/// ```
#[derive(Clone, Debug, Serialize)]
pub struct SmoothObservableBins<T: FloatLike> {
    pub observable: String,
    pub bins: Vec<Complex<F<T>>>,
}

impl<T: FloatLike> SmoothObservableBins<T> {
    /// Number of in-range bins, excluding underflow and overflow.
    pub fn in_range_bin_count(&self) -> usize {
        self.bins.len().saturating_sub(2)
    }

    /// Add the bins of another graph or channel of the same draw.
    pub(crate) fn merge_in_place(&mut self, other: Self) {
        debug_assert_eq!(self.observable, other.observable);
        debug_assert_eq!(self.bins.len(), other.bins.len());
        for (bin, other) in self.bins.iter_mut().zip(other.bins) {
            *bin += other;
        }
    }

    pub(crate) fn scale(&mut self, factor: &Complex<F<T>>) {
        for bin in &mut self.bins {
            *bin *= factor;
        }
    }

    pub(crate) fn to_f64(&self) -> SmoothObservableBins<f64> {
        SmoothObservableBins {
            observable: self.observable.clone(),
            bins: self
                .bins
                .iter()
                .map(|bin| Complex::new(bin.re.into_ff64(), bin.im.into_ff64()))
                .collect(),
        }
    }

    /// Histogram accumulation is sparse: exact-zero bins are omitted, while
    /// nonfinite bins are kept so that they are counted as invalid values.
    fn direct_fill(&self) -> DirectHistogramFill<F<T>> {
        let n_bins = self.in_range_bin_count();
        DirectHistogramFill {
            observable: self.observable.clone(),
            bins: self
                .bins
                .iter()
                .enumerate()
                .filter(|(_, bin)| !bin.re.is_zero() || !bin.im.is_zero())
                .map(|(index, bin)| {
                    let position = match index {
                        index if index < n_bins => HistogramBinPosition::InRange(index),
                        index if index == n_bins => HistogramBinPosition::Underflow,
                        _ => HistogramBinPosition::Overflow,
                    };
                    (position, bin.clone())
                })
                .collect(),
        }
    }

    /// Whether `reported` is the binary64 rounding of these bins.
    fn is_reported_by(&self, reported: &SmoothObservableBins<f64>) -> bool {
        self.observable == reported.observable
            && self.bins.len() == reported.bins.len()
            && self.bins.iter().zip(&reported.bins).all(|(bin, other)| {
                bin.re.into_f64().to_bits() == other.re.0.to_bits()
                    && bin.im.into_f64().to_bits() == other.im.0.to_bits()
            })
    }
}

/// Events and smooth bins of a Quad or Arb evaluation at their native precision.
#[derive(Debug)]
pub(crate) struct NativeObservableData<T: FloatLike> {
    event_groups: GenericEventGroupList<T>,
    smooth_bins: Option<SmoothObservableBins<T>>,
}

/// Shared native observable inputs, kept beside their binary64 report.
#[derive(Clone, Debug)]
pub(crate) enum NativeObservableInputs {
    Quad(Arc<NativeObservableData<f128>>),
    Arb(Arc<NativeObservableData<ArbPrec>>),
}

/// Native observable inputs of precisions above binary64.
pub(crate) trait RetainNativeObservables: FloatLike {
    fn retain(
        event_groups: GenericEventGroupList<Self>,
        smooth_bins: Option<SmoothObservableBins<Self>>,
    ) -> Option<NativeObservableInputs>;
}

impl RetainNativeObservables for f64 {
    fn retain(
        _: GenericEventGroupList<Self>,
        _: Option<SmoothObservableBins<Self>>,
    ) -> Option<NativeObservableInputs> {
        None
    }
}

impl RetainNativeObservables for f128 {
    fn retain(
        event_groups: GenericEventGroupList<Self>,
        smooth_bins: Option<SmoothObservableBins<Self>>,
    ) -> Option<NativeObservableInputs> {
        Some(NativeObservableInputs::Quad(Arc::new(
            NativeObservableData::new(event_groups, smooth_bins),
        )))
    }
}

impl RetainNativeObservables for ArbPrec {
    fn retain(
        event_groups: GenericEventGroupList<Self>,
        smooth_bins: Option<SmoothObservableBins<Self>>,
    ) -> Option<NativeObservableInputs> {
        Some(NativeObservableInputs::Arb(Arc::new(
            NativeObservableData::new(event_groups, smooth_bins),
        )))
    }
}

impl<T: FloatLike> NativeObservableData<T> {
    /// Additional weights are diagnostics; quantities never read them.
    fn new(
        mut event_groups: GenericEventGroupList<T>,
        smooth_bins: Option<SmoothObservableBins<T>>,
    ) -> Self {
        for event in event_groups.iter_mut().flat_map(|group| group.iter_mut()) {
            event.additional_weights = Default::default();
        }
        Self {
            event_groups,
            smooth_bins,
        }
    }

    /// Whether the binary64 report still rounds these events and smooth bins.
    fn is_reported_by(
        &self,
        reported: &[GenericEventGroup<f64>],
        reported_bins: Option<&SmoothObservableBins<f64>>,
    ) -> bool {
        let bins_match = match (&self.smooth_bins, reported_bins) {
            (Some(bins), Some(reported)) => bins.is_reported_by(reported),
            (None, None) => true,
            _ => false,
        };
        bins_match
            && self.event_groups.len() == reported.len()
            && self
                .event_groups
                .iter()
                .zip(reported)
                .all(|(group, other)| {
                    group.len() == other.len()
                        && group.iter().zip(other.iter()).all(|(event, other)| {
                            event.cut_info == other.cut_info
                                && event.weight.re.into_f64().to_bits()
                                    == other.weight.re.0.to_bits()
                                && event.weight.im.into_f64().to_bits()
                                    == other.weight.im.0.to_bits()
                        })
                })
    }

    fn prepare(
        &self,
        runtime: &mut EventProcessingRuntime,
        reported: &[GenericEventGroup<f64>],
        reported_bins: Option<&SmoothObservableBins<f64>>,
        coefficient: &F<f64>,
    ) -> StdResult<ObservableSample, ObservableAccumulationError> {
        if !self.is_reported_by(reported, reported_bins) {
            return Err(ObservableError::InvalidContribution(
                "reported events or smooth bins no longer match their native-precision evaluation"
                    .to_owned(),
            )
            .into());
        }
        // The outer sampler coefficient is a binary64 value: promote it exactly.
        runtime.prepare_sample_with_smooth_bins(
            &self.event_groups,
            self.smooth_bins.as_ref(),
            &F(T::from_f64_exact_binary(coefficient.0)),
        )
    }
}

impl NativeObservableInputs {
    /// Prepare one draw at native precision. The binary64 events and smooth bins
    /// must still be the rounded report of the native ones.
    pub(crate) fn prepare(
        &self,
        runtime: &mut EventProcessingRuntime,
        reported: &[GenericEventGroup<f64>],
        reported_bins: Option<&SmoothObservableBins<f64>>,
        coefficient: &F<f64>,
    ) -> StdResult<ObservableSample, ObservableAccumulationError> {
        match self {
            Self::Quad(data) => data.prepare(runtime, reported, reported_bins, coefficient),
            Self::Arb(data) => data.prepare(runtime, reported, reported_bins, coefficient),
        }
    }
}

impl EventProcessingRuntime {
    /// Prepare one draw whose smooth-reference observable takes its bins from
    /// `smooth_bins` instead of the events; other observables use the events.
    ///
    /// # Errors
    /// Rejects nonfinite coefficients, an unknown smooth observable and invalid
    /// observable contributions.
    pub(crate) fn prepare_sample_with_smooth_bins<Scalar: FloatLike>(
        &mut self,
        event_groups: &[GenericEventGroup<Scalar>],
        smooth_bins: Option<&SmoothObservableBins<Scalar>>,
        coefficient: &F<Scalar>,
    ) -> StdResult<ObservableSample, ObservableAccumulationError> {
        let direct_fills = smooth_bins
            .map(SmoothObservableBins::direct_fill)
            .into_iter()
            .collect::<Vec<_>>();
        self.prepare_sample_with_direct_fills(event_groups, &direct_fills, coefficient)
    }
}
