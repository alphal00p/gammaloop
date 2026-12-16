//! Native events of evaluations reported in `f64` but accepted at a higher precision.
//!
//! Residues and counterterms of one evaluation can cancel far beyond `f64` precision inside one
//! histogram bin. Their `f64` reports keep only rounding errors of such a net, so evaluations
//! accepted in quadruple or arbitrary precision keep their native events beside the report.
//! Observables then sum these events per bin at their own precision and round once.

use super::{
    EventGroupList, EventProcessingRuntime, GenericAdditionalWeightInfo, GenericEventGroupList,
    ObservableAccumulationError, ObservableError, ObservableSample,
};
use crate::utils::{ArbPrec, F, FloatLike, f128};
use std::result::Result as StdResult;
use std::sync::Arc;

/// The events of an evaluation accepted above `f64` precision, kept beside their `f64` report.
///
/// This value belongs to one process: results are serialized without it, and clones share the
/// events. Additional weights, which no observable reads, are dropped.
#[derive(Clone, Debug)]
pub(crate) struct NativeEventGroups(Arc<AcceptedEventGroups>);

#[derive(Debug)]
enum AcceptedEventGroups {
    Quad(GenericEventGroupList<f128>),
    Arb(GenericEventGroupList<ArbPrec>),
}

impl NativeEventGroups {
    pub(crate) fn quad(event_groups: GenericEventGroupList<f128>) -> Self {
        Self(Arc::new(AcceptedEventGroups::Quad(
            Self::without_additional_weights(event_groups),
        )))
    }

    pub(crate) fn arb(event_groups: GenericEventGroupList<ArbPrec>) -> Self {
        Self(Arc::new(AcceptedEventGroups::Arb(
            Self::without_additional_weights(event_groups),
        )))
    }

    fn without_additional_weights<T: FloatLike>(
        mut event_groups: GenericEventGroupList<T>,
    ) -> GenericEventGroupList<T> {
        for event in event_groups.iter_mut().flat_map(|group| group.iter_mut()) {
            event.additional_weights = GenericAdditionalWeightInfo::default();
        }
        event_groups
    }

    fn are_reported_by(&self, reported: &EventGroupList) -> bool {
        match &*self.0 {
            AcceptedEventGroups::Quad(event_groups) => event_groups.are_reported_by(reported),
            AcceptedEventGroups::Arb(event_groups) => event_groups.are_reported_by(reported),
        }
    }
}

impl EventProcessingRuntime {
    /// Prepare the events of one evaluation as one statistical sample. Retained `native` events
    /// are summed at their own precision with the exact binary64 value of `coefficient`;
    /// otherwise the `reported` events are the accepted ones.
    ///
    /// # Errors
    /// Rejects nonfinite coefficients, `reported` events that no longer round the `native` ones,
    /// and invalid observable contributions.
    pub(crate) fn prepare_evaluation(
        &mut self,
        reported: &EventGroupList,
        native: Option<&NativeEventGroups>,
        coefficient: &F<f64>,
    ) -> StdResult<ObservableSample, ObservableAccumulationError> {
        let Some(native) = native else {
            return self.prepare_sample(reported, coefficient);
        };
        if !coefficient.0.is_finite() {
            return Err(ObservableAccumulationError::NonFiniteCoefficient);
        }
        if !native.are_reported_by(reported) {
            return Err(ObservableError::InvalidContribution(
                "the events of this evaluation were modified after they were reported".into(),
            )
            .into());
        }
        match &*native.0 {
            AcceptedEventGroups::Quad(event_groups) => {
                self.prepare_sample(event_groups, &F(f128::from_f64_exact_binary(coefficient.0)))
            }
            AcceptedEventGroups::Arb(event_groups) => self.prepare_sample(
                event_groups,
                &F(ArbPrec::from_f64_exact_binary(coefficient.0)),
            ),
        }
    }
}
