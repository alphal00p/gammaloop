//! Weight-independent event classification with definition-scoped clustering reuse.

use crate::definition::CompiledBundle;
use crate::events::PreparedEvent;
use crate::{Event, HistogramBinPosition, ObservableError, ObservableScalar, Result};
use spenso::algebra::complex::Complex;

/// A selected quantity entry's bin and its unprojected, precision-generic modifier.
/// The event weight and outer sampling coefficient are not included. Repeated bin
/// positions remain separate entries; see [`EventClassifier::classify`].
#[derive(Debug, Clone, PartialEq)]
pub struct ObservableBinEntry<Scalar: ObservableScalar> {
    pub position: HistogramBinPosition,
    pub weight_modifier: Complex<Scalar>,
}

/// Producer-computed weights of one histogram's bins within one draw, replacing
/// the event-driven fills of that histogram. Each weight is the complete complex
/// contribution before the outer sampling coefficient; the histogram's phase
/// selects its projected component. Weights at one position are summed at the
/// precision of `Scalar` and rounded to binary64 once, like event fills.
/// Fills bypass histogram selections and misbinning mitigation. Producers use
/// them for estimators that are not a sum over weighted events, for example
/// per-bin subtraction terms. See
/// [`crate::EventProcessingRuntime::prepare_sample_with_direct_fills`].
#[derive(Debug, Clone, PartialEq)]
pub struct DirectHistogramFill<Scalar: ObservableScalar> {
    pub observable: String,
    pub bins: Vec<(HistogramBinPosition, Complex<Scalar>)>,
}

/// A borrowed event prepared for classification against multiple named observables.
/// Global selectors are evaluated once; jet clustering is cached across selectors
/// and named observables. This context never modifies accumulated statistics.
/// Construct it with [`crate::EventProcessingRuntime::event_classifier`].
///
/// Classification uses histogram-local selections, entry selection, coordinate
/// transformations and canonical binning. Misbinning mitigation runs later on weighted, complete event groups.
#[derive(Debug)]
pub struct EventClassifier<'event, Scalar: ObservableScalar> {
    compiled: &'event CompiledBundle,
    prepared: PreparedEvent<'event, Scalar>,
    passes_global_selectors: bool,
}

impl<'event, Scalar: ObservableScalar> EventClassifier<'event, Scalar> {
    pub(crate) fn new(compiled: &'event CompiledBundle, event: &'event Event<Scalar>) -> Self {
        let mut prepared = PreparedEvent::new(event, compiled.clustering.len());
        let passes_global_selectors = compiled
            .selectors
            .iter()
            .all(|selector| selector.passes_event(&mut prepared, &compiled.clustering));
        Self {
            compiled,
            prepared,
            passes_global_selectors,
        }
    }

    /// Whether the event passed the runtime's global selectors.
    /// Histogram-specific selectors are applied separately by [`Self::classify`].
    pub fn passes_global_selectors(&self) -> bool {
        self.passes_global_selectors
    }

    /// Classify a named observable without inspecting or multiplying the event weight.
    /// Returns `None` for a globally or locally rejected event, and `Some(empty)`
    /// for a selected event without valid entries. Entries with a nonfinite
    /// transformed coordinate or weight modifier are omitted exactly as in weighted
    /// accumulation. Entries are stably sorted by canonical bin position: underflow,
    /// in-range indices, overflow. Repeats retain their quantity order and exact
    /// modifier values, including their signs; moments quantities return each
    /// object's polynomial values `p_i(x)` as the modifiers of bins `i`.
    ///
    /// ```
    /// use feynkit_kinematics::FourMomentum;
    /// use feynkit_observables::{Event, EventMetadata, EventProcessingRuntime,
    ///     EventProcessingSettings, HistogramBinPosition, ObservableError};
    /// use spenso::algebra::complex::Complex;
    /// let settings: EventProcessingSettings = serde_json::from_str(r#"{
    ///   "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
    ///   "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": 2.0, "n_bins": 2}}
    /// }"#)?;
    /// let runtime = EventProcessingRuntime::from_settings(&settings)?;
    /// let event = Event::new(vec![], vec![FourMomentum::from_args(1.0, 0.5, 0.0, 0.0)],
    ///     vec![], vec![1], Complex::new(0.0, 0.0), EventMetadata::default())?;
    /// let mut classifier = runtime.event_classifier(&event);
    /// assert!(classifier.passes_global_selectors());
    /// let entries = classifier.classify("x")?.unwrap();
    /// assert_eq!(entries[0].position, HistogramBinPosition::InRange(0));
    /// assert_eq!(entries[0].weight_modifier.re, 1.0);
    /// assert!(matches!(classifier.classify("missing"), Err(ObservableError::UnknownObservable(_))));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`ObservableError::UnknownObservable`] for an unconfigured name,
    /// even if global selectors rejected the event.
    pub fn classify(&mut self, name: &str) -> Result<Option<Vec<ObservableBinEntry<Scalar>>>> {
        let observable = self
            .compiled
            .histograms
            .get(name)
            .ok_or_else(|| ObservableError::UnknownObservable(name.to_owned()))?;
        if !self.passes_global_selectors {
            return Ok(None);
        }
        for handle in observable.required_clustering_handles() {
            self.compiled
                .clustering
                .prepare_event(&mut self.prepared, handle);
        }
        Ok(observable.classify_event(&self.prepared))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EventMetadata, EventProcessingRuntime, EventProcessingSettings};
    use feynkit_kinematics::FourMomentum;
    use serde_json::json;

    #[test]
    fn clustering_cache_is_shared_by_global_local_and_named_observables() {
        for active in [false, true] {
            let settings: EventProcessingSettings = serde_json::from_value(json!({
                "quantities": {"jets": {"type": "jet", "quantity": "PT", "dR": 0.4, "clustered_pdgs": [1]}},
                "selectors": {"keep": {"quantity": "jets", "selector": "value_range", "min": 1.0, "active": active}},
                "observables": {
                    "first": {"quantity": "jets", "selections": ["keep"], "x_min": 0.0, "x_max": 10.0, "n_bins": 10},
                    "second": {"quantity": "jets", "selections": ["keep"], "x_min": 0.0, "x_max": 10.0, "n_bins": 5}
                }
            })).unwrap();
            let worker = EventProcessingRuntime::from_settings(&settings).unwrap();
            let event = Event::new(
                vec![],
                vec![FourMomentum::from_args(3.0, 3.0, 0.0, 0.0)],
                vec![],
                vec![1],
                Complex::new(0.0, 0.0),
                EventMetadata::default(),
            )
            .unwrap();
            let mut classifier = worker.event_classifier(&event);
            assert_eq!(classifier.prepared.clustered_jets.len(), 1);
            assert_eq!(classifier.prepared.clustered_jets[0].is_some(), active);
            let before = classifier.prepared.clustered_jets[0]
                .as_ref()
                .map(|cache| cache.jets.as_ptr());
            assert_eq!(classifier.classify("first").unwrap().unwrap().len(), 1);
            let cached_jets = classifier.prepared.clustered_jets[0]
                .as_ref()
                .unwrap()
                .jets
                .as_ptr();
            if let Some(before) = before {
                assert_eq!(cached_jets, before);
            }
            assert_eq!(classifier.classify("second").unwrap().unwrap().len(), 1);
            assert_eq!(
                classifier.prepared.clustered_jets[0]
                    .as_ref()
                    .unwrap()
                    .jets
                    .as_ptr(),
                cached_jets
            );
        }
    }
}
