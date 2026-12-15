//! Weight-independent event classification with definition-scoped clustering reuse.

use crate::boundaries::{BoundaryDistanceDescriptor, BoundaryMargin};
use crate::definition::CompiledBundle;
use crate::events::PreparedEvent;
use crate::processing::HistogramObservable;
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

/// A named observable's classification of one event, with the event's normalized distances to
/// every sharp boundary of that classification.
/// See [`EventClassifier::classify_with_margin`] for the boundaries and their normalization.
#[derive(Debug, Clone, PartialEq)]
pub struct ObservableClassificationWithMargin<Scalar: ObservableScalar> {
    /// The result of [`EventClassifier::classify`]: `None` for a rejected event.
    pub entries: Option<Vec<ObservableBinEntry<Scalar>>>,
    /// The smallest dimensionless distance to a sharp boundary, or `None` if no sharp boundary
    /// applies to the event.
    pub margin: Option<Scalar>,
    /// Every individual dimensionless distance to an applicable sharp boundary (global selectors,
    /// non-duplicate local selectors, and each sharp edge of every classified continuous bin),
    /// retained without `min` reduction so smooth product kernels remain kink-free.
    pub boundary_distances: Vec<Scalar>,
}

/// The common classification of one event by the global selectors and several named observables.
/// See [`EventClassifier::classify_partition_with_margin`].
#[derive(Debug, Clone, PartialEq)]
pub struct PartitionClassification<Scalar: ObservableScalar> {
    /// Whether the event passed the global selectors.
    pub passes_global_selectors: bool,
    /// For every requested observable, in the requested order, the result of
    /// [`EventClassifier::classify`]: `None` where a global or local selector rejects the event.
    pub entries: Vec<Option<Vec<ObservableBinEntry<Scalar>>>>,
    /// Every individual dimensionless distance to an applicable sharp boundary, each boundary of
    /// a selector once however many observables apply it.
    pub boundary_distances: Vec<Scalar>,
    /// What every distance of `boundary_distances` is measured from, in the same order.
    pub boundaries: Vec<BoundaryDistanceDescriptor>,
    /// Whether a selector or observable coordinate of the event is not finite. Such an entry has
    /// no bin and no distances, so the other fields describe an event without it; a caller that
    /// relies on the classification must reject the event.
    pub has_nonfinite_coordinate: bool,
}

/// The entries of several observables, in the requested order, and their common boundaries.
type ClassifiedObservables<Scalar> = (
    Vec<Option<Vec<ObservableBinEntry<Scalar>>>>,
    BoundaryMargin<Scalar>,
);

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
    /// The margin of every global selector, computed on first request.
    global_selector_margin: Option<BoundaryMargin<Scalar>>,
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
            global_selector_margin: None,
        }
    }

    /// Whether the event passed the runtime's global selectors.
    /// Histogram-specific selectors are applied separately by [`Self::classify`].
    pub fn passes_global_selectors(&self) -> bool {
        self.passes_global_selectors
    }

    /// Look up a named observable and prepare the clustering its quantity and selectors use.
    fn prepared_observable(&mut self, name: &str) -> Result<&'event HistogramObservable> {
        let compiled = self.compiled;
        let observable = compiled
            .histograms
            .get(name)
            .ok_or_else(|| ObservableError::UnknownObservable(name.to_owned()))?;
        for handle in observable.required_clustering_handles() {
            compiled
                .clustering
                .prepare_event(&mut self.prepared, handle);
        }
        Ok(observable)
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
        let observable = self.prepared_observable(name)?;
        if !self.passes_global_selectors {
            return Ok(None);
        }
        Ok(observable.classify_event(&self.prepared))
    }

    /// The smallest normalized distance of the event to a sharp bound of a global value-range
    /// selector, whether or not the selector passes; `None` without such a bound.
    /// See [`Self::classify_with_margin`] for the normalization.
    ///
    /// ```
    /// use feynkit_kinematics::FourMomentum;
    /// use feynkit_observables::{Event, EventMetadata, EventProcessingRuntime,
    ///     EventProcessingSettings};
    /// use spenso::algebra::complex::Complex;
    /// let settings: EventProcessingSettings = serde_json::from_str(r#"{
    ///   "quantities": {"pt": {"type": "particle", "pdgs": [1], "quantity": "PT"}},
    ///   "selectors": {"hard": {"quantity": "pt", "selector": "value_range", "min": 10.0}}
    /// }"#)?;
    /// let runtime = EventProcessingRuntime::from_settings(&settings)?;
    /// let event = Event::new(vec![], vec![FourMomentum::from_args(13.0, 12.0, 0.0, 5.0)],
    ///     vec![], vec![1], Complex::new(1.0, 0.0), EventMetadata::default())?;
    /// // One-sided cuts are normalized by the magnitude of their bound: (12 - 10) / 10.
    /// assert_eq!(runtime.event_classifier(&event).selector_boundary_margin(), Some(0.2));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[must_use]
    pub fn selector_boundary_margin(&mut self) -> Option<Scalar> {
        self.ensure_global_selector_margin().minimum()
    }

    /// Every normalized distance of the event to a sharp bound of a global value-range selector,
    /// retained individually without `min` reduction. See [`Self::selector_boundary_margin`].
    #[must_use]
    pub fn selector_boundary_distances(&mut self) -> &[Scalar] {
        self.ensure_global_selector_margin().distances()
    }

    fn ensure_global_selector_margin(&mut self) -> &BoundaryMargin<Scalar> {
        if self.global_selector_margin.is_none() {
            let compiled = self.compiled;
            let mut margin = BoundaryMargin::default();
            for selector in &compiled.selectors {
                if let Some(handle) = selector.required_clustering_handle() {
                    compiled
                        .clustering
                        .prepare_event(&mut self.prepared, handle);
                }
                selector.passes_with_margin(&self.prepared, &mut margin);
            }
            self.global_selector_margin = Some(margin);
        }
        self.global_selector_margin
            .as_ref()
            .expect("global selector margin was just initialized")
    }

    /// Classify a named observable as [`Self::classify`] does, together with the event's
    /// normalized distance to the nearest sharp boundary of that classification.
    ///
    /// The margin is the smallest of these dimensionless distances:
    /// - for every bound of a global or histogram-local value-range selector, whether or
    ///   not the event passes: `|x - bound| / scale`. The scale is the selector's width
    ///   `max - min` when it has both bounds, else the attainable extent beyond its single
    ///   bound (`1 - min` for `CosTheta >= min`), else the magnitude of that bound, else one;
    /// - for every classified continuous entry of a selected event, `|x - edge| / width` for
    ///   each edge of its bin, with the uniform bin width of the histogram. Flow bins have a
    ///   single edge, `x_min` or `x_max`, so this is `(x_min - x) / width` below the range.
    ///
    /// Distances use the transformed coordinate in the precision of the event, while bins
    /// are assigned from its binary64 rounding. Within that rounding of an edge, the
    /// classified side may therefore differ from the sign of `x - edge`; the margin is
    /// nearly zero there either way.
    ///
    /// Only sharp boundaries count: the quantity must attain values on both sides of them,
    /// where the side that includes the boundary value attains it. `CosTheta` lies in
    /// `[-1, 1]`, so a lower edge or a minimum at `-1` is not sharp, whereas a maximum at
    /// `-1` (`x <= -1`) isolates the exact backward direction. Likewise an upper edge at `1`
    /// that the last bin includes, or a maximum at `1`, is not sharp, whereas an open upper
    /// edge or a minimum at `1` (`x >= 1`) isolates the exact forward direction. Transverse
    /// momentum, mass and `DeltaR` are never negative, so a lower edge or a minimum at zero
    /// is not sharp, whereas a maximum at zero isolates zero. Discrete coordinates, including
    /// the bins of moments quantities, and count or discrete-range selectors have no
    /// continuous boundary, and a selector over several entries contributes every entry's
    /// distance, which bounds the distance at which its decision can change.
    ///
    /// ```
    /// use feynkit_kinematics::FourMomentum;
    /// use feynkit_observables::{Event, EventMetadata, EventProcessingRuntime,
    ///     EventProcessingSettings, HistogramBinPosition};
    /// use spenso::algebra::complex::Complex;
    /// let settings: EventProcessingSettings = serde_json::from_str(r#"{
    ///   "quantities": {"cos": {"type": "particle", "pdgs": [6], "quantity": "CosTheta",
    ///     "beam_pdg": 11}},
    ///   "observables": {"hemispheres": {"quantity": "cos", "x_min": -1.0, "x_max": 1.0,
    ///     "n_bins": 2, "include_upper_edge": true}}
    /// }"#)?;
    /// let runtime = EventProcessingRuntime::from_settings(&settings)?;
    /// let top = |pz: f64| Event::new(
    ///     vec![FourMomentum::from_args(1.0, 0.0, 0.0, 1.0)],
    ///     vec![FourMomentum::from_args(2.0, (1.0 - pz * pz).sqrt(), 0.0, pz)],
    ///     vec![11], vec![6], Complex::new(1.0, 0.0), EventMetadata::default());
    /// let near_edge = top(0.25)?;
    /// let classified = runtime.event_classifier(&near_edge).classify_with_margin("hemispheres")?;
    /// assert_eq!(classified.entries.unwrap()[0].position, HistogramBinPosition::InRange(1));
    /// assert!((classified.margin.unwrap() - 0.25).abs() < 1e-15);
    /// // The forward direction is far from the only sharp edge, cos θ = 0.
    /// let forward = top(1.0)?;
    /// let classified = runtime.event_classifier(&forward).classify_with_margin("hemispheres")?;
    /// assert_eq!(classified.margin, Some(1.0));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`ObservableError::UnknownObservable`] for an unconfigured name,
    /// even if global selectors rejected the event.
    pub fn classify_with_margin(
        &mut self,
        name: &str,
    ) -> Result<ObservableClassificationWithMargin<Scalar>> {
        let (mut entries, margin) = self.classify_with_boundaries(&[name])?;
        Ok(ObservableClassificationWithMargin {
            entries: entries.pop().expect("one entry list per requested name"),
            margin: margin.minimum(),
            boundary_distances: margin.into_parts().0,
        })
    }

    /// Classify several named observables as one partition of events, as
    /// [`Self::classify_with_margin`] does each of them.
    ///
    /// Every sharp boundary contributes one distance: the bounds of the global selectors first,
    /// then for each observable those of its local selectors that no earlier observable applied
    /// and the edges of its bins. Products over the distances therefore count a shared selector
    /// once. Each distance carries a [`BoundaryDistanceDescriptor`].
    ///
    /// Unlike [`Self::classify`], which omits entries with nonfinite coordinates, the result
    /// flags them, because an event with an undefined coordinate belongs to no cell of the
    /// partition.
    ///
    /// ```
    /// use feynkit_kinematics::FourMomentum;
    /// use feynkit_observables::{Event, EventMetadata, EventProcessingRuntime,
    ///     EventProcessingSettings};
    /// use spenso::algebra::complex::Complex;
    /// let settings: EventProcessingSettings = serde_json::from_str(r#"{
    ///   "quantities": {
    ///     "pt": {"type": "particle", "pdgs": [1], "quantity": "PT"},
    ///     "count": {"type": "integral"}
    ///   },
    ///   "selectors": {"hard": {"quantity": "pt", "selector": "value_range", "min": 10.0,
    ///     "active": false}},
    ///   "observables": {
    ///     "first": {"quantity": "count", "selections": ["hard"], "domain": {"type": "single_bin"}},
    ///     "second": {"quantity": "count", "selections": ["hard"], "domain": {"type": "single_bin"}}
    ///   }
    /// }"#)?;
    /// let runtime = EventProcessingRuntime::from_settings(&settings)?;
    /// let event = Event::new(vec![], vec![FourMomentum::from_args(13.0, 12.0, 0.0, 5.0)],
    ///     vec![], vec![1], Complex::new(1.0, 0.0), EventMetadata::default())?;
    /// let partition = runtime.event_classifier(&event)
    ///     .classify_partition_with_margin(&["first", "second"])?;
    /// assert_eq!(partition.entries.len(), 2);
    /// // The shared selector pT >= 10 is one boundary.
    /// assert_eq!(partition.boundary_distances, [0.2]);
    /// assert!(!partition.has_nonfinite_coordinate);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`ObservableError::UnknownObservable`] for an unconfigured name,
    /// even if global selectors rejected the event.
    pub fn classify_partition_with_margin(
        &mut self,
        names: &[impl AsRef<str>],
    ) -> Result<PartitionClassification<Scalar>> {
        let (entries, margin) = self.classify_with_boundaries(names)?;
        let has_nonfinite_coordinate = margin.has_nonfinite_coordinate();
        let (boundary_distances, boundaries) = margin.into_parts();
        Ok(PartitionClassification {
            passes_global_selectors: self.passes_global_selectors,
            entries,
            boundary_distances,
            boundaries,
            has_nonfinite_coordinate,
        })
    }

    /// The entries of every named observable and the boundaries of their common classification.
    fn classify_with_boundaries(
        &mut self,
        names: &[impl AsRef<str>],
    ) -> Result<ClassifiedObservables<Scalar>> {
        let mut margin = self.ensure_global_selector_margin().clone();
        let mut recorded_selectors: Vec<&str> = self
            .compiled
            .global_selector_names
            .iter()
            .map(String::as_str)
            .collect();
        let mut entries: Vec<Option<Vec<ObservableBinEntry<Scalar>>>> =
            Vec::with_capacity(names.len());
        for (index, name) in names.iter().enumerate() {
            let name = name.as_ref();
            // A repeated observable has the boundaries already recorded.
            if let Some(earlier) = names[..index]
                .iter()
                .position(|other| other.as_ref() == name)
            {
                entries.push(entries[earlier].clone());
                continue;
            }
            let observable = self.prepared_observable(name)?;
            entries.push(observable.classify_event_with_margin(
                &self.prepared,
                self.passes_global_selectors,
                &mut recorded_selectors,
                &mut margin,
            ));
        }
        Ok((entries, margin))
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
