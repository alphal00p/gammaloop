//! Weight-independent event classification with definition-scoped clustering reuse.

use crate::definition::CompiledBundle;
use crate::events::PreparedEvent;
use crate::processing::HistogramObservable;
use crate::{Event, HistogramBinPosition, ObservableError, ObservableScalar, Result};
use numerica::domains::integer::Integer;
use numerica::domains::rational::Rational;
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

/// Nonnegative distances to every applicable sharp boundary of one classification.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct BoundaryMargin<Scalar> {
    distances: Vec<Scalar>,
}

impl<Scalar> Default for BoundaryMargin<Scalar> {
    fn default() -> Self {
        Self {
            distances: Vec::new(),
        }
    }
}

impl<Scalar: ObservableScalar> BoundaryMargin<Scalar> {
    /// The distance `|value - bound| / scale` at the precision of a finite `value`, from a
    /// finite `bound` and in units of a positive finite `scale`. A value on its bound has
    /// distance zero, and a distance beyond the range of `Scalar` is infinite.
    ///
    /// Binary64 settings can overflow the lifted difference, for example `1e308 - (-1e308)`
    /// to a selector bound or flow-bin edge, which double-double scalars return as NaN.
    /// The value is then halved, and the bound and scale exactly in rationals.
    pub(crate) fn distance(value: &Scalar, bound: &Rational, scale: &Rational) -> Scalar {
        let difference = value.clone() - value.from_rational(bound);
        if difference.is_finite() {
            return Self::normalized(difference, scale);
        }
        let two = Rational::from(2);
        let half_difference =
            value.clone() / &value.from_usize(2) - value.from_rational(&(bound / &two));
        Self::normalized(half_difference, &(scale / &two))
    }

    /// `|difference| / scale` for a finite `difference` and a positive `scale`.
    ///
    /// The lifted width of a narrow binary64 range can round to zero, as `2^-1075` does, or
    /// have a reciprocal beyond the binary64 range, which double-double division computes
    /// first. A scale beyond `2^±512` is therefore brought into range by a power of two,
    /// applied in steps of at most `2^512` that binary64 represents:
    ///
    /// - A scale within `2^±512` divides the difference directly.
    /// - A scale below `2^-512` is brought into `(1/4, 1)`, and the difference is multiplied
    ///   up by the same power of two before the division. Multiplying up is exact, and a
    ///   scaled difference that overflows has a larger quotient, which is infinite too.
    /// - A scale above `2^512` is brought into `(1, 4)` and divides the difference first, so
    ///   the quotient stays below the difference and cannot overflow. The quotient is then
    ///   multiplied down by the same power of two, ending with a step of `2^-512`. A distance
    ///   that does not round to zero is at least `2^-1075`, so it exceeds `2^-563` before
    ///   that last step: every earlier step is exact, and only the last one rounds into the
    ///   subnormal range. Multiplying the difference down before the division would round
    ///   twice in that range, taking `5 * 2^-54 / 2^1023` to zero instead of `2^-1074`.
    fn normalized(difference: Scalar, scale: &Rational) -> Scalar {
        const MAX_STEP: i64 = 512;
        if difference.is_zero() {
            return difference.zero();
        }
        let power_of_two = |exponent: i64| {
            let power = Rational::from(2).pow(exponent.unsigned_abs());
            if exponent < 0 { power.inv() } else { power }
        };
        let shifted = |value: Scalar, exponent: i64| {
            let factor = value.from_rational(&power_of_two(exponent));
            value * &factor
        };
        // The scale lies in (2^(exponent - 1), 2^(exponent + 1)).
        let bits = |integer: &Integer| integer.significant_bits() as i64;
        let exponent = bits(scale.numerator_ref()) - bits(scale.denominator_ref());
        let difference = difference.norm();
        let distance = if exponent > MAX_STEP {
            let down_shift = exponent - 1;
            let scaled_scale = difference.from_rational(&(scale * &power_of_two(-down_shift)));
            let mut quotient = difference / &scaled_scale;
            let mut remaining = down_shift;
            while remaining > MAX_STEP {
                let step = (remaining - MAX_STEP).min(MAX_STEP);
                quotient = shifted(quotient, -step);
                remaining -= step;
            }
            shifted(quotient, -remaining)
        } else if exponent < -MAX_STEP {
            let up_shift = -exponent - 1;
            let scaled_scale = difference.from_rational(&(scale * &power_of_two(up_shift)));
            let mut difference = difference;
            let mut remaining = up_shift;
            while remaining > 0 {
                let step = remaining.min(MAX_STEP);
                difference = shifted(difference, step);
                remaining -= step;
            }
            difference / &scaled_scale
        } else {
            let scale = difference.from_rational(scale);
            difference / &scale
        };
        if distance.is_finite() {
            distance
        } else {
            // Double-double arithmetic returns NaN on overflow, while every scalar type
            // returns negative infinity for the logarithm of zero.
            -distance.zero().log()
        }
    }

    pub(crate) fn include(&mut self, distances: impl IntoIterator<Item = Scalar>) {
        self.distances.extend(distances);
    }

    pub(crate) fn minimum(&self) -> Option<Scalar> {
        let mut smallest: Option<&Scalar> = None;
        for distance in &self.distances {
            if smallest.is_none_or(|current| distance < current) {
                smallest = Some(distance);
            }
        }
        smallest.cloned()
    }

    pub(crate) fn distances(&self) -> &[Scalar] {
        &self.distances
    }

    pub(crate) fn into_parts(self) -> (Option<Scalar>, Vec<Scalar>) {
        let minimum = self.minimum();
        (minimum, self.distances)
    }
}

/// A borrowed event prepared for classification against multiple named observables.
/// Global selectors are evaluated once; jet clustering is cached across selectors
/// and named observables. This context never modifies accumulated statistics.
/// Construct it with [`crate::EventProcessingRuntime::event_classifier`].
///
/// Classification uses histogram-local selections, entry selection, coordinate
/// transformations and canonical binning. Misbinning mitigation runs later on weighted,
/// complete event groups, and an edge ramp shares entries between bins only during weighted
/// accumulation.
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
        let observable = self.prepared_observable(name)?;
        let mut margin = self.ensure_global_selector_margin().clone();
        let entries = observable.classify_event_with_margin(
            &self.prepared,
            self.passes_global_selectors,
            &self.compiled.global_selector_names,
            &mut margin,
        );
        let (minimum, boundary_distances) = margin.into_parts();
        Ok(ObservableClassificationWithMargin {
            entries,
            margin: minimum,
            boundary_distances,
        })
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
