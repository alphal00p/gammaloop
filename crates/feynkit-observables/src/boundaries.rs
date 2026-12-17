//! Sharp classification boundaries: their normalized distances and serial descriptions.

use crate::{FilterQuantity, ObservableScalar, ObservableValueTransform, PairQuantity};
use numerica::domains::rational::Rational;

/// The continuous quantity a sharp boundary cuts on, with the momenta it is computed from.
///
/// Outgoing momenta are named by their positions in [`crate::Event::outgoing`]. A particle has
/// one constituent; a jet has the momentum sum of all of its constituents.
/// See [`BoundaryDistanceDescriptor`] for an example.
#[derive(Debug, Clone, PartialEq)]
pub enum BoundaryQuantity {
    /// A quantity of the summed momentum of `constituents`.
    Object {
        quantity: FilterQuantity,
        constituents: Vec<usize>,
        /// The position in [`crate::Event::incoming`] of the beam that `CosTheta` is measured
        /// against, absent for every other quantity.
        beam: Option<usize>,
    },
    /// A quantity of two summed momenta.
    Pair {
        quantity: PairQuantity,
        left: Vec<usize>,
        right: Vec<usize>,
    },
}

/// How one boundary distance follows from the momenta of its event.
///
/// With `x` the `value_transform` of `quantity`, the distance is `sign * (x - bound) / scale`,
/// which is `|x - bound| / scale` at the classified event and smooth in the momenta wherever
/// `x != bound`. A caller can therefore evaluate it in another number type, such as truncated
/// Taylor series, without reclassifying the event.
///
/// ```
/// use feynkit_kinematics::FourMomentum;
/// use feynkit_observables::{BoundaryQuantity, Event, EventMetadata, EventProcessingRuntime,
///     EventProcessingSettings, FilterQuantity};
/// use spenso::algebra::complex::Complex;
/// let settings: EventProcessingSettings = serde_json::from_str(r#"{
///   "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
///   "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": 4.0, "n_bins": 2}}
/// }"#)?;
/// let runtime = EventProcessingRuntime::from_settings(&settings)?;
/// let event = Event::new(vec![], vec![FourMomentum::from_args(1.0, 0.5, 0.0, 0.0)],
///     vec![], vec![1], Complex::new(1.0, 0.0), EventMetadata::default())?;
/// let partition = runtime.event_classifier(&event).classify_partition_with_margin(&["x"])?;
/// // Px = 0.5 lies above the edge 0 and below the edge 2 of its bin of width 2.
/// assert_eq!(partition.boundary_distances, [0.25, 0.75]);
/// let [lower, upper] = partition.boundaries.as_slice() else { unreachable!() };
/// assert_eq!((lower.sign, upper.sign), (1, -1));
/// assert_eq!(lower.quantity, BoundaryQuantity::Object {
///     quantity: FilterQuantity::Px, constituents: vec![0], beam: None });
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct BoundaryDistanceDescriptor {
    pub quantity: BoundaryQuantity,
    /// Coordinate transformation applied to the quantity before comparing it with `bound`.
    pub value_transform: ObservableValueTransform,
    /// The exact bin edge or selector bound, in the transformed coordinate.
    pub bound: Rational,
    /// The exact positive normalization of the distance.
    pub scale: Rational,
    /// The side of the boundary the event lies on: `1` for `x >= bound` and `-1` below it.
    pub sign: i8,
}

/// Nonnegative distances to every applicable sharp boundary of one classification, with their
/// descriptions in the same order.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct BoundaryMargin<Scalar> {
    distances: Vec<Scalar>,
    descriptors: Vec<BoundaryDistanceDescriptor>,
    has_nonfinite_coordinate: bool,
}

impl<Scalar> Default for BoundaryMargin<Scalar> {
    fn default() -> Self {
        Self {
            distances: Vec::new(),
            descriptors: Vec::new(),
            has_nonfinite_coordinate: false,
        }
    }
}

impl<Scalar: ObservableScalar> BoundaryMargin<Scalar> {
    /// Record that a coordinate the classification depends on is not finite. It has no distance
    /// to any boundary.
    pub(crate) fn flag_nonfinite_coordinate(&mut self) {
        self.has_nonfinite_coordinate = true;
    }

    /// Record the distance of the finite coordinate `value`, already transformed by
    /// `value_transform`, to `bound` in units of `scale`.
    pub(crate) fn include(
        &mut self,
        value: &Scalar,
        quantity: &BoundaryQuantity,
        value_transform: ObservableValueTransform,
        bound: Rational,
        scale: Rational,
    ) {
        let mut offset = value.clone() - value.from_rational(&bound);
        let mut divisor = value.from_rational(&scale);
        if !divisor.is_finite() {
            // A wide finite range such as [-1e308, 1e308] can overflow the binary64 width
            // `max - min`; halve numerator and denominator in exact rationals.
            let two = Rational::from(2);
            offset = value.clone() / value.from_usize(2) - value.from_rational(&(&bound / &two));
            divisor = value.from_rational(&(&scale / &two));
        }
        self.descriptors.push(BoundaryDistanceDescriptor {
            quantity: quantity.clone(),
            value_transform,
            bound,
            scale,
            sign: if offset < value.zero() { -1 } else { 1 },
        });
        self.distances.push(offset.norm() / &divisor);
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

    pub(crate) fn has_nonfinite_coordinate(&self) -> bool {
        self.has_nonfinite_coordinate
    }

    pub(crate) fn into_parts(self) -> (Vec<Scalar>, Vec<BoundaryDistanceDescriptor>) {
        (self.distances, self.descriptors)
    }
}
