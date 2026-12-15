//! Sharp classification boundaries: their normalized distances and serial descriptions.

use crate::{FilterQuantity, ObservableScalar, ObservableValueTransform, PairQuantity};
use numerica::domains::integer::Integer;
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
        let (sign, distance) = Self::signed_distance(value, &bound, &scale);
        self.descriptors.push(BoundaryDistanceDescriptor {
            quantity: quantity.clone(),
            value_transform,
            bound,
            scale,
            sign,
        });
        self.distances.push(distance);
    }

    /// The side (`1` for `value >= bound`, `-1` below it) and distance `|value - bound| / scale`
    /// at the precision of a finite `value`, from a finite `bound` and in units of a positive
    /// finite `scale`. A value on its bound has distance zero, and a distance beyond the range of
    /// `Scalar` is infinite.
    ///
    /// Binary64 settings can overflow the lifted difference, for example `1e308 - (-1e308)`
    /// to a selector bound or flow-bin edge, which double-double scalars return as NaN.
    /// The value is then halved, and the bound and scale exactly in rationals.
    fn signed_distance(value: &Scalar, bound: &Rational, scale: &Rational) -> (i8, Scalar) {
        let difference = value.clone() - value.from_rational(bound);
        if difference.is_finite() {
            let sign = if difference < value.zero() { -1 } else { 1 };
            return (sign, Self::normalized(difference, scale));
        }
        let two = Rational::from(2);
        let half_difference =
            value.clone() / &value.from_usize(2) - value.from_rational(&(bound / &two));
        let sign = if half_difference < value.zero() {
            -1
        } else {
            1
        };
        (sign, Self::normalized(half_difference, &(scale / &two)))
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
