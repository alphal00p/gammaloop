//! Jets of the boundary distances of an LU cut event in the variables of a raised pole.
//!
//! `feynkit-observables` classifies events with plain numbers and describes every boundary
//! distance by a [`BoundaryDistanceDescriptor`]. The boundary guard of a raised pole also needs
//! the Taylor coefficients of these distances in the LU cut and threshold variables, which this
//! module gets by evaluating the descriptors on the hyper-dual momenta of the event.

use symbolica::domains::dual::HyperDual;
use symbolica::domains::float::{Real, SingleFloat};
use symbolica::domains::rational::Rational;

use crate::momentum::{FourMomentum, ThreeMomentum};
use crate::observables::{
    BoundaryDistanceDescriptor, BoundaryQuantity, FilterQuantity, ObservableValueTransform,
    PairQuantity,
};
use crate::utils::hyperdual_utils::{max_total_degree, new_constant};
use crate::utils::{F, FloatLike};

/// A hyper-dual momentum of an event.
pub(super) type MomentumJet<T> = FourMomentum<HyperDual<F<T>>>;

/// The momenta of one cut event as jets, in the order of the event.
pub(super) struct EventMomentumJets<T: FloatLike> {
    pub(super) incoming: Vec<MomentumJet<T>>,
    pub(super) outgoing: Vec<MomentumJet<T>>,
}

impl<T: FloatLike> EventMomentumJets<T> {
    /// The jet of the distance that `descriptor` describes, or `None` when a coefficient is not
    /// finite, as for a momentum on the beam axis in its pseudorapidity.
    pub(super) fn distance(
        &self,
        descriptor: &BoundaryDistanceDescriptor,
    ) -> Option<HyperDual<F<T>>> {
        let quantity = match &descriptor.quantity {
            BoundaryQuantity::Object {
                quantity,
                constituents,
                beam,
            } => {
                let momentum = self.object(constituents)?;
                let beam = beam.map(|beam| &self.incoming[beam].spatial);
                object_quantity(*quantity, &momentum, beam)?
            }
            BoundaryQuantity::Pair {
                quantity: PairQuantity::DeltaR,
                left,
                right,
            } => delta_r(&self.object(left)?.spatial, &self.object(right)?.spatial),
        };
        let value = match descriptor.value_transform {
            ObservableValueTransform::Identity => quantity,
            ObservableValueTransform::Log10 => {
                let ten = constant(&quantity, &quantity.values[0].from_i64(10).ln());
                quantity.log() / ten
            }
        };
        // Subtract before dividing by `scale` to preserve precision near the boundary; halve exact
        // rationals only when `scale` itself overflows the scalar type.
        let reference = &value.values[0];
        let scale = reference.from_rational(&descriptor.scale);
        let offset = if scale.is_finite() {
            let bound = reference.from_rational(&descriptor.bound);
            (value.clone() - constant(&value, &bound)) / constant(&value, &scale)
        } else {
            let half = constant(&value, &reference.from_usize(2));
            let half_scale = reference.from_rational(&(&descriptor.scale / &Rational::from(2)));
            let half_bound = reference.from_rational(&(&descriptor.bound / &Rational::from(2)));
            ((value.clone() / half) - constant(&value, &half_bound)) / constant(&value, &half_scale)
        };
        let distance = if descriptor.sign < 0 { -offset } else { offset };
        distance
            .values
            .iter()
            .all(|coefficient| coefficient.is_finite())
            .then_some(distance)
    }

    /// The summed momentum of the outgoing `constituents`, `None` without any.
    fn object(&self, constituents: &[usize]) -> Option<MomentumJet<T>> {
        constituents
            .iter()
            .map(|&constituent| self.outgoing[constituent].clone())
            .reduce(|sum, momentum| sum + momentum)
    }
}

fn constant<T: FloatLike>(shape: &HyperDual<F<T>>, value: &F<T>) -> HyperDual<F<T>> {
    new_constant(shape, value)
}

/// `quantity` of `momentum`, or `None` for an angle to a beam without a beam.
fn object_quantity<T: FloatLike>(
    quantity: FilterQuantity,
    momentum: &MomentumJet<T>,
    beam: Option<&ThreeMomentum<HyperDual<F<T>>>>,
) -> Option<HyperDual<F<T>>> {
    let spatial = &momentum.spatial;
    let energy = &momentum.temporal.value;
    Some(match quantity {
        FilterQuantity::Energy => energy.clone(),
        FilterQuantity::Px => spatial.px.clone(),
        FilterQuantity::Py => spatial.py.clone(),
        FilterQuantity::Pz => spatial.pz.clone(),
        FilterQuantity::PT => pt_squared(spatial).sqrt(),
        FilterQuantity::Mass => {
            let m2 = mass_squared(momentum);
            if m2.values[0] > m2.values[0].zero() {
                m2.sqrt()
            } else {
                constant(&m2, &m2.values[0].zero())
            }
        }
        FilterQuantity::CosThetaP => {
            let beam = beam?;
            beam.clone() * spatial / (beam.norm_squared() * spatial.norm_squared()).sqrt()
        }
        FilterQuantity::PseudoRapidity => pseudorapidity(spatial),
        FilterQuantity::Rapidity => {
            let mass_squared = mass_squared(momentum);
            // Rounding can make the square of a massless momentum negative, which the
            // event classification clamps to zero.
            let transverse = if mass_squared.values[0] > mass_squared.values[0].zero() {
                pt_squared(spatial) + mass_squared
            } else {
                pt_squared(spatial)
            };
            signed_log_ratio(energy, &spatial.pz, &transverse)
        }
    })
}

fn pt_squared<T: FloatLike>(momentum: &ThreeMomentum<HyperDual<F<T>>>) -> HyperDual<F<T>> {
    momentum.px.clone() * &momentum.px + momentum.py.clone() * &momentum.py
}

fn mass_squared<T: FloatLike>(momentum: &MomentumJet<T>) -> HyperDual<F<T>> {
    let energy = &momentum.temporal.value;
    energy.clone() * energy - momentum.spatial.norm_squared()
}

fn pseudorapidity<T: FloatLike>(momentum: &ThreeMomentum<HyperDual<F<T>>>) -> HyperDual<F<T>> {
    signed_log_ratio(
        &momentum.norm_squared().sqrt(),
        &momentum.pz,
        &pt_squared(momentum),
    )
}

/// `ln((x + p_z) / sqrt(transverse))` for `x^2 = p_z^2 + transverse`, which is the rapidity for
/// the energy and the pseudorapidity for the momentum `x`. The equal form
/// `-ln((x - p_z) / sqrt(transverse))` avoids the cancellation at negative `p_z`.
fn signed_log_ratio<T: FloatLike>(
    x: &HyperDual<F<T>>,
    pz: &HyperDual<F<T>>,
    transverse: &HyperDual<F<T>>,
) -> HyperDual<F<T>> {
    let transverse = transverse.sqrt();
    if pz.values[0] < pz.values[0].zero() {
        -((x.clone() - pz) / transverse).log()
    } else {
        ((x.clone() + pz) / transverse).log()
    }
}

/// `sqrt(d eta^2 + d phi^2)`, not finite at zero separation, where it is not differentiable.
fn delta_r<T: FloatLike>(
    left: &ThreeMomentum<HyperDual<F<T>>>,
    right: &ThreeMomentum<HyperDual<F<T>>>,
) -> HyperDual<F<T>> {
    let delta_eta = pseudorapidity(left) - pseudorapidity(right);
    let delta_phi = azimuthal_separation(left, right);
    (delta_eta.clone() * &delta_eta + delta_phi.clone() * &delta_phi).sqrt()
}

/// The azimuth of `right` relative to `left`, in `[-pi, pi]`.
///
/// `HyperDual` has no arctangent. The angle at the expansion point comes from the values, and the
/// remaining rotation, whose tangent `w` has no constant coefficient, from the arctangent series,
/// which terminates at the total degree of the jet.
fn azimuthal_separation<T: FloatLike>(
    left: &ThreeMomentum<HyperDual<F<T>>>,
    right: &ThreeMomentum<HyperDual<F<T>>>,
) -> HyperDual<F<T>> {
    let cosine = left.px.clone() * &right.px + left.py.clone() * &right.py;
    let sine = left.px.clone() * &right.py - left.py.clone() * &right.px;
    let (cosine_value, sine_value) = (&cosine.values[0], &sine.values[0]);
    let angle = sine_value.atan2(cosine_value);
    let (along, across) = (constant(&cosine, cosine_value), constant(&sine, sine_value));
    let mut tangent =
        (along.clone() * &sine - across.clone() * &cosine) / (along * &cosine + across * &sine);
    tangent.values[0] = angle.zero();
    let tangent_squared = tangent.clone() * &tangent;
    let mut separation = constant(&tangent, &angle);
    let mut power = tangent;
    for order in (1..=max_total_degree(&separation)).step_by(2) {
        let inverse = angle.one() / angle.from_usize(order);
        let coefficient = if order % 4 == 1 { inverse } else { -inverse };
        separation += power.clone() * constant(&power, &coefficient);
        power *= &tangent_squared;
    }
    separation
}

#[cfg(test)]
mod tests {
    use symbolica::domains::dual::{DualNumberStructure, HyperDual};
    use symbolica::domains::float::Real;
    use symbolica::domains::rational::Rational;

    use super::EventMomentumJets;
    use crate::momentum::FourMomentum;
    use crate::observables::{
        BoundaryDistanceDescriptor, BoundaryQuantity, EventProcessingRuntime, FilterQuantity,
        GenericEvent, ObservableValueTransform, PairQuantity,
    };
    use crate::settings::RuntimeSettings;
    use crate::utils::F;
    use crate::utils::hyperdual_utils::{mixed_derivative_shape, new_constant};

    type Jet = HyperDual<F<f64>>;

    /// Four massive momenta and two beams, as smooth functions of two variables.
    fn momenta(t: &Jet, r: &Jet) -> EventMomentumJets<f64> {
        let number = |value: f64| new_constant(t, &F(value));
        let momentum = |start: [f64; 3], along_t: [f64; 3], along_r: [f64; 3]| {
            let [px, py, pz] = [0, 1, 2].map(|axis| {
                number(start[axis])
                    + number(along_t[axis]) * t.clone()
                    + number(along_r[axis]) * r.clone() * r.clone()
                    + number(0.1) * t.clone() * r.clone()
            });
            let energy = (px.clone() * px.clone()
                + py.clone() * py.clone()
                + pz.clone() * pz.clone()
                + number(0.16))
            .sqrt();
            FourMomentum::from_args(energy, px, py, pz)
        };
        EventMomentumJets {
            incoming: vec![
                FourMomentum::from_args(number(5.0), number(0.6), number(0.0), number(-4.5)),
                FourMomentum::from_args(number(3.0), number(0.0), number(0.0), number(3.0)),
            ],
            outgoing: vec![
                momentum([0.7, -0.4, 1.1], [0.3, 0.2, -0.5], [0.1, -0.7, 0.2]),
                momentum([-0.9, 0.5, -0.8], [0.1, -0.6, 0.4], [0.5, 0.3, 0.1]),
                momentum([-0.6, -0.2, 0.4], [-0.2, 0.3, 0.6], [0.2, 0.4, -0.3]),
                momentum([0.5, 0.9, 0.2], [0.4, 0.1, 0.2], [-0.4, 0.2, 0.6]),
            ],
        }
    }

    fn descriptors() -> Vec<BoundaryDistanceDescriptor> {
        let object = |quantity, constituents: &[usize], beam| BoundaryQuantity::Object {
            quantity,
            constituents: constituents.to_vec(),
            beam,
        };
        let mut quantities = vec![
            object(FilterQuantity::CosThetaP, &[0], Some(0)),
            object(FilterQuantity::CosThetaP, &[1, 2], Some(1)),
            BoundaryQuantity::Pair {
                quantity: PairQuantity::DeltaR,
                left: vec![0],
                right: vec![1],
            },
            BoundaryQuantity::Pair {
                quantity: PairQuantity::DeltaR,
                left: vec![2, 3],
                right: vec![1],
            },
        ];
        for quantity in [
            FilterQuantity::Energy,
            FilterQuantity::PT,
            FilterQuantity::Px,
            FilterQuantity::Py,
            FilterQuantity::Pz,
            FilterQuantity::Mass,
            FilterQuantity::Rapidity,
            FilterQuantity::PseudoRapidity,
        ] {
            quantities.push(object(quantity, &[0], None));
            quantities.push(object(quantity, &[1, 2], None));
        }
        let mut descriptors = Vec::new();
        for quantity in quantities {
            for sign in [1, -1] {
                descriptors.push(BoundaryDistanceDescriptor {
                    quantity: quantity.clone(),
                    value_transform: ObservableValueTransform::Identity,
                    bound: Rational::from((1, 7)),
                    scale: Rational::from((3, 2)),
                    sign,
                });
            }
        }
        descriptors.push(BoundaryDistanceDescriptor {
            quantity: object(FilterQuantity::PT, &[0, 1, 2], None),
            value_transform: ObservableValueTransform::Log10,
            bound: Rational::from((-1, 3)),
            scale: Rational::from(2),
            sign: 1,
        });
        descriptors
    }

    #[test]
    fn observable_sector_boundary_jets_match_finite_differences() {
        let shape = Jet::new(mixed_derivative_shape(&[2, 2]));
        let jets = momenta(&shape.variable(0, F(0.0)), &shape.variable(1, F(0.2)));
        let at = |t: f64, r: f64, descriptor: &BoundaryDistanceDescriptor| {
            let constant = |value| new_constant(&shape, &F(value));
            momenta(&constant(t), &constant(0.2 + r))
                .distance(descriptor)
                .unwrap()
                .values[0]
                .0
        };
        let h = 1e-4;
        for descriptor in descriptors() {
            let jet = jets.distance(&descriptor).unwrap();
            let value = |t, r| at(t, r, &descriptor);
            let coefficient = |orders: &[usize]| {
                let index = jet
                    .get_shape()
                    .iter()
                    .position(|entry| entry == &orders)
                    .unwrap();
                jet.values[index].0
            };
            let center = value(0.0, 0.0);
            for (orders, expected) in [
                ([0, 0], center),
                ([1, 0], (value(h, 0.0) - value(-h, 0.0)) / (2.0 * h)),
                ([0, 1], (value(0.0, h) - value(0.0, -h)) / (2.0 * h)),
                (
                    [2, 0],
                    (value(h, 0.0) - 2.0 * center + value(-h, 0.0)) / (2.0 * h * h),
                ),
                (
                    [0, 2],
                    (value(0.0, h) - 2.0 * center + value(0.0, -h)) / (2.0 * h * h),
                ),
                (
                    [1, 1],
                    (value(h, h) - value(h, -h) - value(-h, h) + value(-h, -h)) / (4.0 * h * h),
                ),
            ] {
                let actual = coefficient(&orders);
                assert!(
                    (actual - expected).abs() < 1e-6 * (1.0 + expected.abs()),
                    "{descriptor:?} {orders:?}: {actual} is not {expected}"
                );
            }
        }
    }

    #[test]
    fn observable_sector_boundary_jets_reproduce_the_classified_distances() {
        let settings: RuntimeSettings = serde_json::from_value(serde_json::json!({
            "quantities": {
                "cos": {"type": "particle", "pdgs": [1], "quantity": "CosTheta", "beam_pdg": 11},
                "pt": {"type": "particle", "pdgs": [1, 2], "quantity": "PT"},
                "eta": {"type": "particle", "pdgs": [2], "quantity": "eta"},
                "y": {"type": "particle", "pdgs": [2], "quantity": "y"},
                "separation": {"type": "particle", "pdgs": [1, 2], "computation": "pair",
                    "pair_quantity": "DeltaR", "pairing": "all_pairs"}
            },
            "observables": {
                "cos": {"quantity": "cos", "x_min": -1.0, "x_max": 1.0, "n_bins": 4},
                "pt": {"quantity": "pt", "x_min": -3.0, "x_max": 1.0, "n_bins": 5,
                    "value_transform": "log10"},
                "eta": {"quantity": "eta", "x_min": -3.0, "x_max": 3.0, "n_bins": 7},
                "y": {"quantity": "y", "x_min": -3.0, "x_max": 3.0, "n_bins": 7},
                "separation": {"quantity": "separation", "x_min": 0.0, "x_max": 6.0, "n_bins": 5}
            }
        }))
        .unwrap();
        let runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
        let shape = Jet::new(mixed_derivative_shape(&[1]));
        let jets = momenta(
            &new_constant(&shape, &F(0.1)),
            &new_constant(&shape, &F(0.2)),
        );
        let mut event = GenericEvent::<f64>::default();
        let values = |momenta: &[FourMomentum<Jet>]| {
            momenta
                .iter()
                .map(|momentum| momentum.map_ref(&|component: &Jet| component.values[0]))
                .collect::<Vec<_>>()
        };
        event
            .kinematic_configuration
            .0
            .extend(values(&jets.incoming));
        event
            .kinematic_configuration
            .1
            .extend(values(&jets.outgoing));
        event.cut_info.particle_pdgs.0.extend([-11, 11]);
        event.cut_info.particle_pdgs.1.extend([1, 2, 1, 3]);
        let observable_event = event.to_observable_event().unwrap();
        let partition = runtime
            .event_classifier(&observable_event)
            .classify_partition_with_margin(&["cos", "pt", "eta", "y", "separation"])
            .unwrap();
        assert!(partition.boundaries.len() > 10);
        for (distance, descriptor) in partition
            .boundary_distances
            .iter()
            .zip(&partition.boundaries)
        {
            let jet = jets.distance(descriptor).unwrap();
            assert!(
                (jet.values[0].0 - distance.0).abs() < 1e-13,
                "{descriptor:?}: {jet:?} is not {distance:?}"
            );
        }
    }
}
