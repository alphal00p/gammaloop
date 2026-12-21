//! Quantity conventions retained from the original event analysis.

use crate::ObservableScalar;
use feynkit_kinematics::{FourMomentum, ThreeMomentum};

pub(crate) fn pseudorapidity<Scalar: ObservableScalar>(momentum: &FourMomentum<Scalar>) -> Scalar {
    momentum.pseudorapidity()
}

pub(crate) fn delta_r<Scalar: ObservableScalar>(
    left: &FourMomentum<Scalar>,
    right: &FourMomentum<Scalar>,
) -> Scalar {
    left.spatial.delta_r(&right.spatial)
}

/// Cosine of the angle between two spatial momenta, within `[-1, 1]` for finite
/// nonzero momenta. Each momentum is scaled by its largest component first, so
/// extreme finite scales neither overflow nor underflow, and rounding is clamped
/// so the physical endpoints stay reachable and never exceed them. A zero momentum
/// yields `NaN`, counted as a non-finite value by histogram filling.
pub(crate) fn cos_theta<Scalar: ObservableScalar>(
    beam: &ThreeMomentum<Scalar>,
    momentum: &ThreeMomentum<Scalar>,
) -> Scalar {
    let scaled = |momentum: &ThreeMomentum<Scalar>| {
        let scale =
            momentum
                .components()
                .into_iter()
                .fold(momentum.px.zero(), |maximum, component| {
                    let absolute = component.norm();
                    if absolute > maximum {
                        absolute
                    } else {
                        maximum
                    }
                });
        momentum.map_ref(|component| component.clone() / scale.clone())
    };
    let beam = scaled(beam);
    let momentum = scaled(momentum);
    let cosine = beam.dot(&momentum) / (beam.norm() * momentum.norm());
    if !cosine.is_finite() {
        return cosine;
    }
    let one = cosine.one();
    if cosine > one {
        one
    } else if cosine < -one.clone() {
        -one
    } else {
        cosine
    }
}
