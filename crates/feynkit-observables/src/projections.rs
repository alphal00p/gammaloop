//! Quantity conventions retained from the original event analysis.

use crate::ObservableScalar;
use feynkit_kinematics::FourMomentum;

fn epsilon<Scalar: ObservableScalar>(reference: &Scalar) -> Scalar {
    reference
        .from_usize(2)
        .pow(u64::from(reference.get_precision().saturating_sub(1)))
        .inv()
}

fn angular_sentinel<Scalar: ObservableScalar>(reference: &Scalar) -> Scalar {
    let two = reference.from_usize(2);
    two.pow(1023) * (two.clone() - two.pow(52).inv())
}

pub(crate) fn pseudorapidity<Scalar: ObservableScalar>(momentum: &FourMomentum<Scalar>) -> Scalar {
    let transverse = momentum.pt();
    if transverse < epsilon(&transverse)
        && momentum.spatial.pz.norm() < epsilon(&momentum.spatial.pz)
    {
        return if momentum.spatial.pz > momentum.spatial.pz.zero() {
            angular_sentinel(&transverse)
        } else {
            -angular_sentinel(&transverse)
        };
    }
    -(transverse.atan2(&momentum.spatial.pz) / transverse.from_usize(2))
        .tan()
        .log()
}

pub(crate) fn delta_r<Scalar: ObservableScalar>(
    left: &FourMomentum<Scalar>,
    right: &FourMomentum<Scalar>,
) -> Scalar {
    let left_pt = left.pt();
    let right_pt = right.pt();
    let delta_phi = if left_pt.is_zero() || right_pt.is_zero() {
        angular_sentinel(&left_pt)
    } else {
        let cosine = (left.spatial.px.clone() * &right.spatial.px
            + left.spatial.py.clone() * &right.spatial.py)
            / (left_pt * right_pt);
        if cosine.norm() > cosine.one() + epsilon(&cosine) {
            panic!("Cosine larger than 1. in phase-space cuts.");
        }
        if cosine.norm() > cosine.one() {
            (cosine.clone() / cosine.norm()).acos()
        } else {
            cosine.acos()
        }
    };
    let delta_eta = pseudorapidity(left) - pseudorapidity(right);
    (delta_eta.clone() * delta_eta + delta_phi.clone() * delta_phi).sqrt()
}
