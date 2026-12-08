//! Quantity conventions retained from the original event analysis.

use crate::ObservableScalar;
use feynkit_kinematics::FourMomentum;

pub(crate) fn pseudorapidity<Scalar: ObservableScalar>(momentum: &FourMomentum<Scalar>) -> Scalar {
    momentum.pseudorapidity()
}

pub(crate) fn delta_r<Scalar: ObservableScalar>(
    left: &FourMomentum<Scalar>,
    right: &FourMomentum<Scalar>,
) -> Scalar {
    left.spatial.delta_r(&right.spatial)
}
