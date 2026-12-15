//! Precise active rotations of the cyclic group configured by `general.loop_rotation`.

use eyre::Result;
use symbolica::domains::float::Real;
use thiserror::Error;

use crate::momentum::ThreeMomentum;
use crate::settings::runtime::LoopRotation;
use crate::utils::{F, FloatLike};

/// Draws whose loop-rotation orbit cannot be formed.
#[derive(Debug, Error)]
pub(crate) enum LoopRotationError {
    #[error("loop rotations do not support HyperDual loop momenta")]
    HyperDual,
}

/// The `N` active rotations `R_k` by the angles `2 pi k / N`, `k = 0, ..., N - 1`, about one
/// fixed unit axis, evaluated at the precision of a representative value.
///
/// The axis is promoted exactly from its `f64` setting and normalized at the active precision.
/// Angles that are multiples of a quarter turn use exact cosines and sines, so `N = 2` and
/// `N = 4` images are exact; other angles up to a half turn use the active-precision `TAU`.
/// Every `R_(N - k)` reuses the cosine of `R_k` with the opposite sine, so its matrix is exactly
/// the transpose of that of `R_k` and inverts it up to the active precision.
#[derive(Debug, Clone)]
pub(crate) struct CyclicLoopRotations<T: FloatLike> {
    axis: ThreeMomentum<F<T>>,
    /// Cosine and sine of every image angle, starting with the identity.
    angles: Vec<(F<T>, F<T>)>,
}

impl<T: FloatLike> CyclicLoopRotations<T> {
    /// # Errors
    ///
    /// Returns the validation error of an invalid `setting`.
    pub(crate) fn new(setting: &LoopRotation, representative: &F<T>) -> Result<Self> {
        setting.validate()?;
        let axis = unit_axis(setting.axis);
        let (zero, one) = (representative.zero(), representative.one());
        let images = setting.images;
        let mut angles: Vec<(F<T>, F<T>)> = Vec::with_capacity(images);
        for image in 0..images {
            let angle = if (4 * image).is_multiple_of(images) {
                match 4 * image / images {
                    0 => (one.clone(), zero.clone()),
                    1 => (zero.clone(), one.clone()),
                    2 => (-one.clone(), zero.clone()),
                    3 => (zero.clone(), -one.clone()),
                    _ => unreachable!("image index is below the group order"),
                }
            } else if 2 * image > images {
                // `R_(N-k)` is the inverse of `R_k`, already evaluated.
                let (cosine, sine) = &angles[images - image];
                (cosine.clone(), -sine.clone())
            } else {
                let angle = representative.TAU() * representative.from_usize(image)
                    / representative.from_usize(images);
                (angle.cos(), angle.sin())
            };
            angles.push(angle);
        }
        Ok(Self { axis, angles })
    }

    /// Group order `N`.
    pub(crate) fn len(&self) -> usize {
        self.angles.len()
    }

    /// Apply the active rotation of `image` with the Rodrigues formula
    /// `v cos + (n x v) sin + n (n . v) (1 - cos)`; image zero is the identity.
    pub(crate) fn rotate(
        &self,
        image: usize,
        momentum: &ThreeMomentum<F<T>>,
    ) -> ThreeMomentum<F<T>> {
        if image == 0 {
            return momentum.clone();
        }
        let (cosine, sine) = &self.angles[image];
        let projection = &self.axis.px * &momentum.px
            + &self.axis.py * &momentum.py
            + &self.axis.pz * &momentum.pz;
        momentum * cosine
            + self.axis.cross_product(momentum) * sine
            + &self.axis * &(projection * (cosine.one() - cosine))
    }
}

/// Unit vector along a validated finite nonzero binary64 axis at the active precision.
///
/// The components are embedded exactly and divided by the largest absolute component before
/// the norm is formed, so huge and subnormal axes neither overflow nor lose their direction.
fn unit_axis<T: FloatLike>(axis: [f64; 3]) -> ThreeMomentum<F<T>> {
    let axis = ThreeMomentum::from(axis.map(|component| F(T::from_f64_exact_binary(component))));
    let scale = axis.px.norm().max(axis.py.norm()).max(axis.pz.norm());
    let rescaled = ThreeMomentum {
        px: &axis.px / &scale,
        py: &axis.py / &scale,
        pz: &axis.pz / &scale,
    };
    &rescaled * &rescaled.norm().inv()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::ArbPrec;

    fn rotations(axis: [f64; 3], images: usize) -> CyclicLoopRotations<ArbPrec> {
        let one = F::<ArbPrec>::from_f64(1.0);
        CyclicLoopRotations::new(&LoopRotation { axis, images }, &one).unwrap()
    }

    fn point() -> ThreeMomentum<F<ArbPrec>> {
        let one = F::<ArbPrec>::from_f64(1.0);
        ThreeMomentum::new(
            &one / one.from_i64(7),
            -&one / one.from_i64(5),
            one.from_i64(3) / one.from_i64(11),
        )
    }

    fn distance(left: &ThreeMomentum<F<ArbPrec>>, right: &ThreeMomentum<F<ArbPrec>>) -> F<ArbPrec> {
        (left.clone() - right.clone()).norm()
    }

    #[test]
    fn quarter_turn_images_are_exact() {
        let group = rotations([0.0, 0.0, 5.0], 4);
        assert_eq!(group.len(), 4);
        let one = F::<ArbPrec>::from_f64(1.0);
        let x = ThreeMomentum::new(one.clone(), one.zero(), one.from_i64(2));
        let expected = [
            [one.clone(), one.zero(), one.from_i64(2)],
            [one.zero(), one.clone(), one.from_i64(2)],
            [-one.clone(), one.zero(), one.from_i64(2)],
            [one.zero(), -one.clone(), one.from_i64(2)],
        ];
        for (image, [px, py, pz]) in expected.into_iter().enumerate() {
            assert_eq!(group.rotate(image, &x), ThreeMomentum::new(px, py, pz));
        }
    }

    #[test]
    fn images_are_proper_rotations_forming_the_cyclic_group() {
        let tolerance = F::<ArbPrec>::from_f64(2.0).powi(-900);
        let point = point();
        for (axis, images) in [
            ([1.0, 2.0, 2.0], 3),
            ([0.0, -3.0, 1.0e-200], 5),
            ([1.0e300, 0.0, 1.0e300], 6),
        ] {
            let group = rotations(axis, images);
            let axis_point = ThreeMomentum::from(
                axis.map(|component| F(ArbPrec::from_f64_exact_binary(component))),
            );
            for image in 0..images {
                let rotated = group.rotate(image, &point);
                // Orthogonal: the norm is preserved.
                assert!((rotated.norm() - point.norm()).norm() < tolerance);
                // The axis is fixed, so the rotation is proper about it.
                let fixed = group.rotate(image, &axis_point);
                assert!(distance(&fixed, &axis_point) < &tolerance * axis_point.norm());
                // Composition: R_1 applied `image` times equals R_image, and R_1^N = 1.
                let iterated = (0..image).fold(point.clone(), |value, _| group.rotate(1, &value));
                assert!(distance(&iterated, &rotated) < tolerance);
            }
            let full = (0..images).fold(point.clone(), |value, _| group.rotate(1, &value));
            assert!(distance(&full, &point) < tolerance);
            // Orientation: det R = +1 through the triple product of rotated basis vectors.
            let one = F::<ArbPrec>::from_f64(1.0);
            let basis = [
                ThreeMomentum::new(one.clone(), one.zero(), one.zero()),
                ThreeMomentum::new(one.zero(), one.clone(), one.zero()),
                ThreeMomentum::new(one.zero(), one.zero(), one.clone()),
            ]
            .map(|vector| group.rotate(1, &vector));
            let determinant = basis[0].cross_product(&basis[1]) * basis[2].clone();
            assert!((determinant - one).norm() < tolerance);
        }
    }

    #[test]
    fn invalid_settings_are_rejected() {
        let one = F::<ArbPrec>::from_f64(1.0);
        for setting in [
            LoopRotation {
                axis: [0.0; 3],
                images: 2,
            },
            LoopRotation {
                axis: [f64::NAN, 0.0, 1.0],
                images: 2,
            },
            LoopRotation {
                axis: [0.0, 0.0, 1.0],
                images: 0,
            },
            LoopRotation {
                axis: [0.0, 0.0, 1.0],
                images: 1,
            },
            LoopRotation {
                axis: [0.0, 0.0, 1.0],
                images: LoopRotation::MAX_IMAGES + 1,
            },
        ] {
            assert!(
                CyclicLoopRotations::new(&setting, &one).is_err(),
                "{setting:?}"
            );
        }
        let half_turns = rotations([0.0, 0.0, 1.0], 2);
        assert_eq!(half_turns.len(), 2);
        assert_eq!(half_turns.rotate(0, &point()), point());
    }
}
