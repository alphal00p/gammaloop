//! Precise active rotations of the finite set configured by `general.loop_rotation`.

use std::array;
use std::cell::RefCell;
use std::rc::Rc;

use eyre::Result;
use symbolica::domains::float::Real;
use thiserror::Error;

use crate::momentum::ThreeMomentum;
use crate::settings::runtime::{LoopRotation, LoopRotationAxis};
use crate::utils::{F, FloatLike};

/// Draws whose loop-rotation orbit cannot be formed.
#[derive(Debug, Error)]
pub(crate) enum LoopRotationError {
    #[error("loop rotations do not support HyperDual loop momenta")]
    HyperDual,
}

/// A 3x3 matrix stored by rows.
pub(crate) type Matrix3<T> = [[F<T>; 3]; 3];

/// Entrywise tolerance below which two binary64 orbit matrices are the same rotation when
/// `deduplicate` is enabled. The decision is made once in binary64 for every precision.
const DEDUPLICATION_TOLERANCE: f64 = 1e-12;

/// Number of settings whose surviving images are memoized before the memo is reset.
const SURVIVOR_MEMO_CAPACITY: usize = 16;

/// The images `M = R_1^(k_1) R_2^(k_2) ... R_m^(k_m)` of `general.loop_rotation`, where `R_i`
/// is the turn by `2 pi / N_i` about the `i`-th axis, precomputed as 3x3 matrices at the
/// precision of a representative value.
///
/// The images are enumerated in the mixed-radix order of `(k_1, ..., k_m)` with the last index
/// fastest, so image zero is the identity, exactly. With `deduplicate`, the surviving tuples are
/// chosen once from binary64 matrices (see [`surviving_images`]) and only those are formed at
/// the active precision, so the image count and order never depend on the precision.
///
/// Every axis is promoted exactly from its `f64` setting and normalized at the active precision.
/// Angles that are multiples of a quarter turn use exact cosines and sines, so quarter and half
/// turns about coordinate axes have exact `0, +-1` entries. Third turns about the diagonals
/// `(+-a, +-a, +-a)` are the exact signed cyclic permutations. Every `R^(N - k)` is the exact
/// transpose of `R^k`; other angles up to a half turn use the active-precision `TAU`.
#[derive(Debug, Clone)]
pub(crate) struct LoopRotationOrbit<T: FloatLike> {
    matrices: Vec<Matrix3<T>>,
}

impl<T: FloatLike> LoopRotationOrbit<T> {
    /// # Errors
    ///
    /// Returns the validation error of an invalid `setting`.
    pub(crate) fn new(setting: &LoopRotation, representative: &F<T>) -> Result<Self> {
        let survivors = setting.validate_and_surviving_images()?;
        let factors = setting
            .axes
            .iter()
            .map(|factor| cyclic_matrices(factor, representative))
            .collect::<Vec<_>>();
        let compose = |flat: usize| compose(&factors, &setting.axes, flat, representative);
        let matrices = if let Some(survivors) = survivors {
            survivors.iter().map(|&flat| compose(flat)).collect()
        } else {
            let product = setting
                .product_of_orders()
                .expect("validated orbit size fits in usize");
            (0..product).map(compose).collect()
        };
        Ok(Self { matrices })
    }

    /// Number of evaluated images.
    pub(crate) fn len(&self) -> usize {
        self.matrices.len()
    }

    /// The matrix of `image`; image zero is the identity.
    #[cfg(test)]
    pub(crate) fn matrix(&self, image: usize) -> &Matrix3<T> {
        &self.matrices[image]
    }

    /// Apply the active rotation of `image`; image zero is the identity.
    pub(crate) fn rotate(
        &self,
        image: usize,
        momentum: &ThreeMomentum<F<T>>,
    ) -> ThreeMomentum<F<T>> {
        if image == 0 {
            return momentum.clone();
        }
        let [x, y, z] = &self.matrices[image];
        let row = |[a, b, c]: &[F<T>; 3]| a * &momentum.px + b * &momentum.py + c * &momentum.pz;
        ThreeMomentum::new(row(x), row(y), row(z))
    }
}

/// Flat mixed-radix indices of the images kept by `setting`, starting with the identity `0`.
///
/// Without `deduplicate` every tuple survives. With it, a tuple is dropped when its binary64
/// matrix agrees entrywise within `1e-12` with that of an earlier surviving tuple. The result
/// depends only on the binary64 settings, so every precision evaluates the same images in the
/// same order; it is memoized per setting.
///
/// The factors of `setting` must be valid and the product of their orders bounded.
pub(crate) fn surviving_images(setting: &LoopRotation) -> Rc<[usize]> {
    thread_local! {
        static MEMO: RefCell<Vec<(LoopRotation, Rc<[usize]>)>> = const { RefCell::new(Vec::new()) };
    }
    let product = setting
        .product_of_orders()
        .expect("loop rotation factors were validated");
    if !setting.deduplicate {
        return (0..product).collect();
    }
    if let Some(survivors) = MEMO.with(|memo| {
        memo.borrow()
            .iter()
            .find(|(known, _)| known == setting)
            .map(|(_, survivors)| Rc::clone(survivors))
    }) {
        return survivors;
    }
    let one = F(1.0_f64);
    let factors = setting
        .axes
        .iter()
        .map(|factor| cyclic_matrices(factor, &one))
        .collect::<Vec<_>>();
    let mut kept: Vec<Matrix3<f64>> = Vec::new();
    let mut survivors = Vec::new();
    for flat in 0..product {
        let matrix = compose(&factors, &setting.axes, flat, &one);
        let duplicate = kept.iter().any(|known| {
            known
                .iter()
                .flatten()
                .zip(matrix.iter().flatten())
                .all(|(known, entry)| (known.0 - entry.0).abs() <= DEDUPLICATION_TOLERANCE)
        });
        if !duplicate {
            kept.push(matrix);
            survivors.push(flat);
            // Too many survivors is rejected by validation; stop the quadratic scan early.
            if survivors.len() > LoopRotation::MAX_IMAGES {
                return survivors.into();
            }
        }
    }
    let survivors: Rc<[usize]> = survivors.into();
    MEMO.with(|memo| {
        let mut memo = memo.borrow_mut();
        if !memo.iter().any(|(known, _)| known == setting) {
            if memo.len() >= SURVIVOR_MEMO_CAPACITY {
                memo.clear();
            }
            memo.push((setting.clone(), Rc::clone(&survivors)));
        }
    });
    survivors
}

fn identity<T: FloatLike>(representative: &F<T>) -> Matrix3<T> {
    let (zero, one) = (representative.zero(), representative.one());
    [
        [one.clone(), zero.clone(), zero.clone()],
        [zero.clone(), one.clone(), zero.clone()],
        [zero.clone(), zero, one],
    ]
}

fn multiply<T: FloatLike>(left: &Matrix3<T>, right: &Matrix3<T>) -> Matrix3<T> {
    array::from_fn(|row| {
        array::from_fn(|column| {
            &left[row][0] * &right[0][column]
                + &left[row][1] * &right[1][column]
                + &left[row][2] * &right[2][column]
        })
    })
}

fn transpose<T: FloatLike>(matrix: &Matrix3<T>) -> Matrix3<T> {
    array::from_fn(|row| array::from_fn(|column| matrix[column][row].clone()))
}

/// The product `R_1^(k_1) ... R_m^(k_m)` of the mixed-radix tuple `flat`, skipping identity
/// factors so that exact factors stay exact.
fn compose<T: FloatLike>(
    factors: &[Vec<Matrix3<T>>],
    axes: &[LoopRotationAxis],
    mut flat: usize,
    representative: &F<T>,
) -> Matrix3<T> {
    let mut powers = vec![0; axes.len()];
    for (power, axis) in powers.iter_mut().zip(axes).rev() {
        *power = flat % axis.images;
        flat /= axis.images;
    }
    powers
        .iter()
        .zip(factors)
        .filter(|(power, _)| **power != 0)
        .fold(None, |product: Option<Matrix3<T>>, (&power, factor)| {
            Some(match product {
                None => factor[power].clone(),
                Some(product) => multiply(&product, &factor[power]),
            })
        })
        .unwrap_or_else(|| identity(representative))
}

/// The `N` matrices `R^k`, `k = 0, ..., N - 1`, of the turn by `2 pi / N` about one axis.
fn cyclic_matrices<T: FloatLike>(
    factor: &LoopRotationAxis,
    representative: &F<T>,
) -> Vec<Matrix3<T>> {
    let axis = unit_axis::<T>(factor.axis);
    let [x, y, z] = factor.axis.map(f64::abs);
    let diagonal = x == y && y == z;
    let (zero, one) = (representative.zero(), representative.one());
    let images = factor.images;
    let mut matrices: Vec<Matrix3<T>> = Vec::with_capacity(images);
    for image in 0..images {
        let matrix = if image == 0 {
            identity(representative)
        } else if (4 * image).is_multiple_of(images) {
            let (cosine, sine) = match 4 * image / images {
                1 => (zero.clone(), one.clone()),
                2 => (-one.clone(), zero.clone()),
                3 => (zero.clone(), -one.clone()),
                _ => unreachable!("image index is below the group order"),
            };
            rodrigues(&axis, &cosine, &sine)
        } else if diagonal && (3 * image).is_multiple_of(images) {
            signed_cyclic_permutation(factor.axis, 3 * image / images, representative)
        } else if 2 * image > images {
            // `R^(N-k)` is the inverse of `R^k`, already evaluated.
            transpose(&matrices[images - image])
        } else {
            let angle = representative.TAU() * representative.from_usize(image)
                / representative.from_usize(images);
            rodrigues(&axis, &angle.cos(), &angle.sin())
        };
        matrices.push(matrix);
    }
    matrices
}

/// The Rodrigues matrix `cos I + sin [n]_x + (1 - cos) n n^T` of the unit axis `n`.
fn rodrigues<T: FloatLike>(axis: &ThreeMomentum<F<T>>, cosine: &F<T>, sine: &F<T>) -> Matrix3<T> {
    let n = [&axis.px, &axis.py, &axis.pz];
    let complement = cosine.one() - cosine;
    // `[n]_x v = n x v`.
    let cross = |row: usize, column: usize| match (row, column) {
        (0, 1) => -(sine * n[2]),
        (0, 2) => sine * n[1],
        (1, 0) => sine * n[2],
        (1, 2) => -(sine * n[0]),
        (2, 0) => -(sine * n[1]),
        (2, 1) => sine * n[0],
        _ => sine.zero(),
    };
    array::from_fn(|row| {
        array::from_fn(|column| {
            let outer = &complement * &(n[row] * n[column]);
            let diagonal = if row == column {
                cosine.clone()
            } else {
                cosine.zero()
            };
            diagonal + cross(row, column) + outer
        })
    })
}

/// The turn by `2 pi third / 3` about the diagonal `(s_x, s_y, s_z) a`, `a > 0`, which is the
/// signed permutation `D P^(det(D) third) D` with `D = diag(s_x, s_y, s_z)` and `P` the turn
/// `e_x -> e_y -> e_z -> e_x` about `(1, 1, 1)`.
fn signed_cyclic_permutation<T: FloatLike>(
    axis: [f64; 3],
    third: usize,
    representative: &F<T>,
) -> Matrix3<T> {
    let signs = axis.map(|component| if component < 0.0 { -1i64 } else { 1 });
    let determinant = signs.iter().product::<i64>();
    // `P` maps the basis vector `e_j` to `e_(j+1)`, so `P_ij = 1` for `i = j + 1 (mod 3)`.
    let shift = if determinant > 0 {
        third % 3
    } else {
        (3 - third % 3) % 3
    };
    array::from_fn(|row| {
        array::from_fn(|column| {
            if row == (column + shift) % 3 {
                representative.from_i64(signs[row] * signs[column])
            } else {
                representative.zero()
            }
        })
    })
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
    use std::f64::consts::TAU;

    use crate::utils::{ArbPrec, f128};

    fn axis(axis: [f64; 3], images: usize) -> LoopRotationAxis {
        LoopRotationAxis { axis, images }
    }

    fn product(axes: &[LoopRotationAxis], deduplicate: bool) -> LoopRotation {
        LoopRotation {
            axes: axes.to_vec(),
            deduplicate,
        }
    }

    fn orbit<T: FloatLike>(setting: &LoopRotation) -> LoopRotationOrbit<T> {
        LoopRotationOrbit::new(setting, &F(T::from_f64(1.0))).unwrap()
    }

    fn arb_one() -> F<ArbPrec> {
        F::<ArbPrec>::from_f64(1.0)
    }

    fn point() -> ThreeMomentum<F<ArbPrec>> {
        let one = arb_one();
        ThreeMomentum::new(
            &one / one.from_i64(7),
            -&one / one.from_i64(5),
            one.from_i64(3) / one.from_i64(11),
        )
    }

    fn distance(left: &ThreeMomentum<F<ArbPrec>>, right: &ThreeMomentum<F<ArbPrec>>) -> F<ArbPrec> {
        (left.clone() - right.clone()).norm()
    }

    /// The matrix of every image as exact integers, or `None` if any entry is not exactly
    /// `0` or `+-1`.
    fn signed_permutations<T: FloatLike>(
        orbit: &LoopRotationOrbit<T>,
    ) -> Option<Vec<[[i64; 3]; 3]>> {
        let one = F(T::from_f64(1.0));
        (0..orbit.len())
            .map(|image| {
                let mut exact = [[0; 3]; 3];
                for (row, entries) in orbit.matrix(image).iter().enumerate() {
                    for (column, entry) in entries.iter().enumerate() {
                        exact[row][column] = if *entry == one {
                            1
                        } else if *entry == -one.clone() {
                            -1
                        } else if *entry == one.zero() {
                            0
                        } else {
                            return None;
                        };
                    }
                }
                Some(exact)
            })
            .collect()
    }

    fn integer_multiply(left: &[[i64; 3]; 3], right: &[[i64; 3]; 3]) -> [[i64; 3]; 3] {
        array::from_fn(|row| {
            array::from_fn(|column| (0..3).map(|l| left[row][l] * right[l][column]).sum())
        })
    }

    fn integer_determinant(m: &[[i64; 3]; 3]) -> i64 {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    }

    /// Exact signed-permutation orbit at precision `T` of the expected size: identity first,
    /// proper and distinct.
    fn assert_exact_orbit<T: FloatLike>(
        setting: &LoopRotation,
        order: usize,
    ) -> Vec<[[i64; 3]; 3]> {
        let orbit = orbit::<T>(setting);
        assert_eq!(orbit.len(), order, "{setting:?}");
        let exact = signed_permutations(&orbit)
            .unwrap_or_else(|| panic!("{setting:?} has inexact entries"));
        assert_eq!(exact[0], [[1, 0, 0], [0, 1, 0], [0, 0, 1]]);
        for matrix in &exact {
            assert_eq!(integer_determinant(matrix), 1, "{setting:?}: {matrix:?}");
        }
        for (index, matrix) in exact.iter().enumerate() {
            assert!(
                !exact[..index].contains(matrix),
                "{setting:?} repeats {matrix:?}"
            );
        }
        exact
    }

    /// The exact `images` are closed under multiplication, so they form a group.
    fn assert_closed(images: &[[[i64; 3]; 3]]) {
        for matrix in images {
            for other in images {
                assert!(images.contains(&integer_multiply(matrix, other)));
            }
        }
    }

    fn assert_exact_orbit_at_every_precision(
        setting: &LoopRotation,
        order: usize,
    ) -> Vec<[[i64; 3]; 3]> {
        let double = assert_exact_orbit::<f64>(setting, order);
        assert_eq!(assert_exact_orbit::<f128>(setting, order), double);
        assert_eq!(assert_exact_orbit::<ArbPrec>(setting, order), double);
        double
    }

    #[test]
    fn quarter_turn_images_are_exact() {
        let group = orbit::<ArbPrec>(&LoopRotation::single([0.0, 0.0, 5.0], 4));
        assert_eq!(group.len(), 4);
        let one = arb_one();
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
    fn coordinate_products_are_exact_dihedral_groups() {
        let x2 = axis([3.0, 0.0, 0.0], 2);
        let z2 = axis([0.0, 0.0, -1.0], 2);
        let z4 = axis([0.0, 0.0, 2.0], 4);
        let y4 = axis([0.0, -1.0, 0.0], 4);
        assert_closed(&assert_exact_orbit_at_every_precision(
            &product(&[x2, z2], false),
            4,
        ));
        assert_closed(&assert_exact_orbit_at_every_precision(
            &product(&[x2, z4], false),
            8,
        ));
        assert_closed(&assert_exact_orbit_at_every_precision(
            &product(&[y4, x2], false),
            8,
        ));
        // Quarter turns about all three axes generate the 24 proper rotations of the cube.
        let x4 = axis([1.0, 0.0, 0.0], 4);
        assert_closed(&assert_exact_orbit_at_every_precision(
            &product(&[x4, y4, z4], true),
            24,
        ));
    }

    #[test]
    fn diagonal_third_turns_are_exact_in_every_octant() {
        let tolerance = F::<ArbPrec>::from_f64(2.0).powi(-900);
        let one = arb_one();
        for signs in 0..8 {
            let diagonal = [0, 1, 2].map(|bit| if signs & (1 << bit) == 0 { 2.5 } else { -2.5 });
            let axis_point =
                ThreeMomentum::from(diagonal.map(|c| F(ArbPrec::from_f64_exact_binary(c))));
            let unit = unit_axis::<ArbPrec>(diagonal);
            for images in [3, 6, 12] {
                // Third turns are exact signed permutations; every image agrees with the
                // right-handed Rodrigues rotation and fixes the axis.
                let orbit = orbit::<ArbPrec>(&LoopRotation::single(diagonal, images));
                for image in 0..images {
                    let angle = one.TAU() * one.from_usize(image) / one.from_usize(images);
                    let reference = LoopRotationOrbit {
                        matrices: vec![
                            identity(&one),
                            rodrigues(&unit, &angle.cos(), &angle.sin()),
                        ],
                    };
                    let rotated = orbit.rotate(image, &point());
                    assert!(distance(&rotated, &reference.rotate(1, &point())) < tolerance);
                    let fixed = orbit.rotate(image, &axis_point);
                    if (3 * image).is_multiple_of(images) {
                        assert_eq!(fixed, axis_point, "{diagonal:?} {image}/{images}");
                    } else {
                        assert!(distance(&fixed, &axis_point) < &tolerance * axis_point.norm());
                    }
                }
            }
            let exact =
                assert_exact_orbit_at_every_precision(&LoopRotation::single(diagonal, 3), 3);
            assert_closed(&exact);
            // The first image is the right-handed third turn of the binary64 Rodrigues formula.
            let angle = TAU / 3.0;
            let reference = rodrigues(
                &unit_axis::<f64>(diagonal),
                &F(angle.cos()),
                &F(angle.sin()),
            );
            for (row, entries) in reference.iter().enumerate() {
                for (column, entry) in entries.iter().enumerate() {
                    assert!((entry.0 - exact[1][row][column] as f64).abs() < 1e-15);
                }
            }
        }
    }

    #[test]
    fn coordinate_half_turn_times_diagonal_third_turn_is_exact() {
        for diagonal in [
            [1.0, 1.0, 1.0],
            [-1.0, 1.0, 1.0],
            [1.0, -1.0, -1.0],
            [-3.0; 3],
        ] {
            let setting = product(&[axis([1.0, 0.0, 0.0], 2), axis(diagonal, 3)], false);
            assert_exact_orbit_at_every_precision(&setting, 6);
        }
    }

    #[test]
    fn images_are_proper_rotations_forming_the_group() {
        let tolerance = F::<ArbPrec>::from_f64(2.0).powi(-900);
        let one = arb_one();
        let point = point();
        for setting in [
            LoopRotation::single([1.0, 2.0, 2.0], 3),
            LoopRotation::single([0.0, -3.0, 1.0e-200], 5),
            LoopRotation::single([1.0e300, 0.0, 1.0e300], 6),
            product(
                &[axis([1.0, 2.0, 2.0], 3), axis([0.5, -1.0, 3.0], 5)],
                false,
            ),
            product(
                &[
                    axis([1.0, 0.0, 0.0], 2),
                    axis([0.3, 0.1, -0.7], 7),
                    axis([1.0, 1.0, 1.0], 3),
                ],
                false,
            ),
        ] {
            let group = orbit::<ArbPrec>(&setting);
            assert_eq!(group.len(), setting.product_of_orders().unwrap());
            assert_eq!(*group.matrix(0), identity(&one));
            for image in 0..group.len() {
                let matrix = group.matrix(image);
                // R^T R = I.
                let gram = multiply(&transpose(matrix), matrix);
                for (row, entries) in gram.iter().enumerate() {
                    for (column, entry) in entries.iter().enumerate() {
                        let expected = if row == column {
                            one.clone()
                        } else {
                            one.zero()
                        };
                        assert!(
                            (entry - &expected).norm() < tolerance,
                            "{setting:?} {image}"
                        );
                    }
                }
                // det R = +1.
                let [a, b, c] = matrix;
                let determinant = &a[0] * &(&b[1] * &c[2] - &b[2] * &c[1])
                    - &a[1] * &(&b[0] * &c[2] - &b[2] * &c[0])
                    + &a[2] * &(&b[0] * &c[1] - &b[1] * &c[0]);
                assert!(
                    (determinant - one.clone()).norm() < tolerance,
                    "{setting:?} {image}"
                );
                // The matrix acts like its rotation.
                let rotated = group.rotate(image, &point);
                assert!((rotated.norm() - point.norm()).norm() < tolerance);
            }
            // The orbit of a single factor is generated by its first image.
            if let [factor] = setting.axes.as_slice() {
                let axis_point = ThreeMomentum::from(
                    factor
                        .axis
                        .map(|component| F(ArbPrec::from_f64_exact_binary(component))),
                );
                for image in 0..group.len() {
                    let fixed = group.rotate(image, &axis_point);
                    assert!(distance(&fixed, &axis_point) < &tolerance * axis_point.norm());
                    let iterated =
                        (0..image).fold(point.clone(), |value, _| group.rotate(1, &value));
                    assert!(distance(&iterated, &group.rotate(image, &point)) < tolerance);
                }
                let full = (0..group.len()).fold(point.clone(), |value, _| group.rotate(1, &value));
                assert!(distance(&full, &point) < tolerance);
            }
        }
    }

    #[test]
    fn deduplication_is_exact_and_precision_invariant() {
        let z4 = axis([0.0, 0.0, 1.0], 4);
        let z2 = axis([0.0, 0.0, 1.0], 2);
        let x2 = axis([1.0, 0.0, 0.0], 2);
        let x2_scaled = axis([7.0, 0.0, 0.0], 2);
        // Third turns about nearly equal axes: their compositions approach the identity and
        // the half turns repeat to within far less than the tolerance.
        let tilted = axis([1.0, 1.0, 1.0 + 1e-14], 3);
        let diagonal = axis([1.0, 1.0, 1.0], 3);
        for (setting, survivors) in [
            (product(&[z4, z2], true), 4),
            (product(&[x2, x2_scaled], true), 2),
            (product(&[diagonal, tilted], true), 3),
            (product(&[x2, z2], true), 4),
        ] {
            let double = orbit::<f64>(&setting);
            let quad = orbit::<f128>(&setting);
            let arb = orbit::<ArbPrec>(&setting);
            assert_eq!(double.len(), survivors, "{setting:?}");
            assert_eq!(quad.len(), survivors, "{setting:?}");
            assert_eq!(arb.len(), survivors, "{setting:?}");
            assert_eq!(*arb.matrix(0), identity(&arb_one()));
            let indices = surviving_images(&setting);
            assert_eq!(indices[0], 0);
            // The same tuples at every precision: the images agree in binary64.
            for image in 0..survivors {
                for ((left, middle), right) in double
                    .matrix(image)
                    .iter()
                    .flatten()
                    .zip(quad.matrix(image).iter().flatten())
                    .zip(arb.matrix(image).iter().flatten())
                {
                    assert!((left.0 - middle.into_f64()).abs() < 1e-14);
                    assert!((left.0 - right.into_f64()).abs() < 1e-14);
                }
            }
        }
        // The near-duplicate products are dropped at every precision even though they are
        // distinct at the active precision.
        assert_eq!(
            &*surviving_images(&product(&[diagonal, tilted], true)),
            &[0, 1, 2]
        );
        // Without deduplication, every tuple is kept.
        assert_eq!(orbit::<f64>(&product(&[z4, z2], false)).len(), 8);
    }

    #[test]
    fn invalid_settings_are_rejected() {
        let one = arb_one();
        let z = |images| axis([0.0, 0.0, 1.0], images);
        for setting in [
            LoopRotation::single([0.0; 3], 2),
            LoopRotation::single([f64::NAN, 0.0, 1.0], 2),
            LoopRotation::single([f64::INFINITY, 0.0, 1.0], 2),
            LoopRotation::single([0.0, 0.0, 1.0], 0),
            LoopRotation::single([0.0, 0.0, 1.0], 1),
            LoopRotation::single([0.0, 0.0, 1.0], LoopRotation::MAX_IMAGES + 1),
            product(&[], false),
            product(&[], true),
            product(&[z(2), axis([0.0; 3], 2)], false),
            product(&[z(2), axis([0.0, f64::NAN, 1.0], 2)], true),
            product(&[z(2), z(1)], false),
            product(&[z(16), z(17)], false),
            product(&[z(256), z(256)], false),
            // Deduplication: too many images before it, or too many survivors after it.
            product(&[z(256), z(256)], true),
            product(
                &[axis([1.0, 0.0, 0.0], 32), axis([0.0, 1.0, 0.0], 32)],
                true,
            ),
        ] {
            assert!(setting.validate().is_err(), "{setting:?}");
            assert!(
                LoopRotationOrbit::new(&setting, &one).is_err(),
                "{setting:?}"
            );
        }
        // The bounds are inclusive, and exceeding MAX_IMAGES reports "more than" rather than
        // the early-stop count 257.
        assert!(product(&[z(16), z(16)], false).validate().is_ok());
        assert!(product(&[z(256), z(16)], true).validate().is_ok());
        assert!(product(&[z(256), z(17)], true).validate().is_err());
        let too_many_err = product(
            &[axis([1.0, 0.0, 0.0], 32), axis([0.0, 1.0, 0.0], 32)],
            true,
        )
        .validate()
        .unwrap_err()
        .to_string();
        assert!(
            too_many_err.contains("more than 256 of 1024 images survive deduplication"),
            "{too_many_err}"
        );
        let half_turns = orbit::<ArbPrec>(&LoopRotation::single([0.0, 0.0, 1.0], 2));
        assert_eq!(half_turns.len(), 2);
        assert_eq!(half_turns.rotate(0, &point()), point());
    }
}
