use super::*;
use numerica::domains::float::{DoubleFloat, Float, FloatLike, Real, RealLike};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use std::slice;

fn c(re: f64, im: f64) -> Complex<f64> {
    Complex::new(re, im)
}
fn close(a: Complex<f64>, b: Complex<f64>) {
    assert!(
        (a.re - b.re).abs() < 2e-12 && (a.im - b.im).abs() < 2e-12,
        "{a:?} != {b:?}"
    );
}
fn state(p: &FourMomentum<f64>, kind: WavefunctionKind, h: Helicity) -> Vec<Complex<f64>> {
    p.wavefunction(kind, h).unwrap().into_components()
}

#[test]
fn madgraph_massless_axis_and_complex_spinor_fixtures() {
    // Independent reference values retained from GammaLoop's MadGraph controls.
    let minus_z = FourMomentum::from_args(2., 0., 0., -2.);
    for (kind, h, target) in [
        (WavefunctionKind::U, Helicity::PLUS, [0., 0., 0., -2.]),
        (WavefunctionKind::U, Helicity::MINUS, [2., 0., 0., 0.]),
        (WavefunctionKind::V, Helicity::PLUS, [-2., 0., 0., 0.]),
        (WavefunctionKind::V, Helicity::MINUS, [0., 0., 0., 2.]),
    ] {
        for (a, b) in state(&minus_z, kind, h).into_iter().zip(target) {
            close(a, c(b, 0.));
        }
    }
    let y = FourMomentum::from_args(4., 0., 4., 0.);
    for (kind, h, target) in [
        (
            WavefunctionKind::U,
            Helicity::PLUS,
            [c(0., 0.), c(0., 0.), c(2., 0.), c(0., 2.)],
        ),
        (
            WavefunctionKind::U,
            Helicity::MINUS,
            [c(0., 2.), c(2., 0.), c(0., 0.), c(0., 0.)],
        ),
        (
            WavefunctionKind::V,
            Helicity::PLUS,
            [c(0., -2.), c(-2., 0.), c(0., 0.), c(0., 0.)],
        ),
        (
            WavefunctionKind::V,
            Helicity::MINUS,
            [c(0., 0.), c(0., 0.), c(-2., 0.), c(0., -2.)],
        ),
    ] {
        for (a, b) in state(&y, kind, h).into_iter().zip(target) {
            close(a, b);
        }
    }
    let q = std::f64::consts::FRAC_1_SQRT_2;
    for (h, x) in [(Helicity::PLUS, -q), (Helicity::MINUS, q)] {
        let e = state(&minus_z, WavefunctionKind::Epsilon, h);
        for (a, b) in e
            .into_iter()
            .zip([c(0., 0.), c(x, 0.), c(0., q), c(0., 0.)])
        {
            close(a, b);
        }
    }
}

#[test]
fn vector_transversality_norm_and_longitudinal_completeness() {
    for p in [
        FourMomentum::from_args(5., 0., 0., 3.),
        FourMomentum::from_args(5., 1., 2., 2.),
        // Rest frame: the natural frame for a massive vector decay.
        FourMomentum::from_args(4., 0., 0., 0.),
    ] {
        let pv = [p.temporal.value, p.spatial.px, p.spatial.py, p.spatial.pz];
        let states = [Helicity::MINUS, Helicity::ZERO, Helicity::PLUS]
            .map(|h| state(&p, WavefunctionKind::Epsilon, h));
        for (i, a) in states.iter().enumerate() {
            let dot = (0..4).fold(c(0., 0.), |s, k| {
                s + a[k] * c(if k == 0 { pv[k] } else { -pv[k] }, 0.)
            });
            close(dot, c(0., 0.));
            for (j, b) in states.iter().enumerate() {
                let dot = (0..4).fold(c(0., 0.), |s, k| {
                    s + a[k] * b[k].conj() * c(if k == 0 { 1. } else { -1. }, 0.)
                });
                close(dot, c(if i == j { -1. } else { 0. }, 0.));
            }
        }
        for i in 0..4 {
            for j in 0..4 {
                let sum = states.iter().fold(c(0., 0.), |s, e| s + e[i] * e[j].conj());
                let metric = if i != j {
                    0.
                } else if i == 0 {
                    1.
                } else {
                    -1.
                };
                close(sum, c(-metric + pv[i] * pv[j] / p.mass_squared(), 0.));
            }
        }
    }
}

#[test]
fn rest_frame_longitudinal_is_small_momentum_limit_along_plus_z() {
    let rest = state(
        &FourMomentum::from_args(4., 0., 0., 0.),
        WavefunctionKind::Epsilon,
        Helicity::ZERO,
    );
    assert_eq!(rest, [c(0., 0.), c(0., 0.), c(0., 0.), c(1., 0.)]);
    let pz: f64 = 1e-13;
    let moving = state(
        &FourMomentum::from_args((16. + pz * pz).sqrt(), 0., 0., pz),
        WavefunctionKind::Epsilon,
        Helicity::ZERO,
    );
    for (a, b) in moving.into_iter().zip(rest) {
        close(a, b);
    }
}

#[test]
fn longitudinal_polarization_retains_tiny_momentum_direction() {
    for magnitude in [1.0e-200_f64, f64::MIN_POSITIVE, f64::from_bits(1)] {
        assert_eq!(magnitude * magnitude, 0.0);
        for (px, pz, expected_x, expected_z) in [
            (magnitude, 0.0, 1.0, 0.0),
            (-magnitude, 0.0, -1.0, 0.0),
            (0.0, magnitude, 0.0, 1.0),
            (0.0, -magnitude, 0.0, -1.0),
        ] {
            let momentum = FourMomentum::from_args(4.0, px, 0.0, pz);
            let polarization = state(&momentum, WavefunctionKind::Epsilon, Helicity::ZERO);
            assert_eq!(
                polarization,
                [
                    c(magnitude / 4.0, 0.0),
                    c(expected_x, 0.0),
                    c(0.0, 0.0),
                    c(expected_z, 0.0),
                ],
                "momentum {momentum:?}"
            );
            assert_eq!(
                state(&momentum, WavefunctionKind::EpsilonBar, Helicity::ZERO),
                polarization
            );
        }
    }
}

#[test]
fn massive_spinor_completeness_and_dirac_adjoint() {
    // In the chiral basis slash(p) has E-sigma.p and E+sigma.p off-diagonal.
    let p = FourMomentum::from_args(5., 1., 2., 2.);
    let mass = 4.;
    let mut slash = [[c(0., 0.); 4]; 4];
    let sigma = [[c(2., 0.), c(1., -2.)], [c(1., 2.), c(-2., 0.)]];
    for i in 0..2 {
        for j in 0..2 {
            let e = c(if i == j { 5. } else { 0. }, 0.);
            slash[i][j + 2] = e - sigma[i][j];
            slash[i + 2][j] = e + sigma[i][j];
        }
    }
    for (kind, sgn) in [(WavefunctionKind::U, 1.), (WavefunctionKind::V, -1.)] {
        let states = [Helicity::PLUS, Helicity::MINUS].map(|h| p.wavefunction(kind, h).unwrap());
        let mut sum = [[c(0., 0.); 4]; 4];
        for s in states {
            let adj = s.bar();
            assert_eq!(adj.bar(), s);
            for i in 0..4 {
                let lhs = (0..4).fold(c(0., 0.), |a, j| a + slash[i][j] * s.components()[j]);
                close(lhs, s.components()[i] * c(sgn * mass, 0.));
                for (j, entry) in sum[i].iter_mut().enumerate() {
                    *entry += s.components()[i] * adj.components()[j];
                }
            }
        }
        for i in 0..4 {
            for j in 0..4 {
                close(
                    sum[i][j],
                    slash[i][j] + c(if i == j { sgn * mass } else { 0. }, 0.),
                );
            }
        }
    }
}

/// Largest componentwise distance of finite states, taken in their precision.
///
/// A NaN would vanish in the maximum, so every component must be finite.
fn distance<T: KinematicScalar + RealLike>(a: &[Complex<T>], b: &[Complex<T>]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .map(|(a, b)| {
            assert!(
                [&a.re, &a.im, &b.re, &b.im].iter().all(|x| x.is_finite()),
                "{a:?} {b:?}"
            );
            let miss = (a.clone() - b.clone()).norm_squared().to_f64().sqrt();
            assert!(miss.is_finite(), "{a:?} {b:?}");
            miss
        })
        .fold(0., f64::max)
}

/// 1024 units in the last place of the precision of `like`.
fn working_tolerance<T: KinematicScalar>(like: &T) -> f64 {
    1024. * 0.5_f64.powi(i32::try_from(like.get_precision()).unwrap())
}

/// From the transverse plane to `p_T/|p| = 1e-12`, along both directions of the
/// z axis: the spinors keep their phases, their norm and the Dirac equation.
#[test]
fn spinors_keep_full_precision_next_to_the_z_axis() {
    const TOLERANCE: f64 = 16. * f64::EPSILON;
    let (norm, mass) = (200_f64, 150_f64);
    for exponent in 0..=12 {
        let sine = 10_f64.powi(-exponent);
        for direction in [1., -1.] {
            let [px, py] = [0.6 * norm * sine, -0.8 * norm * sine];
            let pz = direction * norm * ((1. - sine) * (1. + sine)).sqrt();
            let energy = mass.hypot(px).hypot(py).hypot(pz);
            let p = FourMomentum::from_args(energy, px, py, pz);
            let precise = p.map_ref(|x| Float::with_val(300, *x));
            for sign in [Sign::Positive, Sign::Negative] {
                let xi = p.helicity_spinor(sign);
                let target = precise
                    .helicity_spinor(sign)
                    .map(|z| c(z.re.to_f64(), z.im.to_f64()));
                let miss = distance(&xi, &target);
                assert!(miss < TOLERANCE, "{p:?} {sign:?}: {miss:e}");
            }

            let sigma = [[c(pz, 0.), c(px, -py)], [c(px, py), c(-pz, 0.)]];
            for (kind, signed_mass) in [(WavefunctionKind::U, mass), (WavefunctionKind::V, -mass)] {
                for h in [Helicity::MINUS, Helicity::PLUS] {
                    let w = state(&p, kind, h);
                    let square: f64 = w.iter().map(|z| z.norm_squared()).sum();
                    assert!((square / (2. * energy) - 1.).abs() < TOLERANCE, "{p:?}");
                    // slash(p) w = +-m w with E -+ sigma.p off the diagonal.
                    let (left, right) = w.split_at(2);
                    for (block, other, sign) in [(left, right, -1.), (right, left, 1.)] {
                        let slashed: [_; 2] = array::from_fn(|i| {
                            other[i] * c(energy, 0.)
                                + (sigma[i][0] * other[0] + sigma[i][1] * other[1]) * c(sign, 0.)
                        });
                        let expected = [block[0], block[1]].map(|z| z * c(signed_mass, 0.));
                        let miss = distance(&slashed, &expected) / energy.powf(1.5);
                        assert!(miss < TOLERANCE, "{p:?} {kind} {h}: {miss:e}");
                    }
                }
            }
        }
    }
    // The azimuth is kept where p_T^2 underflows, also for a huge |p|.
    for pz in [-200., -1e100] {
        for pt in [1e-100, 1e-155, 1e-200, 1e-307] {
            let p = FourMomentum::from_args(200., 0.6 * pt, -0.8 * pt, pz);
            let miss = distance(
                &p.helicity_spinor(Sign::Positive),
                &[c(0., 0.), c(0.6, -0.8)],
            );
            assert!(miss < TOLERANCE, "{p:?}: {miss:e}");
        }
    }
}

/// A rotation and its inverse leave rounding noise in `p_x` and `p_y`. It must
/// not turn into an azimuth of a momentum on the z axis.
fn check_transport_of_the_z_axis<T: KinematicScalar + RealLike>(number: impl Fn(f64) -> T) {
    let euler = |[alpha, beta, gamma]: [f64; 3]| {
        Rotation::euler(number(alpha), number(beta), number(gamma))
    };
    let [first, second, third] = [[0.1, 0.2, 0.3], [0.31, -0.17, 0.23], [1., 2., 3.]].map(euler);
    let several = vec![
        Rotation::quarter_turn(Axis::X),
        first.clone(),
        second.clone(),
        third.clone(),
    ];
    for rotations in [vec![first], vec![second], vec![third], several] {
        for pz in [300., -300.] {
            let beam = FourMomentum::from_args(500., 0., 0., pz).map_ref(|x| number(*x));
            let rotated = rotations
                .iter()
                .fold(beam.clone(), |p, r| r.rotate_four(&p));
            for kind in [
                WavefunctionKind::U,
                WavefunctionKind::V,
                WavefunctionKind::Epsilon,
            ] {
                for h in [Helicity::MINUS, Helicity::PLUS] {
                    let on_axis = beam.wavefunction(kind, h).unwrap();
                    let expected = rotations
                        .iter()
                        .try_fold(on_axis, |state, r| state.rotate(r))
                        .unwrap();
                    let actual = rotated
                        .wavefunction_after_rotations(kind, h, &rotations)
                        .unwrap();
                    let miss = distance(expected.components(), actual.components());
                    let precision = beam.temporal.value.get_precision();
                    let tolerance = working_tolerance(&beam.temporal.value);
                    assert!(miss < tolerance, "{kind} {h} {pz} {precision}: {miss:e}");
                }
            }
        }
    }
}

#[test]
fn transported_states_on_the_z_axis_keep_their_phase() {
    check_transport_of_the_z_axis(|x| x);
    check_transport_of_the_z_axis(DoubleFloat::from);
    check_transport_of_the_z_axis(|x| Float::with_val(300, x));
}

/// A transverse momentum well above the rounding noise keeps its azimuth.
#[test]
fn transported_states_next_to_the_z_axis_keep_their_azimuth() {
    let rotation = Rotation::euler(0.1, 0.2, 0.3);
    for pz in [300., -300.] {
        let p = FourMomentum::from_args(500., 0.6 * 3e-4, -0.8 * 3e-4, pz);
        let rotated = rotation.rotate_four(&p);
        for kind in [WavefunctionKind::U, WavefunctionKind::Epsilon] {
            for h in [Helicity::MINUS, Helicity::PLUS] {
                let expected = p.wavefunction(kind, h).unwrap().rotate(&rotation).unwrap();
                let actual = rotated
                    .wavefunction_after_rotations(kind, h, &[rotation])
                    .unwrap();
                // The noise of about 1e-16 |p| is 1e-10 of this p_T.
                let miss = distance(actual.components(), expected.components());
                assert!(miss < 1e-7, "{kind} {h} {pz}: {miss:e}");
            }
        }
    }
}

#[test]
fn tilt_follows_the_image_of_the_z_axis_through_elementary_rotations() {
    let euler = Rotation::euler;
    let [x, y, z] = [Axis::X, Axis::Y, Axis::Z].map(Rotation::quarter_turn);
    let one = Binary::of(&1.).unwrap();
    let weight = |rotations: &[Rotation<f64>]| Tilt::of(rotations, &one, None).map(|t| t.weight);
    for rotations in [
        vec![],
        vec![Rotation::Identity, x, y, z],
        vec![euler(0., 0., 0.)],
        vec![euler(0., 0., 0.7)],
        // The quarter turns take the z axis to x and to y.
        vec![y, euler(0.7, 0., 0.)],
        vec![x, euler(0., 0.7, 0.)],
    ] {
        assert_eq!(weight(&rotations), Some(0.), "{rotations:?}");
    }
    // Half and full turns return the z axis up to rounding.
    for rotations in [
        vec![euler(PI, 0., 0.)],
        vec![euler(TAU, 0., 0.)],
        vec![euler(TAU, TAU, TAU)],
    ] {
        let weight = weight(&rotations).unwrap();
        assert!(weight > 0. && weight < 1e-15, "{rotations:?}: {weight:e}");
    }
    close(
        c(weight(&[euler(0.7, 0., 0.)]).unwrap(), 0.),
        c(0.7_f64.sin(), 0.),
    );
    let tilted = weight(&[x, euler(0., 0., 0.7)]).unwrap();
    assert!(tilted > 0.5, "{tilted:e}");
    // Each elementary turn changes the nearest axis, though the y axis returns.
    let around = weight(&[x, euler(FRAC_PI_2, FRAC_PI_2, -FRAC_PI_2)]).unwrap();
    assert!(around >= 3., "{around:e}");
    for angle in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for rotation in [
            euler(angle, 0., 0.),
            euler(0., angle, 0.),
            euler(0., 0., angle),
        ] {
            assert!(weight(&[rotation]).is_none(), "{rotation:?}");
        }
    }
}

#[test]
fn only_types_with_the_exponent_range_of_binary64_have_a_subnormal_spacing() {
    let spacing = f64::from_bits(1);
    assert_eq!(subnormal_spacing(&1.), Some(spacing));
    assert_eq!(
        subnormal_spacing(&DoubleFloat::from(1.)),
        Some(DoubleFloat::from(spacing))
    );
    assert!(subnormal_spacing(&Float::with_val(300, 1.)).is_none());
    check_subnormal_steps(|x| x);
    check_subnormal_steps(DoubleFloat::from);
}

/// Which elementary steps of a rotation tilt `p_z` by half a subnormal spacing,
/// from the subnormal range to the largest normal numbers.
fn check_subnormal_steps<T: KinematicScalar + RealLike>(number: impl Fn(f64) -> T) {
    let spacing = number(f64::from_bits(1));
    let steps = |[alpha, beta, gamma]: [f64; 3], along: f64| {
        let rotation = Rotation::euler(number(alpha), number(beta), number(gamma));
        let along = Binary::of(&number(along)).unwrap();
        let tilt = Tilt::of(&[rotation], &along, Some(&spacing)).unwrap();
        assert!(tilt.weight.is_finite(), "{tilt:?}");
        tilt.subnormal_steps
    };
    let s = f64::from_bits(1);
    assert_eq!(steps([0., 0.7, 0.], 1e-311), 1);
    assert_eq!(steps([0.1, 0.2, 0.3], 1.), 3);
    // The rounding of a full turn is far below the subnormal range.
    assert_eq!(steps([TAU, 0., 0.], 1e-311), 0);
    // Below half a spacing: 0.1 of the smallest p_z, and the cosine of a
    // quarter turn, which is exact even where its sine is a full step.
    assert_eq!(steps([0.1, 0., 0.], s), 0);
    assert_eq!(steps([FRAC_PI_2, 0., 0.], s), 0);
    assert_eq!(steps([FRAC_PI_2, 0., 0.], 16. * s), 0);
    assert_eq!(steps([0., 0.7, 0.], 16. * s), 1);
    // After a quarter turn onto y, a turn about y is exact, one about z not.
    assert_eq!(steps([FRAC_PI_2, 0.7, 0.], 16. * s), 0);
    assert_eq!(steps([FRAC_PI_2, 0., 0.7], 16. * s), 1);
    // Two tilts each below half a spacing, which a turn about z combines.
    assert_eq!(steps([0.025, 0.025, 0.], 16. * s), 0);
    assert_eq!(steps([0.025, 0.025, FRAC_PI_4], 16. * s), 1);
    assert_eq!(steps([0., 0., 0.7], 1e308), 0);
    // No product overflows next to the largest normal number.
    assert_eq!(steps([0.7, 0., 0.], 1e308), 1);
    assert_eq!(steps([FRAC_PI_2, 0., 0.], 1e308), 1);
}

#[test]
fn binary_splits_are_exact_beyond_the_exponent_range() {
    let s = f64::from_bits(1);
    let split = |x: f64| Binary::of(&x).map(|b| (b.mantissa, b.exponent));
    assert_eq!(split(1.), Some((1., 0)));
    assert_eq!(split(3.), Some((1.5, 1)));
    assert_eq!(split(0.375), Some((1.5, -2)));
    assert_eq!(split(s), Some((1., -1074)));
    assert_eq!(split(3. * s), Some((1.5, -1073)));
    assert_eq!(split(f64::MAX), Some((2. - f64::EPSILON, 1023)));
    for x in [0., -1., f64::NAN, f64::INFINITY] {
        assert_eq!(split(x), None);
    }
    let double = Binary::of(&DoubleFloat::from(s)).unwrap();
    assert_eq!(
        (double.mantissa, double.exponent),
        (DoubleFloat::from(1.), -1074)
    );
    let tiny = Float::with_val(300, 0.5).pow(5000) * Float::with_val(300, 3.);
    let precise = Binary::of(&tiny).unwrap();
    assert_eq!(
        (precise.mantissa, precise.exponent),
        (Float::with_val(300, 1.5), -4999)
    );
    // Half a spacing against the tilt of p_z, without under- or overflow.
    let half_spacing = Binary::of(&s).unwrap().shifted(-1);
    let tilt = |step: f64, along: f64| {
        Binary::of(&step)
            .unwrap()
            .product(&Binary::of(&along).unwrap())
    };
    assert!(half_spacing.is_at_most(&tilt(0.5, s)));
    assert!(!half_spacing.is_at_most(&tilt(0.25, s)));
    assert!(half_spacing.is_at_most(&tilt(1., 1e308)));
    let huge = tilt(1e308, 1e308);
    assert_eq!(huge.exponent, 2046);
    assert!(huge.mantissa.is_finite());

    // Scaling a double-double down rounds subnormal bits of its lower half
    // once, and the residual keeps the rest exactly, in units of 2^-1074 of
    // the mantissa. A negative lower half can round the mantissa up to two.
    let double = DoubleFloat::from_compensated_sum;
    let sparse = |hi: f64, lo: f64| Binary::of(&double(hi, lo)).unwrap();
    let plain = |x: f64| Binary::of(&DoubleFloat::from(x)).unwrap();
    let tiny = s * 2_f64.powi(51);
    for ((hi, lo), (mantissa, exponent, residual)) in [
        ((2., s), (double(1., 0.), 1, 0.5)),
        ((4., -s), (double(2., 0.), 1, -0.5)),
        ((8., 5. * s), (double(1., s), 3, -0.375)),
        ((8., -5. * s), (double(2., -s), 2, -0.25)),
        ((65536., 36864. * s), (double(1., s), 16, -0.4375)),
        ((f64::MAX, -s), (double(2. - f64::EPSILON, 0.), 1023, -tiny)),
    ] {
        let split = sparse(hi, lo);
        let expected = (mantissa, exponent, DoubleFloat::from(residual));
        assert_eq!(
            (split.mantissa, split.exponent, split.residual),
            expected,
            "{hi:e} {lo:e}"
        );
    }
    assert_eq!(plain(f64::MAX).residual, DoubleFloat::from(0.));
    // Distinct values are strictly ordered, also where they are rounded at
    // different exponents and shifted.
    let increasing = |values: &[Binary<DoubleFloat>]| {
        for (i, a) in values.iter().enumerate() {
            assert!(a.is_at_most(a), "{a:?}");
            for b in &values[i + 1..] {
                assert!(a.is_at_most(b) && !b.is_at_most(a), "{a:?} {b:?}");
            }
        }
    };
    let big = 2_f64.powi(514);
    let shifted = |hi: f64, lo: f64| sparse(hi, lo).shifted(13);
    for values in [
        vec![sparse(4., s), sparse(4., 2. * s)],
        vec![
            sparse(8., s),
            sparse(8., 2. * s),
            sparse(8., 3. * s),
            sparse(8., 5. * s),
        ],
        vec![
            sparse(4., -3. * s),
            sparse(4., -2. * s),
            sparse(4., -s),
            plain(4.),
            sparse(4., s),
        ],
        vec![
            sparse(f64::MAX, -2. * s),
            sparse(f64::MAX, -s),
            plain(f64::MAX),
        ],
        vec![
            sparse(big, -s),
            plain(big),
            sparse(big, s),
            sparse(big, 2. * s),
        ],
        // 2 - s, 2 - s/2, 2, 2 + s/2, 2 + s.
        vec![
            sparse(2., -s),
            sparse(4., -s).shifted(-1),
            plain(2.),
            sparse(4., s).shifted(-1),
            sparse(2., s),
        ],
        // 2^16 + 36864 s < 2^16 + 40960 s, though the halves round apart.
        vec![sparse(65536., 36864. * s), shifted(8., 5. * s)],
        vec![shifted(8., -5. * s), sparse(65536., -36864. * s)],
        vec![sparse(65536., -10000. * s), shifted(8., -s), plain(65536.)],
        vec![
            sparse(big, 36864. * s),
            sparse(big / 8192., 5. * s).shifted(13),
        ],
    ] {
        increasing(&values);
    }
    for (a, b) in [
        (shifted(8., 4. * s), sparse(65536., 32768. * s)),
        (sparse(4., 2. * s).shifted(-1), sparse(2., s)),
    ] {
        assert!(a.is_at_most(&b) && b.is_at_most(&a), "{a:?} {b:?}");
    }
    // A product is rounded far above a residual and has none, and mantissas
    // of two multiply to four.
    assert_eq!(
        sparse(2., s).product(&plain(1.)).residual,
        DoubleFloat::from(0.)
    );
    let sixteen = sparse(4., -s).product(&sparse(4., -s));
    assert_eq!(
        (sixteen.mantissa, sixteen.exponent),
        (DoubleFloat::from(1.), 4)
    );
}

/// Transverse momenta of a few subnormal spacings are kept unless they are the
/// rounding noise of `p_z`: without `p_z` there is none, a rotation about x
/// keeps `p_x` exactly, and quarter turns about x are exact at this scale.
fn check_subnormal_transverse_momenta<T: KinematicScalar + RealLike>(number: impl Fn(f64) -> T) {
    let s = f64::from_bits(1);
    let about_x = [0.7, 0., 0.];
    let quarter_turns = [[FRAC_PI_2, 0., 0.]; 4];
    for (p, rotations, tolerance) in [
        ([8. * s, 0., 0.], &[about_x][..], 1e-14),
        // Within the echo of p_z = 0, but there is no p_z to leak.
        ([s, 0., 0.], &[about_x], 1e-14),
        ([8. * s, 0., -16. * s], &quarter_turns, 1e-14),
        ([0., 8. * s, -16. * s], &quarter_turns, 1e-14),
        // p_z rounds to a neighbouring spacing.
        ([8. * s, 0., -16. * s], &[about_x], 0.25),
        ([8. * s, 0., -16. * s], &[[0., 0.7, 0.]], 0.25),
    ] {
        let [px, py, pz] = p;
        let p = FourMomentum::from_args(4., px, py, pz).map_ref(|x| number(*x));
        let rotations: Vec<_> = rotations
            .iter()
            .map(|angles| {
                let [alpha, beta, gamma] = angles.map(&number);
                Rotation::euler(alpha, beta, gamma)
            })
            .collect();
        let rotated = rotations.iter().fold(p.clone(), |p, r| r.rotate_four(&p));
        for (kind, h) in [
            (WavefunctionKind::U, Helicity::PLUS),
            (WavefunctionKind::U, Helicity::MINUS),
            (WavefunctionKind::Epsilon, Helicity::PLUS),
        ] {
            let expected = rotations
                .iter()
                .try_fold(p.wavefunction(kind, h).unwrap(), |state, r| state.rotate(r))
                .unwrap();
            let actual = rotated
                .wavefunction_after_rotations(kind, h, &rotations)
                .unwrap();
            let miss = distance(actual.components(), expected.components());
            assert!(miss < tolerance, "{p:?} {rotations:?} {kind} {h}: {miss:e}");
        }
    }
}

#[test]
fn transported_subnormal_transverse_momenta_are_not_taken_as_noise() {
    check_subnormal_transverse_momenta(|x| x);
    check_subnormal_transverse_momenta(DoubleFloat::from);
}

/// `p_T = 1e-225` is far above the noise `1e-235` of a tilt by `1e-320` of
/// `p_z = -1e100`, though both underflow relative to `|p|`. The rotation
/// keeps `p_x` exactly, so only the comparison protects `p_y`.
fn check_tiny_tilt_of_a_huge_momentum<T: KinematicScalar + RealLike>(number: impl Fn(f64) -> T) {
    let rotation = Rotation::euler(number(1e-320), number(0.), number(0.));
    for (px, py) in [(1e-225, 0.), (0., 1e-225)] {
        let p = FourMomentum::from_args(2e100, px, py, -1e100).map_ref(|x| number(*x));
        let rotated = rotation.rotate_four(&p);
        let (kind, h) = (WavefunctionKind::U, Helicity::PLUS);
        let expected = p.wavefunction(kind, h).unwrap().rotate(&rotation).unwrap();
        let actual = rotated
            .wavefunction_after_rotations(kind, h, slice::from_ref(&rotation))
            .unwrap();
        let miss = distance(actual.components(), expected.components()) / 1e50;
        assert!(miss < 1e-12, "{p:?}: {miss:e}");
        // The azimuth puts +1 or +i, not the -1 of the axis, in xi.
        let dominant = &actual.components()[3];
        let zero = dominant.re.zero();
        let kept = if py > 0. {
            dominant.im > zero
        } else {
            dominant.re > zero
        };
        assert!(kept, "{p:?}: {actual:?}");
    }
}

#[test]
fn a_tiny_tilt_of_a_huge_momentum_keeps_its_transverse_momentum() {
    check_tiny_tilt_of_a_huge_momentum(|x| x);
    check_tiny_tilt_of_a_huge_momentum(DoubleFloat::from);
}

/// Identities, rotations about the z axis, quarter turns, and half and full
/// turns keep a transverse momentum of `1e-16 |p|` with its azimuth.
#[test]
fn rotations_keeping_the_z_axis_keep_a_tiny_azimuth() {
    let [x, y, z] = [Axis::X, Axis::Y, Axis::Z].map(Rotation::quarter_turn);
    for p in [
        FourMomentum::from_args(4., 0., 1e-16, -1.),
        FourMomentum::from_args(4., 1e-16, 0., -1.),
    ] {
        for rotations in [
            vec![Rotation::euler(0., 0., 0.)],
            vec![Rotation::euler(0., 0., 0.7)],
            vec![z, Rotation::Identity],
            vec![y, Rotation::euler(0.7, 0., 0.)],
            vec![x, Rotation::euler(0., 0.7, 0.)],
            vec![Rotation::euler(PI, 0., 0.)],
            vec![Rotation::euler(TAU, 0., 0.)],
            vec![Rotation::euler(TAU, TAU, TAU)],
        ] {
            let rotated = rotations.iter().fold(p, |p, r| r.rotate_four(&p));
            for (kind, h) in [
                (WavefunctionKind::U, Helicity::PLUS),
                (WavefunctionKind::U, Helicity::MINUS),
                (WavefunctionKind::V, Helicity::PLUS),
                (WavefunctionKind::Epsilon, Helicity::PLUS),
            ] {
                let expected = rotations
                    .iter()
                    .try_fold(p.wavefunction(kind, h).unwrap(), |state, r| state.rotate(r))
                    .unwrap();
                let actual = rotated
                    .wavefunction_after_rotations(kind, h, &rotations)
                    .unwrap();
                let miss = distance(actual.components(), expected.components());
                assert!(miss < 1e-14, "{p:?} {rotations:?} {kind} {h}: {miss:e}");
            }
        }
    }
    // Rotations that keep the x axis keep a tiny p_x of a momentum next to it.
    let p = FourMomentum::from_args(4., 1e-17, 0., -1.);
    for rotations in [
        vec![Rotation::euler(0.7, 0., 0.)],
        vec![y, Rotation::euler(0., 0., 0.7)],
    ] {
        let rotated = rotations.iter().fold(p, |p, r| r.rotate_four(&p));
        let (kind, h) = (WavefunctionKind::U, Helicity::PLUS);
        let expected = rotations
            .iter()
            .try_fold(p.wavefunction(kind, h).unwrap(), |state, r| state.rotate(r))
            .unwrap();
        let actual = rotated
            .wavefunction_after_rotations(kind, h, &rotations)
            .unwrap();
        let miss = distance(actual.components(), expected.components());
        assert!(miss < 1e-14, "{rotations:?}: {miss:e}");
    }
    // The azimuth pi/2 puts i, not the -1 of the axis, in the dominant component.
    let u = FourMomentum::from_args(4., 0., 1e-16, -1.)
        .wavefunction_after_rotations(
            WavefunctionKind::U,
            Helicity::PLUS,
            &[Rotation::euler(0., 0., 0.)],
        )
        .unwrap();
    close(u.components()[3], c(0., 5_f64.sqrt()));
}

/// The transported state of `p` against the rotated state of `p`.
fn transport_miss<T: KinematicScalar + RealLike>(
    p: &FourMomentum<T>,
    rotations: &[Rotation<T>],
    kind: WavefunctionKind,
    h: Helicity,
) -> f64 {
    let rotated = rotations.iter().fold(p.clone(), |p, r| r.rotate_four(&p));
    let expected = rotations
        .iter()
        .try_fold(p.wavefunction(kind, h).unwrap(), |state, r| state.rotate(r))
        .unwrap();
    let actual = rotated
        .wavefunction_after_rotations(kind, h, rotations)
        .unwrap();
    distance(actual.components(), expected.components())
}

/// A rotation that keeps `p_x` exactly leaves noise in `p_y` alone, which is
/// zeroed while `p_x` and its azimuth stay, and likewise for x and y swapped.
fn check_noise_next_to_a_kept_axis<T: KinematicScalar + RealLike>(number: impl Fn(f64) -> T) {
    let s = f64::from_bits(1);
    // The round trip leaves p_y = -s, which would turn the azimuth by 0.2.
    let p = FourMomentum::from_args(4., 5. * s, 0., -1000. * s).map_ref(|x| number(*x));
    let rotation = Rotation::euler(0.25, 0., 0.).map(&number);
    for (kind, h) in [
        (WavefunctionKind::U, Helicity::PLUS),
        (WavefunctionKind::U, Helicity::MINUS),
        (WavefunctionKind::Epsilon, Helicity::PLUS),
    ] {
        let miss = transport_miss(&p, slice::from_ref(&rotation), kind, h);
        assert!(miss < 1e-14, "{p:?} {kind} {h}: {miss:e}");
    }
}

#[test]
fn rotations_keeping_one_axis_zero_the_noise_of_the_other() {
    for ([px, py], rotation) in [
        ([1e-17, 0.], Rotation::euler(0.25, 0., 0.)),
        ([0., 1e-17], Rotation::euler(0., 0.25, 0.)),
    ] {
        let p = FourMomentum::from_args(4., px, py, -1.1);
        for (kind, h) in [
            (WavefunctionKind::U, Helicity::PLUS),
            (WavefunctionKind::U, Helicity::MINUS),
            (WavefunctionKind::V, Helicity::PLUS),
            (WavefunctionKind::Epsilon, Helicity::PLUS),
        ] {
            let miss = transport_miss(&p, &[rotation], kind, h);
            assert!(miss < 1e-14, "{p:?} {kind} {h}: {miss:e}");
        }
    }
    check_noise_next_to_a_kept_axis(|x| x);
    check_noise_next_to_a_kept_axis(DoubleFloat::from);

    // A transverse momentum far above the noise is not taken as noise, so
    // neither component is zeroed.
    let rotation = Rotation::euler(0.25, 0., 0.);
    let p = FourMomentum::from_args(4., 1e-10, 5e-16, -1.1);
    let reference = rotation.inverse_rotate_four(&rotation.rotate_four(&p));
    let direction = Direction::of(&reference.spatial).unwrap().unwrap();
    assert!(!direction.is_rotation_noise(&reference.spatial, &[rotation], [true, false]));
    let miss = transport_miss(&p, &[rotation], WavefunctionKind::U, Helicity::PLUS);
    assert!(miss < 1e-5, "{miss:e}");
}

/// A tilting rotation takes `p_T = 1e-15 |p|` as noise for transverse and
/// spinor states, but a longitudinal state has no phase to protect.
#[test]
fn longitudinal_states_keep_a_tiny_transverse_momentum() {
    let rotation = Rotation::euler(0.7, 0., 0.);
    // A rotation about x keeps the x component exactly, about 1e-16 E / m.
    let p = FourMomentum::from_args(4., 1e-16, 0., -1.);
    let rotated = rotation.rotate_four(&p);
    let (kind, h) = (WavefunctionKind::Epsilon, Helicity::ZERO);
    let expected = p.wavefunction(kind, h).unwrap().rotate(&rotation).unwrap();
    let actual = rotated
        .wavefunction_after_rotations(kind, h, &[rotation])
        .unwrap();
    let [expected, actual] = [&expected, &actual].map(|state| state.components()[1].re);
    assert!(expected > 1e-17, "{expected:e}");
    assert!((actual / expected - 1.).abs() < 1e-12, "{actual:e}");

    // It tilts p_y = 1e-15, below 16 sin(0.7) units in the last place of |p|.
    let p = FourMomentum::from_args(4., 0., 1e-15, -1.);
    let rotated = rotation.rotate_four(&p);
    let transported = |kind, h| {
        rotated
            .wavefunction_after_rotations(kind, h, &[rotation])
            .unwrap()
    };
    let direct =
        |p: FourMomentum<f64>, kind, h| p.wavefunction(kind, h).unwrap().rotate(&rotation).unwrap();
    // The spinor is the one on the axis.
    let (kind, h) = (WavefunctionKind::U, Helicity::PLUS);
    let on_axis = direct(FourMomentum::from_args(4., 0., 0., -1.), kind, h);
    let miss = distance(transported(kind, h).components(), on_axis.components());
    assert!(miss < 1e-14, "{miss:e}");
    let unsnapped = distance(on_axis.components(), direct(p, kind, h).components());
    assert!(unsnapped > 1., "{unsnapped:e}");
    // The longitudinal state keeps p_y, up to the noise of the rotation.
    let (kind, h) = (WavefunctionKind::Epsilon, Helicity::ZERO);
    let expected = direct(p, kind, h);
    let actual = transported(kind, h);
    let on_axis = direct(FourMomentum::from_args(4., 0., 0., -1.), kind, h);
    let miss = distance(actual.components(), expected.components());
    let snapped = distance(on_axis.components(), expected.components());
    assert!(
        snapped > 1e-16 && miss < 0.5 * snapped,
        "{miss:e} {snapped:e}"
    );
}

/// Undoing a tilt of a subnormal momentum on the z axis leaves `p_x` of a few
/// subnormal spacings, far above its unit in the last place.
fn check_subnormal_round_trip<T: KinematicScalar + RealLike>(
    number: impl Fn(f64) -> T,
    pz: f64,
    rotations: &[Rotation<f64>],
) {
    let rotations: Vec<_> = rotations.iter().map(|r| r.map(&number)).collect();
    let p = FourMomentum::from_args(4., 0., 0., pz).map_ref(|x| number(*x));
    let rotated = rotations.iter().fold(p.clone(), |p, r| r.rotate_four(&p));
    let tolerance = working_tolerance(&p.temporal.value);
    let precision = p.temporal.value.get_precision();
    for kind in [
        WavefunctionKind::U,
        WavefunctionKind::V,
        WavefunctionKind::Epsilon,
    ] {
        for h in [Helicity::MINUS, Helicity::PLUS] {
            let expected = rotations
                .iter()
                .try_fold(p.wavefunction(kind, h).unwrap(), |state, r| state.rotate(r))
                .unwrap();
            let actual = rotated
                .wavefunction_after_rotations(kind, h, &rotations)
                .unwrap();
            let miss = distance(actual.components(), expected.components());
            assert!(
                miss < tolerance,
                "{pz:e} {rotations:?} {kind} {h} {precision}: {miss:e}"
            );
        }
    }
}

#[test]
fn transported_states_of_a_subnormal_momentum_on_the_z_axis_keep_their_phase() {
    let single = [Rotation::euler(0., 0.7, 0.)];
    let several = [
        Rotation::quarter_turn(Axis::X),
        Rotation::euler(0.1, 0.2, 0.3),
        Rotation::euler(0.31, -0.17, 0.23),
    ];
    for rotations in [&single[..], &several] {
        for pz in [-1e-311, 1e-311] {
            check_subnormal_round_trip(|x| x, pz, rotations);
            check_subnormal_round_trip(DoubleFloat::from, pz, rotations);
            check_subnormal_round_trip(|x| Float::with_val(300, x), pz, rotations);
        }
        // The lower half of a double-double reaches the subnormal range first.
        for pz in [-1e-300, 1e-300] {
            check_subnormal_round_trip(DoubleFloat::from, pz, rotations);
        }
    }
    // Turns about x and y each tilt p_z = 16 s by less than half a spacing,
    // and the turn about z combines them into one.
    let s = f64::from_bits(1);
    let combined = [Rotation::euler(0.025, 0.025, FRAC_PI_4)];
    for pz in [-16. * s, 16. * s] {
        check_subnormal_round_trip(|x| x, pz, &combined);
        check_subnormal_round_trip(DoubleFloat::from, pz, &combined);
        check_subnormal_round_trip(|x| Float::with_val(300, x), pz, &combined);
    }
}

/// A momentum that is not finite gives no finite state.
fn check_non_finite_momenta<T: KinematicScalar + RealLike>(number: impl Fn(f64) -> T) {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for p in [
            FourMomentum::from_args(4., bad, 0., -1.),
            FourMomentum::from_args(4., 0., 0., bad),
        ] {
            let p = p.map_ref(|x| number(*x));
            for sign in [Sign::Positive, Sign::Negative] {
                let xi = p.helicity_spinor(sign);
                assert!(
                    xi.iter().all(|z| !z.re.is_finite() && !z.im.is_finite()),
                    "{p:?} {sign:?}: {xi:?}"
                );
            }
            let basis = p.transverse_basis();
            assert!(
                basis.iter().flatten().all(|x| !x.is_finite()),
                "{p:?}: {basis:?}"
            );
            let rotation = Rotation::euler(number(0.7), number(0.), number(0.));
            for (kind, h) in [
                (WavefunctionKind::U, Helicity::PLUS),
                (WavefunctionKind::Epsilon, Helicity::ZERO),
                (WavefunctionKind::Epsilon, Helicity::MINUS),
            ] {
                assert_eq!(p.wavefunction(kind, h), Err(WavefunctionError::NonFinite));
                assert_eq!(
                    p.wavefunction_after_rotations(kind, h, slice::from_ref(&rotation)),
                    Err(WavefunctionError::NonFinite)
                );
            }
        }
    }
}

#[test]
fn non_finite_momenta_give_no_finite_state_in_any_precision() {
    check_non_finite_momenta(|x| x);
    check_non_finite_momenta(DoubleFloat::from);
    check_non_finite_momenta(|x| Float::with_val(300, x));
}

/// The rounded squares of a tiny momentum vanish. It still has an azimuth, and
/// its longitudinal state keeps its direction after any rotation.
#[test]
fn transported_states_of_a_tiny_momentum_keep_its_direction() {
    let p = FourMomentum::from_args(4., 1e-200, 0., 0.);
    for rotation in [Rotation::euler(0., 0., 0.), Rotation::euler(0.1, 0.2, 0.3)] {
        let rotated = rotation.rotate_four(&p);
        for (kind, h) in [
            (WavefunctionKind::Epsilon, Helicity::ZERO),
            (WavefunctionKind::Epsilon, Helicity::MINUS),
            (WavefunctionKind::Epsilon, Helicity::PLUS),
            (WavefunctionKind::U, Helicity::PLUS),
            (WavefunctionKind::V, Helicity::MINUS),
        ] {
            let expected = p.wavefunction(kind, h).unwrap().rotate(&rotation).unwrap();
            let actual = rotated
                .wavefunction_after_rotations(kind, h, &[rotation])
                .unwrap();
            let miss = distance(actual.components(), expected.components());
            assert!(miss < 1e-14, "{rotation:?} {kind} {h}: {miss:e}");
        }
    }
    // Along x, not along the z axis.
    let longitudinal = [c(1e-200 / 4., 0.), c(1., 0.), c(0., 0.), c(0., 0.)];
    assert_eq!(
        state(&p, WavefunctionKind::Epsilon, Helicity::ZERO),
        longitudinal
    );
    let transported = p
        .wavefunction_after_rotations(
            WavefunctionKind::Epsilon,
            Helicity::ZERO,
            &[Rotation::euler(0., 0., 0.)],
        )
        .unwrap();
    assert_eq!(transported.components(), longitudinal);
}

/// `p_x = 1e-310` next to the negative z axis is subnormal, and a double-double
/// reciprocal of it overflows.
fn check_subnormal_transverse_momentum<T: KinematicScalar + RealLike>(number: impl Fn(f64) -> T) {
    let p = FourMomentum::from_args(4., 1e-310, 0., -1.).map_ref(|x| number(*x));
    let tolerance = working_tolerance(&p.temporal.value);
    let (zero, one) = (number(0.), number(1.));
    let precision = p.temporal.value.get_precision();
    let plus = p.helicity_spinor(Sign::Positive);
    // The azimuth zero leaves sin(theta/2) = 1 real.
    let miss = distance(&plus[1..], &[Complex::new(one.clone(), zero.clone())]);
    assert!(miss < tolerance, "{precision}: {plus:?}");
    // cos(theta/2) = p_x / 2, to the precision of a subnormal f64.
    assert!(plus[0].im.is_zero(), "{precision}: {plus:?}");
    let half = plus[0].re.to_f64() / 1e-310;
    assert!((half - 0.5).abs() < 1e-12, "{precision}: {plus:?}");
    let minus = p.helicity_spinor(Sign::Negative);
    let target = [Complex::new(-one.clone(), zero.clone()), plus[0].clone()];
    assert!(
        distance(&minus, &target) < tolerance,
        "{precision}: {minus:?}"
    );

    for kind in [WavefunctionKind::U, WavefunctionKind::V] {
        for h in [Helicity::MINUS, Helicity::PLUS] {
            let w = p.wavefunction(kind, h).unwrap();
            let square = w
                .components()
                .iter()
                .fold(zero.clone(), |sum, z| sum + z.norm_squared());
            // The norm of u and v is 2E.
            let miss = (square / number(8.) - one.clone()).norm().to_f64();
            assert!(miss < tolerance, "{kind} {h} {precision}: {miss:e}");
        }
    }
}

#[test]
fn spinors_of_a_subnormal_transverse_momentum_are_finite_in_every_precision() {
    check_subnormal_transverse_momentum(|x| x);
    check_subnormal_transverse_momentum(DoubleFloat::from);
    check_subnormal_transverse_momentum(|x| Float::with_val(300, x));
}

/// The helicity spinors and the transverse basis depend only on the direction.
/// They stay finite and unchanged under scaling by a power of two into the
/// subnormal range or to where the squares of the components overflow.
fn check_scale_invariance<T: KinematicScalar + RealLike>(number: impl Fn(f64) -> T) {
    let (half, two) = (number(0.5), number(2.));
    let factors = [
        half.pow(1040),
        half.pow(600),
        two.pow(600),
        two.pow(1000),
        two.pow(1023),
    ];
    let real = |row: [T; 4]| row.map(|x| Complex::new(x.clone(), x.zero()));
    for [px, py, pz] in [
        [0.75, -0.5, -1.],
        [0.75, -0.5, 1.],
        [0., 0.5, -1.],
        [0.5, 0., 0.],
        [0.5_f64.powi(30), 0., -1.],
        [0., 0., 1.],
    ] {
        let p = FourMomentum::from_args(4., px, py, pz).map_ref(|x| number(*x));
        let precision = p.temporal.value.get_precision();
        let tolerance = working_tolerance(&p.temporal.value);
        for factor in &factors {
            let scaled = FourMomentum::new(
                p.temporal.clone(),
                p.spatial.map_ref(|x| x.clone() * factor),
            );
            for sign in [Sign::Positive, Sign::Negative] {
                let miss = distance(&scaled.helicity_spinor(sign), &p.helicity_spinor(sign));
                assert!(
                    miss < tolerance,
                    "{scaled:?} {sign:?} {precision}: {miss:e}"
                );
            }
            for (a, b) in scaled
                .transverse_basis()
                .into_iter()
                .zip(p.transverse_basis())
            {
                let miss = distance(&real(a), &real(b));
                assert!(miss < tolerance, "{scaled:?} {precision}: {miss:e}");
            }
        }
    }
}

#[test]
fn spinors_and_transverse_bases_are_scale_invariant_in_every_precision() {
    check_scale_invariance(|x| x);
    check_scale_invariance(DoubleFloat::from);
    check_scale_invariance(|x| Float::with_val(300, x));
}

#[test]
fn scalar_adjoint_and_all_direct_barred_states() {
    let p = FourMomentum::from_args(5., 1., 2., 2.);
    assert_eq!(
        state(&p, WavefunctionKind::Scalar, Helicity::ZERO),
        vec![c(1., 0.)]
    );
    let scalar = Wavefunction::from_components(WavefunctionKind::Scalar, vec![c(2., 3.)]).unwrap();
    assert_eq!(scalar.bar().components(), &[c(2., -3.)]);
    for kind in [
        WavefunctionKind::Epsilon,
        WavefunctionKind::U,
        WavefunctionKind::V,
    ] {
        for h in [Helicity::MINUS, Helicity::PLUS] {
            let s = p.wavefunction(kind, h).unwrap();
            assert_eq!(p.wavefunction(kind.bar(), h).unwrap(), s.bar());
            assert_eq!(s.bar().bar(), s);
        }
    }
    // Preserve GammaLoop's zero-spatial-momentum spinor branch and imaginary root.
    let rest = FourMomentum::from_args(4., 0., 0., 0.);
    assert_eq!(
        rest.helicity_spinor(Sign::Positive),
        [c(0., 0.), c(-1., 0.)]
    );
    assert!(
        rest.wavefunction(WavefunctionKind::U, Helicity::PLUS)
            .is_ok()
    );
    close(
        FourMomentum::from_args(1., 0., 0., 2.).spinor_energy_factor(Sign::Negative),
        c(0., 1.),
    );
}

#[test]
fn invalid_states_have_explicit_errors() {
    let p = FourMomentum::from_args(5., 0., 0., 3.);
    assert_eq!(
        p.wavefunction(WavefunctionKind::U, Helicity::ZERO),
        Err(WavefunctionError::Helicity(WavefunctionKind::U))
    );
    assert!(
        p.wavefunction(WavefunctionKind::Scalar, Helicity::PLUS)
            .is_err()
    );
    for p in [
        FourMomentum::from_args(2., 0., 0., 2.),
        FourMomentum::from_args(0., 0., 0., 0.),
        FourMomentum::from_args(1., 0., 0., 2.),
    ] {
        assert_eq!(
            p.wavefunction(WavefunctionKind::Epsilon, Helicity::ZERO),
            Err(WavefunctionError::UndefinedLongitudinal)
        );
    }
    assert_eq!(
        FourMomentum::from_args(f64::NAN, 0., 0., 1.)
            .wavefunction(WavefunctionKind::Epsilon, Helicity::PLUS),
        Err(WavefunctionError::NonFinite)
    );
    assert!(Wavefunction::from_components(WavefunctionKind::U, vec![c(0., 0.)]).is_err());
    assert!(
        Wavefunction::from_components(WavefunctionKind::Scalar, vec![c(f64::INFINITY, 0.)])
            .is_err()
    );
}

#[test]
fn shared_numerica_precision_stays_generic() {
    let zero = DoubleFloat::default();
    let p = FourMomentum::from_args(
        zero.from_usize(5),
        zero.from_usize(1),
        zero.from_usize(2),
        zero.from_usize(2),
    );
    let p64 = FourMomentum::from_args(5., 1., 2., 2.);
    for kind in [
        WavefunctionKind::Epsilon,
        WavefunctionKind::U,
        WavefunctionKind::V,
    ] {
        let state = p.wavefunction(kind, Helicity::PLUS).unwrap();
        let target = p64.wavefunction(kind, Helicity::PLUS).unwrap();
        for (a, b) in state.components().iter().zip(target.components()) {
            close(c(a.re.to_f64(), a.im.to_f64()), *b);
        }
    }
}

fn test_rotations() -> [Rotation<f64>; 4] {
    [
        Rotation::quarter_turn(Axis::X),
        Rotation::quarter_turn(Axis::Y),
        Rotation::quarter_turn(Axis::Z),
        Rotation::euler(0.3, -0.2, 0.7),
    ]
}

/// Rotate the spatial real and imaginary parts of a vector state.
fn rotated_vector(rotation: &Rotation<f64>, state: &[Complex<f64>]) -> Vec<Complex<f64>> {
    let part = |f: fn(&Complex<f64>) -> f64| {
        rotation.rotate_three(&ThreeMomentum::new(
            f(&state[1]),
            f(&state[2]),
            f(&state[3]),
        ))
    };
    let (re, im) = (part(|c| c.re), part(|c| c.im));
    vec![state[0], c(re.px, im.px), c(re.py, im.py), c(re.pz, im.pz)]
}

#[test]
fn rest_vector_states_follow_the_rotated_quantization_axis() {
    let rest = FourMomentum::from_args(4., 0., 0., 0.);
    for rotation in test_rotations() {
        for h in [Helicity::MINUS, Helicity::ZERO, Helicity::PLUS] {
            let unrotated = state(&rest, WavefunctionKind::Epsilon, h);
            let expected = rotated_vector(&rotation, &unrotated);
            for kind in [WavefunctionKind::Epsilon, WavefunctionKind::EpsilonBar] {
                let transported = rest
                    .wavefunction_after_rotations(kind, h, &[rotation])
                    .unwrap()
                    .into_components();
                let expected = if kind == WavefunctionKind::Epsilon {
                    expected.clone()
                } else {
                    expected.iter().map(Complex::conj).collect()
                };
                for (a, b) in transported.into_iter().zip(expected) {
                    close(a, b);
                }
            }
        }
    }
    // The longitudinal axis +z follows each quarter turn explicitly.
    for (axis, target) in [
        (Axis::X, [0., 0., -1., 0.]),
        (Axis::Y, [0., 1., 0., 0.]),
        (Axis::Z, [0., 0., 0., 1.]),
    ] {
        let transported = rest
            .wavefunction_after_rotations(
                WavefunctionKind::Epsilon,
                Helicity::ZERO,
                &[Rotation::quarter_turn(axis)],
            )
            .unwrap()
            .into_components();
        for (a, b) in transported.into_iter().zip(target) {
            close(a, c(b, 0.));
        }
    }
    assert_eq!(
        rest.wavefunction_after_rotations(WavefunctionKind::Epsilon, Helicity::ZERO, &[]),
        rest.wavefunction(WavefunctionKind::Epsilon, Helicity::ZERO)
    );
}

#[test]
fn transported_moving_states_differ_from_rotated_momentum_states_by_a_phase() {
    let p = FourMomentum::from_args(5., 1., 2., 2.);
    for rotation in test_rotations() {
        let rotated = rotation.rotate_four(&p);
        for (kind, helicities) in [
            (
                WavefunctionKind::Epsilon,
                &[Helicity::MINUS, Helicity::ZERO, Helicity::PLUS][..],
            ),
            (WavefunctionKind::U, &[Helicity::MINUS, Helicity::PLUS][..]),
            (WavefunctionKind::V, &[Helicity::MINUS, Helicity::PLUS][..]),
            (
                WavefunctionKind::UBar,
                &[Helicity::MINUS, Helicity::PLUS][..],
            ),
            (
                WavefunctionKind::VBar,
                &[Helicity::MINUS, Helicity::PLUS][..],
            ),
        ] {
            for &h in helicities {
                let transported = rotated
                    .wavefunction_after_rotations(kind, h, &[rotation])
                    .unwrap()
                    .into_components();
                let direct = state(&rotated, kind, h);
                let norm: f64 = direct.iter().map(|z| z.norm_squared()).sum();
                let overlap = direct
                    .iter()
                    .zip(&transported)
                    .fold(c(0., 0.), |sum, (d, t)| sum + d.conj() * *t);
                let phase = c(overlap.re / norm, overlap.im / norm);
                close(c(phase.norm_squared(), 0.), c(1., 0.));
                for (t, d) in transported.into_iter().zip(direct) {
                    close(t, phase * d);
                }
            }
        }
    }
}

#[test]
fn transported_states_compose_rotations_in_order() {
    let [x, y, z, euler] = test_rotations();
    for p in [
        FourMomentum::from_args(4., 0., 0., 0.),
        FourMomentum::from_args(5., 1., 2., 2.),
    ] {
        let rotated = euler.rotate_four(&z.rotate_four(&x.rotate_four(&p)));
        for (kind, h) in [
            (WavefunctionKind::Epsilon, Helicity::ZERO),
            (WavefunctionKind::Epsilon, Helicity::PLUS),
            (WavefunctionKind::U, Helicity::PLUS),
            (WavefunctionKind::VBar, Helicity::MINUS),
        ] {
            let stepwise = p
                .wavefunction(kind, h)
                .unwrap()
                .rotate(&x)
                .unwrap()
                .rotate(&z)
                .unwrap()
                .rotate(&euler)
                .unwrap();
            let transported = rotated
                .wavefunction_after_rotations(kind, h, &[x, z, euler])
                .unwrap();
            for (a, b) in transported.components().iter().zip(stepwise.components()) {
                close(*a, *b);
            }
        }
    }
    // A full turn about y is the identity on vectors and minus one on spinors.
    let rest = FourMomentum::from_args(4., 0., 0., 0.);
    let turns = [y; 4];
    let spinor = rest
        .wavefunction(WavefunctionKind::U, Helicity::PLUS)
        .unwrap();
    let turned = rest
        .wavefunction_after_rotations(WavefunctionKind::U, Helicity::PLUS, &turns)
        .unwrap();
    for (a, b) in turned.components().iter().zip(spinor.components()) {
        close(*a, -*b);
    }
}

#[test]
fn transported_states_reject_nonfinite_rotation_components() {
    let rest = FourMomentum::from_args(4.0, 0.0, 0.0, 0.0);
    for angle in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let rotation = Rotation::euler(angle, 0.0, 0.0);
        for (kind, helicity) in [
            (WavefunctionKind::Epsilon, Helicity::ZERO),
            (WavefunctionKind::EpsilonBar, Helicity::PLUS),
            (WavefunctionKind::U, Helicity::PLUS),
            (WavefunctionKind::VBar, Helicity::MINUS),
        ] {
            let state = rest.wavefunction(kind, helicity).unwrap();
            assert_eq!(state.rotate(&rotation), Err(WavefunctionError::NonFinite));
            assert_eq!(
                rest.wavefunction_after_rotations(kind, helicity, &[rotation]),
                Err(WavefunctionError::NonFinite),
            );
        }
    }
}

#[test]
fn transported_spinors_retain_the_working_precision() {
    let zero = DoubleFloat::default();
    let momentum = FourMomentum::from_args(zero.from_usize(4), zero, zero, zero);
    let quarter = Rotation::quarter_turn(Axis::X);
    let euler = Rotation::euler(zero.pi() / zero.from_usize(2), zero, zero);
    let tolerance = zero
        .from_usize(2)
        .pow(u64::from(zero.get_precision()))
        .inv()
        * zero.from_usize(256);
    for kind in [WavefunctionKind::U, WavefunctionKind::VBar] {
        let initial = momentum.wavefunction(kind, Helicity::PLUS).unwrap();
        let exact = initial.rotate(&quarter).unwrap();
        let trigonometric = initial.rotate(&euler).unwrap();
        for (a, b) in exact.components().iter().zip(trigonometric.components()) {
            assert!((a.re - b.re).norm() <= tolerance);
            assert!((a.im - b.im).norm() <= tolerance);
        }
        let full_turn = momentum
            .wavefunction_after_rotations(kind, Helicity::PLUS, &[quarter; 4])
            .unwrap();
        for (a, b) in full_turn.components().iter().zip(initial.components()) {
            assert!((a.re + b.re).norm() <= tolerance);
            assert!((a.im + b.im).norm() <= tolerance);
        }
    }
}
