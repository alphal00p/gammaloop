use statrs::function::gamma::{gamma, gamma_lr, gamma_ur};
use thiserror::Error;

use crate::float::MomTropFloat;

/// Bound on the terms of the expansions of the incomplete gamma functions. Converging needs about
/// a hundred terms in quadruple precision and up to some ten thousand at 1000 bits.
const MAX_EXPANSION_TERMS: usize = 200_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("the inverse of the incomplete gamma function could not be computed")]
/// Error type for when sampling from the gamma distribution has failed.
pub struct GammaError {}

/// Compute the inverse lower gamma function. Used to sample from the gamma distribution by the inverse CDF method.
///
/// Returns the `x` for which the regularized lower incomplete gamma function `P(a, x)` equals `p`,
/// for `a > 0` and `p` strictly between zero and one. The result has the precision of `T`: a
/// binary64 estimate is refined in `T` if `T` resolves more than binary64. The estimate takes at most
/// `max_n_iter` iterations and stops once its error in `p` is below `epsilon_tolerance` times
/// [`f64::EPSILON`]. The refinement also takes at most `max_n_iter` iterations, but always continues
/// to the precision of `T`.
///
/// The precision matters because the Jacobian of a sample does not depend on `x`. It assumes that
/// `x` follows the gamma distribution exactly, so an error of the quantile is not compensated.
///
///```rust
/// use feynkit_tropical::gamma::inverse_gamma_lr;
///
/// // P(1, x) = 1 - exp(-x)
/// let quantile = inverse_gamma_lr(&1.0, &0.5, 50, &5.0)?;
/// assert!((quantile - 2.0_f64.ln()).abs() < 1.0e-15);
/// # Ok::<(), feynkit_tropical::gamma::GammaError>(())
/// ```
///
/// # Errors
/// Returns `Err` if `p` is not strictly between zero and one or if the iterations do not converge.
/// The gamma function of `a` must not overflow binary64, which limits `a` to about 171, and the
/// quantile must not underflow `T`.
pub fn inverse_gamma_lr<T: MomTropFloat>(
    a: &T,
    p: &T,
    max_n_iter: usize,
    epsilon_tolerance: &T,
) -> Result<T, GammaError> {
    let one = a.one();
    if !(p > &a.zero() && p < &one) {
        return Err(GammaError {});
    }

    let resolves_more_than_binary64 = one.ref_add(&a.from_f64(2.0_f64.powi(-60))) != one;
    let q = one - p;
    let estimate = estimate_quantile(
        a.to_f64(),
        p.to_f64(),
        // Narrowing `p` first would lose the upper tail.
        if resolves_more_than_binary64 {
            q.to_f64()
        } else {
            1.0 - p.to_f64()
        },
        max_n_iter,
        epsilon_tolerance.to_f64(),
    );

    if resolves_more_than_binary64 {
        refine_quantile(a, p, &q, estimate, max_n_iter)
    } else if estimate.is_nan() {
        Err(GammaError {})
    } else {
        Ok(a.from_f64(estimate))
    }
}

/// Solve `P(a, x) = p` in `T`, starting from an estimate of `x`. `q` is `1 - p`.
///
/// Dividing the lower and upper incomplete gamma functions by `x^a exp(-x)` gives the functions
/// `L` and `U` below, which are sums of positive terms and a continued fraction. Then
/// `P = L / (L + U)` and `dP/dx = 1 / (x (L + U))`, so the Newton step `(P - p) / (dP/dx)` is
/// `x (q L - p U)`, without the gamma function or cancellations within `L` and `U`.
fn refine_quantile<T: MomTropFloat>(
    a: &T,
    p: &T,
    q: &T,
    estimate: f64,
    max_n_iter: usize,
) -> Result<T, GammaError> {
    let zero = a.zero();
    let one = a.one();
    let two = a.from_isize(2);

    // The continued fraction converges slowly for small `x`. There, `L + U` follows from its value
    // at a larger argument, because `(L + U) x^a exp(-x)` is the constant gamma function.
    let continued_fraction_start = a.ref_add(&one);
    let reference = a.ref_add(&a.from_isize(32));
    let reference_sum = scaled_lower_gamma(a, &reference)? + scaled_upper_gamma(a, &reference)?;

    // For small `x`, P(a, x) is close to x^a / gamma(a + 1). Its solution can underflow binary64.
    let leading_term =
        (reference_sum.ref_mul(a) * p * reference.ref_neg().exp()).powf(&a.inv()) * &reference;
    let mut x = if leading_term > zero && leading_term < a.from_f64(2.0_f64.powi(-20)) {
        leading_term
    } else if leading_term > zero && estimate.is_finite() && estimate > 0.0 {
        a.from_f64(estimate)
    } else {
        return Err(GammaError {});
    };
    let mut relative_step = one.clone();
    for _ in 0..max_n_iter {
        let lower = scaled_lower_gamma(a, &x)?;
        let newton_step = if x < continued_fraction_start {
            let sum = reference.ref_div(&x).powf(a) * x.ref_sub(&reference).exp() * &reference_sum;
            (lower - sum * p) * &x
        } else {
            (lower * q - scaled_upper_gamma(a, &x)? * p) * &x
        };

        // Include the second derivative of P close to the solution, as the estimate does.
        let curvature = (a.ref_sub(&one) - &x) / (two.ref_mul(&x));
        let correction = newton_step.ref_mul(&curvature);
        let step = if correction.abs() < a.from_f64(0.125) {
            newton_step * (correction + &one)
        } else {
            newton_step
        };

        let next = x.ref_sub(&step);
        x = if next > zero { next } else { x / &two };

        // The next step would change `x` by less than the square of this relative step.
        relative_step = (step / &x).abs();
        let next_step_bound = relative_step.ref_mul(&relative_step) * &x;
        if x.ref_add(&next_step_bound) == x {
            return Ok(x);
        }
    }

    // Accept rounding noise of types without a uniform relative precision.
    if relative_step < a.from_f64(f64::EPSILON) {
        Ok(x)
    } else {
        Err(GammaError {})
    }
}

/// Lower incomplete gamma function divided by `x^a exp(-x)`, from its power series
/// `1/a + x/(a (a+1)) + x^2/(a (a+1) (a+2)) + ...`.
fn scaled_lower_gamma<T: MomTropFloat>(a: &T, x: &T) -> Result<T, GammaError> {
    let one = a.one();
    let mut denominator = a.clone();
    let mut term = a.inv();
    let mut sum = term.clone();

    for _ in 0..MAX_EXPANSION_TERMS {
        denominator += &one;
        term = term * x / &denominator;
        let next = sum.ref_add(&term);
        if next == sum {
            return Ok(sum);
        }
        sum = next;
    }

    Err(GammaError {})
}

/// Upper incomplete gamma function divided by `x^a exp(-x)` for `x >= a + 1`, from the continued
/// fraction `1/(x+1-a - 1 (1-a)/(x+3-a - 2 (2-a)/(x+5-a - ...)))` with Steed's algorithm.
fn scaled_upper_gamma<T: MomTropFloat>(a: &T, x: &T) -> Result<T, GammaError> {
    let one = a.one();
    let two = a.from_isize(2);
    let mut index = a.zero();
    let mut denominator = x.ref_sub(a) + &one;
    let mut ratio = denominator.inv();
    let mut term = ratio.clone();
    let mut sum = ratio.clone();

    for _ in 0..MAX_EXPANSION_TERMS {
        index += &one;
        denominator += &two;
        let numerator = a.ref_sub(&index) * &index;
        ratio = (numerator * &ratio + &denominator).inv();
        term *= &(denominator.ref_mul(&ratio) - &one);
        let next = sum.ref_add(&term);
        if next == sum {
            return Ok(sum);
        }
        sum = next;
    }

    Err(GammaError {})
}

/// Compute the inverse lower gamma function in binary64, see [`inverse_gamma_lr`].
///
/// Returns NaN if the computation fails.
#[inline]
pub fn inverse_gamma_lr_impl(a: f64, p: f64, max_n_iter: usize, epsilon_tolerance: f64) -> f64 {
    estimate_quantile(a, p, 1.0 - p, max_n_iter, epsilon_tolerance)
}

/// Binary64 quantile at probability `p`. `q` is `1 - p`, which `p` cannot resolve in the upper tail.
fn estimate_quantile(a: f64, p: f64, q: f64, max_n_iter: usize, epsilon_tolerance: f64) -> f64 {
    // this algorithm is taken from https://dl.acm.org/doi/pdf/10.1145/22721.23109

    // get an estimate for x0 to start newton iterations.
    if (1.0 - 1.0e-8..=1.0 + 1.0e-8).contains(&a) {
        return -q.ln();
    }

    let gamma_a = gamma(a);
    let b = q * gamma_a;
    let c = 0.577_215_664_901_532_9;

    let mut x0 = 0.5;
    if a < 1.0 {
        if b > 0.6 || (b >= 0.45 && a >= 0.3) {
            let u = if b * q > 10e-8 {
                (p * gamma(a + 1.0)).powf(a.recip())
            } else {
                (-q / a - c).exp()
            };
            x0 = u / (1.0 - u / (a + 1.0));
        } else if a < 0.3 && (0.35..=0.6).contains(&b) {
            let t = (-c - b).exp();
            let u = t * t.exp();
            x0 = t * u.exp();
        } else if (0.15..=0.35).contains(&b) || ((0.15..0.45).contains(&b) && a >= 0.3) {
            let y = -b.ln();
            let u = y - (1.0 - a) * y.ln();
            x0 = y - (1.0 - a) * y.ln() - (1.0 + (1.0 - a) / (1.0 + u)).ln();
        } else if 0.01 < b && b < 0.15 {
            let y = -b.ln();
            let u = y - (1.0 - a) * y.ln();
            x0 = y
                - (1.0 - a) * u.ln()
                - ((u * u + 2.0 * (3.0 - a) * u + (2.0 - a) * (3.0 - a))
                    / (u * u + (5.0 - a) * u + 2.0))
                    .ln();
        } else if b <= 0.01 {
            let y = -b.ln();
            let c1 = (a - 1.0) * y.ln();
            let c2 = (a - 1.0) * (1.0 + c1);
            let c3 = (a - 1.0) * (-0.5 * c1 * c1 + (a - 2.0) * c1 + (3.0 * a - 5.0) * 0.5);
            let c4 = (a - 1.0)
                * (1.0 / 3.0 * c1 * c1 * c1 - (3.0 * a - 5.0) * 0.5 * c1 * c1
                    + (a * a - 6.0 * a + 7.0) * c1
                    + (11.0 * a * a - 46.0 * a + 47.0) / 6.0);
            let c5 = (a - 1.0)
                * (-0.25 * c1 * c1 * c1 * c1
                    + (11.0 * a - 7.0) / 6.0 * c1 * c1 * c1
                    + (-3.0 * a * a - 13.0) * c1 * c1
                    + (2.0 * a * a * a - 25.0 * a * a + 72.0 * a - 61.0) * 0.5 * c1
                    + (25.0 * a * a * a - 195.0 * a * a + 477.0 * a - 379.0) / 12.0);
            x0 = y + c1 + c2 / (y) + c3 / (y * y) + c4 / (y * y * y) + c5 / (y * y * y * y);

            if b <= 1.0e-28 {
                return x0;
            }
        }
    } else {
        let (pref, tau) = if p < 0.5 { (-1.0, p) } else { (1.0, q) };
        let t = (-2.0 * tau.ln()).sqrt();

        let a_0 = 3.31125922108741;
        let a_1 = 11.6616720288968;
        let a_2 = 4.28342155967104;
        let a_3 = 0.213623493715853;

        let b_1 = 6.61053765625462;
        let b_2 = 6.40691597760039;
        let b_3 = 1.27364489782223;
        let b_4 = 3.611_708_101_884_203e-2;

        let t2 = t * t;
        let t3 = t2 * t;
        let t4 = t3 * t;

        let numerator = a_0 + a_1 * t + a_2 * t2 + a_3 * t3;
        let denominator = 1.0 + b_1 * t + b_2 * t2 + b_3 * t3 + b_4 * t4;

        let s = pref * (t - numerator / denominator);
        let s2 = s * s;
        let s3 = s * s2;
        let s4 = s * s3;
        let s5 = s * s4;

        let a_sqrt = a.sqrt();

        let w = a + s * a_sqrt + (s2 - 1.0) / 3.0 + (s3 - 7.0 * s) / (36.0 * a_sqrt)
            - (3.0 * s4 + 7.0 * s2 - 16.0) / (810.0 * a)
            + (9.0 * s5 + 256.0 * s3 - 433.0 * s) / (38880.0 * a * a_sqrt);

        if a >= 500.0 && (1.0 - w / a).abs() < 1.0e-6 {
            return w;
        } else if p > 0.5 {
            if w < 3.0 * a {
                x0 = w;
            } else {
                let d = 2f64.max(a * (a - 1.0));
                if b > 10f64.powf(-d) {
                    let u = -b.ln() + (a - 1.0) * w.ln() - (1.0 + (1.0 - a) / (1.0 + w)).ln();
                    x0 = -b.ln() + (a - 1.0) * u.ln() - (1.0 + (1.0 - a) / (1.0 + u)).ln();
                } else {
                    let y = -b.ln();
                    let c1 = (a - 1.0) * y.ln();
                    let c2 = (a - 1.0) * (1.0 + c1);
                    let c3 = (a - 1.0) * (-0.5 * c1 * c1 + (a - 2.0) * c1 + (3.0 * a - 5.0) * 0.5);
                    let c4 = (a - 1.0)
                        * (1.0 / 3.0 * c1 * c1 * c1 - (3.0 * a - 5.0) * 0.5 * c1 * c1
                            + (a * a - 6.0 * a + 7.0) * c1
                            + (11.0 * a * a - 46.0 * a + 47.0) / 6.0);
                    let c5 = (a - 1.0)
                        * (-0.25 * c1 * c1 * c1 * c1
                            + (11.0 * a - 7.0) / 6.0 * c1 * c1 * c1
                            + (-3.0 * a * a - 13.0) * c1 * c1
                            + (2.0 * a * a * a - 25.0 * a * a + 72.0 * a - 61.0) * 0.5 * c1
                            + (25.0 * a * a * a - 195.0 * a * a + 477.0 * a - 379.0) / 12.0);
                    x0 = y + c1 + c2 / (y) + c3 / (y * y) + c4 / (y * y * y) + c5 / (y * y * y * y);
                }
            }
        } else {
            // this part is heavily simplified from the paper, if any issues occur this estimate
            // will need more refinement.
            let v = (p * gamma(a + 1.0)).ln();
            x0 = ((v + w) / a).exp();
        }
    }

    // start iteration
    let mut x_n = x0;
    for _ in 0..max_n_iter {
        let r = x_n.powf(a - 1.0) * (-x_n).exp() / gamma_a;
        if x_n <= 0. {
            x_n = 1.0e-16;
        }
        // For example if gamma(a) overflows. The incomplete gamma functions panic in this case.
        if !x_n.is_finite() {
            return f64::NAN;
        }

        let err = if p <= 0.5 {
            gamma_lr(a, x_n) - p
        } else {
            -(gamma_ur(a, x_n) - q)
        };

        if err.abs() < epsilon_tolerance * f64::EPSILON {
            return x_n;
        }

        let t_n = err / r;

        let w_n = (a - 1.0 - x_n) / 2.0;

        let h_n = if t_n.abs() <= 0.1 && (w_n * t_n).abs() <= 0.1 {
            t_n + w_n * t_n * t_n
        } else {
            t_n
        };

        x_n -= h_n;
    }

    x_n
}

#[cfg(test)]
mod tests {
    use rug::Float;
    use statrs::function::gamma::gamma_lr;

    use crate::assert_approx_eq;
    use crate::test_float::TestFloat;

    use super::{GammaError, inverse_gamma_lr};

    const NITER_FOR_TEST: usize = 50;
    const EPSILON_TOLERANCE: f64 = 5.0;
    const TOLERANCE: f64 = 1.0e-14;

    #[test]
    fn test_1() {
        let omega = 1.;

        for p in [0.1, 0.3, 0.5, 0.7, 0.9] {
            let inverse_lower_gamma =
                inverse_gamma_lr(&omega, &p, NITER_FOR_TEST, &EPSILON_TOLERANCE).unwrap();
            assert_approx_eq(&(gamma_lr(omega, inverse_lower_gamma)), &p, &TOLERANCE);
        }
    }

    #[test]
    fn test_half() {
        let omega = 0.5;
        for p in [0.1, 0.3, 0.5, 0.7, 0.9] {
            let inverse_lower_gamma =
                inverse_gamma_lr(&omega, &p, NITER_FOR_TEST, &EPSILON_TOLERANCE).unwrap();
            assert_approx_eq(&(gamma_lr(omega, inverse_lower_gamma)), &p, &TOLERANCE);
        }
    }

    #[test]
    fn test_2() {
        let omega = 2.0;
        for p in [0.1, 0.3, 0.5, 0.7, 0.9] {
            let inverse_lower_gamma =
                inverse_gamma_lr(&omega, &p, NITER_FOR_TEST, &EPSILON_TOLERANCE).unwrap();
            assert_approx_eq(&(gamma_lr(omega, inverse_lower_gamma)), &p, &TOLERANCE);
        }
    }

    #[test]
    fn test_10() {
        let omega = 10.0;
        for p in [0.1, 0.3, 0.5, 0.7, 0.9] {
            let inverse_lower_gamma =
                inverse_gamma_lr(&omega, &p, NITER_FOR_TEST, &EPSILON_TOLERANCE).unwrap();
            assert_approx_eq(&(gamma_lr(omega, inverse_lower_gamma)), &p, &TOLERANCE);
        }
    }

    /// Relative error of the quantile `x`, from MPFR's incomplete gamma function.
    fn relative_error(a: &Float, p: &Float, x: &Float) -> f64 {
        // Resolve the upper tail of `p` and the cancellation in `q - upper / gamma`.
        let precision = 3 * p.prec() + 200;
        let wide = |value: &Float| Float::with_val(precision, value);
        let (a, x) = (wide(a), wide(x));
        let gamma = a.clone().gamma();
        let q = 1 - wide(p);
        let error = q - a.clone().gamma_inc(&x) / &gamma;
        // x dP/dx
        let slope = (a * x.clone().ln() - x).exp() / gamma;
        Float::with_val(precision, error / slope).abs().to_f64()
    }

    #[test]
    fn test_quantile_has_the_precision_of_its_type() {
        for precision in [64, 113, 400] {
            let tolerance = 2.0_f64.powi(16 - precision as i32);
            for a in [
                0.05,
                0.3,
                0.5,
                1.0,
                1.0 + 1.0e-9,
                1.5,
                2.0,
                3.7,
                10.0,
                60.0,
                150.0,
            ] {
                for p in [
                    1.0e-20,
                    1.0e-6,
                    0.01,
                    0.1,
                    0.3,
                    0.5,
                    0.7,
                    0.9,
                    0.999,
                    1.0 - 1.0e-12,
                ] {
                    let a = TestFloat::new(precision, a);
                    // Not representable in binary64.
                    let p = TestFloat(
                        TestFloat::new(precision, p).0
                            * (1 - TestFloat::new(precision, 1.0e-3).0 / 7),
                    );
                    let tolerance_in_p = TestFloat::new(precision, EPSILON_TOLERANCE);
                    let x = inverse_gamma_lr(&a, &p, NITER_FOR_TEST, &tolerance_in_p).unwrap();
                    let error = relative_error(&a.0, &p.0, &x.0);
                    assert!(
                        error < tolerance,
                        "precision {precision}, a {}, p {}: relative error {error:e}",
                        a.0,
                        p.0
                    );
                }
            }
        }
    }

    #[test]
    fn test_quantile_resolves_probabilities_that_binary64_rounds_to_one() {
        let precision = 113;
        for exponent in [-60, -90, -110] {
            let p = TestFloat(1 - TestFloat::new(precision, 2.0_f64.powi(exponent)).0);
            assert_eq!(p.0.to_f64(), 1.0);
            for a in [0.5, 1.0, 1.5, 7.5] {
                let a = TestFloat::new(precision, a);
                let tolerance_in_p = TestFloat::new(precision, EPSILON_TOLERANCE);
                let x = inverse_gamma_lr(&a, &p, NITER_FOR_TEST, &tolerance_in_p).unwrap();
                let error = relative_error(&a.0, &p.0, &x.0);
                assert!(
                    error < 2.0_f64.powi(-97),
                    "a {}, p = 1 - 2^{exponent}: relative error {error:e}",
                    a.0
                );
            }
        }
    }

    #[test]
    fn test_overflowing_gamma_function_is_an_error() {
        for p in [0.1, 0.9] {
            let result = inverse_gamma_lr(&600.0, &p, NITER_FOR_TEST, &EPSILON_TOLERANCE);
            assert_eq!(result, Err(GammaError {}));
        }
    }

    #[test]
    fn test_probability_must_be_inside_the_open_unit_interval() {
        for p in [0.0, 1.0, -0.5, 1.5, f64::NAN, f64::INFINITY] {
            assert_eq!(
                inverse_gamma_lr(&1.5, &p, NITER_FOR_TEST, &EPSILON_TOLERANCE),
                Err(GammaError {})
            );
            let [a, p, tolerance] =
                [1.5, p, EPSILON_TOLERANCE].map(|value| TestFloat::new(113, value));
            assert_eq!(
                inverse_gamma_lr(&a, &p, NITER_FOR_TEST, &tolerance),
                Err(GammaError {})
            );
        }
    }
}
