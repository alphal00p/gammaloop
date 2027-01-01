use std::ops::Range;

use statrs::consts::EULER_MASCHERONI;
use statrs::function::gamma::{gamma, gamma_lr, gamma_ur};
use thiserror::Error;

use crate::float::{MomTropFloat, is_finite};

/// Bound on the terms of the expansions of the incomplete gamma functions. Converging needs about
/// a hundred terms in quadruple precision and up to some ten thousand at 1000 bits.
const MAX_EXPANSION_TERMS: usize = 200_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("the inverse of the incomplete gamma function could not be computed")]
/// Error type for when sampling from the gamma distribution has failed.
pub struct GammaError {}

/// Largest error of the binary64 iteration, relative to the quantile, at which its result is kept.
///
/// This applies to the remaining step and to the rounding error of the residual. The tolerance of
/// the residual is absolute, so a small residual alone does not show that the quantile is accurate.
const MAX_RELATIVE_ERROR: f64 = 1.0e-12;

/// Arguments that the binary64 iteration accepts. The incomplete gamma functions of `statrs` panic
/// for infinite arguments and treat arguments below about 1e-15 as zero.
const BINARY64_QUANTILES: Range<f64> = 1.0e-14..f64::INFINITY;

/// Largest shape for which [`leading_quantile`] is used. Larger shapes do not amplify rounding
/// errors much.
const MAX_LEADING_SHAPE: f64 = 1.0 / 64.0;

/// Coefficients `(-1)^k zeta(k) / k` of the Taylor series of `ln(gamma(1 + a))` for `k` from 2 to 8.
/// The coefficient of `a` is minus [`EULER_MASCHERONI`]. At [`MAX_LEADING_SHAPE`], the remainder is
/// less than `1e-15 a`.
const LN_GAMMA_COEFFICIENTS: [f64; 7] = [
    0.822_467_033_424_113_2,
    -0.400_685_634_386_531_43,
    0.270_580_808_427_784_54,
    -0.207_385_551_028_673_98,
    0.169_557_176_997_408_2,
    -0.144_049_896_768_846_1,
    0.125_509_669_524_743_04,
];

/// Compute the inverse lower gamma function. Used to sample from the gamma distribution by the inverse CDF method.
///
/// Returns the `x` for which the regularized lower incomplete gamma function `P(a, x)` equals `p`,
/// for `a > 0` and `p` strictly between zero and one. The result has the precision of `T` and is
/// positive and finite.
///
/// Binary64 has closed forms for `a = 1` and for tiny quantiles of small `a`. Otherwise, a
/// binary64 iteration first takes at most `max_n_iter` steps. It converges once its error in `p`
/// is below `epsilon_tolerance` times [`f64::EPSILON`] and both its remaining step and the rounding
/// error of the probability are negligible for the quantile. If it does not converge, or if `T`
/// resolves more than binary64, a second iteration starts from its result. This one also takes at
/// most `max_n_iter` steps and only converges to the precision of `T`, whatever the value of
/// `epsilon_tolerance`.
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
/// Returns `Err` if `a` is not positive, if `p` is not strictly between zero and one or if the
/// iterations do not converge within `max_n_iter` steps. The gamma function of `a` must not
/// overflow binary64, which limits `a` to slightly less than 170, and the quantile must not
/// underflow `T`.
pub fn inverse_gamma_lr<T: MomTropFloat>(
    a: &T,
    p: &T,
    max_n_iter: usize,
    epsilon_tolerance: &T,
) -> Result<T, GammaError> {
    let one = a.one();
    let binary64_a = a.to_f64();
    let is_valid = a > &a.zero() && p > &a.zero() && p < &one;
    if !(is_valid && gamma(binary64_a).is_finite()) {
        return Err(GammaError {});
    }

    // Half of the spacing of binary64 at one, which every type with more mantissa bits resolves.
    let resolves_more_than_binary64 = one.ref_add(&a.from_f64(f64::EPSILON / 2.0)) != one;
    let binary64_p = p.to_f64();
    let q = one - p;
    let binary64_q = if resolves_more_than_binary64 {
        // Narrowing `p` first would lose the upper tail.
        q.to_f64()
    } else {
        1.0 - binary64_p
    };
    let estimate = estimate_quantile(
        binary64_a,
        binary64_p,
        binary64_q,
        max_n_iter,
        epsilon_tolerance.to_f64(),
    );

    let quantile = if resolves_more_than_binary64 {
        refine_quantile(a, p, &q, estimate.quantile, max_n_iter)?
    } else if estimate.converged {
        a.from_f64(estimate.quantile)
    } else {
        a.from_f64(refine_quantile(
            &binary64_a,
            &binary64_p,
            &binary64_q,
            estimate.quantile,
            max_n_iter,
        )?)
    };

    if is_positive_and_finite(&quantile) {
        Ok(quantile)
    } else {
        Err(GammaError {})
    }
}

fn is_positive_and_finite<T: MomTropFloat>(x: &T) -> bool {
    x > &x.zero() && is_finite(x)
}

/// Solve `P(a, x) = p` in `T` by a bracketed Newton iteration. `q` is `1 - p`. The iteration starts
/// from `estimate` if this is inside the initial bracket.
///
/// With the density `D(x) = x^a exp(-x) / gamma(a)` of `ln(x)`, the functions `L = P / D` and
/// `U = Q / D` have no large or small factors. The iteration solves `ln(P / p) = 0` or, in the
/// upper half, `ln(Q / q) = 0` for `ln(x)`. The derivatives of the logarithms are `1 / L` and
/// `-1 / U`. They are nearly linear in the tails, and concave, so that the Newton steps overshoot
/// at most once.
///
/// The powers `x^a` and `p^(1/a)` only enter through their logarithms, because they can overflow or
/// underflow although the quantile does not.
fn refine_quantile<T: MomTropFloat>(
    a: &T,
    p: &T,
    q: &T,
    estimate: f64,
    max_n_iter: usize,
) -> Result<T, GammaError> {
    let one = a.one();
    let two = a.from_isize(2);
    let three = a.from_isize(3);
    let gamma_functions = ScaledIncompleteGamma::new(a)?;
    let ln_p = p.ln();

    // The logarithm of the solution of x^a / gamma(a + 1) = p, which approximates the lower tail.
    // It is a lower bound of the quantile, because `P` is smaller than its leading term.
    let ln_leading_term = if a < &one {
        // Without the factor gamma(a + 1)^(1/a), which is between exp(-0.58) and one. Its
        // logarithm is a difference of much larger numbers for small `a`.
        ln_p.ref_div(a)
    } else {
        (gamma_functions.gamma.ref_mul(a).ln() + &ln_p) / a + &gamma_functions.ln_reference
    };
    let leading_term = ln_leading_term.exp();

    // Leave room for the omitted factor and for rounding.
    let mut lower_bound = ln_leading_term.ref_sub(&one);
    let is_lower_tail = &leading_term.ref_mul(&three) <= a;
    let mut upper_bound = if is_lower_tail {
        // From P(a, x) > x^a exp(-x) / gamma(a + 1).
        ln_leading_term.ref_add(&three.ln())
    } else {
        // From the Chernoff bound Q(a, x) <= (x / a)^a exp(a - x).
        (a.ref_sub(&q.ln()) * &two).ln()
    };
    if upper_bound.exp() == a.zero() {
        // The quantile underflows.
        return Err(GammaError {});
    }

    let ln_estimate = is_positive_and_finite(&estimate).then(|| a.from_f64(estimate).ln());
    let mut ln_x = match ln_estimate {
        Some(ln_estimate) if ln_estimate > lower_bound && ln_estimate < upper_bound => ln_estimate,
        // Include the next term of the expansion of `P`.
        _ if is_lower_tail => leading_term / &a.ref_add(&one) + &ln_leading_term,
        _ => mean(&lower_bound, &upper_bound),
    };

    // Whether rounding to `T` loses a relative change. 1/3 has a full mantissa: types without a
    // uniform relative precision, such as double-double numbers, resolve much smaller changes of
    // round values.
    let third = three.inv();
    let is_negligible = |relative_change: &T| third.ref_mul(relative_change) + &third == third;

    // The smaller probability determines the quantile accurately.
    let solves_for_p = p <= q;
    for _ in 0..max_n_iter {
        let x = ln_x.exp();
        let ln_weight = gamma_functions.ln_weight(&ln_x, &x);
        // `L` or `U`, and the Newton step of `ln(x)`.
        let (scaled_tail, step) = if solves_for_p {
            let lower = scaled_lower_gamma(a, &x)?;
            let ln_ratio = lower.ref_div(&gamma_functions.gamma).ln() - &ln_p + &ln_weight;
            let step = -(ln_ratio * &lower);
            (lower, step)
        } else {
            let upper = gamma_functions.scaled_upper(&ln_x, &x)?;
            let ln_ratio = (upper.ref_div(&gamma_functions.gamma) / q).ln() + &ln_weight;
            let step = ln_ratio * &upper;
            (upper, step)
        };
        let next = ln_x.ref_add(&step);

        // The second-order terms bound the error of `next` and of the probability there.
        let inverse_tail = scaled_tail.inv();
        let curvature = x.ref_sub(a).abs() + &inverse_tail;
        let quantile_error = step.ref_mul(&step) * &curvature;
        let probability_error = quantile_error.ref_mul(&inverse_tail);
        if is_negligible(&quantile_error) && is_negligible(&probability_error) {
            return Ok(next.exp());
        }

        if step > a.zero() {
            lower_bound = ln_x;
        } else {
            upper_bound = ln_x;
        }
        ln_x = if next > lower_bound && next < upper_bound {
            next
        } else {
            // Also taken if `next` is NaN.
            mean(&lower_bound, &upper_bound)
        };
    }

    Err(GammaError {})
}

fn mean<T: MomTropFloat>(x: &T, y: &T) -> T {
    x.ref_add(y) / x.from_isize(2)
}

/// Incomplete gamma functions of one shape `a`, without the factor `x^a exp(-x)`.
///
/// Powers are taken relative to a reference point `r` above `a`, where the expansions of both
/// incomplete gamma functions converge fast.
struct ScaledIncompleteGamma<'a, T> {
    shape: &'a T,
    /// `ln(r)`
    ln_reference: T,
    /// `gamma(a) / r^a`, in the precision of `T`.
    gamma: T,
    /// For `a < 1`, `(gamma(a) - r^a / a) / r^a`. The difference to `gamma` diverges for small `a`.
    gamma_without_pole: Option<T>,
}

impl<'a, T: MomTropFloat> ScaledIncompleteGamma<'a, T> {
    fn new(shape: &'a T) -> Result<Self, GammaError> {
        let reference = shape.ref_add(&shape.from_isize(32));
        let weight = reference.ref_neg().exp();
        let upper = scaled_upper_gamma(shape, &reference)?;
        let gamma_without_pole = if shape < &shape.one() {
            let correction = lower_gamma_correction(shape, &reference)?;
            Some(upper.ref_sub(&correction) * &weight)
        } else {
            None
        };
        Ok(Self {
            shape,
            ln_reference: reference.ln(),
            gamma: (scaled_lower_gamma(shape, &reference)? + &upper) * &weight,
            gamma_without_pole,
        })
    }

    /// Return `ln((x / r)^a exp(-x))`.
    fn ln_weight(&self, ln_x: &T, x: &T) -> T {
        ln_x.ref_sub(&self.ln_reference) * self.shape - x
    }

    /// Upper incomplete gamma function divided by `x^a exp(-x)`.
    fn scaled_upper(&self, ln_x: &T, x: &T) -> Result<T, GammaError> {
        // The continued fraction converges slowly for small `x`.
        if x >= &self.shape.ref_add(&self.shape.one()) {
            return scaled_upper_gamma(self.shape, x);
        }
        let Some(gamma_without_pole) = &self.gamma_without_pole else {
            let inverse_density = self.ln_weight(ln_x, x).ref_neg().exp() * &self.gamma;
            return Ok(inverse_density - scaled_lower_gamma(self.shape, x)?);
        };

        // Both gamma(a) and the lower incomplete gamma function diverge as 1/a. Their difference
        // is the sum of the remainders and of (r^a - x^a) / a.
        let ln_ratio = self.ln_reference.ref_sub(ln_x);
        let exponent = ln_ratio.ref_mul(self.shape);
        let pole_difference = relative_exp_m1(&exponent)? * &ln_ratio;
        let scaled_gamma = exponent.exp() * gamma_without_pole + &pole_difference;
        Ok(scaled_gamma * x.exp() + lower_gamma_correction(self.shape, x)?)
    }
}

/// Return `(exp(x) - 1) / x` for `x >= 0` without cancellation.
fn relative_exp_m1<T: MomTropFloat>(x: &T) -> Result<T, GammaError> {
    let one = x.one();
    if x > &one {
        return Ok((x.exp() - &one) / x);
    }

    let mut denominator = one.clone();
    let mut term = one.clone();
    let mut sum = one.clone();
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

/// Return `exp(x) / a` minus the lower incomplete gamma function divided by `x^a exp(-x)`.
///
/// This is the sum of `x^n / n! (1 - n! / ((a+1) ... (a+n))) / a` over `n >= 1`. It has only
/// positive terms and is finite for small `a`.
fn lower_gamma_correction<T: MomTropFloat>(a: &T, x: &T) -> Result<T, GammaError> {
    let one = a.one();
    let mut index = a.zero();
    // x^n / n!
    let mut power = one.clone();
    // n! / ((a+1) ... (a+n)), and its difference to one divided by `a`.
    let mut product = one.clone();
    let mut coefficient = a.zero();
    let mut sum = a.zero();

    for _ in 0..MAX_EXPANSION_TERMS {
        index += &one;
        let inverse_denominator = a.ref_add(&index).inv();
        coefficient += &product.ref_mul(&inverse_denominator);
        product = product * &index * &inverse_denominator;
        power = power * x / &index;
        let next = power.ref_mul(&coefficient) + &sum;
        if next == sum {
            return Ok(sum);
        }
        sum = next;
    }

    Err(GammaError {})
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
    inverse_gamma_lr(&a, &p, max_n_iter, &epsilon_tolerance).unwrap_or(f64::NAN)
}

/// Result of the binary64 iteration.
struct QuantileEstimate {
    quantile: f64,
    /// Whether `quantile` has the precision of binary64. Otherwise, it can be any number or NaN.
    converged: bool,
}

/// Binary64 quantile at probability `p`. `q` is `1 - p`, which `p` cannot resolve in the upper tail.
fn estimate_quantile(
    a: f64,
    p: f64,
    q: f64,
    max_n_iter: usize,
    epsilon_tolerance: f64,
) -> QuantileEstimate {
    // P(1, x) = 1 - exp(-x). Each form is accurate in its half.
    let exponential_quantile = if p < 0.5 { -(-p).ln_1p() } else { -q.ln() };
    if a == 1.0 {
        return QuantileEstimate {
            quantile: exponential_quantile,
            converged: true,
        };
    }

    if let Some(quantile) = leading_quantile(a, p) {
        return QuantileEstimate {
            quantile,
            converged: true,
        };
    }

    let mut x_n = if (1.0 - 1.0e-8..=1.0 + 1.0e-8).contains(&a) {
        exponential_quantile
    } else {
        initial_estimate(a, p, q)
    };
    let gamma_a = gamma(a);
    for _ in 0..max_n_iter {
        if !BINARY64_QUANTILES.contains(&x_n) {
            break;
        }
        let r = x_n.powf(a - 1.0) * (-x_n).exp() / gamma_a;
        // The power can overflow for large `a`, which would make the step vanish.
        if !r.is_finite() {
            break;
        }

        let err = if p <= 0.5 {
            gamma_lr(a, x_n) - p
        } else {
            -(gamma_ur(a, x_n) - q)
        };

        let t_n = err / r;

        if err.abs() < epsilon_tolerance * f64::EPSILON {
            // Binary64 does not resolve a smaller residual.
            let rounding_step = probability_rounding_error(a, x_n, p, q, gamma_a) / r;
            return QuantileEstimate {
                quantile: x_n,
                converged: t_n.abs().max(rounding_step) <= MAX_RELATIVE_ERROR * x_n,
            };
        }

        let w_n = (a - 1.0 - x_n) / 2.0;

        let h_n = if t_n.abs() <= 0.1 && (w_n * t_n).abs() <= 0.1 {
            t_n + w_n * t_n * t_n
        } else {
            t_n
        };

        x_n -= h_n;
    }

    QuantileEstimate {
        quantile: x_n,
        converged: false,
    }
}

/// Solution `(p gamma(a + 1))^(1/a)` of `x^a / gamma(a + 1) = p`, if `a` is small and this is the
/// quantile up to rounding.
///
/// `P(a, x)` is this leading term times `1 - O(a x)`. A rounding error of a probability changes the
/// quantile by up to `1/a` times as much. Here, only the one of `ln(p)` is amplified, by `1/a`, to
/// less than `ln(1/x)` units in the last place of the quantile.
fn leading_quantile(a: f64, p: f64) -> Option<f64> {
    if a > MAX_LEADING_SHAPE {
        return None;
    }
    let ln_p = p.ln();
    let ln_power = ln_p / a;
    let division_error = (-ln_power).mul_add(a, ln_p) / a;
    // ln(gamma(a + 1)) / a
    let ln_gamma_factor = LN_GAMMA_COEFFICIENTS
        .iter()
        .rev()
        .fold(0.0, |sum, coefficient| (sum + coefficient) * a)
        - EULER_MASCHERONI;
    let quantile = ln_power.exp() * (division_error + ln_gamma_factor).exp();
    (quantile < f64::EPSILON / 4.0).then_some(quantile)
}

/// Estimate of the rounding error of the smaller one of the probabilities `p` and `q` at `x`, as
/// computed by `statrs`.
fn probability_rounding_error(a: f64, x: f64, p: f64, q: f64, gamma_a: f64) -> f64 {
    // `statrs` expands the lower function here and the upper one elsewhere. It subtracts the result
    // from one to get the other function, which loses the relative precision of a small result.
    let expands_lower_function = x <= 1.0 || x <= a;
    let solves_for_p = p <= 0.5;
    let magnitude = if expands_lower_function == solves_for_p {
        p.min(q)
    } else {
        1.0
    };
    // The terms in the exponent of x^a exp(-x) / gamma(a).
    let exponent_terms = (a * x.ln()).abs() + x + gamma_a.ln().abs();
    f64::EPSILON * (1.0 + exponent_terms) * magnitude
}

/// Starting point of the binary64 iteration.
fn initial_estimate(a: f64, p: f64, q: f64) -> f64 {
    // this algorithm is taken from https://dl.acm.org/doi/pdf/10.1145/22721.23109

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

        if p > 0.5 {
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

    x0
}

#[cfg(test)]
mod tests {
    use std::f64::consts::FRAC_PI_4;

    use rug::Float;
    use rug::ops::Pow;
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

    #[test]
    fn test_binary64_quantiles_are_accurate_in_both_tails() {
        for a in [0.05, 0.5, 0.9, 1.0, 1.0 + 1.0e-9, 1.5, 7.5, 50.0, 165.0] {
            for p in [
                1.0e-100,
                1.0e-20,
                1.0e-12,
                1.0e-6,
                0.1,
                0.5,
                0.9,
                1.0 - 1.0e-12,
                1.0 - f64::EPSILON / 2.0,
            ] {
                // The quantile, which is close to p^(1/a), underflows.
                if a == 0.05 && p < 1.0e-15 {
                    continue;
                }
                let x = inverse_gamma_lr(&a, &p, NITER_FOR_TEST, &EPSILON_TOLERANCE).unwrap();
                let error = relative_error(
                    &Float::with_val(53, a),
                    &Float::with_val(53, p),
                    &Float::with_val(53, x),
                );
                assert!(error < 2.0e-12, "a {a}, p {p}: relative error {error:e}");
            }
        }
    }

    #[test]
    fn test_binary64_quantiles_of_small_shapes_are_accurate() {
        // The first two shapes are 0.001 and the degree of divergence of a bubble with weights 1
        // and 0.501. The closed form of tiny quantiles does not apply to those with a larger
        // tolerance.
        for (a, p, tolerance) in [
            (0.001, 0.5, 1.0e-13),
            (1.0 + 0.501 - 1.5, 0.5, 1.0e-13),
            (0.001, 0.75, 1.0e-13),
            (0.001, 0.95, 1.0e-13),
            (0.001, 0.97, 1.0e-12),
            (1.0e-5, 0.9999, 1.0e-13),
            (0.01, 0.01, 1.0e-13),
            (0.015, 0.5, 1.0e-13),
            (0.016, 0.5, 1.0e-12),
        ] {
            let x = inverse_gamma_lr(&a, &p, NITER_FOR_TEST, &EPSILON_TOLERANCE).unwrap();
            let error = relative_error(
                &Float::with_val(53, a),
                &Float::with_val(53, p),
                &Float::with_val(53, x),
            );
            assert!(error < tolerance, "a {a}, p {p}: relative error {error:e}");
        }
    }

    #[test]
    fn test_small_shapes_do_not_converge_on_a_residual_that_rounds_to_zero() {
        // 1 - P(a, x) has hardly any significant digits here.
        let a = 2.0_f64.powi(-46);
        let p = 1.0 - 37.0 * 2.0_f64.powi(-53);
        let x = inverse_gamma_lr(&a, &p, NITER_FOR_TEST, &EPSILON_TOLERANCE).unwrap();
        assert_approx_eq(&x, &0.840_078_650_4, &1.0e-10);

        for a in [
            1.0e-300,
            1.0e-16,
            2.0_f64.powi(-46),
            1.0e-10,
            1.0e-5,
            1.0e-2,
        ] {
            for ulps in [1.0, 2.0, 37.0, 1.0e3, 1.0e6, 1.0e12] {
                let p = 1.0 - ulps * f64::EPSILON / 2.0;
                let Ok(x) = inverse_gamma_lr(&a, &p, NITER_FOR_TEST, &EPSILON_TOLERANCE) else {
                    // The quantile is close to exp(-q / a) and underflows.
                    assert!((1.0 - p) / a > 700.0, "a {a}, p {p}");
                    continue;
                };
                let error = relative_error(
                    &Float::with_val(53, a),
                    &Float::with_val(53, p),
                    &Float::with_val(53, x),
                );
                assert!(error < 2.0e-12, "a {a}, p {p}: relative error {error:e}");
            }
        }
    }

    #[test]
    fn test_representable_quantiles_do_not_overflow_or_underflow_intermediates() {
        for (a, p, expected) in [
            // gamma(a)^(1/a) overflows.
            (1.0 / 256.0, 0.5, 4.864_432_35e-78),
            // The inverse of P(a, x) and of the density of ln(x) overflow.
            (2.0, 1.0e-310, 2.0e-310_f64.sqrt()),
            // P(a, x) = x^a / gamma(a + 1) up to rounding.
            (0.5, 1.0e-150, 1.0e-300 * FRAC_PI_4),
        ] {
            let x = inverse_gamma_lr(&a, &p, NITER_FOR_TEST, &EPSILON_TOLERANCE).unwrap();
            assert_approx_eq(&x, &expected, &1.0e-8);
            let error = relative_error(
                &Float::with_val(53, a),
                &Float::with_val(53, p),
                &Float::with_val(53, x),
            );
            assert!(error < 2.0e-12, "a {a}, p {p}: relative error {error:e}");
        }

        let precision = 113;
        let [a, tolerance_in_p] =
            [1.0e-8, EPSILON_TOLERANCE].map(|value| TestFloat::new(precision, value));
        let p = TestFloat(1 - TestFloat::new(precision, 2.0_f64.powi(-80)).0);
        let x = inverse_gamma_lr(&a, &p, NITER_FOR_TEST, &tolerance_in_p).unwrap();
        assert_approx_eq(&x.0.to_f64(), &33.491_187, &1.0e-7);
        let error = relative_error(&a.0, &p.0, &x.0);
        assert!(error < 2.0_f64.powi(-97), "relative error {error:e}");
    }

    #[test]
    fn test_exponential_quantile_does_not_round_small_probabilities_to_zero() {
        // The solution of 1 - exp(-x) = p is p + p^2 / 2 + ...
        for p in [f64::MIN_POSITIVE, 1.0e-20, 1.0e-17] {
            let x = inverse_gamma_lr(&1.0, &p, NITER_FOR_TEST, &EPSILON_TOLERANCE).unwrap();
            assert_eq!(x, p);
        }
    }

    #[test]
    fn test_quantile_that_underflows_is_an_error() {
        // The quantile is close to p^(1/a) = 10^-2000.
        let result = inverse_gamma_lr(&0.01, &1.0e-20, NITER_FOR_TEST, &EPSILON_TOLERANCE);
        assert_eq!(result, Err(GammaError {}));
    }

    #[test]
    fn test_exhausted_iterations_are_an_error() {
        for (a, p) in [(1.0, 0.5), (2.5, 0.3), (50.0, 0.9)] {
            let [wide_a, wide_p, tolerance] =
                [a, p, EPSILON_TOLERANCE].map(|value| TestFloat::new(400, value));
            for max_n_iter in [0, 1] {
                assert_eq!(
                    inverse_gamma_lr(&wide_a, &wide_p, max_n_iter, &tolerance),
                    Err(GammaError {}),
                    "a {a}, p {p}, max_n_iter {max_n_iter}"
                );
            }
            let x = inverse_gamma_lr(&wide_a, &wide_p, NITER_FOR_TEST, &tolerance).unwrap();
            assert!(relative_error(&wide_a.0, &wide_p.0, &x.0) < 2.0_f64.powi(-384));
        }

        for (a, p, max_n_iter) in [(2.5, 0.3, 0), (0.1, 0.95, 1)] {
            assert_eq!(
                inverse_gamma_lr(&a, &p, max_n_iter, &EPSILON_TOLERANCE),
                Err(GammaError {}),
                "a {a}, p {p}, max_n_iter {max_n_iter}"
            );
        }
    }

    /// Relative error of the quantile `x`, from MPFR's incomplete gamma function.
    fn relative_error(a: &Float, p: &Float, x: &Float) -> f64 {
        // Resolve both tails of `p` and the cancellation in `q - upper / gamma`.
        let lower_tail = p.get_exp().map_or(0, i32::unsigned_abs);
        let precision = 3 * p.prec() + 200 + lower_tail;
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
        for precision in [54, 56, 60, 64, 113, 400] {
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
    fn test_types_slightly_wider_than_binary64_keep_their_precision() {
        let precision = 56;
        let a = TestFloat::new(precision, 1.0);
        let p = TestFloat(1 - TestFloat::new(precision, 2.0_f64.powi(-55)).0);
        assert_eq!(p.0.to_f64(), 1.0);
        let tolerance_in_p = TestFloat::new(precision, EPSILON_TOLERANCE);
        let x = inverse_gamma_lr(&a, &p, NITER_FOR_TEST, &tolerance_in_p).unwrap();
        // -ln(2^-55)
        let expected = Float::with_val(precision, 2).ln() * 55;
        assert_approx_eq(
            &x,
            &TestFloat(expected),
            &TestFloat::new(precision, 1.0e-15),
        );
    }

    #[test]
    fn test_quantile_in_extreme_tails() {
        let precision = 113;
        let lower = |exponent: i32| Float::with_val(precision, 2).pow(exponent);
        let upper = |exponent: i32| 1 - lower(exponent);
        for (a, p, expected) in [
            (50.0, lower(-400), Some(0.076_220_287_505_210_04)),
            (100.0, lower(-800), Some(0.148_627_494_509_298_1)),
            (0.5, lower(-800), None),
            (1.0, lower(-5000), None),
            (1.5, lower(-5000), None),
            (165.0, lower(-5000), None),
            (0.01, upper(-80), None),
            (0.5, upper(-80), None),
            (1.0, upper(-80), None),
            (7.5, upper(-80), None),
            (50.0, upper(-80), None),
            (165.0, upper(-80), None),
            (165.0, upper(-113), None),
        ] {
            let [a, tolerance_in_p] =
                [a, EPSILON_TOLERANCE].map(|value| TestFloat::new(precision, value));
            let p = TestFloat(p);
            let x = inverse_gamma_lr(&a, &p, NITER_FOR_TEST, &tolerance_in_p)
                .unwrap_or_else(|error| panic!("a {}, p {}: {error}", a.0, p.0));
            if let Some(expected) = expected {
                assert_approx_eq(&x.0.to_f64(), &expected, &1.0e-14);
            }
            let error = relative_error(&a.0, &p.0, &x.0);
            assert!(
                error < 2.0_f64.powi(-97),
                "a {}, p {}: relative error {error:e}",
                a.0,
                p.0
            );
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
    fn test_shape_must_be_positive_and_finite() {
        for a in [0.0, -1.5, f64::NAN, f64::INFINITY] {
            let result = inverse_gamma_lr(&a, &0.5, NITER_FOR_TEST, &EPSILON_TOLERANCE);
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
