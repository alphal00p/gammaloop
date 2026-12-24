use std::cmp::Ordering;

use crate::cff::Esurface;
use bincode_trait_derive::{Decode, Encode};
use eyre::Result;
use itertools::Itertools;
use linnet::half_edge::involution::EdgeVec;
use spenso::algebra::algebraic_traits::IsZero;
use spenso::algebra::complex::Complex;
use symbolica::{
    atom::{Atom, AtomCore, Symbol},
    domains::{
        dual::{DualNumberStructure, HyperDual},
        float::Real,
    },
    evaluate::{FunctionMap, OptimizationSettings},
    function, parse,
    poly::PolyVariable,
    symbol,
};
use tracing::debug;
use typed_index_collections::TiVec;

use crate::{
    GammaLoopContext,
    graph::{LmbIndex, LoopMomentumBasis},
    integrands::{
        evaluation::EvaluationMetaData,
        process::{GenericEvaluator, evaluators::evaluate_evaluator},
    },
    momentum::{
        Energy, FourMomentum,
        sample::{MomentumSample, SubspaceData},
    },
    processes::EvaluatorSettings,
    settings::runtime::{
        IntegratedCounterTermRange, IntegratedCounterTermSettings, UVLocalisationSettings,
    },
    utils::{
        self, F, FloatLike, GS,
        hyperdual_utils::{DualOrNot, mixed_derivative_shape, new_constant, simple_n_deriv_shape},
    },
};

pub mod amplitude_counterterm;
pub mod lu_counterterm;
pub mod overlap;
pub mod overlap_subspace;

/// The UV damper `b(r, r*)` of a pole at `r*`, at scalar or dual radii.
///
/// A smooth sliver takes the bump [`SliverPosition::smooth_damp`] of the dimensionless position
/// `u = (r-r*)/W`, which is flat at the sliver edge. A hard sliver takes the Gaussian
/// `exp(-(r-r*)²/σ²)` on the closed sliver `|r-r*| ≤ W`, which is the profile `b̃_0` of
/// [`SliverPosition::hard_damp`].
fn evaluate_uv_damper<T: FloatLike, X: DamperNumber<T>>(
    radius: &X,
    radius_star: &X,
    e_cm: &F<T>,
    settings: &UVLocalisationSettings,
) -> X {
    if settings.force_uv_dampers_to_one {
        return radius.one();
    }
    if settings.smooth_sliver {
        return SliverPosition::new(radius, radius_star, e_cm, settings)
            .map_or_else(|| radius.zero(), |position| position.smooth_damp());
    }

    let normalizing_scale = if settings.dynamic_width {
        radius_star.clone()
    } else {
        radius.constant(e_cm)
    };

    let delta_r = radius.clone() - radius_star;
    let sliver_width = radius.constant(&F::from_f64(settings.sliver_width)) * &normalizing_scale;

    if delta_r.value().abs() > *sliver_width.value() {
        return radius.zero();
    }

    let delta_r_sq = delta_r.clone() * &delta_r;
    let width = radius.constant(&F::from_f64(settings.gaussian_width)) * normalizing_scale;
    let width_sq = width.clone() * &width;
    (-delta_r_sq / width_sq).taylor_exp()
}

/// A real damper input: a float, or a hyperdual of floats whose components carry its derivatives.
pub(crate) trait DamperNumber<T: FloatLike>: Real {
    /// The value, without its derivatives.
    fn value(&self) -> &F<T>;

    /// The constant `value`, shaped like `self`.
    fn constant(&self, value: &F<T>) -> Self;

    /// `self / denominator`, dividing the value and every derivative directly by the scalar.
    ///
    /// Unlike a division by [`Self::constant`], it never rounds through the reciprocal
    /// `1/denominator`, so `x / x` is exactly one.
    fn div_scalar(self, denominator: &F<T>) -> Self;

    /// Replaces the scalar value while preserving every derivative component.
    fn with_value(self, value: F<T>) -> Self;

    /// The highest total order of the derivatives carried: zero for a float.
    fn taylor_order(&self) -> usize;

    /// The exponential, whose Taylor coefficients follow from `D e^g = e^g D g` with the Euler
    /// operator `D`, which multiplies the coefficient of a monomial by its total degree:
    /// `|p| e_p = Σ_{i+j=p} |j| g_j e_i`.
    ///
    /// Every term is a product of computed coefficients, with no factorial, so it stays finite
    /// at every order, unlike the power series of [`Real::exp`], whose factorials overflow
    /// `usize` from order 21. In one variable it is `e_m = Σ_{j=1}^{m} j g_j e_{m-j} / m`.
    fn taylor_exp(&self) -> Self;
}

impl<T: FloatLike> DamperNumber<T> for F<T> {
    fn value(&self) -> &F<T> {
        self
    }

    fn constant(&self, value: &F<T>) -> Self {
        value.clone()
    }

    fn div_scalar(self, denominator: &F<T>) -> Self {
        self / denominator
    }

    fn with_value(self, value: F<T>) -> Self {
        value
    }

    fn taylor_order(&self) -> usize {
        0
    }

    fn taylor_exp(&self) -> Self {
        self.exp()
    }
}

impl<T: FloatLike> DamperNumber<T> for HyperDual<F<T>> {
    fn value(&self) -> &F<T> {
        &self.values[0]
    }

    fn constant(&self, value: &F<T>) -> Self {
        new_constant(self, value)
    }

    fn div_scalar(mut self, denominator: &F<T>) -> Self {
        for component in &mut self.values {
            *component /= denominator;
        }
        self
    }

    fn with_value(mut self, value: F<T>) -> Self {
        self.values[0] = value;
        self
    }

    fn taylor_order(&self) -> usize {
        self.get_shape()
            .iter()
            .map(|orders| orders.iter().sum())
            .max()
            .unwrap_or(0)
    }

    fn taylor_exp(&self) -> Self {
        let degrees = self
            .get_shape()
            .iter()
            .map(|orders| orders.iter().sum::<usize>())
            .collect_vec();
        // Every product `i·j = p` of the multiplication table has a non-constant `j`, so `e_i`
        // has a lower degree than `e_p` and is complete once the lower degrees are.
        let mut products = vec![Vec::new(); self.values.len()];
        for &(i, j, p) in self.get_multiplication_table() {
            products[p].push((i, j));
        }
        let mut exponential = new_constant(self, &self.values[0].exp());
        for p in (1..self.values.len()).sorted_by_key(|&p| degrees[p]) {
            let mut sum = self.values[0].zero();
            for &(i, j) in &products[p] {
                sum += exponential.values[i].clone()
                    * &self.values[j]
                    * self.values[0].from_usize(degrees[j]);
            }
            exponential.values[p] = sum / self.values[0].from_usize(degrees[p]);
        }
        exponential
    }
}

/// The largest argument `max(N, 1) - 1/2` at which [`gamma_series`] of order `N` is used.
fn gamma_series_bound<T: FloatLike>(order: usize, reference: &F<T>) -> F<T> {
    reference.from_usize(2 * order.max(1) - 1) / reference.from_usize(2)
}

/// The number of terms after which [`gamma_series`] of order `N` has converged at the precision
/// of `reference`, for every argument up to [`gamma_series_bound`] `Y`.
///
/// The `i`-th term is then at most `Π_{j=1}^{i} Y/(N+j)`. Eight further terms keep the dual
/// derivative components, whose series start up to eight terms later, at the same precision.
fn gamma_series_terms<T: FloatLike>(order: usize, reference: &F<T>) -> usize {
    let epsilon = reference.epsilon();
    let ratio = gamma_series_bound(order, reference);
    let mut bound = reference.one();
    let mut terms = 0;
    while bound >= epsilon {
        terms += 1;
        bound = bound * &ratio / reference.from_usize(order + terms);
    }
    terms + 8
}

/// `S_N(y) = Σ_{i≥0} N! y^i / (N+i)!` for `0 ≤ y ≤` [`gamma_series_bound`].
///
/// It writes the regularized lower incomplete gamma function as `P(N, y) = e^(-y) y^N S_N(y)/N!`,
/// without the cancellation of `1 - e^(-y) Σ_{j<N} y^j/j!` at small `y`, and `S_0(y) = e^y`. Its
/// terms are positive.
fn gamma_series<T: FloatLike, X: DamperNumber<T>>(order: usize, y: &X) -> X {
    let mut term = y.one();
    let mut sum = y.one();
    for i in 1..gamma_series_terms(order, y.value()) {
        term = term * y / y.from_usize(order + i);
        sum += &term;
    }
    sum
}

/// The regularized lower incomplete gamma function `P(N, y) = 1 - e^(-y) Σ_{j<N} y^j/j!` of a
/// non-negative `y`, with `P(0, y) = 1`.
///
/// Up to `y = N - 1/2` it is `e^(-y) y^N S_N(y)/N!` from [`gamma_series`], which keeps its relative
/// precision as `y → 0`. Beyond, the complement `e^(-y) Σ_{j<N} y^j/j!` is below `e^(-1/2)` and
/// is subtracted without significant cancellation. Its terms are built up from `e^(-y)`, so an
/// underflowing exponential gives `P = 1` rather than `0·∞`.
fn regularized_lower_gamma<T: FloatLike, X: DamperNumber<T>>(order: usize, y: &X) -> X {
    if order == 0 {
        return y.one();
    }
    let mut term = (-y.clone()).taylor_exp();
    if y.value() <= &gamma_series_bound(order, y.value()) {
        for j in 1..=order {
            term = term * y / y.from_usize(j);
        }
        term * gamma_series(order, y)
    } else {
        let mut complement = term.clone();
        for j in 1..order {
            term = term * y / y.from_usize(j);
            complement += &term;
        }
        y.one() - complement
    }
}

/// The dimensionless position `u = Δ/W` of a radius strictly inside a UV sliver of width `W`,
/// held at the scale `λ ≥ 1` as `v = λu`, with `gap = λ² - v²` and the edge ratio `R = W/σ` of
/// the sliver to its Gaussian width `σ`.
///
/// Every intermediate of the dampers built from it is dimensionless: `v`, `R`, `R/λ` and the
/// finite `R²` of validated settings. The positions of [`SliverPosition::new`] have the unit scale
/// `λ = 1`. The raised-pole dampers expand at the scale `λ = max(R, 1)`, where `v = Δ/σ` counts
/// Gaussian widths for `R > 1`, so their Taylor coefficients are of the scale of the Gaussian,
/// see [`ThresholdDamperProfile::raised_pole_dampers`].
struct SliverPosition<T: FloatLike, X> {
    u: X,
    gap: X,
    ratio: F<T>,
    scale: F<T>,
}

/// Exact binary exponent `e` of a finite non-zero `f64` such that `|x| * 2^-e` lies in `[1, 2)`.
fn binary_exponent_f64(x: f64) -> Option<i32> {
    let abs = x.abs();
    if !abs.is_finite() || abs == 0.0 {
        return None;
    }
    let bits = abs.to_bits();
    let exp_bits = ((bits >> 52) & 0x7ff) as i32;
    if exp_bits != 0 {
        Some(exp_bits - 1023)
    } else {
        let frac = bits & ((1u64 << 52) - 1);
        let leading_bit = 63 - frac.leading_zeros() as i32;
        Some(leading_bit - 1074)
    }
}

/// Exact power of two `2^step` for `|step| <= 512`, always normal in binary64.
fn pow2_factor<T: FloatLike>(step: i32) -> F<T> {
    debug_assert!((-512..=512).contains(&step));
    let bits = ((step + 1023) as u64) << 52;
    F(T::from_f64_exact_binary(f64::from_bits(bits)))
}

/// Multiplies `value` by `2^shift` in exact binary steps that never overflow or underflow the
/// scale factor itself.
fn scale_pow2<T: FloatLike, X: DamperNumber<T>>(mut value: X, mut shift: i32) -> X {
    while shift != 0 {
        let step = shift.clamp(-512, 512);
        let factor = value.constant(&pow2_factor(step));
        value *= factor;
        shift -= step;
    }
    value
}

impl<T: FloatLike, X: DamperNumber<T>> SliverPosition<T, X> {
    /// The position of `radius` around `radius_star`, or `None` on or beyond the sliver edge.
    fn new(
        radius: &X,
        radius_star: &X,
        e_cm: &F<T>,
        settings: &UVLocalisationSettings,
    ) -> Option<Self> {
        let normalizing_scale = if settings.dynamic_width {
            radius_star.clone()
        } else {
            radius.constant(e_cm)
        };
        let sliver_setting = radius.constant(&F::from_f64(settings.sliver_width));
        // Normalize the width W = s N of the setting s and the scale N by exact powers of two
        // before multiplying and dividing. The scale shrinks into [1/4, 1/2) and the setting into
        // [1, 2), so the width unit lies in [1/4, 1). Shifting the dual scale rather than the
        // scalar setting bounds every component of the scaled scale, and of the width unit after
        // it, by |N_k / N_0|: no intermediate overflows unless the relative width derivative
        // W_k / W_0 = N_k / N_0 does. Δ = r - r* takes the same shift, which keeps its components
        // below |Δ_k / W_0|.
        let (width_unit, delta_scaled) = match (
            binary_exponent_f64(normalizing_scale.value().clone().into_ff64().0),
            binary_exponent_f64(settings.sliver_width),
        ) {
            (Some(norm_exp), Some(setting_exp)) => {
                let width_unit = scale_pow2(normalizing_scale, -(norm_exp + 2))
                    * scale_pow2(sliver_setting, -setting_exp);
                let delta_scaled =
                    scale_pow2(radius.clone() - radius_star, -(norm_exp + setting_exp + 2));
                (width_unit, delta_scaled)
            }
            _ => (
                normalizing_scale * sliver_setting,
                radius.clone() - radius_star,
            ),
        };
        let w0 = width_unit.value().clone();
        if delta_scaled.value().abs().partial_cmp(&w0) != Some(Ordering::Less) {
            return None;
        }
        // Divide by the scalar value `w0` of the width unit directly, component by component: a
        // division by a constant hyperdual multiplies by the rounded reciprocal `1/w0`, which can
        // round an interior `|u| < 1` onto the edge `|u| = 1`. A dynamic width then divides by
        // `W/w0 = 1 + (W - w0)/w0`, whose value is exactly one: `u` keeps the correctly rounded
        // scalar quotient, and no `1/w0²` amplifies the derivatives of the reciprocal.
        let delta_over_w0 = delta_scaled.div_scalar(&w0);
        let u = if settings.dynamic_width {
            let relative_width = radius.one() + (width_unit - radius.constant(&w0)).div_scalar(&w0);
            delta_over_w0 / relative_width
        } else {
            delta_over_w0
        };
        // Compute dual derivatives from `1 - u²` so `(1 - u)(1 + u)` cannot overflow before
        // opposing derivative terms cancel, while keeping `(1 - u₀)(1 + u₀)` for the scalar value
        // to avoid catastrophic cancellation at the sliver edge `|u₀| → 1`.
        let u0 = u.value();
        let scalar_gap = (u0.one() - u0) * (u0.one() + u0);
        let gap = (radius.one() - u.clone() * &u).with_value(scalar_gap);
        (gap.value() > &gap.value().zero()).then(|| {
            let ratio = uv_sliver_edge_ratio(radius.value(), settings);
            Self {
                u,
                gap,
                scale: ratio.one(),
                ratio,
            }
        })
    }

    /// The ratio `R/λ` of the Gaussian argument `Δ/σ = vR/λ` to the scaled position `v`.
    fn gaussian_ratio(&self) -> F<T> {
        self.ratio.clone() / &self.scale
    }

    /// The exponent `u²R²` of the Gaussian, plus the sliver term `u²/(1-u²)` of a smooth sliver.
    fn exponent(&self, smooth: bool) -> X {
        let Self { u, gap, .. } = self;
        let gaussian = (u.clone() * u.constant(&self.gaussian_ratio())).pow(2);
        if smooth {
            gaussian + u.clone() * u / gap
        } else {
            gaussian
        }
    }

    /// Whether `exp(-exponent)` of [`Self::exponent`] underflows at the scalar position.
    ///
    /// The derivatives of the damper are then those of an underflowing exponential times powers
    /// of the derivatives of its exponent, which are zero too. This is checked before any dual
    /// arithmetic: those powers, such as `1/(1-u²)` near the sliver edge or the derivative
    /// `2v(R/λ)²` of the Gaussian exponent far outside its width, overflow where the exponential
    /// underflows, and give `0·∞` rather than zero.
    fn exponential_underflows(&self, smooth: bool) -> bool {
        let scalar = SliverPosition::<T, F<T>> {
            u: self.u.value().clone(),
            gap: self.gap.value().clone(),
            ratio: self.ratio.clone(),
            scale: self.scale.clone(),
        };
        (-scalar.exponent(smooth)).exp().is_zero()
    }

    /// The smooth-sliver bump `b = exp(-u²R² - u²/(1-u²))`, which is flat at the sliver edge.
    ///
    /// Where it underflows, its derivatives, the exponential times powers of `1/(1-u²)`, are
    /// returned as zero too rather than as `0·∞`.
    fn smooth_damp(&self) -> X {
        if self.exponential_underflows(true) {
            return self.u.zero();
        }
        let damp = (-self.exponent(true)).taylor_exp();
        if damp.value().is_zero() {
            return self.u.zero();
        }
        damp
    }

    /// The hard-sliver profile of edge order `N`,
    /// `b̃_N = exp(-u²R²) P(N, (1-u²)R²) / P(N, R²)`, with the regularized lower incomplete gamma
    /// function `P` of [`regularized_lower_gamma`].
    ///
    /// It is even in `u`, with `b̃_N(0) = 1` and `b̃_N = 1 + O(u²)`, and vanishes to order `N` at
    /// the sliver edge: `P(N, y) = y^N/N! + O(y^(N+1))`, and `1-u²` has simple zeros at `u = ±1`.
    /// `b̃_0 = exp(-u²R²)` is the hard-sliver damper `b` of [`evaluate_uv_damper`], and
    /// `b̃_1 = (b - b(W⁻))/(1 - b(W⁻))` renormalizes it to vanish at the edge. For a large `R`,
    /// `b̃_N` differs from `b` only by `O(R^(2N) exp(-(1-u²)R²))` near the edge.
    ///
    /// The `t`-derivatives of an LU threshold counterterm move the sliver edge, `u(t) = ±1`. The
    /// hyperduals differentiate pointwise, so the `n`-th derivative of a damped term misses the
    /// distributional terms of its edge discontinuities unless the term is `C^(n-1)` across the
    /// edge, that is, unless its damper vanishes to order `n` there. Without them, the LU
    /// integration by parts against `δ^(n)(t - t*)` leaves an edge contribution, see
    /// [`ThresholdDamperProfile`] for the edge order this requires.
    ///
    /// Below `R² = 1/2` it evaluates the equivalent `x^N S_N(xR²) / S_N(R²)` with `x = 1-u²` and
    /// [`gamma_series`], so `R → 0` stays finite, where `b̃_N → (1-u²)^N`. At the scale `λ`, the
    /// argument `(1-u²)R²` is `gap (R/λ)²`.
    fn hard_damp(&self, order: usize) -> X {
        let Self { u, gap, ratio, .. } = self;
        let edge = ratio.square();
        if edge < edge.one() / edge.from_usize(2) {
            debug_assert!(
                self.scale == edge.one(),
                "positions with R < 1 have the unit scale"
            );
            let scaled_gap = gap.clone() * u.constant(&edge);
            let normalization = gamma_series(order, &edge);
            // Reserve exact power-of-two headroom so every intermediate derivative
            // `d/dt [x^k S_N(x R²) / S_N(R²)]` stays strictly below `|x'| ≤ f64::MAX` for all
            // `1 ≤ k ≤ N` and `R² < 1/2`, then restore the exponent exactly after the loop.
            let headroom = if order >= 2 {
                (order + 1).next_power_of_two().trailing_zeros() as i32
            } else {
                0
            };
            let mut value = scale_pow2(
                gamma_series(order, &scaled_gap).div_scalar(&normalization),
                -headroom,
            );
            for _ in 0..order {
                value *= gap;
            }
            return scale_pow2(value, headroom);
        }
        if self.exponential_underflows(false) {
            return u.zero();
        }
        let scaled_gap = gap.clone() * u.constant(&self.gaussian_ratio().square());
        let gaussian_damp = (-self.exponent(false)).taylor_exp();
        if gaussian_damp.value().is_zero() {
            return u.zero();
        }
        let normalization = regularized_lower_gamma(order, &edge);
        (gaussian_damp * regularized_lower_gamma(order, &scaled_gap)).div_scalar(&normalization)
    }
}

/// The dimensionless edge ratio `R = W/σ` of a UV sliver of width `W` around a Gaussian of width
/// `σ`, which share their normalizing scale.
///
/// # Panics
///
/// Panics unless both widths are positive and finite and `R²` is finite, as
/// [`UVLocalisationSettings::validate`] requires of runtime settings.
fn uv_sliver_edge_ratio<T: FloatLike>(reference: &F<T>, settings: &UVLocalisationSettings) -> F<T> {
    if let Err(error) = settings.validate() {
        panic!("{error}");
    }
    reference.one() * F::from_f64(settings.sliver_width) / F::from_f64(settings.gaussian_width)
}

/// The damper profile `h_{-1}(r, r*)` that every pole of the LU threshold counterterms on one
/// threshold side shares, and the dampers `h_{-k}` of their raised poles.
///
/// A threshold counterterm of order `p` subtracts
/// `Σ_{k=1}^{p} a_{-k} J [h_{-k}(r, r*)/(r-r*)^k + h_{-k}(-r, r*)/(-r-r*)^k]`. The simple-pole
/// damper `h_{-1} = φ(u)` is an even profile of the dimensionless position `u = (r-a)/W(a)` in
/// the sliver around the threshold `a = r*`, whose width `W` follows `a` for a dynamic width. A
/// raised pole takes `h_{-k}(r, a) = Σ_{j<k} (r-a)^j/j! ∂_a^j h_{-1}(r, a)` at fixed `r`, which
/// makes it the confluent divided difference
/// `h_{-k}(r, a)/(r-a)^k = ∂_a^(k-1) [h_{-1}(r, a)/(r-a)]/(k-1)!`:
/// - `h_{-k}` is the degree-`(k-1)` Taylor polynomial of `a' ↦ h_{-1}(r, a')` around `a`,
///   evaluated at `a' = r`, where `h_{-1}(r, r) = 1`. So `h_{-k} = 1 + O((r-a)^k)` keeps every
///   subtracted Laurent coefficient.
/// - Its Hadamard finite part over the mirrored radial line, which is the real line in `r`, is
///   `∂_a^(k-1) PV ∫ φ(u)/u du/(k-1)!`. It vanishes for the even `φ`, so the raised poles need no
///   integrated counterpart.
/// - The counterterms of the thresholds of an integrand contract its Laurent coefficients with
///   the confluent divided differences of the one kernel `a ↦ h_{-1}(r, a)/(r-a)`. As two
///   thresholds coalesce, `a → b`, their sum tends to a divided difference of that kernel over
///   the coalesced poles, and the spurious poles in `a - b` of the separate counterterms cancel
///   wherever the kernel is smooth enough between `a` and `b`, see below.
///
/// The last property needs one `h_{-1}` for all thresholds whose counterterms are summed: those
/// on one side of an LU cut group at one LU derivative order `n`, where `p_max` is the highest
/// threshold order whose raised poles the side damps, see
/// [`LUThresholdHelperEvaluators::damped_threshold_orders`](lu_counterterm::LUThresholdHelperEvaluators::damped_threshold_orders).
/// A hard sliver takes the profile `b̃_N` of [`SliverPosition::hard_damp`]. Then `∂_a^j h_{-1}`
/// vanishes to order `N - j` at the sliver edge, and `h_{-k}` to order `N - k + 1`. The
/// hyperduals take the `n` LU derivatives pointwise, which moves the edge, and so need every
/// damped pole to be `C^(n-1)` across it: `N = n + p_max - 1`, which is `N = n` on sides with
/// simple poles alone. Smooth slivers are flat at their edge for every order, and forced unit
/// dampers give `h_{-k} = 1`.
///
/// # Coalescing thresholds
///
/// The smooth-sliver kernel is flat to all orders at the sliver edge, so it is smooth in `a`
/// away from `a = r`, and the counterterm sum stays regular as thresholds coalesce at every
/// radius `r`.
///
/// The hard-sliver kernel is `C^(N-1)` in `a` across the edge `|r-a| = W(a)` and vanishes
/// beyond it. The spurious poles in `a - b` cancel exactly when both coalescing thresholds lie
/// strictly inside the sliver around `r`, or both outside it. A pair that straddles the edge,
/// `|r-a| > W(a)` but `|r-b| < W(b)`, is not guaranteed regular: its divided difference of order
/// `p_a + p_b - 1` can need more derivatives than the `N - 1` that the kernel keeps across the
/// edge, and then grows like a power of `1/(a-b)` on the radii within `O(|a-b|)` of the edge.
/// The hard edge order `N` guarantees the `C^(n-1)` continuity of every damped pole across the
/// moving edge and its vanishing Hadamard finite part, not coalescence regularity across the edge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct ThresholdDamperProfile<'a> {
    settings: &'a UVLocalisationSettings,
    /// The order `N` to which a hard-sliver profile vanishes at the sliver edge.
    hard_edge_order: usize,
    /// The highest pole order `p_max` of the side.
    max_pole_order: usize,
}

impl<'a> ThresholdDamperProfile<'a> {
    /// The profile of a side whose counterterms carry `lu_derivative_order` LU derivatives and
    /// whose highest threshold order is `max_pole_order`.
    ///
    /// # Panics
    ///
    /// Panics if `max_pole_order` is zero: every threshold pole starts at order one.
    pub(crate) fn new(
        settings: &'a UVLocalisationSettings,
        lu_derivative_order: usize,
        max_pole_order: usize,
    ) -> Self {
        assert!(
            max_pole_order >= 1,
            "threshold poles start at order one, not {max_pole_order}"
        );
        Self {
            settings,
            hard_edge_order: lu_derivative_order + max_pole_order - 1,
            max_pole_order,
        }
    }

    /// The simple-pole damper `h_{-1}` at scalar or dual radii.
    ///
    /// For `N = 0`, smooth slivers and forced dampers, it is [`evaluate_uv_damper`] itself, whose
    /// smooth bump is the profile `φ` of the raised poles too.
    pub(crate) fn simple_pole_damper<T: FloatLike, X: DamperNumber<T>>(
        &self,
        radius: &X,
        radius_star: &X,
        e_cm: &F<T>,
    ) -> X {
        let settings = self.settings;
        if self.hard_edge_order == 0 || settings.smooth_sliver || settings.force_uv_dampers_to_one {
            return evaluate_uv_damper(radius, radius_star, e_cm, settings);
        }
        SliverPosition::new(radius, radius_star, e_cm, settings).map_or_else(
            || radius.zero(),
            |position| position.hard_damp(self.hard_edge_order),
        )
    }

    /// The raised-pole dampers `[h_{-2}, …, h_{-p_max}]` at `radius` around `radius_star`; the
    /// mirrored dampers are those at `-radius`.
    ///
    /// Each is a function `H_k(u)` of the sliver position alone. Moving the threshold to
    /// `a' = a + W(a) η` moves the position to `u' = (u - η)/(1 + sη)` for a dynamic width
    /// `W(a) = s a`, or to `u' = u - η` for a fixed one, and reaches `a' = r` at `η = u`. With
    /// `η = uζ`, `H_k(u) = Σ_{j<k} [ζ^j] φ(u(1-ζ)/(1 + suζ))`: the first `k` Taylor coefficients of
    /// a function of `ζ` that is one at `ζ = 1`.
    ///
    /// Those coefficients are evaluated in a scalar Taylor arithmetic, in `ζ` and in the offset
    /// `ν = v - v₀` of the scaled position `v = λu` from its scalar value `v₀`, and then composed
    /// with the dual offset `λ(u - u₀)` at `radius`. The scale `λ = max(R, 1)` of
    /// [`SliverPosition`] makes `v = Δ/σ` for `R > 1`, so the Gaussian `exp(-v²)` and its
    /// coefficients keep their unit scale for every edge ratio `R`, whereas the `ν`-coefficients
    /// of `u²R²` alone would grow like `R²`. No intermediate therefore carries the scale of the
    /// dual derivatives, which only the final composition multiplies in: `H_k` keeps every finite
    /// derivative that the derivatives of `u` give it, even where the separate terms of its sum
    /// would overflow. Where the exponential of the profile underflows at `u₀`, every `H_k` and
    /// its derivatives are zero, without any Taylor arithmetic.
    pub(crate) fn raised_pole_dampers<T: FloatLike, X: DamperNumber<T>>(
        &self,
        radius: &X,
        radius_star: &X,
        e_cm: &F<T>,
    ) -> Vec<X> {
        let count = self.max_pole_order - 1;
        if self.settings.force_uv_dampers_to_one {
            return vec![radius.one(); count];
        }
        if count == 0 {
            return Vec::new();
        }
        let Some(position) = SliverPosition::new(radius, radius_star, e_cm, self.settings) else {
            return vec![radius.zero(); count];
        };
        if position.exponential_underflows(self.settings.smooth_sliver) {
            return vec![radius.zero(); count];
        }
        let ratio = &position.ratio;
        let scale = if ratio > &ratio.one() {
            ratio.clone()
        } else {
            ratio.one()
        };
        let u0 = position.u.value();
        let offset = (position.u.clone() - position.u.constant(u0)) * position.u.constant(&scale);
        let scaled_position = SliverPosition {
            u: u0.clone() * &scale,
            gap: position.gap.value().clone() * scale.square(),
            ratio: ratio.clone(),
            scale,
        };
        self.raised_pole_taylor_coefficients(&scaled_position, position.u.taylor_order())
            .iter()
            .map(|coefficients| {
                coefficients
                    .iter()
                    .rev()
                    .fold(offset.zero(), |sum, coefficient| {
                        sum * &offset + offset.constant(coefficient)
                    })
            })
            .collect()
    }

    /// The Taylor coefficients `[ν^i] H_k`, `i ≤ taylor_order`, in the offset `ν = v - v₀` of the
    /// raised-pole dampers `H_k`, `k = 2..=p_max`, of [`Self::raised_pole_dampers`] at the scalar
    /// position `v₀` of `position`, held at its scale `λ`.
    fn raised_pole_taylor_coefficients<T: FloatLike>(
        &self,
        position: &SliverPosition<T, F<T>>,
        taylor_order: usize,
    ) -> Vec<Vec<F<T>>> {
        let SliverPosition {
            u: v0,
            gap: scalar_gap,
            ratio,
            scale,
        } = position;
        let degree = self.max_pole_order - 1;
        let shape = mixed_derivative_shape(&[taylor_order, degree]);
        let unit = HyperDual::from_values(shape.clone(), vec![v0.zero(); shape.len()]);
        let one = new_constant(&unit, &v0.one());
        let v = if taylor_order > 0 {
            unit.variable(0, v0.clone())
        } else {
            new_constant(&unit, v0)
        };
        let zeta = unit.variable(1, v0.zero());
        let shifted = if self.settings.dynamic_width {
            // `s u ζ = (s/λ) v ζ`.
            let width_setting = v0.one() * F::from_f64(self.settings.sliver_width) / scale;
            v.clone() * (one.clone() - &zeta) / (one + v * zeta * &width_setting)
        } else {
            v * (one - zeta)
        };
        // The shift leaves the scalar position, and its factored gap, unchanged.
        let gap = (new_constant(&unit, &scale.square()) - shifted.clone() * &shifted)
            .with_value(scalar_gap.clone());
        let profile = self.profile(&SliverPosition {
            u: shifted,
            gap,
            ratio: ratio.clone(),
            scale: scale.clone(),
        });
        let coefficient = |orders: [usize; 2]| {
            let index = shape
                .iter()
                .position(|component| component[..] == orders[..])
                .expect("the rectangular shape has every Taylor coefficient");
            profile.values[index].clone()
        };
        let mut partial_sums = (0..=taylor_order)
            .map(|order| coefficient([order, 0]))
            .collect_vec();
        (1..=degree)
            .map(|power| {
                for (order, sum) in partial_sums.iter_mut().enumerate() {
                    *sum += coefficient([order, power]);
                }
                partial_sums.clone()
            })
            .collect()
    }

    /// The profile `φ` at `position`.
    fn profile<T: FloatLike, X: DamperNumber<T>>(&self, position: &SliverPosition<T, X>) -> X {
        if self.settings.smooth_sliver {
            position.smooth_damp()
        } else {
            position.hard_damp(self.hard_edge_order)
        }
    }
}

fn evaluate_integrated_ct_normalisation<T: FloatLike>(
    radius: &F<T>,
    radius_star: &F<T>,
    _e_cm: &F<T>,
    settings: &IntegratedCounterTermSettings,
) -> F<T> {
    match &settings.range {
        IntegratedCounterTermRange::Infinite {
            h_function_settings,
        } => {
            // The helper's inverse radial measure leaves dr, so this density must
            // integrate to one in r: dr / r_star = d(r / r_star).
            let h = utils::h(&(radius / radius_star), None, None, h_function_settings);
            h * (radius_star).inv()
        }
        IntegratedCounterTermRange::Compact {} => {
            todo!();
        }
    }
}

fn evaluate_integrated_ct_normalisation_dual<T: FloatLike>(
    radius: &HyperDual<F<T>>,
    radius_star: &HyperDual<F<T>>,
    _e_cm: &F<T>,
    settings: &IntegratedCounterTermSettings,
) -> HyperDual<F<T>> {
    match &settings.range {
        IntegratedCounterTermRange::Infinite {
            h_function_settings,
        } => {
            let h = utils::h_dual(
                &(radius.clone() / radius_star.clone()),
                None,
                None,
                h_function_settings,
            );
            h / radius_star.clone()
        }
        IntegratedCounterTermRange::Compact {} => {
            todo!();
        }
    }
}

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub(crate) struct RstarTDependenceEvaluator {
    dual_shape_for_esurface_evaluation: Vec<Vec<usize>>,
    implicit_function_theorem: Option<GenericEvaluator>,
}

impl RstarTDependenceEvaluator {
    pub(crate) fn supports_t_derivatives(&self) -> bool {
        self.implicit_function_theorem.is_some()
    }

    fn evaluate_alpha<T: FloatLike>(
        &mut self,
        input: RstarTDependenceInput<'_, T>,
        evaluation_metadata: &mut EvaluationMetaData,
    ) -> HyperDual<F<T>> {
        let RstarTDependenceInput {
            t_star,
            alpha,
            overlap_center,
            subspace,
            unrescaled_momentum_sample,
            representative_sample,
            masses,
            threshold_esurface,
            lmb,
            all_lmbs,
        } = input;
        debug!("t-star: {}", t_star);
        debug!("projection alpha: {}", alpha);

        let dual = HyperDual::new(self.dual_shape_for_esurface_evaluation.clone());
        let dual_alpha = dual.variable(0, alpha.clone());
        let dual_t = dual.variable(1, t_star.clone());

        let rescale_tstar = unrescaled_momentum_sample
            .loop_moms()
            .rescale_with_hyper_dual(&dual_t, None);

        let dualized_externals_three_momenta = unrescaled_momentum_sample
            .external_moms()
            .iter()
            .map(|fm: &FourMomentum<F<T>>| fm.spatial.map_ref(&|x| new_constant(&dual, x)))
            .collect();

        let mut lmb_transform = rescale_tstar.lmb_transform(
            lmb,
            subspace.get_lmb(all_lmbs),
            &dualized_externals_three_momenta,
        );

        // The derivative ray comes from raw generation data, while its base is
        // the actual transformed representative used by the projection solve.
        // Retain every derivative, aligning the base before differentiating eta.
        for (momentum, base) in lmb_transform
            .0
            .iter_mut()
            .zip(representative_sample.loop_moms().iter())
        {
            momentum.px.values[0] = base.px.clone();
            momentum.py.values[0] = base.py.clone();
            momentum.pz.values[0] = base.pz.clone();
        }

        let dualized_overlap_center = overlap_center
            .iter()
            .map(|momentum| momentum.map_ref(&|x| new_constant(&dual, x)))
            .collect::<crate::momentum::sample::LoopMomenta<_>>();

        let shifted_t_dependent_momenta = lmb_transform
            .iter()
            .zip(dualized_overlap_center.iter())
            .map(|(momentum, center)| momentum.clone() - center.clone())
            .collect::<crate::momentum::sample::LoopMomenta<_>>();

        let dualized_external_fourmomenta = dualized_externals_three_momenta
            .into_iter()
            .zip(unrescaled_momentum_sample.external_moms())
            .map(|(spatial, fm)| FourMomentum {
                spatial,
                temporal: Energy {
                    value: new_constant(&dual, &fm.temporal.value),
                },
            })
            .collect();

        // The same IFT backend differentiates the dimensionless root. Keep the
        // raw active displacement so null directions never enter a normalization.
        let rescale_rstar = shifted_t_dependent_momenta
            .rescale(&dual_alpha, subspace.as_subspace_simple())
            .iter()
            .zip(dualized_overlap_center.iter())
            .map(|(momentum, center)| momentum.clone() + center.clone())
            .collect::<crate::momentum::sample::LoopMomenta<_>>();

        let dual_esurface = threshold_esurface.compute_from_dual_momenta(
            subspace.get_lmb(all_lmbs),
            masses,
            &rescale_rstar,
            &dualized_external_fourmomenta,
        );

        debug!("Dual e-surface: {}", dual_esurface);

        // HyperDual stores Taylor coefficients, whereas the generated IFT
        // parameters are ordinary mixed partial derivatives.
        let params = dual_esurface.values[1..]
            .iter()
            .zip(dual_esurface.get_shape().into_iter().skip(1))
            .map(|(coefficient, orders)| {
                let derivative = orders
                    .iter()
                    .flat_map(|order| 2..=*order)
                    .fold(coefficient.clone(), |value, factor| {
                        value * coefficient.from_usize(factor)
                    });
                Complex::new_re(derivative)
            })
            .collect_vec();

        debug!("Parameters for implicit function theorem: {:#?}", params);

        let result = evaluate_evaluator(
            self.implicit_function_theorem
                .as_mut()
                .expect("alpha(t) evaluator requested without t-derivative support"),
            &params,
            evaluation_metadata,
        )
        .into_iter()
        .map(DualOrNot::unwrap_real)
        .collect_vec();

        debug!("Result from implicit function theorem: {:#?}", result);

        let mut dual_values = vec![alpha.clone()];
        let mut n_factorial = alpha.one();
        for (i, result) in result.into_iter().enumerate() {
            n_factorial *= alpha.from_usize(i + 1);
            dual_values.push(result.re / &n_factorial);
        }

        HyperDual::from_values(simple_n_deriv_shape(dual_values.len() - 1), dual_values)
    }
}

pub(crate) struct RstarTDependenceInput<'a, T: FloatLike> {
    pub t_star: &'a F<T>,
    pub alpha: &'a F<T>,
    pub overlap_center: &'a crate::momentum::sample::LoopMomenta<F<T>>,
    pub subspace: &'a SubspaceData,
    pub unrescaled_momentum_sample: &'a MomentumSample<T>,
    pub representative_sample: &'a MomentumSample<T>,
    pub masses: &'a EdgeVec<F<T>>,
    pub threshold_esurface: &'a Esurface,
    pub lmb: &'a LoopMomentumBasis,
    pub all_lmbs: &'a TiVec<LmbIndex, LoopMomentumBasis>,
}

// Use the chain rule to express derivatives of the projection root in terms of
// the mixed derivatives of eta(root(t), t). The neutral symbolic program names
// that scalar r_star; runtime supplies alpha and forms the physical radius later.
pub(crate) fn generate_rstar_t_dependence_evaluator(
    num_t_derivatives: usize,
) -> Result<RstarTDependenceEvaluator> {
    if num_t_derivatives == 0 {
        return Ok(RstarTDependenceEvaluator {
            dual_shape_for_esurface_evaluation: Vec::new(),
            implicit_function_theorem: None,
        });
    }

    let t = symbol!("t");

    let rstar = parse!("r_star(t)");
    let e_surface = function!(GS.eta, rstar.clone(), Atom::var(t));

    let mut rstar_derivatives = vec![];
    for i in 0..num_t_derivatives {
        if i == 0 {
            rstar_derivatives.push(rstar.derivative(t));
        } else {
            rstar_derivatives.push(rstar_derivatives.last().unwrap().derivative(t));
        }
    }

    let mut equations = vec![];
    for i in 0..num_t_derivatives {
        if i == 0 {
            equations.push(e_surface.derivative(t));
        } else {
            equations.push(equations.last().unwrap().derivative(t));
        }
    }

    let mut solutions = equations
        .iter()
        .zip(&rstar_derivatives)
        .map(|(eq, variable)| {
            let solutions = Atom::solve(std::slice::from_ref(eq))
                .wrt_with_exponent::<u8, _>(std::slice::from_ref(variable))
                .unwrap();
            let [solution] = solutions.iter().as_slice() else {
                panic!(
                    "expected one implicit-function solution, got {} branches",
                    solutions.len()
                );
            };
            assert!(
                solution.free_variables().is_empty(),
                "implicit-function solution is underdetermined"
            );
            let variable = PolyVariable::try_from(variable.clone()).unwrap();
            solution.get(&variable).cloned().unwrap()
        })
        .collect_vec();

    for i in 1..solutions.len() {
        for j in 0..i {
            solutions[i] = solutions[i]
                .replace(rstar_derivatives[j].clone())
                .with(solutions[j].clone());
        }
    }

    // dual shape is for e-surface derivatives, implict function theorem should NOT be dualized with this
    let mut dual_shape = vec![vec![0, 0]];
    let mut params = vec![];
    for i in 1..=num_t_derivatives {
        let mut eta_derivatives_at_this_order = vec![];

        let mut current_r_derivative_counter = 0;
        let mut current_t_derivative_counter = i;

        loop {
            dual_shape.push(vec![
                current_r_derivative_counter,
                current_t_derivative_counter,
            ]);
            let eta_derivative = function!(
                Symbol::DERIVATIVE,
                current_r_derivative_counter,
                current_t_derivative_counter,
                GS.eta,
                rstar.clone(),
                Atom::var(t)
            );

            eta_derivatives_at_this_order.push(eta_derivative);

            if current_t_derivative_counter == 0 {
                break;
            }
            current_r_derivative_counter += 1;
            current_t_derivative_counter -= 1;
        }

        params.extend(eta_derivatives_at_this_order);
    }

    let fn_map = FunctionMap::new();
    let fn_map_entries = vec![];
    let implict_function_theorem = GenericEvaluator::new_from_raw_params(
        solutions,
        &params,
        &fn_map,
        fn_map_entries,
        OptimizationSettings::default(),
        None,
        &EvaluatorSettings::default(),
    )?;

    Ok(RstarTDependenceEvaluator {
        dual_shape_for_esurface_evaluation: dual_shape,
        implicit_function_theorem: Some(implict_function_theorem),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        integrands::process::GenericEvaluatorFloat,
        processes::cross_section::CrossSectionGraph,
        settings::runtime::{HFunction, HFunctionSettings},
        utils::hyperdual_utils::new_from_values,
    };

    #[test]
    fn integrated_ct_profiles_preserve_the_radial_residue() {
        for (function, power) in [
            (HFunction::Exponential, None),
            (HFunction::PolyExponential, None),
            (HFunction::PolyExponential, Some(4)),
            (HFunction::PolyExponential, Some(16)),
            // This profile's p=0 normalization is a focused regression
            // check. Higher powers need log-space quadrature because their
            // integrable x -> 0 peak is too narrow for a uniform grid.
            (HFunction::PolyLeftRightExponential, None),
        ] {
            for sigma in [0.5, 2.0] {
                let settings = IntegratedCounterTermSettings {
                    range: IntegratedCounterTermRange::Infinite {
                        h_function_settings: HFunctionSettings {
                            function: function.clone(),
                            sigma,
                            power,
                            ..Default::default()
                        },
                    },
                };
                for radius_star in [0.3, 3.0] {
                    // The generated helper cancels r^(3L-1) from the measure.
                    // Gaussian profiles are negligible after 8 sigma. The
                    // left/right exponential has only exponential (rather than
                    // Gaussian) tails, so integrate it over a wider finite
                    // window before comparing its analytic normalization.
                    let tail_multiple = if function == HFunction::PolyLeftRightExponential {
                        64.0
                    } else {
                        8.0
                    };
                    let step = tail_multiple * sigma * radius_star / 2048.0;
                    let integral: f64 = (0..2048)
                        .map(|i| {
                            evaluate_integrated_ct_normalisation(
                                &F((i as f64 + 0.5) * step),
                                &F(radius_star),
                                &F(1.0),
                                &settings,
                            )
                            .0
                        })
                        .sum::<f64>()
                        * step;
                    let tolerance = if function == HFunction::PolyLeftRightExponential {
                        1.0e-8
                    } else {
                        2.0e-12
                    };
                    assert!(
                        (integral - 1.0).abs() < tolerance,
                        "{function:?}, power={power:?}, sigma={sigma}, r_star={radius_star}: {integral}"
                    );
                }
            }
        }
    }

    #[test]
    fn integrated_ct_profile_dual_matches_normalized_density_derivatives() {
        let sigma = 0.6_f64;
        let radius_star = 1.7_f64;
        let settings = IntegratedCounterTermSettings {
            range: IntegratedCounterTermRange::Infinite {
                h_function_settings: HFunctionSettings {
                    function: HFunction::Exponential,
                    sigma,
                    ..Default::default()
                },
            },
        };
        let shape = HyperDual::new(simple_n_deriv_shape(2));
        let dual_star = new_from_values(&shape, &[F(radius_star), F(1.0), F(0.0)]);
        for radius in [0.2_f64, 1.4, 4.0] {
            let dual_radius = new_from_values(&shape, &[F(radius), F(0.0), F(0.0)]);
            let actual = evaluate_integrated_ct_normalisation_dual(
                &dual_radius,
                &dual_star,
                &F(1.0),
                &settings,
            );
            // Analytic half-Gaussian density and its first two r_star derivatives.
            let x = radius / (sigma * radius_star);
            let density =
                2.0 * (-x * x).exp() / (std::f64::consts::PI.sqrt() * sigma * radius_star);
            let log_derivative = (2.0 * x * x - 1.0) / radius_star;
            let second_log_derivative = (1.0 - 6.0 * x * x) / radius_star.powi(2);
            let expected = [
                density,
                density * log_derivative,
                density * (log_derivative.powi(2) + second_log_derivative) / 2.0,
            ];
            for (actual, expected) in actual.values.iter().zip(expected) {
                assert!((actual.0 - expected).abs() < 2.0e-13 * expected.abs().max(1.0));
            }
        }
    }

    #[test]
    fn uv_smooth_sliver_preserves_pole_symmetry_and_hard_mode() {
        for dynamic_width in [false, true] {
            let settings = UVLocalisationSettings {
                smooth_sliver: true,
                sliver_width: 0.5,
                dynamic_width,
                ..Default::default()
            };
            let radius_star = F(2.0_f64);
            let e_cm = F(4.0_f64);
            let half_width = if dynamic_width { 1.0 } else { 2.0 };
            assert_eq!(
                evaluate_uv_damper(&radius_star, &radius_star, &e_cm, &settings),
                F(1.0)
            );
            for fraction in [0.25, 0.75] {
                let delta = F(fraction * half_width);
                assert_eq!(
                    evaluate_uv_damper(&(radius_star + delta), &radius_star, &e_cm, &settings),
                    evaluate_uv_damper(&(radius_star - delta), &radius_star, &e_cm, &settings)
                );
            }
            let hard = UVLocalisationSettings {
                smooth_sliver: false,
                ..settings.clone()
            };
            for sign in [-1.0, 1.0] {
                let edge = F(radius_star.0 + sign * half_width);
                assert_eq!(
                    evaluate_uv_damper(&edge, &radius_star, &e_cm, &settings),
                    F(0.0)
                );
                // The existing hard sliver includes its endpoints.
                assert_eq!(
                    evaluate_uv_damper(&edge, &radius_star, &e_cm, &hard),
                    F((-0.25_f64).exp())
                );
            }
            let forced = UVLocalisationSettings {
                force_uv_dampers_to_one: true,
                ..settings
            };
            assert_eq!(
                evaluate_uv_damper(&F(100.0), &radius_star, &e_cm, &forced),
                F(1.0)
            );
        }
    }

    #[test]
    fn uv_smooth_sliver_dual_matches_derivatives_and_flat_boundary() {
        let shape = HyperDual::new(simple_n_deriv_shape(2));
        let radius_star = new_from_values(&shape, &[F(2.0_f64), F(0.7), F(0.0)]);
        for dynamic_width in [false, true] {
            let settings = UVLocalisationSettings {
                smooth_sliver: true,
                sliver_width: 0.5,
                dynamic_width,
                ..Default::default()
            };
            let scale = if dynamic_width { 2.0 } else { 4.0 };
            let scale_derivative = if dynamic_width { 0.7 } else { 0.0 };
            for u in [-0.4_f64, 0.0, 0.125] {
                let radius = new_from_values(&shape, &[F(2.0 + u * scale), F(0.3), F(0.0)]);
                let actual = evaluate_uv_damper(&radius, &radius_star, &F(4.0), &settings);
                // Differentiate the dimensionless even profile, including S(t).
                let gap = 0.25 - u * u;
                let value = (-u * u - u * u / gap).exp();
                let log_first = -2.0 * u - 0.5 * u / gap.powi(2);
                let log_second = -2.0 - 0.5 / gap.powi(2) - 2.0 * u * u / gap.powi(3);
                let u_first = (-0.4 - u * scale_derivative) / scale;
                let u_second = -2.0 * scale_derivative * u_first / scale;
                let expected = [
                    value,
                    value * log_first * u_first,
                    value
                        * ((log_first.powi(2) + log_second) * u_first.powi(2)
                            + log_first * u_second)
                        / 2.0,
                ];
                let scalar = evaluate_uv_damper(
                    &radius.values[0],
                    &radius_star.values[0],
                    &F(4.0),
                    &settings,
                );
                assert!((actual.values[0].0 - scalar.0).abs() < 2.0e-14);
                for (actual, expected) in actual.values.iter().zip(expected) {
                    assert!((actual.0 - expected).abs() < 2.0e-13 * expected.abs().max(1.0));
                }
            }
            for u in [-0.6_f64, -0.5, -0.4995, 0.4995, 0.5, 0.6] {
                let radius = new_from_values(&shape, &[F(2.0 + u * scale), F(0.3), F(0.0)]);
                let actual = evaluate_uv_damper(&radius, &radius_star, &F(4.0), &settings);
                for coefficient in actual.values {
                    assert!(coefficient.0.abs() < 1.0e-190);
                    if u.abs() >= 0.5 {
                        assert_eq!(coefficient, F(0.0));
                    }
                }
            }
            let forced = UVLocalisationSettings {
                force_uv_dampers_to_one: true,
                ..settings
            };
            let radius = new_from_values(&shape, &[F(100.0), F(0.3), F(0.0)]);
            assert_eq!(
                evaluate_uv_damper(&radius, &radius_star, &F(4.0), &forced).values,
                vec![F(1.0), F(0.0), F(0.0)]
            );
        }
    }

    #[test]
    fn uv_smooth_sliver_helper_preserves_signed_radial_principal_value() {
        crate::initialisation::test_initialise().unwrap();
        let settings = UVLocalisationSettings {
            smooth_sliver: true,
            sliver_width: 1.5,
            ..Default::default()
        };
        for loop_count in [1, 2] {
            let (pieces, _) =
                CrossSectionGraph::single_th_prefactor_helper_atoms(1, loop_count, false, false);
            let mut helper = GenericEvaluator::new_from_raw_params(
                [pieces.local],
                &CrossSectionGraph::single_th_prefactor_helper_params(1, false),
                &FunctionMap::new(),
                vec![],
                OptimizationSettings::default(),
                None,
                &EvaluatorSettings::default(),
            )
            .unwrap()
            .into_eager_only();
            for radius_star in [0.5, 2.0] {
                // Equal midpoint bins pair around the pole. W > r_star in the
                // first case requires the helper's negative-radius mirror term.
                let step = 1.0 / 2048.0;
                let steps = ((radius_star + settings.sliver_width) / step) as usize;
                let mut integral = 0.0;
                for i in 0..steps {
                    let radius = F((i as f64 + 0.5) * step);
                    let plus = evaluate_uv_damper(&radius, &F(radius_star), &F(1.0), &settings);
                    let minus = evaluate_uv_damper(&(-radius), &F(radius_star), &F(1.0), &settings);
                    let params = [F(1.0), F(1.0), radius, F(radius_star), plus, minus, F(0.0)]
                        .map(Complex::new_re);
                    let value = f64::get_evaluator_single(&mut helper)(&params);
                    integral += value.re.0 * radius.0.powi(3 * loop_count as i32 - 1) * step;
                }
                assert!(
                    integral.abs() < 1.0e-10,
                    "{loop_count} loops, r_star={radius_star}: PV={integral}"
                );
            }
        }
    }

    #[test]
    fn uv_damper_can_be_forced_to_one() {
        let settings = UVLocalisationSettings {
            force_uv_dampers_to_one: true,
            ..Default::default()
        };

        assert_eq!(
            evaluate_uv_damper(&F(100.0_f64), &F(1.0_f64), &F(1.0_f64), &settings),
            F(1.0_f64)
        );
    }

    #[test]
    fn uv_damper_dual_can_be_forced_to_constant_one() {
        let settings = UVLocalisationSettings {
            force_uv_dampers_to_one: true,
            ..Default::default()
        };
        let shape = HyperDual::new(simple_n_deriv_shape(1));
        let radius = new_from_values(&shape, &[F(100.0_f64), F(5.0_f64)]);
        let radius_star = new_from_values(&shape, &[F(1.0_f64), F(3.0_f64)]);

        let damper = evaluate_uv_damper(&radius, &radius_star, &F(1.0_f64), &settings);

        assert_eq!(damper.values, vec![F(1.0_f64), F(0.0_f64)]);
    }

    #[test]
    fn test_rstar_t_dependence_evaluator() {
        generate_rstar_t_dependence_evaluator(3).unwrap();
    }

    #[test]
    fn test_rstar_t_dependence_evaluator_zero_derivatives() {
        let evaluator = generate_rstar_t_dependence_evaluator(0).unwrap();
        assert!(!evaluator.supports_t_derivatives());
    }

    /// A profile of the hard-sliver edge order `hard_edge_order`, whatever the LU order, for the
    /// profiles of too low an edge order which the runtime never builds.
    fn profile_with_edge_order(
        settings: &UVLocalisationSettings,
        hard_edge_order: usize,
        max_pole_order: usize,
    ) -> ThresholdDamperProfile<'_> {
        ThresholdDamperProfile {
            settings,
            hard_edge_order,
            max_pole_order,
        }
    }

    /// The dampers `[h_{-1}, …, h_{-p_max}]` of `profile` at scalar or dual radii.
    fn pole_dampers<T: FloatLike, X: DamperNumber<T>>(
        profile: &ThresholdDamperProfile<'_>,
        radius: &X,
        radius_star: &X,
        e_cm: &F<T>,
    ) -> Vec<X> {
        let simple = if profile.settings.force_uv_dampers_to_one {
            radius.one()
        } else {
            SliverPosition::new(radius, radius_star, e_cm, profile.settings)
                .map_or_else(|| radius.zero(), |position| profile.profile(&position))
        };
        std::iter::once(simple)
            .chain(profile.raised_pole_dampers(radius, radius_star, e_cm))
            .collect()
    }

    /// The hard and smooth slivers, each with a fixed and a dynamic width, of the edge ratio
    /// `R = sliver_width/gaussian_width`.
    fn sliver_combinations(sliver_width: f64, gaussian_width: f64) -> [UVLocalisationSettings; 4] {
        [(false, false), (false, true), (true, false), (true, true)].map(
            |(smooth_sliver, dynamic_width)| UVLocalisationSettings {
                sliver_width,
                gaussian_width,
                smooth_sliver,
                dynamic_width,
                ..Default::default()
            },
        )
    }

    /// The half-width `W` of the sliver around `radius_star`.
    fn sliver_half_width<T: FloatLike>(
        settings: &UVLocalisationSettings,
        radius_star: &F<T>,
        e_cm: &F<T>,
    ) -> F<T> {
        let scale = if settings.dynamic_width {
            radius_star
        } else {
            e_cm
        };
        scale.clone() * F::from_f64(settings.sliver_width)
    }

    /// In the limit `R → 0`, `b̃_N = (1-u²)^N` gives the raised dampers in closed form: with a fixed
    /// width `h_{-2} = φ - uφ'` and `h_{-3} = h_{-2} + u²φ''/2`, and with a dynamic width `W = s r*`
    /// `h_{-2} = φ - u(1+su)φ'`. Every damper is one at the pole, zero outside the sliver and one
    /// everywhere when forced, and the simple-pole damper of a profile is that of the runtime.
    #[test]
    fn raised_pole_dampers_have_their_closed_forms() {
        let radius_star = 1.3;
        let e_cm = F(1.0);
        let at = |settings: &UVLocalisationSettings,
                  lu_derivative_order: usize,
                  max_pole_order: usize,
                  u: f64| {
            let profile =
                ThresholdDamperProfile::new(settings, lu_derivative_order, max_pole_order);
            let width = sliver_half_width(settings, &F(radius_star), &e_cm).0;
            pole_dampers(
                &profile,
                &F(radius_star + u * width),
                &F(radius_star),
                &e_cm,
            )
            .into_iter()
            .map(|damper| damper.0)
            .collect_vec()
        };
        let fixed = UVLocalisationSettings {
            sliver_width: 1.0,
            gaussian_width: 2.0_f64.powi(30),
            ..Default::default()
        };
        let dynamic = UVLocalisationSettings {
            dynamic_width: true,
            ..fixed.clone()
        };
        for u in [-0.6, 0.3, 0.5] {
            let u2 = u * u;
            for (settings, lu_derivative_order, max_pole_order, expected) in [
                // N = 1, φ = 1 - u².
                (&fixed, 0, 2, vec![1.0 - u2, 1.0 + u2]),
                // N = 2, φ = (1 - u²)².
                (
                    &fixed,
                    0,
                    3,
                    vec![
                        (1.0 - u2).powi(2),
                        (1.0 - u2) * (1.0 + 3.0 * u2),
                        1.0 + 3.0 * u2 * u2,
                    ],
                ),
                (
                    &fixed,
                    1,
                    2,
                    vec![(1.0 - u2).powi(2), (1.0 - u2) * (1.0 + 3.0 * u2)],
                ),
                // N = 1 and s = 1.
                (&dynamic, 0, 2, vec![1.0 - u2, 1.0 + u2 + 2.0 * u2 * u]),
            ] {
                let actual = at(settings, lu_derivative_order, max_pole_order, u);
                assert_eq!(actual.len(), expected.len());
                for (index, (actual, expected)) in actual.into_iter().zip(expected).enumerate() {
                    assert!(
                        (actual - expected).abs() < 1.0e-12,
                        "{settings:?}, n = {lu_derivative_order}, p = {max_pole_order}: \
                         h_-{} at u = {u} is {actual}, not {expected}",
                        index + 1
                    );
                }
            }
        }

        let shape = HyperDual::new(simple_n_deriv_shape(2));
        for settings in sliver_combinations(1.5, 1.0)
            .iter()
            .chain(&sliver_combinations(0.5, 1.0))
        {
            let width = sliver_half_width(settings, &F(radius_star), &e_cm).0;
            let forced = UVLocalisationSettings {
                force_uv_dampers_to_one: true,
                ..settings.clone()
            };
            for lu_derivative_order in 0..=2 {
                for max_pole_order in 1..=4 {
                    let at = |settings, u| at(settings, lu_derivative_order, max_pole_order, u);
                    for damper in at(settings, 0.0) {
                        assert!((damper - 1.0).abs() < 1.0e-15, "{settings:?}: {damper}");
                    }
                    for u in [-1.5, 1.01, 1.2] {
                        assert!(at(settings, u).iter().all(|damper| *damper == 0.0));
                    }
                    for u in [-1.5, -0.4, 0.0, 0.7] {
                        assert!(at(&forced, u).iter().all(|damper| *damper == 1.0));
                    }

                    let profile =
                        ThresholdDamperProfile::new(settings, lu_derivative_order, max_pole_order);
                    for u in [-0.9, -0.2, 0.4, 0.99] {
                        let radius = radius_star + u * width;
                        let scalar = profile.simple_pole_damper(&F(radius), &F(radius_star), &e_cm);
                        let [radius, fixed_star] = [[radius, 0.4, 0.1], [radius_star, 0.7, 0.0]]
                            .map(|values| new_from_values(&shape, &values.map(F)));
                        let dual = profile.simple_pole_damper(&radius, &fixed_star, &e_cm);
                        let model = pole_dampers(&profile, &radius, &fixed_star, &e_cm).remove(0);
                        for (actual, expected) in std::iter::once(&scalar)
                            .chain(&dual.values)
                            .zip(model.values.iter().take(1).chain(&model.values))
                        {
                            assert!(
                                (actual.0 - expected.0).abs()
                                    <= 1.0e-14 * expected.0.abs().max(1.0),
                                "{settings:?} at u = {u}: {actual} != {expected}"
                            );
                        }
                    }
                }
            }
        }
    }

    /// `h_{-k}(r, a)/(r-a)^k = ∂_a^(k-1) [h_{-1}(r, a)/(r-a)]/(k-1)!`, which the runtime simple-pole
    /// damper gives independently when `r*` is the dual variable, including the `r*`-dependence of
    /// a dynamic width. Each `h_{-k} = 1 + O((r-a)^k)` keeps the Laurent coefficients: at a tenth
    /// of the distance, `h_{-k} - 1` shrinks at least `10^k/2`-fold.
    #[test]
    fn raised_pole_dampers_are_divided_differences_of_the_simple_pole_damper() {
        let radius_star = q(1.3);
        let e_cm = q(1.0);
        for settings in [
            sliver_combinations(0.5, 1.0),
            sliver_combinations(1.5, 1.0),
            sliver_combinations(10.0, 1.0),
        ]
        .iter()
        .flatten()
        {
            let width = sliver_half_width(settings, &radius_star, &e_cm);
            // The profile varies over min(W, σ).
            let profile_scale = width * q(settings.gaussian_width.min(settings.sliver_width))
                / q(settings.sliver_width);
            for lu_derivative_order in 0..=2 {
                for max_pole_order in [2, 3, 5] {
                    let profile =
                        ThresholdDamperProfile::new(settings, lu_derivative_order, max_pole_order);
                    let shape = HyperDual::new(simple_n_deriv_shape(max_pole_order - 1));
                    let moving_star = shape.variable(0, radius_star);
                    for u in [-0.9, -0.45, 0.2, 0.7, 0.97] {
                        let radius = radius_star + q(u) * width;
                        let dampers = pole_dampers(&profile, &radius, &radius_star, &e_cm);
                        let fixed_radius = new_constant(&moving_star, &radius);
                        let kernel = profile.simple_pole_damper(&fixed_radius, &moving_star, &e_cm)
                            / (fixed_radius - moving_star.clone());
                        for (index, damper) in dampers.iter().enumerate() {
                            let expected =
                                kernel.values[index] * power(radius - radius_star, index as u8 + 1);
                            assert!(
                                (*damper - expected).abs().into_ff64().0
                                    <= 1.0e-25 * expected.abs().into_ff64().0.max(1.0),
                                "{settings:?}, n = {lu_derivative_order}, p = {max_pole_order}: \
                                 h_-{} at u = {u} is {damper}, not {expected}",
                                index + 1
                            );
                        }
                    }
                    for sign in [-1.0, 1.0] {
                        let shifted = [1.0e-2, 1.0e-3, 1.0e-4].map(|fraction| {
                            let radius = radius_star + q(sign * fraction) * profile_scale;
                            pole_dampers(&profile, &radius, &radius_star, &e_cm)
                                .into_iter()
                                .map(|damper| (damper - q(1.0)).abs().into_ff64().0)
                                .collect_vec()
                        });
                        for pole_order in 2..=max_pole_order {
                            for pair in shifted.windows(2) {
                                let [near, nearer] =
                                    [&pair[0], &pair[1]].map(|shifted| shifted[pole_order - 1]);
                                assert!(
                                    nearer
                                        <= 2.0 * 0.1_f64.powi(pole_order as i32) * near + 1.0e-30,
                                    "{settings:?}, n = {lu_derivative_order}, p = {max_pole_order}: \
                                     h_-{pole_order} - 1 falls from {near} to {nearer} only"
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    /// A numerator `G` of the threshold poles, at dual radii.
    type DualNumerator<'a, T> = dyn Fn(&HyperDual<F<T>>) -> HyperDual<F<T>> + 'a;

    /// The counterterm terms `c_{-k}^x h_{-k}(r, x)/(r-x)^k` of the pole `G(r)/Π_x (r-x)^(m_x)` at
    /// each threshold `x` of multiplicity `m_x` in `thresholds`, damped by its profile, at the
    /// `t`-dual radius `radius`.
    fn threshold_counterterm_terms<T: FloatLike>(
        thresholds: &[(F<T>, usize, ThresholdDamperProfile<'_>)],
        numerator: &DualNumerator<'_, T>,
        radius: &HyperDual<F<T>>,
        e_cm: &F<T>,
    ) -> Vec<HyperDual<F<T>>> {
        let mut terms = Vec::new();
        for (index, (threshold, multiplicity, profile)) in thresholds.iter().enumerate() {
            // c_{-k} = [ε^(m-k)] G(x+ε)/Π_{y≠x} (x+ε-y)^(m_y).
            let node =
                HyperDual::new(simple_n_deriv_shape(*multiplicity)).variable(0, threshold.clone());
            let regular = thresholds
                .iter()
                .enumerate()
                .filter(|(other, _)| *other != index)
                .fold(numerator(&node), |regular, (_, (other, power, _))| {
                    let gap = node.clone() - new_constant(&node, other);
                    (0..*power).fold(regular, |regular, _| regular / gap.clone())
                });
            let fixed_threshold = new_constant(radius, threshold);
            let distance = radius.clone() - fixed_threshold.clone();
            let dampers = pole_dampers(profile, radius, &fixed_threshold, e_cm);
            let mut pole = new_constant(radius, &threshold.one());
            for (order, damper) in dampers.into_iter().enumerate().take(*multiplicity) {
                pole /= distance.clone();
                let coefficient = new_constant(radius, &regular.values[multiplicity - order - 1]);
                terms.push(damper * pole.clone() * coefficient);
            }
        }
        terms
    }

    /// The radius `t r` as a Taylor series in the LU rescaling `t` around `t = 1`, to order
    /// `lu_derivative_order`, in any precision.
    fn rescaled_radius<T: FloatLike>(radius: &F<T>, lu_derivative_order: usize) -> HyperDual<F<T>> {
        let mut values = vec![radius.zero(); lu_derivative_order + 1];
        values[0] = radius.clone();
        if let Some(slope) = values.get_mut(1) {
            *slope = radius.clone();
        }
        new_from_values(
            &HyperDual::new(simple_n_deriv_shape(lu_derivative_order)),
            &values,
        )
    }

    /// The `t`-Taylor coefficients of `[ε^order] (G K)(a+ε)` and of the next order, at the radius
    /// `t r` of [`rescaled_radius`], for the kernel `K(x) = h_{-1}(r, x)/(r-x)` of `profile`:
    /// the limit of the confluent divided differences of `G K` over `order + 1` nodes that
    /// coalesce at `a`.
    fn coalesced_kernel_coefficients<T: FloatLike>(
        profile: &ThresholdDamperProfile<'_>,
        numerator: &DualNumerator<'_, T>,
        radius: &F<T>,
        threshold: &F<T>,
        e_cm: &F<T>,
        lu_derivative_order: usize,
        order: usize,
    ) -> [Vec<F<T>>; 2] {
        let shape = mixed_derivative_shape(&[lu_derivative_order, order + 1]);
        let unit = HyperDual::from_values(shape.clone(), vec![radius.zero(); shape.len()]);
        let rescaled = if lu_derivative_order > 0 {
            unit.variable(0, radius.one()) * new_constant(&unit, radius)
        } else {
            new_constant(&unit, radius)
        };
        let moving = unit.variable(1, threshold.clone());
        let kernel =
            profile.simple_pole_damper(&rescaled, &moving, e_cm) / (rescaled - moving.clone());
        let product = numerator(&moving) * kernel;
        [order, order + 1].map(|power| {
            (0..=lu_derivative_order)
                .map(|j| {
                    let index = shape
                        .iter()
                        .position(|component| component[..] == [j, power])
                        .expect("the rectangular shape has every coefficient");
                    product.values[index].clone()
                })
                .collect()
        })
    }

    /// The counterterms of the thresholds of `G(r)/((r-a)^(m_a) (r-b)^(m_b))` contract its
    /// Laurent coefficients with the dampers of one kernel `K(x) = h_{-1}(r, x)/(r-x)`, so they
    /// add up to the confluent divided difference of `G K` over the nodes `a` and `b`. Its limit
    /// `[ε^(m_a+m_b-1)] (G K)(a+ε)` is regular as `b → a`, while the separate terms grow like
    /// `|a-b|^(1-m_a-m_b)`. The sum matches the limit to `O(|a-b|)` plus the rounding of its
    /// terms, in double and quad precision, for `|a-b| = 1e-3, 1e-6, 1e-9`, raised poles of both
    /// thresholds, a numerator from nonlinear E-surfaces `√(r²+μ²) - √(x²+μ²)`, every
    /// `t`-derivative to LU cut order 3, hard and smooth slivers with a fixed and a dynamic width,
    /// and radii on the mirrored side `r < 0`. A hard sliver needs one profile for both thresholds:
    /// for a moderate `R`, the edge order of the simple pole of `b` alone leaves a spurious pole in
    /// `a - b`.
    #[test]
    fn coalescing_thresholds_keep_their_counterterm_sum_regular() {
        fn check<T: FloatLike>() {
            let e_cm = F::<T>::from_f64(1.0);
            let a = F::<T>::from_f64(1.3);
            let mass_squared = F::<T>::from_f64(0.49);
            let epsilon = e_cm.epsilon();
            for settings in [
                sliver_combinations(1.5, 1.0),
                sliver_combinations(0.5, 1.0),
                sliver_combinations(10.0, 1.0),
            ]
            .iter()
            .flatten()
            {
                let width = sliver_half_width(settings, &a, &e_cm);
                // For R = 10 the profiles of different edge orders differ by O(exp(-R²)) alone.
                let moderate_hard_sliver = !settings.smooth_sliver
                    && settings.sliver_width <= 1.5 * settings.gaussian_width;
                for (m_a, m_b) in [(2, 1), (3, 1), (2, 2)] {
                    let order = m_a + m_b - 1;
                    for lu_derivative_order in 0..=2 {
                        let shared = ThresholdDamperProfile::new(
                            settings,
                            lu_derivative_order,
                            m_a.max(m_b),
                        );
                        let own = ThresholdDamperProfile::new(settings, lu_derivative_order, m_b);
                        for separation in [1.0e-3, 1.0e-6, 1.0e-9] {
                            let b = a.clone() + F::from_f64(separation);
                            for nonlinear in [false, true] {
                                // G = (1 + x/3) Π_y ((x-y)/η_y(x))^(m_y), η_y = E(x) - E(y).
                                let numerator = |x: &HyperDual<F<T>>| {
                                    let one = new_constant(x, &e_cm);
                                    if !nonlinear {
                                        return one;
                                    }
                                    let energy = |y: &HyperDual<F<T>>| {
                                        (y.clone() * y.clone() + new_constant(y, &mass_squared))
                                            .sqrt()
                                    };
                                    let mut numerator =
                                        one + x.clone() * new_constant(x, &F::from_f64(1.0 / 3.0));
                                    for (threshold, power) in [(&a, m_a), (&b, m_b)] {
                                        let threshold = new_constant(x, threshold);
                                        let factor = (energy(x) + energy(&threshold))
                                            / (x.clone() + threshold);
                                        for _ in 0..power {
                                            numerator *= factor.clone();
                                        }
                                    }
                                    numerator
                                };
                                let mut largest_mismatch = 0.0_f64;
                                for u in [-0.95, -0.6, -0.3, 0.3, 0.7] {
                                    let radius_value = a.clone() + F::from_f64(u) * &width;
                                    let radius =
                                        rescaled_radius(&radius_value, lu_derivative_order);
                                    let [expected, next] = coalesced_kernel_coefficients(
                                        &shared,
                                        &numerator,
                                        &radius_value,
                                        &a,
                                        &e_cm,
                                        lu_derivative_order,
                                        order,
                                    );
                                    let sum_and_tolerance = |profile_b| {
                                        let terms = threshold_counterterm_terms(
                                            &[
                                                (a.clone(), m_a, shared),
                                                (b.clone(), m_b, profile_b),
                                            ],
                                            &numerator,
                                            &radius,
                                            &e_cm,
                                        );
                                        (0..=lu_derivative_order)
                                            .map(|j| {
                                                let (sum, magnitude) = terms.iter().fold(
                                                    (e_cm.zero(), e_cm.zero()),
                                                    |(sum, magnitude), term| {
                                                        (
                                                            sum + &term.values[j],
                                                            magnitude + term.values[j].abs(),
                                                        )
                                                    },
                                                );
                                                let tolerance =
                                                    F::<T>::from_f64(4.0 * m_b as f64 * separation)
                                                        * (expected[j].abs() + next[j].abs())
                                                        + F::<T>::from_f64(1.0e3)
                                                            * &epsilon
                                                            * magnitude;
                                                (sum, tolerance)
                                            })
                                            .collect_vec()
                                    };
                                    for (j, (sum, tolerance)) in
                                        sum_and_tolerance(shared).into_iter().enumerate()
                                    {
                                        let error = (sum.clone() - &expected[j]).abs();
                                        assert!(
                                            error <= tolerance,
                                            "{settings:?}, ({m_a}, {m_b}), n = \
                                             {lu_derivative_order}, |a-b| = {separation}, \
                                             nonlinear {nonlinear}, u = {u}: coefficient {j} \
                                             is {sum}, not {}",
                                            expected[j]
                                        );
                                    }
                                    if moderate_hard_sliver && m_b < m_a {
                                        let (sum, tolerance) = sum_and_tolerance(own).remove(0);
                                        let mismatch =
                                            ((sum - &expected[0]).abs() / tolerance).into_ff64().0;
                                        largest_mismatch = largest_mismatch.max(mismatch);
                                    }
                                }
                                if moderate_hard_sliver && m_b < m_a {
                                    assert!(
                                        largest_mismatch > 1.0e3,
                                        "{settings:?}, ({m_a}, {m_b}), n = {lu_derivative_order}, \
                                         |a-b| = {separation}: the profile of b alone only \
                                         misses by {largest_mismatch} tolerances"
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
        check::<f64>();
        check::<Q>();
    }

    pub(super) type Q = crate::utils::f128;

    pub(super) fn q(value: f64) -> F<Q> {
        F::<Q>::from_f64(value)
    }

    fn power(base: F<Q>, exponent: u8) -> F<Q> {
        (0..exponent).fold(q(1.0), |power, _| power * base)
    }

    /// `∫_a^b` of every component of `integrand`, by ten-point Gauss-Legendre on `panels` equal
    /// panels.
    fn gauss_legendre<const N: usize>(
        a: F<Q>,
        b: F<Q>,
        panels: usize,
        mut integrand: impl FnMut(F<Q>) -> [F<Q>; N],
    ) -> [F<Q>; N] {
        // Nodes and weights on [0, 1] of the symmetric rule on [-1, 1].
        let nodes = [
            (0.148_874_338_981_631_2, 0.295_524_224_714_752_9),
            (0.433_395_394_129_247_2, 0.269_266_719_309_996_4),
            (0.679_409_568_299_024_4, 0.219_086_362_515_982_04),
            (0.865_063_366_688_984_5, 0.149_451_349_150_580_6),
            (0.973_906_528_517_171_7, 0.066_671_344_308_688_14),
        ];
        let panel = (b - a) / q(panels as f64);
        let mut integral = [q(0.0); N];
        for index in 0..panels {
            let center = a + (q(index as f64) + q(0.5)) * panel;
            for (node, weight) in nodes {
                for sign in [-1.0, 1.0] {
                    let values = integrand(center + q(sign * node / 2.0) * panel);
                    for (sum, value) in integral.iter_mut().zip(values) {
                        *sum += value * q(weight / 2.0) * panel;
                    }
                }
            }
        }
        integral
    }

    /// The panels of `[-W, W]` around a pole at zero, for a damper that varies over
    /// `profile_scale ≤ W`. Few and odd central panels within a quarter of that scale put the pole
    /// at a panel center, which keeps every node at least `profile_scale/140` from the cancellation
    /// in `D - 1`, and fine panels resolve the peaks that the high derivatives of a smooth sliver
    /// take near its edge.
    fn pole_windows(half_line: F<Q>, profile_scale: F<Q>) -> [(F<Q>, F<Q>, usize); 5] {
        let center = profile_scale / q(4.0);
        let inner_edge = half_line * q(0.85);
        [
            (-half_line, -inner_edge, 100),
            (-inner_edge, -center, 80),
            (-center, center, 5),
            (center, inner_edge, 80),
            (inner_edge, half_line, 100),
        ]
    }

    /// The Hadamard finite parts of `∫_R D(t)/t^k dt` for the dampers `D` of `dampers` and their
    /// pole orders `k` in `orders`, when every `D = 1 + O(t^k)` vanishes beyond `|t| = half_line`
    /// and varies over `profile_scale`, see [`pole_windows`].
    ///
    /// The finite part of `∫_{-W}^{W} dt/t^k` is `-2/((k-1) W^(k-1))` for even `k` and zero for odd
    /// `k`; the rest, `∫_{-W}^{W} (D(t)-1)/t^k dt`, converges and is integrated in quad precision.
    fn hadamard_finite_parts<const N: usize>(
        half_line: F<Q>,
        profile_scale: F<Q>,
        orders: [u8; N],
        dampers: impl Fn(F<Q>) -> [F<Q>; N],
    ) -> [f64; N] {
        let integrand = |t: F<Q>| {
            let dampers = dampers(t);
            std::array::from_fn(|index| (dampers[index] - q(1.0)) / power(t, orders[index]))
        };
        let mut integrals = [q(0.0); N];
        for (a, b, panels) in pole_windows(half_line, profile_scale) {
            let piece: [F<Q>; N] = gauss_legendre(a, b, panels, integrand);
            for (sum, piece) in integrals.iter_mut().zip(piece) {
                *sum += piece;
            }
        }
        std::array::from_fn(|index| {
            let order = orders[index];
            let mut finite_part = integrals[index];
            if order.is_multiple_of(2) {
                finite_part -= q(2.0) / (q(f64::from(order - 1)) * power(half_line, order - 1));
            }
            finite_part.into_ff64().0
        })
    }

    /// The mirrored radial integral of a damped pole `h_{-k}(Δ)/Δ^k` is its Hadamard finite part
    /// over the whole line `FP ∫_R dΔ h_{-k}(Δ)/Δ^k`, which vanishes with that of `1/Δ^k` for the
    /// even profile `φ`. The `n`-th LU derivative moves the sliver edge, which the hyperduals
    /// differentiate through pointwise, so every Taylor coefficient keeps the zero finite part only
    /// if each damped pole is `C^(n-1)` across the edge: `N = n + k - 1` for a hard sliver on a
    /// side whose highest pole order is `k`. This holds for every pole order through five, hard
    /// and smooth slivers with a fixed and a dynamic width, both `R² < 1/2` and the default
    /// `R = 10`, and LU cut orders one to four. A dynamic sliver of the default width reaches
    /// across `r = 0`, onto the mirrored pole. One edge order fewer leaves a moving-boundary term:
    /// `-2φ(1)/W` for `h_{-2}` at the zeroth LU order, and `2 r* b(W⁻)/W` and `2 h_{-2}(W⁻)/W` in the
    /// first coefficient at the first one.
    #[test]
    fn damped_threshold_poles_keep_a_zero_hadamard_finite_part_in_every_lu_derivative() {
        let radius_star = q(1.3);
        let e_cm = q(1.0);
        for settings in sliver_combinations(0.5, 1.0)
            .iter()
            .chain(&sliver_combinations(10.0, 1.0))
        {
            let half_line = sliver_half_width(settings, &radius_star, &e_cm);
            let profile_scale = half_line
                * q(settings.gaussian_width.min(settings.sliver_width) / settings.sliver_width);
            for pole_order in 1..=5_u8 {
                let index = usize::from(pole_order) - 1;
                // The scalar dampers, as at the zeroth LU order.
                let profile = ThresholdDamperProfile::new(settings, 0, index + 1);
                let [scalar] = hadamard_finite_parts(half_line, profile_scale, [pole_order], |t| {
                    [pole_dampers(&profile, &(radius_star + t), &radius_star, &e_cm)[index]]
                });
                let width_scale = power(half_line, pole_order - 1).into_ff64().0;
                assert!(
                    scalar.abs() * width_scale < 1.0e-12,
                    "{settings:?}: order {pole_order} has scalar finite part {scalar}"
                );

                for lu_derivative_order in 1..=3 {
                    let profile =
                        ThresholdDamperProfile::new(settings, lu_derivative_order, index + 1);
                    let finite_parts = lu_rescaled_finite_parts(
                        pole_order,
                        lu_derivative_order,
                        radius_star,
                        half_line,
                        profile_scale,
                        |radius, radius_star| {
                            pole_dampers(&profile, radius, radius_star, &e_cm).swap_remove(index)
                        },
                    );
                    for (j, [finite_part, scale]) in finite_parts.into_iter().enumerate() {
                        assert!(
                            finite_part.abs() < 1.0e-12 * scale,
                            "{settings:?}: order {pole_order} at LU order {lu_derivative_order} \
                             has finite part {finite_part} in coefficient {j} of scale {scale}"
                        );
                    }
                }
            }
        }

        // R = 1 and W = 1.5 > r*, so the lower edge s = r* - W of the reproducer is mirrored.
        let reproducer = UVLocalisationSettings {
            sliver_width: 1.5,
            gaussian_width: 1.5,
            ..Default::default()
        };
        let half_line = q(1.5);
        let edge_damp = (-1.0_f64).exp();
        // N = 0 takes φ = exp(-u²R²), which jumps from φ(1) = exp(-R²) to zero at the edge.
        let low = profile_with_edge_order(&reproducer, 0, 2);
        let [biased] = hadamard_finite_parts(half_line, half_line, [2], |t| {
            [pole_dampers(&low, &(radius_star + t), &radius_star, &e_cm)[1]]
        });
        let expected = -2.0 * edge_damp / 1.5;
        assert!(
            (biased - expected).abs() * 1.5 < 1.0e-12,
            "{biased} != {expected}"
        );
        // At the first LU order, N = k - 1 leaves b(W⁻) = exp(-R²) of b̃_0 at the edge, and
        // h_{-2}(W⁻) = -φ'(1) = 2R²/(exp(R²) - 1) of b̃_1.
        let raised_edge_damp = 2.0 / (1.0_f64.exp() - 1.0);
        assert!((2.0 * raised_edge_damp / 1.5 - 1.552).abs() < 1.0e-3);
        for (pole_order, expected) in [
            (1, 2.0 * 1.3 * edge_damp / 1.5),
            (2, 2.0 * raised_edge_damp / 1.5),
        ] {
            let index = usize::from(pole_order) - 1;
            let low = profile_with_edge_order(&reproducer, index, index + 1);
            let finite_parts = lu_rescaled_finite_parts(
                pole_order,
                1,
                radius_star,
                half_line,
                half_line,
                |radius, star| pole_dampers(&low, radius, star, &e_cm).swap_remove(index),
            );
            let [[value, value_scale], [slope, slope_scale]] = finite_parts[..] else {
                unreachable!("the first LU order has two coefficients")
            };
            assert!(value.abs() < 1.0e-12 * value_scale, "{value}");
            assert!(
                (slope - expected).abs() < 1.0e-12 * slope_scale,
                "order {pole_order}: {slope} != {expected}"
            );
        }
    }

    /// The raised dampers depend on `Δ/W` and `R = W/σ` alone, at every scale and in every dual
    /// component, and stay finite where an exponential underflows or `R` is extreme.
    #[test]
    fn raised_pole_dampers_are_dimensionless_and_finite_at_extreme_scales() {
        let shape = HyperDual::new(simple_n_deriv_shape(2));
        let fractions = [-0.95, -0.5, 0.0, 0.3, 0.9];
        // Radius and r* move with their scale, so every dual component is scale-free.
        let sample = |settings: &UVLocalisationSettings,
                      lu_derivative_order: usize,
                      fraction: f64,
                      scale: f64| {
            let profile = ThresholdDamperProfile::new(settings, lu_derivative_order, 4);
            let radius_star = 1.3 * scale;
            let e_cm = F(scale);
            let radius =
                radius_star + fraction * sliver_half_width(settings, &F(radius_star), &e_cm).0;
            let scalar = profile.raised_pole_dampers(&F(radius), &F(radius_star), &e_cm);
            let dual = profile.raised_pole_dampers(
                &new_from_values(&shape, &[F(radius), F(0.4 * scale), F(0.0)]),
                &new_from_values(&shape, &[F(radius_star), F(0.7 * scale), F(0.0)]),
                &e_cm,
            );
            let dual = dual
                .into_iter()
                .flat_map(|damper| damper.values)
                .collect_vec();
            (scalar, dual)
        };
        for settings in sliver_combinations(0.5, 1.0)
            .iter()
            .chain(&sliver_combinations(2.0, 1.0))
        {
            for lu_derivative_order in [0, 2] {
                for fraction in fractions {
                    let (scalar, dual) = sample(settings, lu_derivative_order, fraction, 1.0);
                    for scale in [1.0e-150, 1.0e150] {
                        let (scaled_scalar, scaled_dual) =
                            sample(settings, lu_derivative_order, fraction, scale);
                        for (actual, expected) in scaled_scalar
                            .iter()
                            .zip(&scalar)
                            .chain(scaled_dual.iter().zip(&dual))
                        {
                            assert!(
                                actual.0.is_finite()
                                    && (actual.0 - expected.0).abs()
                                        <= 1.0e-12 * expected.0.abs().max(1.0e-300),
                                "{settings:?} at u = {fraction}, scale {scale}: {actual} != \
                                 {expected}"
                            );
                        }
                    }
                }
                // A smooth damper underflows before the sliver edge; a hard one stays finite.
                for fraction in [0.99, 1.0 - 1.0e-6, 1.0 - 1.0e-12, 1.0 - 1.0e-15] {
                    for scale in [1.0e-150, 1.0, 1.0e150] {
                        let (scalar, dual) = sample(settings, lu_derivative_order, fraction, scale);
                        for value in scalar.iter().chain(&dual) {
                            assert!(
                                value.0.is_finite(),
                                "{settings:?} at u = {fraction}: {value}"
                            );
                        }
                    }
                }
            }
        }

        // R = 1e-160 leaves R² subnormal, at the limit R → 0 of N = 3: φ = (1-u²)³,
        // h_{-2} = (1-u²)²(1+5u²), h_{-3} = 1+9u⁴-10u⁶ and h_{-4} = 1-3u⁴+10u⁶, while R = 1e150
        // confines every damper to the pole.
        for gaussian_width in [1.0e160, 1.0e-150] {
            let settings = UVLocalisationSettings {
                sliver_width: 1.0,
                gaussian_width,
                ..Default::default()
            };
            for fraction in [-0.5, 0.0, 0.25] {
                let (scalar, dual) = sample(&settings, 0, fraction, 1.0);
                let u2 = fraction * fraction;
                let expected = if gaussian_width > 1.0 {
                    vec![
                        (1.0 - u2).powi(2) * (1.0 + 5.0 * u2),
                        1.0 + 9.0 * u2 * u2 - 10.0 * u2 * u2 * u2,
                        1.0 - 3.0 * u2 * u2 + 10.0 * u2 * u2 * u2,
                    ]
                } else if fraction == 0.0 {
                    vec![1.0; 3]
                } else {
                    vec![0.0; 3]
                };
                for (actual, expected) in scalar.iter().zip(expected) {
                    assert!(
                        (actual.0 - expected).abs() < 1.0e-15,
                        "σ = {gaussian_width} at u = {fraction}: {actual} != {expected}"
                    );
                }
                for value in &dual {
                    assert!(value.0.is_finite(), "σ = {gaussian_width}: {dual:?}");
                }
            }
        }
    }

    /// For `R > 1`, the raised dampers expand in the Gaussian position `v = Ru = Δ/σ`, so no
    /// intermediate overflows at the largest valid `R`. Along `r(t) = 2 + 2t` around `a = 1` with
    /// `σ = 1`, `v = 1 + 2t`, and at `n = 2` and `p_max = 2` every profile is `φ = e^(-v²)`: the
    /// `P`-ratio of the hard profile of edge order `N = 3` is one, and the sliver term `u²/(1-u²)`
    /// of a smooth one is below `R^-2`. A fixed width gives `h_{-1} = e^(-v²)` with the Taylor
    /// coefficients `[1, -4, 4]/e` and `h_{-2} = φ - uφ' = e^(-v²)(1 + 2v²)` with `[3, -4, -12]/e`.
    /// A dynamic width `W = s a` with `su = v` gives `h_{-2} = φ - u(1+su)φ' =
    /// e^(-v²)(1 + 2v² + 2v³)` with `[5, 0, -28]/e`. Where the Gaussian underflows, up to the
    /// sliver edge `|u| → 1`, every damper and derivative is exactly zero.
    #[test]
    fn raised_pole_dampers_expand_in_gaussian_widths_at_large_edge_ratios() {
        let shape = HyperDual::new(simple_n_deriv_shape(2));
        let e = 1.0_f64.exp();
        let radius = new_from_values(&shape, &[F(2.0), F(2.0), F(0.0)]);
        let radius_star = new_from_values(&shape, &[F(1.0), F(0.0), F(0.0)]);
        for edge_ratio in [1.0e8, 1.0e150, 1.0e154] {
            for settings in sliver_combinations(edge_ratio, 1.0) {
                let profile = ThresholdDamperProfile::new(&settings, 2, 2);
                let dampers = pole_dampers(&profile, &radius, &radius_star, &F(1.0));
                let simple = profile.simple_pole_damper(&radius, &radius_star, &F(1.0));
                let raised = if settings.dynamic_width {
                    [5.0, 0.0, -28.0]
                } else {
                    [3.0, -4.0, -12.0]
                };
                for (damper, expected) in [
                    (&simple, [1.0, -4.0, 4.0]),
                    (&dampers[0], [1.0, -4.0, 4.0]),
                    (&dampers[1], raised),
                ] {
                    for (actual, expected) in damper.values.iter().zip(expected) {
                        assert!(
                            (actual.0 - expected / e).abs() <= 1.0e-14,
                            "{settings:?}: {:?} is not {expected}/e",
                            damper.values
                        );
                    }
                }

                // The dual radius crosses Gaussian widths at the rate of sliver widths.
                let width = sliver_half_width(&settings, &F(1.0), &F(1.0)).0;
                for fraction in [-1.0e-153, 0.5, -0.999, 1.0 - 1.0e-12, 1.0 - 1.0e-16] {
                    let radius = new_from_values(
                        &shape,
                        &[F(1.0 + fraction * width), F(0.4 * width), F(0.0)],
                    );
                    let dampers = pole_dampers(&profile, &radius, &radius_star, &F(1.0));
                    let scalar =
                        pole_dampers(&profile, &radius.values[0], &radius_star.values[0], &F(1.0));
                    for (dual, scalar) in dampers.iter().zip(&scalar) {
                        assert_eq!(dual.values[0], *scalar, "{settings:?} at u = {fraction}");
                        for value in &dual.values {
                            assert!(
                                value.0.is_finite(),
                                "{settings:?} at u = {fraction}: {:?}",
                                dual.values
                            );
                            if fraction.abs() >= 0.5 {
                                assert_eq!(value.0, 0.0, "{settings:?} at u = {fraction}");
                            }
                        }
                    }
                }
            }
        }
    }

    /// A smooth simple-pole damper is the bump of the dimensionless position `u` that the raised
    /// dampers expand, so a threshold `a = 2^-1023`, whose `Δ²` and `W²` underflow, keeps the
    /// dampers of `a = 1` at `u = 1/2` and `R = 1` exactly, with
    /// `h_{-1} = exp(-u²R² - u²/(1-u²)) = exp(-1/4 - 1/3)`, in every dual component.
    #[test]
    fn smooth_simple_pole_dampers_share_the_dimensionless_bump_of_the_raised_poles() {
        let settings = UVLocalisationSettings {
            sliver_width: 1.0,
            gaussian_width: 1.0,
            smooth_sliver: true,
            dynamic_width: true,
            ..Default::default()
        };
        let shape = HyperDual::new(simple_n_deriv_shape(2));
        let e_cm = F(1.0);
        // `[h_{-1}` of every path`]` and the raised dampers, at scalar and at dual radii `r + at`.
        let dampers = |a: f64| {
            let (radius, radius_star) = (F(1.5 * a), F(a));
            let dual_radius = new_from_values(&shape, &[radius, F(a), F(0.0)]);
            let dual_star = new_from_values(&shape, &[radius_star, F(0.0), F(0.0)]);
            let simple = ThresholdDamperProfile::new(&settings, 1, 1);
            let raised = ThresholdDamperProfile::new(&settings, 1, 3);
            let mut scalar = vec![
                evaluate_uv_damper(&radius, &radius_star, &e_cm, &settings),
                simple.simple_pole_damper(&radius, &radius_star, &e_cm),
                raised.simple_pole_damper(&radius, &radius_star, &e_cm),
            ];
            scalar.extend(pole_dampers(&raised, &radius, &radius_star, &e_cm));
            let mut dual = vec![
                evaluate_uv_damper(&dual_radius, &dual_star, &e_cm, &settings),
                simple.simple_pole_damper(&dual_radius, &dual_star, &e_cm),
                raised.simple_pole_damper(&dual_radius, &dual_star, &e_cm),
            ];
            dual.extend(pole_dampers(&raised, &dual_radius, &dual_star, &e_cm));
            (scalar, dual)
        };
        let subnormal = f64::from_bits(1 << 51);
        assert_eq!(subnormal, 2.0_f64.powi(-1023));
        let (scalar, dual) = dampers(1.0);
        let (subnormal_scalar, subnormal_dual) = dampers(subnormal);
        let expected = (-0.25_f64 - 1.0 / 3.0).exp();
        assert!((expected - 0.558_035_15).abs() < 1.0e-8);
        for (index, (damper, subnormal_damper)) in scalar.iter().zip(&subnormal_scalar).enumerate()
        {
            assert_eq!(damper, subnormal_damper, "damper {index}");
            if index < 4 {
                assert!(
                    (damper.0 - expected).abs() <= 1.0e-15,
                    "h_-1 of path {index} is {damper}"
                );
            }
        }
        for (index, (damper, subnormal_damper)) in dual.iter().zip(&subnormal_dual).enumerate() {
            assert_eq!(damper.values[0], scalar[index], "dual damper {index}");
            assert_eq!(
                damper.values, subnormal_damper.values,
                "dual damper {index}"
            );
            assert!(damper.values.iter().all(|value| value.0.is_finite()));
            if index < 4 {
                assert_eq!(damper.values, dual[0].values, "h_-1 of path {index}");
            }
        }
    }

    /// The counterterm sum of coalescing thresholds that straddle the sliver edge of `r` is not
    /// regular for a hard sliver. At `r = 2`, `W = σ = 1` and `n = 0`, `G/((r-a)²(r-b))` with
    /// `G = 1`, `a = 1 - ε` and `b = 1 + ε` puts `a` beyond the edge and `b` inside it, where
    /// `h_{-1} = b̃_1(1 - ε) = (2ε + ε²)/(e - 1) + O(ε³)`. With `c_{-1}^b = 1/(4ε²)` the sum is
    /// `(1 + 3ε/2 + O(ε²))/(2(e - 1)ε)`, while the flat smooth bump keeps it negligible.
    #[test]
    fn hard_slivers_leave_thresholds_straddling_their_edge_irregular() {
        let e_cm = F(1.0);
        let radius = rescaled_radius(&F(2.0), 0);
        let numerator = |x: &HyperDual<F<f64>>| new_constant(x, &F(1.0));
        for smooth_sliver in [false, true] {
            let settings = UVLocalisationSettings {
                sliver_width: 1.0,
                gaussian_width: 1.0,
                smooth_sliver,
                ..Default::default()
            };
            let profile = ThresholdDamperProfile::new(&settings, 0, 2);
            for epsilon in [1.0e-3, 1.0e-4, 1.0e-5] {
                let sum = threshold_counterterm_terms(
                    &[
                        (F(1.0 - epsilon), 2, profile),
                        (F(1.0 + epsilon), 1, profile),
                    ],
                    &numerator,
                    &radius,
                    &e_cm,
                )
                .iter()
                .map(|term| term.values[0].0)
                .sum::<f64>();
                if smooth_sliver {
                    assert!(sum.abs() < 1.0e-100, "smooth sum at ε = {epsilon}: {sum}");
                } else {
                    let scaled = sum * 2.0 * (1.0_f64.exp() - 1.0) * epsilon;
                    assert!(
                        (scaled - 1.0 - 1.5 * epsilon).abs() <= 10.0 * epsilon * epsilon,
                        "hard sum at ε = {epsilon}: {sum}, scaled {scaled}"
                    );
                }
            }
        }
    }

    /// The exponential of the dampers keeps its Taylor coefficients exact beyond order 21, where
    /// the factorials of the power series overflow `usize`: `e^(x₀)/m!` in one variable to order
    /// 25, and `e^(x₀+2y₀) 2^j/(i! j!)` in two. Smooth raised dampers to `p_max = 22`, and hard
    /// ones of edge order `N = 22`, stay the divided differences of their simple-pole damper,
    /// whose `r*`-derivatives to order 22 the runtime takes independently.
    #[test]
    fn dampers_keep_their_taylor_coefficients_beyond_order_twenty_one() {
        let x = HyperDual::<F<f64>>::new(simple_n_deriv_shape(25)).variable(0, F(0.3));
        let mut factorial = 1.0_f64;
        for (order, value) in x.taylor_exp().values.iter().enumerate() {
            factorial *= order.max(1) as f64;
            let expected = 0.3_f64.exp() / factorial;
            assert!(
                (value.0 - expected).abs() <= 1.0e-14 * expected,
                "order {order}: {value} is not {expected}"
            );
        }
        let shape = mixed_derivative_shape(&[22, 3]);
        let unit = HyperDual::<F<f64>>::from_values(shape.clone(), vec![F(0.0); shape.len()]);
        let exponent = unit.variable(0, F(0.1)) + unit.variable(1, F(0.2)) * F(2.0);
        let factorial = |n: usize| (1..=n).map(|k| k as f64).product::<f64>();
        for (orders, value) in shape.iter().zip(&exponent.taylor_exp().values) {
            let expected = 0.5_f64.exp() * 2.0_f64.powi(orders[1] as i32)
                / factorial(orders[0])
                / factorial(orders[1]);
            assert!(
                (value.0 - expected).abs() <= 1.0e-14 * expected,
                "{orders:?}: {value} is not {expected}"
            );
        }

        let radius_star = q(1.3);
        let e_cm = q(1.0);
        for settings in sliver_combinations(0.5, 1.0)
            .iter()
            .chain(&sliver_combinations(1.5, 1.0))
        {
            let max_pole_order = if settings.smooth_sliver { 22 } else { 23 };
            let profile = ThresholdDamperProfile::new(settings, 0, max_pole_order);
            let width = sliver_half_width(settings, &radius_star, &e_cm);
            let moving_star =
                HyperDual::new(simple_n_deriv_shape(max_pole_order - 1)).variable(0, radius_star);
            for u in [-0.45, 0.2, 0.45] {
                let radius = radius_star + q(u) * width;
                let dampers = pole_dampers(&profile, &radius, &radius_star, &e_cm);
                assert_eq!(dampers.len(), max_pole_order);
                let fixed_radius = new_constant(&moving_star, &radius);
                let kernel = profile.simple_pole_damper(&fixed_radius, &moving_star, &e_cm)
                    / (fixed_radius - moving_star.clone());
                let mut magnitude = q(0.0);
                for (index, damper) in dampers.iter().enumerate() {
                    let term = kernel.values[index] * power(radius - radius_star, index as u8 + 1);
                    magnitude += term.abs();
                    let error = (*damper - term).abs().into_ff64().0;
                    assert!(
                        damper.into_ff64().0.is_finite()
                            && error <= 1.0e-24 * magnitude.into_ff64().0.max(1.0),
                        "{settings:?} at u = {u}: h_-{} is {damper}, not {term}",
                        index + 1
                    );
                }
            }
        }
    }

    #[test]
    fn uv_localisation_settings_reject_widths_the_dampers_cannot_use() {
        assert!(UVLocalisationSettings::default().validate().is_ok());
        for (sliver_width, gaussian_width) in [
            (0.0, 1.0),
            (1.0, -1.0),
            (f64::NAN, 1.0),
            (1.0, f64::INFINITY),
            (1.0e200, 1.0e-200),
        ] {
            let settings = UVLocalisationSettings {
                sliver_width,
                gaussian_width,
                ..Default::default()
            };
            assert!(
                settings.validate().is_err(),
                "{sliver_width} and {gaussian_width} were accepted"
            );
        }
    }

    /// The parameter roles of a single LU threshold helper of order `pole_order` on the left.
    #[derive(Clone, Copy, Debug)]
    enum HelperInput {
        F(usize),
        Eta(usize),
        Radius,
        RadiusStar,
        Damp(usize),
        HFunction,
        Raised(usize),
    }

    fn single_helper_inputs(pole_order: u8) -> Vec<HelperInput> {
        let f_jet = |order| {
            (0..order).fold(function!(symbol!("f"), GS.radius_star_left), |jet, _| {
                jet.derivative(GS.radius_star_left)
            })
        };
        let eta_jet = |order| {
            (0..order).fold(function!(GS.eta, GS.radius_star_left), |jet, _| {
                jet.derivative(GS.radius_star_left)
            })
        };
        let order = usize::from(pole_order);
        let raised = CrossSectionGraph::raised_pole_damper_params(pole_order, false);
        CrossSectionGraph::single_th_prefactor_helper_params(pole_order, false)
            .iter()
            .map(|parameter| {
                if let Some(jet) = (0..order).find(|&jet| *parameter == f_jet(jet)) {
                    HelperInput::F(jet)
                } else if let Some(jet) = (1..=order).find(|&jet| *parameter == eta_jet(jet)) {
                    HelperInput::Eta(jet)
                } else if let Some(index) = raised.iter().position(|symbol| symbol == parameter) {
                    HelperInput::Raised(index)
                } else if *parameter == Atom::var(GS.radius_left) {
                    HelperInput::Radius
                } else if *parameter == Atom::var(GS.radius_star_left) {
                    HelperInput::RadiusStar
                } else if *parameter == Atom::var(GS.uv_damp_plus_left) {
                    HelperInput::Damp(0)
                } else if *parameter == Atom::var(GS.uv_damp_minus_left) {
                    HelperInput::Damp(1)
                } else if *parameter == Atom::var(GS.hfunction_left_th) {
                    HelperInput::HFunction
                } else {
                    panic!("unexpected helper parameter {parameter}")
                }
            })
            .collect()
    }

    /// The generated LU threshold helper of a pole `f/η^p` with `η = r - r*` and
    /// `f = (r - r*)^(p-k)` subtracts `a_{-k} J [h_{-k}(r, r*)/(r-r*)^k + h_{-k}(-r, r*)/(-r-r*)^k]`
    /// with `a_{-k} = 1`. Over `r ≥ 0` its Hadamard finite part is that of `h_{-k}(t)/t^k` over the
    /// whole line, so it vanishes as for the undamped `h_{-k} = 1`. A sliver wider than `r*` puts
    /// the sliver edge of the mirrored pole at `r = W - r* > 0`, so the mirrored term is essential.
    /// Order four is left out: its generated Laurent coefficients still contain
    /// `feynkit_cff::residue_delta`, so its helper fails to build; the scalar finite-part test
    /// covers `h_{-4}` and `h_{-5}`. The hard-sliver profile `b̃_0`, one edge order too low for
    /// `h_{-2}`, keeps `b(W⁻) = exp(-R²)` at the edge and so the finite part `-2 b(W⁻)/W`.
    #[test]
    fn raised_threshold_helpers_keep_a_zero_radial_finite_part() {
        crate::initialisation::test_initialise().unwrap();
        let radius_star = q(0.5);
        let e_cm = q(1.0);
        for pole_order in 2..=3_u8 {
            let (pieces, _) =
                CrossSectionGraph::single_th_prefactor_helper_atoms(pole_order, 1, false, false);
            let inputs = single_helper_inputs(pole_order);
            let mut helper = GenericEvaluator::new_from_raw_params(
                [pieces.local],
                &CrossSectionGraph::single_th_prefactor_helper_params(pole_order, false),
                &FunctionMap::new(),
                vec![],
                OptimizationSettings::default(),
                None,
                &EvaluatorSettings::default(),
            )
            .unwrap()
            .into_eager_only();
            for smooth_sliver in [false, true] {
                let settings = UVLocalisationSettings {
                    sliver_width: 1.5,
                    gaussian_width: if smooth_sliver { 1.0 } else { 1.5 },
                    smooth_sliver,
                    ..Default::default()
                };
                let half_line = q(settings.sliver_width) * e_cm;
                let profile = ThresholdDamperProfile::new(&settings, 0, usize::from(pole_order));
                let low = profile_with_edge_order(&settings, 0, usize::from(pole_order));
                // `h_{-k}^±` at ±r for k = 1, …, p, of `profile`, or none.
                let dampers = |radius: F<Q>, profile: Option<&ThresholdDamperProfile<'_>>| {
                    let Some(profile) = profile else {
                        return vec![q(1.0); 2 * usize::from(pole_order)];
                    };
                    let [plus, minus] = [radius, -radius]
                        .map(|radius| pole_dampers(profile, &radius, &radius_star, &e_cm));
                    plus.into_iter()
                        .zip(minus)
                        .flat_map(|(plus, minus)| [plus, minus])
                        .collect_vec()
                };

                for laurent_order in 2..=pole_order {
                    let jet = usize::from(pole_order - laurent_order);
                    let mut evaluate = |radius: F<Q>, dampers: &[F<Q>]| {
                        let params = inputs
                            .iter()
                            .map(|input| {
                                Complex::new_re(match *input {
                                    HelperInput::F(order) if order == jet => {
                                        q((1..=jet).product::<usize>() as f64)
                                    }
                                    HelperInput::F(_) => q(0.0),
                                    HelperInput::Eta(order) => {
                                        q(if order == 1 { 1.0 } else { 0.0 })
                                    }
                                    HelperInput::Radius => radius,
                                    HelperInput::RadiusStar => radius_star,
                                    HelperInput::Damp(side) => dampers[side],
                                    HelperInput::HFunction => q(0.0),
                                    HelperInput::Raised(index) => dampers[2 + index],
                                })
                            })
                            .collect::<Vec<_>>();
                        // r^(3L-1) cancels the helper's measure ratio.
                        Q::get_evaluator_single(&mut helper)(&params).re * radius * radius
                    };

                    // The undamped helper is the bare mirrored pole.
                    let probe = radius_star + half_line / q(2.0);
                    let bare = q(1.0) / power(probe - radius_star, laurent_order)
                        + q(1.0) / power(-probe - radius_star, laurent_order);
                    let undamped_probe = evaluate(probe, &dampers(probe, None));
                    assert!(
                        ((undamped_probe - bare) / bare).abs().into_ff64().0 < 1.0e-28,
                        "order {pole_order}/{laurent_order}: {undamped_probe} != {bare}"
                    );

                    // The undamped finite part over r ≥ 0 vanishes, and both helpers vanish beyond
                    // r* + W, where only the undamped one remains. The windows end at both sliver
                    // edges and at the pole.
                    let outer = radius_star + half_line;
                    let breakpoints = [q(0.0), radius_star, half_line - radius_star, outer];
                    let mut radial_finite_part = |profile: &ThresholdDamperProfile<'_>| {
                        let mut finite_part = q(0.0);
                        for window in breakpoints.windows(2) {
                            let [piece] = gauss_legendre(window[0], window[1], 400, |radius| {
                                [evaluate(radius, &dampers(radius, Some(profile)))
                                    - evaluate(radius, &dampers(radius, None))]
                            });
                            finite_part += piece;
                        }
                        // r = (r* + W)/y maps the undamped tail onto y in (0, 1].
                        let [tail] = gauss_legendre(q(0.0), q(1.0), 400, |y| {
                            let radius = outer / y;
                            [evaluate(radius, &dampers(radius, None)) * radius / y]
                        });
                        (finite_part - tail).into_ff64().0
                    };
                    let scale = power(half_line, laurent_order - 1).into_ff64().0;
                    let finite_part = radial_finite_part(&profile);
                    assert!(
                        finite_part.abs() * scale < 1.0e-12,
                        "order {pole_order}/{laurent_order}, smooth {smooth_sliver}: {finite_part}"
                    );
                    if !smooth_sliver && laurent_order == 2 {
                        let expected = -2.0 * (-1.0_f64).exp() / settings.sliver_width;
                        let biased = radial_finite_part(&low);
                        assert!(
                            (biased - expected).abs() * scale < 1.0e-12,
                            "order {pole_order}/{laurent_order}: b̃_0 gives {biased}, not {expected}"
                        );
                        assert!(expected.abs() * scale > 0.1, "{expected}");
                    }
                }
            }
        }
    }

    /// `C(n, j)`.
    fn binomial(n: usize, j: usize) -> F<Q> {
        (0..j).fold(q(1.0), |coefficient, i| {
            coefficient * q((n - i) as f64) / q((i + 1) as f64)
        })
    }

    /// The Taylor coefficients in `t` at `t = 1`, to order `lu_derivative_order`, that the
    /// hyperduals give the mirrored radial integral `FP ∫_R ds D(ts - r*)/(ts - r*)^k` of an
    /// LU-rescaled threshold pole, with `s = ±|k|` and a damper `D` that vanishes beyond the sliver
    /// `|ts - r*| < W` and varies over `profile_scale`, see [`pole_windows`]. Each comes with the
    /// scale of its undamped part.
    ///
    /// The hyperduals differentiate `D(ts - r*)/(ts - r*)^k` pointwise, without the moving-boundary
    /// terms of its discontinuities at the sliver edges `ts = r* ± W`. The integral is
    /// `FP ∫_R dΔ D(Δ)/Δ^k / t`, which vanishes for the dampers of the threshold counterterms at
    /// every `t`, so every coefficient vanishes exactly when the damped pole needs no such terms.
    ///
    /// `(D - 1)/(ts - r*)^k` is regular in the sliver and integrated in quad precision. The
    /// coefficient `j` of the undamped `1/(ts - r*)^k` is
    /// `(-1)^j C(k+j-1, j) Σ_i C(j, i) r*^(j-i) Δ^(i-k-j)`, whose finite part over `|Δ| < W` is
    /// `2 W^(1-m)/(1-m)` for even `m = k+j-i` and zero for odd `m`.
    pub(super) fn lu_rescaled_finite_parts(
        pole_order: u8,
        lu_derivative_order: usize,
        radius_star: F<Q>,
        half_line: F<Q>,
        profile_scale: F<Q>,
        damper: impl Fn(&HyperDual<F<Q>>, &HyperDual<F<Q>>) -> HyperDual<F<Q>>,
    ) -> Vec<[f64; 2]> {
        let k = usize::from(pole_order);
        let integrand = |delta: F<Q>| {
            let radius = rescaled_radius(&(radius_star + delta), lu_derivative_order);
            let fixed_star = new_constant(&radius, &radius_star);
            let diff = radius.clone() - &fixed_star;
            let one = new_constant(&radius, &q(1.0));
            let pole = (0..k).fold(one.clone(), |acc, _| acc * &diff);
            let shifted = (damper(&radius, &fixed_star) - one) / pole;
            std::array::from_fn(|j| shifted.values.get(j).copied().unwrap_or(q(0.0)))
        };
        let mut integrals = [q(0.0); 4];
        for (a, b, panels) in pole_windows(half_line, profile_scale) {
            let piece: [F<Q>; 4] = gauss_legendre(a, b, panels, integrand);
            for (sum, piece) in integrals.iter_mut().zip(piece) {
                *sum += piece;
            }
        }
        (0..=lu_derivative_order)
            .map(|j| {
                let sign = if j.is_multiple_of(2) { 1.0 } else { -1.0 };
                let coefficient = q(sign) * binomial(k + j - 1, j);
                let (mut undamped, mut scale) = (q(0.0), q(0.0));
                for i in 0..=j {
                    let m = k + j - i;
                    let weight = coefficient * binomial(j, i) * power(radius_star, (j - i) as u8);
                    let magnitude =
                        q(2.0) / (q((m - 1).max(1) as f64) * power(half_line, (m - 1) as u8));
                    if m.is_multiple_of(2) {
                        undamped -= weight * magnitude;
                    }
                    scale += weight.abs() * magnitude;
                }
                [(integrals[j] + undamped).into_ff64().0, scale.into_ff64().0]
            })
            .collect()
    }

    /// The values and every dual component of `f` at `R² = 1/2 - δ`, `1/2` and `1/2 + δ`, with
    /// `δ = 1e-8`, at the sliver position `u`: the series branch, then the closed form.
    fn across_the_branch_switch<T: FloatLike>(
        u: f64,
        f: impl Fn(&SliverPosition<T, HyperDual<F<T>>>) -> HyperDual<F<T>>,
    ) -> [Vec<F<T>>; 3] {
        let e_cm = F::<T>::from_f64(1.0);
        let radius_star = F::<T>::from_f64(1.3);
        [0.5 - 1.0e-8, 0.5, 0.5 + 1.0e-8].map(|edge: f64| {
            let settings = UVLocalisationSettings {
                sliver_width: edge.sqrt(),
                gaussian_width: 1.0,
                ..Default::default()
            };
            let half_line = F::<T>::from_f64(settings.sliver_width);
            // The radius is the dual variable, so the components are the Taylor coefficients in u
            // through fourth order.
            let shape = HyperDual::new(simple_n_deriv_shape(4));
            let radius = new_from_values(
                &shape,
                &[
                    radius_star.clone() + F::<T>::from_f64(u) * &half_line,
                    half_line,
                    e_cm.zero(),
                    e_cm.zero(),
                    e_cm.zero(),
                ],
            );
            let fixed_star = new_constant(&radius, &radius_star);
            let position = SliverPosition::new(&radius, &fixed_star, &e_cm, &settings)
                .expect("every sampled position lies inside the sliver");
            f(&position).values
        })
    }

    /// Scalar counterpart of [`across_the_branch_switch`] exercising `SliverPosition<T, F<T>>`
    /// independently of `HyperDual`.
    fn across_the_branch_switch_scalar<T: FloatLike>(
        u: f64,
        f: impl Fn(&SliverPosition<T, F<T>>) -> F<T>,
    ) -> [F<T>; 3] {
        let e_cm = F::<T>::from_f64(1.0);
        let radius_star = F::<T>::from_f64(1.3);
        [0.5 - 1.0e-8, 0.5, 0.5 + 1.0e-8].map(|edge: f64| {
            let settings = UVLocalisationSettings {
                sliver_width: edge.sqrt(),
                gaussian_width: 1.0,
                ..Default::default()
            };
            let half_line = F::<T>::from_f64(settings.sliver_width);
            let radius = radius_star.clone() + F::<T>::from_f64(u) * &half_line;
            let position = SliverPosition::new(&radius, &radius_star, &e_cm, &settings)
                .expect("every sampled position lies inside the sliver");
            f(&position)
        })
    }

    /// Below `R² = 1/2` the hard-sliver profiles take the series form, and the closed form from
    /// there on. Both forms agree across the switch in the scalar path and in every dual component
    /// through fourth order, in double and quad precision: the second differences over `δ = 1e-8`
    /// are those of a smooth function, `O(δ²)`.
    #[test]
    fn hard_sliver_profiles_are_continuous_across_their_branch_switch() {
        fn check<T: FloatLike>(tolerance: f64) {
            for order in 0..=4 {
                for u in [0.0, 0.3, 0.7, 0.95, 1.0 - 1.0e-6] {
                    type DualProfile<T> =
                        Box<dyn Fn(&SliverPosition<T, HyperDual<F<T>>>) -> HyperDual<F<T>>>;
                    type ScalarProfile<T> = Box<dyn Fn(&SliverPosition<T, F<T>>) -> F<T>>;
                    let functions: [(&str, ScalarProfile<T>, DualProfile<T>); 1] = [(
                        "damp",
                        Box::new(move |position| position.hard_damp(order)),
                        Box::new(move |position| position.hard_damp(order)),
                    )];
                    for (name, scalar_fn, dual_fn) in functions {
                        let [s_below, s_at, s_above] =
                            across_the_branch_switch_scalar(u, scalar_fn);
                        let [below, at, above] = across_the_branch_switch(u, dual_fn);
                        for (scalar_val, dual_val) in [
                            (&s_below, &below[0]),
                            (&s_at, &at[0]),
                            (&s_above, &above[0]),
                        ] {
                            let diff = (scalar_val.clone() - dual_val.clone()).into_ff64().0.abs();
                            let scale = scalar_val.clone().into_ff64().0.abs().max(1.0);
                            assert!(
                                diff <= tolerance * scale,
                                "scalar/dual mismatch for {name} of order {order} at u={u}: \
                                 {scalar_val} != {dual_val}"
                            );
                        }
                        let s_second_diff =
                            (s_above.clone() - s_at.clone() * F::<T>::from_f64(2.0) + &s_below)
                                .into_ff64()
                                .0;
                        let s_jump = (s_above.clone() - &s_below).into_ff64().0;
                        let s_mag = s_at.clone().into_ff64().0.abs().max(1.0);
                        assert!(
                            s_second_diff.abs() <= tolerance * s_mag
                                && s_jump.abs() <= 1.0e-6 * s_mag,
                            "scalar {name} of order {order} at u={u}: {s_below} | {s_at} | {s_above}"
                        );
                        for (component, ((below, at), above)) in
                            below.iter().zip(&at).zip(&above).enumerate()
                        {
                            let second_difference =
                                (above.clone() - at.clone() * F::<T>::from_f64(2.0) + below)
                                    .into_ff64()
                                    .0;
                            let jump = (above.clone() - below).into_ff64().0;
                            let magnitude = at.clone().into_ff64().0.abs().max(1.0);
                            assert!(
                                second_difference.abs() <= tolerance * magnitude
                                    && jump.abs() <= 1.0e-6 * magnitude,
                                "{name} of order {order} at u={u}, component {component}: \
                                 {below} | {at} | {above}"
                            );
                        }
                    }
                }
            }
        }
        check::<f64>(1.0e-12);
        check::<Q>(1.0e-14);
    }

    /// A subnormal physical sliver width (where `1 / W` overflows binary64) must still produce the
    /// exact dimensionless position `u = Δ/W` and order-one damper in both scalar and HyperDual
    /// evaluation, including the simple-pole hard-sliver path and dynamic-width mode.
    #[test]
    fn subnormal_physical_sliver_width_keeps_interior_hyperdual_and_scalar_dampers() {
        // Static-width reproducer: W = 2^-500 * 2^-530 = 2^-1030 (subnormal), Δ = 2^-1031 => u = 1/2.
        let e_cm = F(2.0_f64.powi(-500));
        let settings = UVLocalisationSettings {
            sliver_width: 2.0_f64.powi(-530),
            gaussian_width: 1.0,
            dynamic_width: false,
            smooth_sliver: false,
            ..Default::default()
        };
        let r_star_val = F(2.0_f64.powi(-1000));
        let delta_val = F(f64::from_bits(1u64 << 43)); // 2^-1031
        let r_val = r_star_val + delta_val;
        let shape = HyperDual::new(simple_n_deriv_shape(1));
        // r(t) = t * r_val, fixed r*: dr/dt = r_val = 2^-1000 + 2^-1031, so du/dt = r_val / W = 2^30 + 1/2.
        let radius_dual = new_from_values(&shape, &[r_val, r_val]);
        let star_dual = new_constant(&radius_dual, &r_star_val);

        // Simple-pole path at LU derivative order 1 uses b̃_1(1/2) = 1 - u² = 3/4 (up to O(R²)=2^-1060).
        let simple_dual = ThresholdDamperProfile::new(&settings, 1, 1).simple_pole_damper(
            &radius_dual,
            &star_dual,
            &e_cm,
        );
        assert!(
            (simple_dual.values[0].0 - 0.75).abs() < 1.0e-12,
            "expected ~0.75, got {}",
            simple_dual.values[0].0
        );
        // d/dt (1 - u²) = -2 u (du/dt) = -(2^30 + 1/2).
        let expected_deriv = -(2.0_f64.powi(30) + 0.5);
        assert!(
            (simple_dual.values[1].0 - expected_deriv).abs() <= 1.0e-12 * expected_deriv.abs(),
            "expected {expected_deriv:e}, got {:e}",
            simple_dual.values[1].0
        );

        // The order-two raised pole of LU derivative order 0 takes N = 1, φ = 1 - u² and
        // h_{-2} = φ - uφ' = 1 + u² = 5/4, whose derivative is 2uu' = 2^30 + 1/2. At LU derivative
        // order 1, N = 2 gives h_{-2} = (1 - u²)(1 + 3u²) = 21/16, whose derivative is u'/2.
        for (lu_derivative_order, value, slope) in [(0, 1.25, 1.0), (1, 1.3125, 0.5)] {
            let profile = ThresholdDamperProfile::new(&settings, lu_derivative_order, 2);
            let scalar = profile
                .raised_pole_dampers(&r_val, &r_star_val, &e_cm)
                .remove(0);
            let dual = profile
                .raised_pole_dampers(&radius_dual, &star_dual, &e_cm)
                .remove(0);
            let expected_slope = -slope * expected_deriv;
            assert!(
                (scalar.0 - value).abs() < 1.0e-12 && (dual.values[0].0 - value).abs() < 1.0e-12,
                "n = {lu_derivative_order}: h_-2 is {scalar} and {}, not {value}",
                dual.values[0]
            );
            assert!(
                (dual.values[1].0 - expected_slope).abs() <= 1.0e-12 * expected_slope.abs(),
                "n = {lu_derivative_order}: expected {expected_slope:e}, got {:e}",
                dual.values[1].0
            );
        }

        // Derivative-headroom reproducer: W = (1.5 * 2^-24) * (1.5 * 2^-1000) = 2.25 * 2^-1024,
        // r* = 2^-1000, r = r* + W/2, r' = r, r*' = 1. Scaling Δ' ≈ -1 by 2^1024 would overflow
        // before dividing by 2.25, whereas reserving two bits keeps the finite derivative ~7.99e307.
        let headroom_e_cm = F(1.5 * 2.0_f64.powi(-24));
        let headroom_settings = UVLocalisationSettings {
            sliver_width: 1.5 * 2.0_f64.powi(-1000),
            gaussian_width: 1.0,
            dynamic_width: false,
            smooth_sliver: false,
            ..Default::default()
        };
        let headroom_half_w = F(1.125 * f64::from_bits(1u64 << 50)); // (2.25 * 2^-1024) / 2 = 1.125 * 2^-1024
        let headroom_r = r_star_val + headroom_half_w;
        let headroom_r_dual = new_from_values(&shape, &[headroom_r, headroom_r]);
        let headroom_star_dual = new_from_values(&shape, &[r_star_val, F(1.0)]);
        let headroom_simple = ThresholdDamperProfile::new(&headroom_settings, 1, 1)
            .simple_pole_damper(&headroom_r_dual, &headroom_star_dual, &headroom_e_cm);
        assert!(
            (headroom_simple.values[0].0 - 0.75).abs() < 1.0e-12,
            "headroom value: expected ~0.75, got {}",
            headroom_simple.values[0].0
        );
        // u = 1/2, u' = (r' - r*') / W ≈ -1 / (2.25 * 2^-1024) = -(8/9) * 2^1023,
        // so d/dt (1 - u²) = -2 u u' ≈ +(8/9) * 2^1023 ≈ 7.990066857828841e307.
        let expected_headroom_deriv = (8.0 / 9.0) * 2.0_f64.powi(1023);
        assert!(
            headroom_simple.values[1].0.is_finite()
                && (headroom_simple.values[1].0 - expected_headroom_deriv).abs()
                    <= 1.0e-12 * expected_headroom_deriv,
            "headroom deriv: expected {expected_headroom_deriv:e}, got {:e}",
            headroom_simple.values[1].0
        );

        // Dynamic-width mode with subnormal r* = 2^-1030, sliver_width = 1, Δ = 2^-1031 => u = 1/2.
        let dyn_settings = UVLocalisationSettings {
            sliver_width: 1.0,
            gaussian_width: 1.0,
            dynamic_width: true,
            smooth_sliver: false,
            ..Default::default()
        };
        let dyn_star = F(f64::from_bits(1u64 << 44)); // 2^-1030
        let dyn_r = dyn_star + delta_val;
        let dyn_radius_dual = new_from_values(&shape, &[dyn_r, dyn_r]);
        let dyn_star_dual = new_constant(&dyn_radius_dual, &dyn_star);
        let dyn_simple = ThresholdDamperProfile::new(&dyn_settings, 1, 1).simple_pole_damper(
            &dyn_radius_dual,
            &dyn_star_dual,
            &F(1.0),
        );
        // At R = 1, u = 1/2: b̃_1(1/2) = (e^-0.25 - e^-1) / (1 - e^-1).
        let expected_dyn = ((-0.25_f64).exp() - (-1.0_f64).exp()) / (1.0 - (-1.0_f64).exp());
        assert!(
            (dyn_simple.values[0].0 - expected_dyn).abs() < 1.0e-12,
            "dynamic subnormal r*: expected {expected_dyn}, got {}",
            dyn_simple.values[0].0
        );

        // Dynamic-width reproducer with non-constant r*: r* = 2^-1022, r = 1.5 r*, r' = r, r*' = 1,
        // sliver_width = 1, gaussian_width = 2^30. Normalizing the denominator by its scalar value
        // avoids a 4x reciprocal-derivative amplification that would overflow `-2^1024`.
        let dyn_headroom_settings = UVLocalisationSettings {
            sliver_width: 1.0,
            gaussian_width: 2.0_f64.powi(30),
            dynamic_width: true,
            smooth_sliver: false,
            ..Default::default()
        };
        let dyn_h_star = F(2.0_f64.powi(-1022));
        let dyn_h_r = F(1.5 * 2.0_f64.powi(-1022));
        let dyn_h_r_dual = new_from_values(&shape, &[dyn_h_r, dyn_h_r]);
        let dyn_h_star_dual = new_from_values(&shape, &[dyn_h_star, F(1.0)]);
        let dyn_h_simple = ThresholdDamperProfile::new(&dyn_headroom_settings, 1, 1)
            .simple_pole_damper(&dyn_h_r_dual, &dyn_h_star_dual, &F(1.0));
        assert!(
            (dyn_h_simple.values[0].0 - 0.75).abs() < 1.0e-12,
            "dynamic headroom value: expected ~0.75, got {}",
            dyn_h_simple.values[0].0
        );
        // u = 1/2, u' = (r' - r*')/r* - u*(r*'/r*) ≈ -1.5 * 2^1022,
        // so d/dt (1 - u²) = -2 u u' ≈ +1.5 * 2^1022.
        let expected_dyn_h_deriv = 1.5 * 2.0_f64.powi(1022);
        assert!(
            dyn_h_simple.values[1].0.is_finite()
                && (dyn_h_simple.values[1].0 - expected_dyn_h_deriv).abs()
                    <= 1.0e-12 * expected_dyn_h_deriv,
            "dynamic headroom deriv: expected {expected_dyn_h_deriv:e}, got {:e}",
            dyn_h_simple.values[1].0
        );
        // At LU derivative order 1, an order-two raised pole takes N = 2, φ = (1 - u²)² + O(R²) and,
        // for s = 1, h_{-2} = φ - u(1 + u)φ' = 27/16 at u = 1/2, whose slope 9/4 in u gives the
        // finite derivative (9/4)u' ≈ -3.375 * 2^1022. The t-duals of φ - u(1 + su)φ' itself would
        // overflow at its second term, whose derivative is (15/4)u' ≈ -5.625 * 2^1022.
        let dyn_h_raised = ThresholdDamperProfile::new(&dyn_headroom_settings, 1, 2)
            .raised_pole_dampers(&dyn_h_r_dual, &dyn_h_star_dual, &F(1.0))
            .remove(0);
        assert!(
            (dyn_h_raised.values[0].0 - 1.6875).abs() < 1.0e-12,
            "dynamic headroom h_-2: expected 27/16, got {}",
            dyn_h_raised.values[0].0
        );
        let expected_raised_deriv = -3.375 * 2.0_f64.powi(1022);
        assert!(
            dyn_h_raised.values[1].0.is_finite()
                && (dyn_h_raised.values[1].0 - expected_raised_deriv).abs()
                    <= 1.0e-12 * expected_raised_deriv.abs(),
            "dynamic headroom h_-2 deriv: expected {expected_raised_deriv:e}, got {:e}",
            dyn_h_raised.values[1].0
        );

        // Dynamic-width exact-unit-scalar reproducer: sliver_width = 49/64, r* = 1, r*' = 0,
        // r = 15/64 + 2^-53, r' = r. Because w0 * (1/w0) rounds below 1 for w0 = 49/128, naive
        // `width_unit / w0` would round u = -1 + 2^-52 to -1 and discard the interior derivative
        // 30/49 ≈ 0.6122448979591837.
        let unit_settings = UVLocalisationSettings {
            sliver_width: 49.0 / 64.0,
            gaussian_width: 2.0_f64.powi(30),
            dynamic_width: true,
            smooth_sliver: false,
            ..Default::default()
        };
        let unit_r = F(15.0 / 64.0 + 2.0_f64.powi(-53));
        let unit_r_dual = new_from_values(&shape, &[unit_r, unit_r]);
        let unit_star_dual = new_from_values(&shape, &[F(1.0), F(0.0)]);
        let unit_simple = ThresholdDamperProfile::new(&unit_settings, 1, 1).simple_pole_damper(
            &unit_r_dual,
            &unit_star_dual,
            &F(1.0),
        );
        let expected_unit_deriv = 30.0 / 49.0;
        assert!(
            (unit_simple.values[1].0 - expected_unit_deriv).abs() < 1.0e-12,
            "dynamic unit-scalar deriv: expected {expected_unit_deriv}, got {}",
            unit_simple.values[1].0
        );
    }

    /// A dynamic sliver position divides by the scalar width unit directly, so an interior point
    /// just inside the edge stays interior, and normalizes the width without overflowing a
    /// representable width derivative. Both reproducers take a hard sliver at the first LU order,
    /// `b̃_1 = 1 - u² + O(R²)` with `R = W/σ ≈ 2^-30`, whose derivative is `-2 u u'`.
    #[test]
    fn dynamic_sliver_positions_divide_exactly_and_keep_width_derivatives_finite() {
        let shape = HyperDual::new(simple_n_deriv_shape(1));
        let hard_dynamic = |sliver_width| UVLocalisationSettings {
            sliver_width,
            gaussian_width: 2.0_f64.powi(30),
            dynamic_width: true,
            smooth_sliver: false,
            ..Default::default()
        };
        let position =
            |radius: [f64; 2], radius_star: [f64; 2], settings: &UVLocalisationSettings| {
                let [radius, radius_star] =
                    [radius, radius_star].map(|values| new_from_values(&shape, &values.map(F)));
                let position = SliverPosition::new(&radius, &radius_star, &F(1.0), settings);
                let damper = ThresholdDamperProfile::new(settings, 1, 1).simple_pole_damper(
                    &radius,
                    &radius_star,
                    &F(1.0),
                );
                (position.map(|position| position.u.values[0].0), damper)
            };

        // W = 105/128 r* with r* = 1 and r = r' = 23/128 + 2^-53, so u = -1 + 2^-46/105 rounds to
        // -1 + 2^-53 and u' = r'/W ≈ 23/105. Multiplying Δ by the rounded reciprocal of the width
        // unit 105/256 rounds u onto the edge, where the damper vanishes.
        let settings = hard_dynamic(105.0 / 128.0);
        let radius = 23.0 / 128.0 + 2.0_f64.powi(-53);
        let (u, damper) = position([radius, radius], [1.0, 0.0], &settings);
        assert_eq!(u, Some(-1.0 + 2.0_f64.powi(-53)));
        let expected = 46.0 / 105.0;
        assert!(
            (damper.values[1].0 - expected).abs() < 1.0e-12 * expected,
            "interior derivative: expected {expected}, got {}",
            damper.values[1].0
        );

        // W = 1.5 r* with r* = 1.5 * 2^-1023, r*' = 1.5 and r = r' = 0.625 r*, so u = -1/4 and
        // u' = (r' - r*')/W - u r*'/r* ≈ -(5/12) 2^1023. The width derivative r*'/r* = 2^1023
        // would overflow as 2.25 * 2^1023 if the scale were normalized into [1, 2) before the
        // setting's mantissa multiplies it.
        let settings = hard_dynamic(1.5);
        let radius_star = f64::from_bits(3 << 50);
        let radius = f64::from_bits(15 << 47);
        assert_eq!(radius_star, 1.5 * 2.0_f64.powi(-1023));
        assert_eq!(radius, 0.625 * radius_star);
        let (u, damper) = position([radius, radius], [radius_star, 1.5], &settings);
        assert_eq!(u, Some(-0.25));
        assert!(
            (damper.values[0].0 - 0.9375).abs() < 1.0e-12,
            "{:?}",
            damper.values
        );
        let expected = -(5.0 / 24.0) * 2.0_f64.powi(1023);
        assert!(
            damper.values[1].0.is_finite()
                && (damper.values[1].0 - expected).abs() <= 1.0e-12 * expected.abs(),
            "extreme width derivative: expected {expected:e}, got {:e}",
            damper.values[1].0
        );

        // Same width with r = r' = (31/16) r*: u = 5/8 and u' ≈ -(31/24) 2^1023. The factored
        // product `(1 - u)(1 + u)` would overflow a term `(1 + u₀)(-u') = (403/192) 2^1023`
        // before cancelling, whereas `1 - u²` gives the finite derivative `(155/96) 2^1023`.
        let radius_gap = (31.0 / 16.0) * radius_star;
        let (u_gap, damper_gap) = position([radius_gap, radius_gap], [radius_star, 1.5], &settings);
        assert_eq!(u_gap, Some(0.625));
        assert!(
            (damper_gap.values[0].0 - 39.0 / 64.0).abs() < 1.0e-12,
            "{:?}",
            damper_gap.values
        );
        let expected_gap = (155.0 / 96.0) * 2.0_f64.powi(1023);
        assert!(
            damper_gap.values[1].0.is_finite()
                && (damper_gap.values[1].0 - expected_gap).abs() <= 1.0e-12 * expected_gap,
            "extreme gap derivative: expected {expected_gap:e}, got {:e}",
            damper_gap.values[1].0
        );

        // With gaussian_width = 2.25 (R = 2/3, R² = 4/9 < 1/2), dividing the gamma series by
        // S_N(R²) > 1 before multiplying by gap^N avoids overflowing > 2 * 2^1023 on both the
        // simple-pole damper of a side with simple poles alone (N = 1) and that of a side with
        // order-two poles (N = 2).
        let mid_edge_settings = UVLocalisationSettings {
            gaussian_width: 2.25,
            ..settings.clone()
        };
        let radius_gap_dual = new_from_values(&shape, &[F(radius_gap), F(radius_gap)]);
        let radius_star_dual = new_from_values(&shape, &[F(radius_star), F(1.5)]);
        let simple_mid = ThresholdDamperProfile::new(&mid_edge_settings, 1, 1).simple_pole_damper(
            &radius_gap_dual,
            &radius_star_dual,
            &F(1.0),
        );
        let raised_side = ThresholdDamperProfile::new(&mid_edge_settings, 1, 2);
        let raised_mid =
            raised_side.simple_pole_damper(&radius_gap_dual, &radius_star_dual, &F(1.0));
        let r_sq = (1.5_f64 / 2.25_f64).powi(2);
        let u_val = 5.0_f64 / 8.0_f64;
        let u_prime_over_2_1023 = -31.0_f64 / 24.0_f64;
        let exp_u2_r2 = (-(u_val * u_val) * r_sq).exp();
        let p1_r2 = 1.0 - (-r_sq).exp();
        let p2_r2 = 1.0 - (1.0 + r_sq) * (-r_sq).exp();
        let p1_gap_r2 = 1.0 - (-(1.0 - u_val * u_val) * r_sq).exp();
        let expected_simple_mid =
            (-2.0 * u_val * r_sq * exp_u2_r2 / p1_r2) * u_prime_over_2_1023 * 2.0_f64.powi(1023);
        let expected_raised_mid = (-2.0 * u_val * r_sq * exp_u2_r2 * p1_gap_r2 / p2_r2)
            * u_prime_over_2_1023
            * 2.0_f64.powi(1023);
        assert!(
            simple_mid.values[1].0.is_finite()
                && (simple_mid.values[1].0 - expected_simple_mid).abs()
                    <= 1.0e-12 * expected_simple_mid,
            "mid-edge simple damper deriv: expected {expected_simple_mid:e}, got {:e}",
            simple_mid.values[1].0
        );
        assert!(
            raised_mid.values[1].0.is_finite()
                && (raised_mid.values[1].0 - expected_raised_mid).abs()
                    <= 1.0e-12 * expected_raised_mid,
            "mid-edge N = 2 damper deriv: expected {expected_raised_mid:e}, got {:e}",
            raised_mid.values[1].0
        );

        // Raising r*' from 1.5 to 1.53125 pushes (gap²)' above 2 * 2^1023, so multiplying the
        // normalized gamma series by `gap` one factor at a time avoids overflowing before
        // normalization takes effect.
        let radius_star_tight = new_from_values(&shape, &[F(radius_star), F(1.53125)]);
        let raised_tight =
            raised_side.simple_pole_damper(&radius_gap_dual, &radius_star_tight, &F(1.0));
        let expected_raised_tight = expected_raised_mid * (1.53125 / 1.5);
        assert!(
            raised_tight.values[1].0.is_finite()
                && (raised_tight.values[1].0 - expected_raised_tight).abs()
                    <= 1.0e-12 * expected_raised_tight,
            "mid-edge tight N = 2 damper deriv: expected {expected_raised_tight:e}, got {:e}",
            raised_tight.values[1].0
        );

        // At r = r' = (523/256) r* (u = 89/128) and r*' = 3243/2048, even the first `value *= gap`
        // step would reach ~2.0009 * 2^1023 without power-of-two headroom, though the final N = 2
        // derivative (~1.9910 * 2^1023) is finite.
        let radius_headroom = (523.0 / 256.0) * radius_star;
        let radius_headroom_dual =
            new_from_values(&shape, &[F(radius_headroom), F(radius_headroom)]);
        let radius_star_headroom = new_from_values(&shape, &[F(radius_star), F(3243.0 / 2048.0)]);
        let raised_headroom =
            raised_side.simple_pole_damper(&radius_headroom_dual, &radius_star_headroom, &F(1.0));
        let u_headroom = 89.0_f64 / 128.0_f64;
        let u_prime_headroom_over_2_1023 =
            -(523.0_f64 / 256.0_f64) * (3243.0_f64 / 2048.0_f64) / 2.25;
        let exp_u2_r2_headroom = (-(u_headroom * u_headroom) * r_sq).exp();
        let p1_gap_r2_headroom = 1.0 - (-(1.0 - u_headroom * u_headroom) * r_sq).exp();
        let expected_raised_headroom =
            (-2.0 * u_headroom * r_sq * exp_u2_r2_headroom * p1_gap_r2_headroom / p2_r2)
                * u_prime_headroom_over_2_1023
                * 2.0_f64.powi(1023);
        assert!(
            raised_headroom.values[1].0.is_finite()
                && (raised_headroom.values[1].0 - expected_raised_headroom).abs()
                    <= 1.0e-12 * expected_raised_headroom,
            "mid-edge headroom N = 2 damper deriv: expected {expected_raised_headroom:e}, got {:e}",
            raised_headroom.values[1].0
        );
    }

    /// `b̃_N` is one at the pole and vanishes to order `N` at the sliver edge.
    #[test]
    fn hard_sliver_profiles_vanish_to_their_order() {
        let e_cm = q(1.0);
        let radius_star = q(1.3);
        for gaussian_width in [2.0, 1.0, 0.125] {
            let settings = UVLocalisationSettings {
                sliver_width: 1.0,
                gaussian_width,
                ..Default::default()
            };
            let position = |u: f64| {
                let shape = HyperDual::new(simple_n_deriv_shape(1));
                let radius = new_from_values(&shape, &[radius_star + q(u), q(1.0)]);
                let fixed_star = new_constant(&radius, &radius_star);
                SliverPosition::new(&radius, &fixed_star, &e_cm, &settings)
                    .expect("every sampled position lies inside the sliver")
            };
            for order in 0..=4 {
                let center = position(0.0).hard_damp(order).values[0];
                assert!((center - q(1.0)).abs().into_ff64().0 < 1.0e-30, "{center}");
                if order >= 1 {
                    let [near, nearer] =
                        [2.0e-8, 1.0e-8].map(|gap| position(1.0 - gap).hard_damp(order).values[0]);
                    let ratio = (nearer / near).into_ff64().0;
                    let expected = 0.5_f64.powi(order as i32);
                    assert!(
                        (ratio / expected - 1.0).abs() < 1.0e-5,
                        "{settings:?}: order {order} has edge ratio {ratio}"
                    );
                }
            }
        }
    }

    /// The generated LU threshold helpers with the dual shape of LU order `n + 1`, evaluated at the
    /// Taylor coefficients in the LU rescaling `t` of radius `t r`, fixed `r*` and the runtime
    /// dampers of LU derivative order `n`. Each Taylor coefficient of `r² H` is that of the
    /// mirrored pole `a_{-k} [h_{-k}(tr, r*)/(tr - r*)^k + h_{-k}(-tr, r*)/(-tr - r*)^k]`, so its
    /// radial integral is `FP ∫_R dΔ h_{-k}(Δ)/Δ^k / t`. It vanishes in every coefficient on hard
    /// and smooth slivers, for the simple and raised poles, while the hard-sliver profiles of one
    /// edge order fewer, `N = k - 1`, leave the moving-boundary terms `2 r* b(W⁻)/W` and
    /// `2 h_{-2}(W⁻)/W` in the first one.
    #[test]
    fn lu_threshold_helpers_keep_a_zero_radial_finite_part_in_every_lu_derivative() {
        crate::initialisation::test_initialise().unwrap();
        let radius_star = q(0.5);
        let e_cm = q(1.0);
        for lu_derivative_order in 1..=2 {
            let shape = HyperDual::new(simple_n_deriv_shape(lu_derivative_order));
            let components = lu_derivative_order + 1;
            let constant = |value: F<Q>| new_constant(&shape, &value);
            for pole_order in 1..=3_u8 {
                let (pieces, _) = CrossSectionGraph::single_th_prefactor_helper_atoms(
                    pole_order, 1, false, false,
                );
                let inputs = single_helper_inputs(pole_order);
                let mut helper = GenericEvaluator::new_from_raw_params(
                    [pieces.local],
                    &CrossSectionGraph::single_th_prefactor_helper_params(pole_order, false),
                    &FunctionMap::new(),
                    vec![],
                    OptimizationSettings::default(),
                    Some((simple_n_deriv_shape(lu_derivative_order), Vec::new())),
                    &EvaluatorSettings::default(),
                )
                .unwrap()
                .into_eager_only();
                for smooth_sliver in [false, true] {
                    let settings = UVLocalisationSettings {
                        sliver_width: 1.5,
                        gaussian_width: if smooth_sliver { 1.0 } else { 1.5 },
                        smooth_sliver,
                        ..Default::default()
                    };
                    let half_line = q(settings.sliver_width) * e_cm;
                    // `h_{-k}^±` at ±tr for k = 1, …, p, of `profile`, or none. The simple-pole
                    // dampers are those of the runtime.
                    let dampers =
                        |radius: &HyperDual<F<Q>>, profile: Option<&ThresholdDamperProfile<'_>>| {
                            let fixed_star = constant(radius_star);
                            let Some(profile) = profile else {
                                return vec![constant(q(1.0)); 2 * usize::from(pole_order)];
                            };
                            let [plus, minus] = [radius.clone(), -radius.clone()].map(|radius| {
                                let simple =
                                    profile.simple_pole_damper(&radius, &fixed_star, &e_cm);
                                std::iter::once(simple)
                                    .chain(profile.raised_pole_dampers(&radius, &fixed_star, &e_cm))
                                    .collect_vec()
                            });
                            plus.into_iter()
                                .zip(minus)
                                .flat_map(|(plus, minus)| [plus, minus])
                                .collect_vec()
                        };
                    let profile = ThresholdDamperProfile::new(
                        &settings,
                        lu_derivative_order,
                        usize::from(pole_order),
                    );

                    for laurent_order in 1..=pole_order {
                        let jet = usize::from(pole_order - laurent_order);
                        // The Taylor coefficients of r² H at the radius r.
                        let mut evaluate =
                            |radius: F<Q>, profile: Option<&ThresholdDamperProfile<'_>>| {
                                let radius = rescaled_radius(&radius, lu_derivative_order);
                                let dampers = dampers(&radius, profile);
                                let params = inputs
                                    .iter()
                                    .flat_map(|input| {
                                        let value = match *input {
                                            HelperInput::F(order) if order == jet => {
                                                constant(q((1..=jet).product::<usize>() as f64))
                                            }
                                            HelperInput::F(_) => constant(q(0.0)),
                                            HelperInput::Eta(order) => {
                                                constant(q(if order == 1 { 1.0 } else { 0.0 }))
                                            }
                                            HelperInput::Radius => radius.clone(),
                                            HelperInput::RadiusStar => constant(radius_star),
                                            HelperInput::Damp(side) => dampers[side].clone(),
                                            HelperInput::HFunction => constant(q(0.0)),
                                            HelperInput::Raised(index) => {
                                                dampers[2 + index].clone()
                                            }
                                        };
                                        // The helper evaluates in Taylor arithmetic.
                                        value.values.into_iter().map(Complex::new_re)
                                    })
                                    .collect::<Vec<_>>();
                                let [output] = &Q::get_evaluator(&mut helper)(&params)[..] else {
                                    unreachable!("the helper has one output")
                                };
                                let DualOrNot::Dual(output) = output else {
                                    unreachable!("the helper is dual")
                                };
                                let output = new_from_values(
                                    &shape,
                                    &output
                                        .values
                                        .iter()
                                        .map(|value| value.re)
                                        .collect::<Vec<_>>(),
                                );
                                // r^(3L-1) cancels the helper's measure ratio.
                                let measured = output * &radius * &radius;
                                measured.values
                            };

                        // The windows end at both sliver edges, with coarse panels around the
                        // pole that keep the nodes away from the cancellation of the poles.
                        let outer = radius_star + half_line;
                        let pole_window = q(0.25);
                        let windows = [
                            (q(0.0), radius_star - pole_window, 200),
                            (radius_star - pole_window, radius_star + pole_window, 25),
                            (radius_star + pole_window, half_line - radius_star, 200),
                            (half_line - radius_star, outer, 400),
                        ];
                        let mut radial_finite_parts = |profile: &ThresholdDamperProfile<'_>| {
                            let mut finite_parts = [q(0.0); 3];
                            for (a, b, panels) in windows {
                                let pieces: [F<Q>; 3] = gauss_legendre(a, b, panels, |radius| {
                                    let damped = evaluate(radius, Some(profile));
                                    let undamped = evaluate(radius, None);
                                    std::array::from_fn(|j| {
                                        if j < components {
                                            damped[j] - undamped[j]
                                        } else {
                                            q(0.0)
                                        }
                                    })
                                });
                                for (sum, piece) in finite_parts.iter_mut().zip(pieces) {
                                    *sum += piece;
                                }
                            }
                            // r = (r* + W)/y maps the undamped tail onto y in (0, 1].
                            let tails: [F<Q>; 3] = gauss_legendre(q(0.0), q(1.0), 400, |y| {
                                let radius = outer / y;
                                let undamped = evaluate(radius, None);
                                std::array::from_fn(|j| {
                                    if j < components {
                                        undamped[j] * radius / y
                                    } else {
                                        q(0.0)
                                    }
                                })
                            });
                            std::array::from_fn::<f64, 3, _>(|j| {
                                (finite_parts[j] - tails[j]).into_ff64().0
                            })
                        };

                        // The derivative coefficients grow with the radius: (r/W)^j.
                        let scale = |j: usize| {
                            power(half_line, laurent_order - 1).into_ff64().0
                                / (outer / half_line).into_ff64().0.powi(j as i32)
                        };
                        let finite_parts = radial_finite_parts(&profile);
                        for (j, finite_part) in finite_parts.iter().take(components).enumerate() {
                            assert!(
                                finite_part.abs() * scale(j) < 1.0e-12,
                                "LU order {lu_derivative_order}, order \
                                 {pole_order}/{laurent_order}, smooth {smooth_sliver}: \
                                 coefficient {j} is {finite_part}"
                            );
                        }
                        if !smooth_sliver && lu_derivative_order == 1 && laurent_order <= 2 {
                            let edge_damp = (-1.0_f64).exp();
                            let expected = if laurent_order == 1 {
                                2.0 * radius_star.into_ff64().0 * edge_damp / 1.5
                            } else {
                                2.0 * (2.0 / (1.0_f64.exp() - 1.0)) / 1.5
                            };
                            let biased = radial_finite_parts(&profile_with_edge_order(
                                &settings,
                                usize::from(laurent_order) - 1,
                                usize::from(pole_order),
                            ));
                            assert!(
                                biased[0].abs() * scale(0) < 1.0e-12
                                    && (biased[1] - expected).abs() * scale(1) < 1.0e-12,
                                "order {pole_order}/{laurent_order}: {biased:?} misses {expected}"
                            );
                        }
                    }
                }
            }
        }
    }
}
