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
        hyperdual_utils::{DualOrNot, new_constant, simple_n_deriv_shape},
    },
};

pub mod amplitude_counterterm;
pub mod lu_counterterm;
pub mod overlap;
pub mod overlap_subspace;

fn evaluate_uv_damper<T: FloatLike>(
    radius: &F<T>,
    radius_star: &F<T>,
    e_cm: &F<T>,
    settings: &UVLocalisationSettings,
) -> F<T> {
    if settings.force_uv_dampers_to_one {
        return radius.one();
    }

    let normalizing_scale = match settings.dynamic_width {
        true => radius_star,
        false => e_cm,
    };

    let delta_r = radius - radius_star;
    let sliver_width = F::from_f64(settings.sliver_width) * normalizing_scale;

    if delta_r.abs() > sliver_width || (settings.smooth_sliver && delta_r.abs() == sliver_width) {
        return radius.zero();
    }

    let delta_r_sq = &delta_r * &delta_r;
    let width = F::from_f64(settings.gaussian_width) * normalizing_scale;
    let width_sq = &width * &width;

    let mut exponent = -&delta_r_sq / width_sq;
    if settings.smooth_sliver {
        // This even bump is one at the pole and flat to all orders at the edge.
        let gap = sliver_width.square() - &delta_r_sq;
        exponent -= delta_r_sq / gap;
    }
    exponent.exp()
}

/// The simple-pole damper `b` of [`evaluate_uv_damper`] at dual radii, on an LU threshold whose
/// counterterm is differentiated `lu_derivative_order` times in the LU rescaling `t`.
///
/// A hard sliver then takes the profile `b̃_n` of [`SliverPosition::hard_damp`], with `n` the LU
/// derivative order. It is `b` itself for `n = 0`, and vanishes to order `n` at the sliver edge
/// otherwise, which keeps the `t`-derivatives of the simple pole free of moving-boundary terms.
/// Smooth slivers are flat at their edge and keep `b` at every order.
fn evaluate_uv_damper_dual<T: FloatLike>(
    radius: &HyperDual<F<T>>,
    radius_star: &HyperDual<F<T>>,
    e_cm: &F<T>,
    settings: &UVLocalisationSettings,
    lu_derivative_order: usize,
) -> HyperDual<F<T>> {
    if settings.force_uv_dampers_to_one {
        return new_constant(radius, &radius.values[0].one());
    }
    if !settings.smooth_sliver && lu_derivative_order > 0 {
        return SliverPosition::new(radius, radius_star, e_cm, settings).map_or_else(
            || new_constant(radius, &radius.values[0].zero()),
            |position| position.hard_damp(lu_derivative_order),
        );
    }

    let normalizing_scale = if settings.dynamic_width {
        radius_star.clone()
    } else {
        new_constant(radius, e_cm)
    };

    let delta_r = radius.clone() - radius_star.clone();
    let sliver_width =
        new_constant(radius, &F::from_f64(settings.sliver_width)) * normalizing_scale.clone();

    if delta_r.values[0].abs() > sliver_width.values[0]
        || (settings.smooth_sliver && delta_r.values[0].abs() == sliver_width.values[0])
    {
        return new_constant(radius, &radius.values[0].zero());
    }

    let delta_r_sq = delta_r.clone() * delta_r;
    let width = new_constant(radius, &F::from_f64(settings.gaussian_width)) * normalizing_scale;
    let width_sq = width.clone() * width;

    let mut exponent = -delta_r_sq.clone() / width_sq;
    if settings.smooth_sliver {
        let gap = sliver_width.clone() * sliver_width - delta_r_sq.clone();
        exponent -= delta_r_sq / gap;
    }
    exponent.exp()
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
}

/// The base damper `B` of the raised threshold poles and its slope `S = Δ·∂_Δ B`, see
/// [`evaluate_raised_pole_damper`].
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct RaisedPoleDamper<N> {
    pub(crate) damp: N,
    pub(crate) slope: N,
}

impl<N> RaisedPoleDamper<N> {
    /// Applies `f` to the damper and to its slope.
    pub(crate) fn map<M>(self, f: impl Fn(N) -> M) -> RaisedPoleDamper<M> {
        RaisedPoleDamper {
            damp: f(self.damp),
            slope: f(self.slope),
        }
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
    let mut term = (-y.clone()).exp();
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
/// with `gap = 1 - u²` and the edge ratio `R = W/σ` of the sliver to its Gaussian width `σ`.
///
/// Every intermediate of the dampers built from it is dimensionless: `u`, `R` and the finite `R²`
/// of validated settings.
struct SliverPosition<T: FloatLike, X> {
    u: X,
    gap: X,
    ratio: F<T>,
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
        (gap.value() > &gap.value().zero()).then(|| Self {
            u,
            gap,
            ratio: uv_sliver_edge_ratio(radius.value(), settings),
        })
    }

    /// The smooth-sliver bump `b = exp(-u²R² - u²/(1-u²))` and its slope `u·∂_u b`, which are flat
    /// at the sliver edge.
    fn smooth(&self) -> RaisedPoleDamper<X> {
        let Self { u, gap, ratio } = self;
        let gaussian = (u.clone() * u.constant(ratio)).pow(2);
        let sliver = u.clone() * u / gap;
        let damp = (-(gaussian.clone() + &sliver)).exp();
        if damp.value().is_zero() {
            // The logarithmic slope may overflow where the damper underflows.
            return self.zero();
        }
        let slope = -(damp.clone() * u.from_usize(2)) * (gaussian + sliver / gap);
        RaisedPoleDamper { damp, slope }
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
    /// [`raised_threshold_damper_atom`].
    ///
    /// Below `R² = 1/2` it evaluates the equivalent `x^N S_N(xR²) / S_N(R²)` with `x = 1-u²` and
    /// [`gamma_series`], so `R → 0` stays finite, where `b̃_N → (1-u²)^N`.
    fn hard_damp(&self, order: usize) -> X {
        let Self { u, gap, ratio } = self;
        let edge = ratio.square();
        let scaled_gap = gap.clone() * u.constant(&edge);
        if edge < edge.one() / edge.from_usize(2) {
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
        let gaussian_damp = (-(u.clone() * u.constant(ratio)).pow(2)).exp();
        if gaussian_damp.value().is_zero() {
            return u.zero();
        }
        let normalization = regularized_lower_gamma(order, &edge);
        (gaussian_damp * regularized_lower_gamma(order, &scaled_gap)).div_scalar(&normalization)
    }

    /// The slope `u·∂_u b̃_N` of [`Self::hard_damp`] for `N ≥ 1`,
    /// `-2u²R² exp(-u²R²) P(N-1, (1-u²)R²) / P(N, R²)`, or `-2N u² x^(N-1) S_(N-1)(xR²) / S_N(R²)`
    /// with `x = 1-u²` below `R² = 1/2`, where it tends to `-2N u² (1-u²)^(N-1)` as `R → 0`.
    fn hard_slope(&self, order: usize) -> X {
        assert!(
            order >= 1,
            "the slope is only needed for raised-pole base dampers"
        );
        let Self { u, gap, ratio } = self;
        let edge = ratio.square();
        let scaled_gap = gap.clone() * u.constant(&edge);
        let u_sq = u.clone() * u;
        if edge < edge.one() / edge.from_usize(2) {
            let normalization = gamma_series(order, &edge);
            let headroom = if order >= 2 {
                (order + 1).next_power_of_two().trailing_zeros() as i32
            } else {
                0
            };
            let mut value = scale_pow2(
                gamma_series(order - 1, &scaled_gap).div_scalar(&normalization),
                -headroom,
            );
            if order >= 2 {
                value *= u_sq * gap;
                for _ in 2..order {
                    value *= gap;
                }
            } else {
                value *= u_sq;
            }
            return scale_pow2(-(value * u.from_usize(2 * order)), headroom);
        }
        let gaussian = (u.clone() * u.constant(ratio)).pow(2);
        let gaussian_damp = (-gaussian.clone()).exp();
        if gaussian_damp.value().is_zero() {
            return u.zero();
        }
        let normalization = regularized_lower_gamma(order, &edge);
        -((gaussian_damp * gaussian * regularized_lower_gamma(order - 1, &scaled_gap))
            .div_scalar(&normalization)
            * u.from_usize(2))
    }

    fn zero(&self) -> RaisedPoleDamper<X> {
        RaisedPoleDamper {
            damp: self.u.zero(),
            slope: self.u.zero(),
        }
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

/// The base damper `B` of the raised threshold poles at `Δ = radius - radius_star`, and its slope
/// `S = Δ·∂_Δ B` with `radius_star`, and so both widths, held fixed, on an LU threshold whose
/// counterterm is differentiated `lu_derivative_order` times in the LU rescaling `t`.
///
/// [`raised_threshold_damper_atom`] needs `B = 1 + O(Δ²)` at the pole, `B` even in `Δ`, and a
/// `B` that vanishes continuously at the sliver edge: a profile that jumps from `P(W⁻)` to zero
/// there adds `-2 P(W⁻) / ((k-1) W^(k-1))` to the Hadamard finite part of an even raised pole
/// `1/Δ^k`. Its `n` LU derivatives also need `D_k` to vanish to order `n` at the edge, so `B` to
/// order `n + 1`, see [`SliverPosition::hard_damp`].
///
/// A smooth sliver is flat at its edge and takes the simple-pole damper `b` and its slope at every
/// LU order. A hard sliver takes the profile `b̃_(n+1)` of [`SliverPosition::hard_damp`], with `n`
/// the LU derivative order; `b̃_1 = (b - b(W⁻))/(1 - b(W⁻))` renormalizes the simple-pole damper
/// `b` of [`evaluate_uv_damper`]. Forced unit dampers leave the raised poles undamped.
pub(crate) fn evaluate_raised_pole_damper<T: FloatLike, X: DamperNumber<T>>(
    radius: &X,
    radius_star: &X,
    e_cm: &F<T>,
    settings: &UVLocalisationSettings,
    lu_derivative_order: usize,
) -> RaisedPoleDamper<X> {
    if settings.force_uv_dampers_to_one {
        return RaisedPoleDamper {
            damp: radius.one(),
            slope: radius.zero(),
        };
    }
    let Some(position) = SliverPosition::new(radius, radius_star, e_cm, settings) else {
        return RaisedPoleDamper {
            damp: radius.zero(),
            slope: radius.zero(),
        };
    };
    if settings.smooth_sliver {
        return position.smooth();
    }
    let order = lu_derivative_order + 1;
    RaisedPoleDamper {
        damp: position.hard_damp(order),
        slope: position.hard_slope(order),
    }
}

/// The localizing damper `D_k` of a raised threshold pole `1/Δ^k`, `k ≥ 2`, from the even base
/// damper `B(Δ)` of [`evaluate_raised_pole_damper`] and its slope `S = Δ·∂_Δ B`.
///
/// With `m = ⌈(k-1)/2⌉` and `P = 1 - (1-B)^m = 1 + O(Δ^(2m))`, the damper
/// `D_k = P - Δ·P'/(k-1) = 1 - (1-B)^m - m (1-B)^(m-1) S/(k-1)` turns the pole into the exact
/// derivative `D_k/Δ^k = -d/dΔ [P / ((k-1) Δ^(k-1))]`:
/// - `D_k = 1 + O(Δ^k)` keeps every Laurent coefficient of the subtracted pole;
/// - since `P` vanishes continuously with `B` at the sliver edge, the Hadamard finite part of
///   `D_k/Δ^k` over the mirrored radial line vanishes, as it did for the undamped pole, so the
///   raised pole still has no integrated counterpart;
/// - where `B` vanishes to order `n + 1` at the edge, so does `P`, and `D_k` to order `n`: the
///   damped pole is `C^(n-1)` across the moving edge, and its first `n` LU derivatives keep the
///   zero finite part when the hyperduals differentiate it pointwise;
/// - `D_k` vanishes wherever `B` does.
pub(crate) fn raised_threshold_damper_atom(pole_order: u8, damp: &Atom, slope: &Atom) -> Atom {
    assert!(
        pole_order >= 2,
        "raised threshold poles start at order 2, not {pole_order}"
    );
    let m = i64::from(pole_order / 2);
    let complement = Atom::one() - damp;
    // Spelled out for m = 1, where (1-b)^0 would read 0^0 at a forced unit damper.
    let slope_factor = if m == 1 {
        Atom::one()
    } else {
        Atom::num(m) * complement.pow(m - 1)
    };
    Atom::one() - complement.pow(m) - slope_factor * slope / Atom::num(i64::from(pole_order) - 1)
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
                let actual = evaluate_uv_damper_dual(&radius, &radius_star, &F(4.0), &settings, 0);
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
                let actual = evaluate_uv_damper_dual(&radius, &radius_star, &F(4.0), &settings, 0);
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
                evaluate_uv_damper_dual(&radius, &radius_star, &F(4.0), &forced, 0).values,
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

        let damper = evaluate_uv_damper_dual(&radius, &radius_star, &F(1.0_f64), &settings, 0);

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

    /// `D_k` of [`raised_threshold_damper_atom`], from the damper `b` and its slope `s`.
    fn raised_threshold_damper<T: FloatLike, X: DamperNumber<T>>(
        pole_order: u8,
        damp: &X,
        slope: &X,
    ) -> X {
        let m = pole_order / 2;
        let complement = damp.one() - damp;
        let mut complement_power = damp.one();
        for _ in 1..m {
            complement_power *= &complement;
        }
        damp.one()
            - complement_power.clone() * &complement
            - complement_power * slope * damp.from_usize(usize::from(m))
                / damp.from_usize(usize::from(pole_order - 1))
    }

    #[test]
    fn raised_threshold_damper_atom_matches_its_closed_form() {
        // b=1/3 and s=-1/5 give 1-(2/3)^m-m(2/3)^(m-1)(-1/5)/(k-1) with m=floor(k/2).
        for (pole_order, expected) in [(2, (8, 15)), (3, (13, 30)), (4, (29, 45)), (5, (28, 45))] {
            assert_eq!(
                raised_threshold_damper_atom(pole_order, &Atom::num((1, 3)), &Atom::num((-1, 5))),
                Atom::num(expected),
                "order {pole_order}"
            );
        }
        // Forcing the dampers to one leaves the raised poles undamped.
        for pole_order in 2..=5 {
            assert_eq!(
                raised_threshold_damper_atom(pole_order, &Atom::one(), &Atom::zero()),
                Atom::one()
            );
        }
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

    /// The Hadamard finite parts of `∫_R D(t)/t^k dt` for the dampers `D` of `dampers` and their
    /// pole orders `k` in `orders`, when every `D = 1 + O(t^k)` vanishes beyond `|t| = half_line`.
    ///
    /// The finite part of `∫_{-W}^{W} dt/t^k` is `-2/((k-1) W^(k-1))` for even `k` and zero for odd
    /// `k`; the rest, `∫_{-W}^{W} (D(t)-1)/t^k dt`, converges and is integrated in quad precision.
    fn hadamard_finite_parts<const N: usize>(
        half_line: F<Q>,
        orders: [u8; N],
        dampers: impl Fn(F<Q>) -> [F<Q>; N],
    ) -> [f64; N] {
        let integrals: [F<Q>; N] = gauss_legendre(-half_line, half_line, 4000, |t| {
            let dampers = dampers(t);
            std::array::from_fn(|index| (dampers[index] - q(1.0)) / power(t, orders[index]))
        });
        std::array::from_fn(|index| {
            let order = orders[index];
            let mut finite_part = integrals[index];
            if order.is_multiple_of(2) {
                finite_part -= q(2.0) / (q(f64::from(order - 1)) * power(half_line, order - 1));
            }
            finite_part.into_ff64().0
        })
    }

    /// The Hadamard finite part a raised pole gains from a damper that jumps from `P(W⁻)` to zero
    /// at the sliver edge, for the simple-pole damper `edge_damp = b(W⁻)` used as `b̃`.
    fn sliver_edge_bias(pole_order: u8, edge_damp: F<Q>, half_line: F<Q>) -> F<Q> {
        if !pole_order.is_multiple_of(2) {
            return q(0.0);
        }
        let edge_value = q(1.0) - power(q(1.0) - edge_damp, pole_order / 2);
        -(q(2.0) * edge_value) / (q(f64::from(pole_order - 1)) * power(half_line, pole_order - 1))
    }

    /// The mirrored raised counterterm `∫_0^∞ dr [D_k(r-r*)/(r-r*)^k + D_k(-r-r*)/(-r-r*)^k]`
    /// is the Hadamard finite part of `∫_R dt D_k(t)/t^k`, which the undamped `D_k = 1`
    /// sets to zero. The base damper `b̃` of the hard sliver vanishes at its edge for every
    /// `R = W/σ`, while `b` itself keeps `exp(-R²)` there: the latter's finite parts are the edge
    /// bias.
    #[test]
    fn raised_threshold_dampers_keep_a_zero_hadamard_finite_part_and_the_laurent_coefficients() {
        let radius_star = q(1.3);
        let e_cm = q(1.0);
        let shape = HyperDual::new(simple_n_deriv_shape(1));
        let hard_dynamic = |sliver_width, gaussian_width| UVLocalisationSettings {
            dynamic_width: true,
            sliver_width,
            gaussian_width,
            ..Default::default()
        };
        for settings in [
            UVLocalisationSettings::default(),
            UVLocalisationSettings {
                dynamic_width: true,
                sliver_width: 0.5,
                smooth_sliver: true,
                ..Default::default()
            },
            hard_dynamic(10.0, 0.3),
            hard_dynamic(0.5, 1.0),
            hard_dynamic(1.0, 1.0),
            UVLocalisationSettings {
                sliver_width: 0.01,
                gaussian_width: 10.0,
                ..Default::default()
            },
        ] {
            let scale = if settings.dynamic_width {
                radius_star
            } else {
                e_cm
            };
            let width = q(settings.gaussian_width.min(settings.sliver_width)) * scale;
            let half_line = q(settings.sliver_width) * scale;
            let scalar = |t: F<Q>| {
                evaluate_raised_pole_damper(&(radius_star + t), &radius_star, &e_cm, &settings, 0)
            };
            // The radius is the dual variable, so its derivative gives the slope at fixed r*.
            let dual = |t: F<Q>| {
                let radius = new_from_values(&shape, &[radius_star + t, q(1.0)]);
                let fixed_star = new_from_values(&shape, &[radius_star, q(0.0)]);
                evaluate_raised_pole_damper(&radius, &fixed_star, &e_cm, &settings, 0)
            };

            for u in [-0.99, -0.6, -0.1, 0.0, 0.05, 0.4, 0.9, 1.0 - 1.0e-9] {
                let t = q(u) * half_line;
                let (scalar, dual) = (scalar(t), dual(t));
                let tolerance = |value: F<Q>| 1.0e-28 * value.abs().into_ff64().0.max(1.0);
                for (actual, expected) in [
                    (dual.damp.values[0], scalar.damp),
                    (dual.slope.values[0], scalar.slope),
                    (dual.damp.values[1] * t, scalar.slope),
                ] {
                    assert!(
                        (actual - expected).abs().into_ff64().0 <= tolerance(expected),
                        "{settings:?} at u={u}: {actual} != {expected}"
                    );
                }
            }
            // b̃ is continuous at the edge of either sliver.
            let near_edge = scalar(q(1.0 - 1.0e-10) * half_line);
            assert!(
                near_edge.damp.into_ff64().0.abs() < 1.0e-8,
                "{settings:?}: {near_edge:?}"
            );

            // Scalar dampers first, then the values of the dual ones.
            let orders = [2, 3, 4, 5, 2, 3, 4, 5];
            let dampers = |t: F<Q>| {
                let (scalar, dual) = (scalar(t), dual(t));
                let [damp, slope] = [dual.damp.values[0], dual.slope.values[0]];
                std::array::from_fn(|index| {
                    if index < 4 {
                        raised_threshold_damper(orders[index], &scalar.damp, &scalar.slope)
                    } else {
                        raised_threshold_damper(orders[index], &damp, &slope)
                    }
                })
            };
            let finite_parts = hadamard_finite_parts(half_line, orders, dampers);
            for (finite_part, order) in finite_parts.into_iter().zip(orders) {
                let scale = power(width, order - 1).into_ff64().0;
                assert!(
                    finite_part.abs() * scale < 1.0e-12,
                    "{settings:?}: order {order} has finite part {finite_part}"
                );
            }

            // The bare simple-pole damper would shift the finite part of 1/t^2.
            let [bare] = hadamard_finite_parts(half_line, [2], |t| {
                [evaluate_uv_damper(
                    &(radius_star + t),
                    &radius_star,
                    &e_cm,
                    &settings,
                )]
            });
            assert!(
                bare.abs() > 0.1 / width.into_ff64().0,
                "{settings:?}: {bare}"
            );
            if !settings.smooth_sliver {
                // The raised dampers built from b rather than b̃ keep the edge bias.
                let ratio = settings.sliver_width / settings.gaussian_width;
                let edge_damp = q(-ratio * ratio).exp();
                let unnormalized = hadamard_finite_parts(half_line, [2, 3, 4, 5], |t| {
                    let b = evaluate_uv_damper(&(radius_star + t), &radius_star, &e_cm, &settings);
                    let slope = (q(1.0) - edge_damp) * scalar(t).slope;
                    [2, 3, 4, 5].map(|order| raised_threshold_damper(order, &b, &slope))
                });
                for (finite_part, order) in unnormalized.into_iter().zip([2, 3, 4, 5]) {
                    let expected = sliver_edge_bias(order, edge_damp, half_line).into_ff64().0;
                    let scale = power(width, order - 1).into_ff64().0;
                    assert!(
                        (finite_part - expected).abs() * scale < 1.0e-12,
                        "{settings:?}: unnormalized order {order}: {finite_part} != {expected}"
                    );
                }
            }

            for pole_order in 2..=5 {
                let damper = |t: F<Q>| {
                    let damper = scalar(t);
                    raised_threshold_damper(pole_order, &damper.damp, &damper.slope)
                };
                // D_k = 1 + O(t^k): a lower power would grow against t^k as t -> 0.
                for fraction in [1.0e-2, 1.0e-3, 1.0e-4] {
                    for sign in [-1.0, 1.0] {
                        let t = q(sign * fraction) * width;
                        let shifted = (damper(t) - q(1.0)).abs().into_ff64().0;
                        assert!(
                            shifted <= 1.0e2 * fraction.powi(i32::from(pole_order)),
                            "{settings:?}: order {pole_order} at t/w={}: {shifted}",
                            sign * fraction
                        );
                    }
                }
                // The damper still localizes: it vanishes with b̃ outside the sliver.
                for edge in [-1.01, 1.01, 2.0] {
                    assert_eq!(damper(q(edge) * half_line).into_ff64().0, 0.0);
                }
            }
        }
    }

    /// `b̃` and `s̃` depend on `Δ/W` and `R = W/σ` alone, at every scale and in every dual
    /// component, and stay finite where an exponential underflows or `R` is extreme.
    #[test]
    fn raised_pole_dampers_are_dimensionless_and_finite_at_extreme_scales() {
        let shape = HyperDual::new(simple_n_deriv_shape(2));
        let settings_list = [
            UVLocalisationSettings {
                dynamic_width: true,
                sliver_width: 0.5,
                ..Default::default()
            },
            UVLocalisationSettings {
                sliver_width: 2.0,
                gaussian_width: 1.0,
                ..Default::default()
            },
            UVLocalisationSettings {
                dynamic_width: true,
                sliver_width: 0.5,
                smooth_sliver: true,
                ..Default::default()
            },
            UVLocalisationSettings {
                sliver_width: 1.5,
                smooth_sliver: true,
                ..Default::default()
            },
        ];
        let fractions = [-0.95, -0.5, 0.0, 0.3, 0.9];
        // Radius and r* move with their scale, so every dual component is scale-free.
        let sample = |settings: &UVLocalisationSettings, fraction: f64, scale: f64| {
            let radius_star = 1.3 * scale;
            let width = settings.sliver_width
                * if settings.dynamic_width {
                    radius_star
                } else {
                    scale
                };
            let radius = radius_star + fraction * width;
            let e_cm = F(scale);
            let scalar =
                evaluate_raised_pole_damper(&F(radius), &F(radius_star), &e_cm, settings, 0);
            let dual = evaluate_raised_pole_damper(
                &new_from_values(&shape, &[F(radius), F(0.4 * scale), F(0.0)]),
                &new_from_values(&shape, &[F(radius_star), F(0.7 * scale), F(0.0)]),
                &e_cm,
                settings,
                0,
            );
            (scalar, dual)
        };
        for settings in &settings_list {
            for fraction in fractions {
                let (scalar, dual) = sample(settings, fraction, 1.0);
                for scale in [1.0e-150, 1.0e150] {
                    let (scaled_scalar, scaled_dual) = sample(settings, fraction, scale);
                    let close = |actual: F<f64>, expected: F<f64>| {
                        assert!(
                            actual.0.is_finite()
                                && (actual.0 - expected.0).abs()
                                    <= 1.0e-12 * expected.0.abs().max(1.0e-300),
                            "{settings:?} at u={fraction}, scale {scale}: {actual} != {expected}"
                        );
                    };
                    close(scaled_scalar.damp, scalar.damp);
                    close(scaled_scalar.slope, scalar.slope);
                    for (actual, expected) in scaled_dual
                        .damp
                        .values
                        .iter()
                        .chain(&scaled_dual.slope.values)
                        .zip(dual.damp.values.iter().chain(&dual.slope.values))
                    {
                        close(*actual, *expected);
                    }
                }
            }
            // A smooth damper underflows before the sliver edge; a hard one stays finite.
            for fraction in [0.99, 1.0 - 1.0e-6, 1.0 - 1.0e-12, 1.0 - 1.0e-15] {
                for scale in [1.0e-150, 1.0, 1.0e150] {
                    let (scalar, dual) = sample(settings, fraction, scale);
                    for value in [scalar.damp, scalar.slope]
                        .into_iter()
                        .chain(dual.damp.values)
                        .chain(dual.slope.values)
                    {
                        assert!(value.0.is_finite(), "{settings:?} at u={fraction}: {value}");
                    }
                }
            }
        }

        // R = 1e-160 leaves R² subnormal, at the R -> 0 limit b̃ = 1 - u² and s̃ = -2u², while
        // R = 1e150 confines b̃ to the pole.
        for gaussian_width in [1.0e160, 1.0e-150] {
            let settings = UVLocalisationSettings {
                sliver_width: 1.0,
                gaussian_width,
                ..Default::default()
            };
            for fraction in [-0.5, 0.0, 0.25] {
                let (scalar, dual) = sample(&settings, fraction, 1.0);
                let expected = if gaussian_width > 1.0 {
                    [1.0 - fraction * fraction, -2.0 * fraction * fraction]
                } else if fraction == 0.0 {
                    [1.0, 0.0]
                } else {
                    [0.0, 0.0]
                };
                for (actual, expected) in [scalar.damp, scalar.slope].into_iter().zip(expected) {
                    assert!(
                        (actual.0 - expected).abs() < 1.0e-15,
                        "σ={gaussian_width} at u={fraction}: {actual} != {expected}"
                    );
                }
                for value in dual.damp.values.iter().chain(&dual.slope.values) {
                    assert!(value.0.is_finite(), "σ={gaussian_width}: {dual:?}");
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
        let raised = CrossSectionGraph::raised_pole_damper_symbols(false).map(Atom::var);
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
    /// `f = (r - r*)^(p-k)` subtracts `a_{-k} J [D_k/(r-r*)^k + D_k/(-r-r*)^k]` with `a_{-k} = 1`.
    /// Over `r ≥ 0` its Hadamard finite part is that of `D_k(t)/t^k` over the whole line, so it
    /// vanishes as for the undamped `D_k = 1`. A sliver wider than `r*` puts the sliver edge of
    /// the mirrored pole at `r = W - r* > 0`, so the mirrored term is essential. Order four is
    /// left out: its generated Laurent coefficients still contain `feynkit_cff::residue_delta`, so
    /// its helper fails to build; the scalar finite-part test covers `D_4` and `D_5`.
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
                let edge_damp = if smooth_sliver { q(0.0) } else { q(-1.0).exp() };
                let damped = |radius: F<Q>| {
                    let [plus, minus] = [radius, -radius].map(|radius| {
                        evaluate_raised_pole_damper(&radius, &radius_star, &e_cm, &settings, 0)
                    });
                    [plus.damp, minus.damp, plus.slope, minus.slope]
                };
                // The raised dampers of b, whose slope is that of b̃ scaled by 1 - b(W⁻).
                let unnormalized = |radius: F<Q>| {
                    let [_, _, slope_plus, slope_minus] = damped(radius);
                    let [b_plus, b_minus] = [radius, -radius]
                        .map(|radius| evaluate_uv_damper(&radius, &radius_star, &e_cm, &settings));
                    let complement = q(1.0) - edge_damp;
                    [
                        b_plus,
                        b_minus,
                        complement * slope_plus,
                        complement * slope_minus,
                    ]
                };
                let undamped = |_: F<Q>| [q(1.0), q(1.0), q(0.0), q(0.0)];

                for laurent_order in 2..=pole_order {
                    let jet = usize::from(pole_order - laurent_order);
                    let mut evaluate = |radius: F<Q>, raised: [F<Q>; 4]| {
                        let [b_plus, b_minus] = [radius, -radius].map(|radius| {
                            evaluate_uv_damper(&radius, &radius_star, &e_cm, &settings)
                        });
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
                                    HelperInput::Damp(0) => b_plus,
                                    HelperInput::Damp(_) => b_minus,
                                    HelperInput::HFunction => q(0.0),
                                    HelperInput::Raised(index) => raised[index],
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
                    let undamped_probe = evaluate(probe, undamped(probe));
                    assert!(
                        ((undamped_probe - bare) / bare).abs().into_ff64().0 < 1.0e-28,
                        "order {pole_order}/{laurent_order}: {undamped_probe} != {bare}"
                    );

                    // The undamped finite part over r ≥ 0 vanishes, and both helpers vanish beyond
                    // r* + W, where only the undamped one remains. The windows end at both sliver
                    // edges and at the pole.
                    let outer = radius_star + half_line;
                    let breakpoints = [q(0.0), radius_star, half_line - radius_star, outer];
                    let radial_finite_part =
                        |raised: &dyn Fn(F<Q>) -> [F<Q>; 4],
                         evaluate: &mut dyn FnMut(F<Q>, [F<Q>; 4]) -> F<Q>| {
                            let mut finite_part = q(0.0);
                            for window in breakpoints.windows(2) {
                                let [piece] = gauss_legendre(window[0], window[1], 400, |radius| {
                                    [evaluate(radius, raised(radius))
                                        - evaluate(radius, undamped(radius))]
                                });
                                finite_part += piece;
                            }
                            // r = (r* + W)/y maps the undamped tail onto y in (0, 1].
                            let [tail] = gauss_legendre(q(0.0), q(1.0), 400, |y| {
                                let radius = outer / y;
                                [evaluate(radius, undamped(radius)) * radius / y]
                            });
                            (finite_part - tail).into_ff64().0
                        };
                    let scale = power(half_line, laurent_order - 1).into_ff64().0;
                    let finite_part = radial_finite_part(&damped, &mut evaluate);
                    assert!(
                        finite_part.abs() * scale < 1.0e-12,
                        "order {pole_order}/{laurent_order}, smooth {smooth_sliver}: {finite_part}"
                    );
                    if !smooth_sliver {
                        let expected = sliver_edge_bias(laurent_order, edge_damp, half_line)
                            .into_ff64()
                            .0;
                        let biased = radial_finite_part(&unnormalized, &mut evaluate);
                        assert!(
                            (biased - expected).abs() * scale < 1.0e-12,
                            "order {pole_order}/{laurent_order}: unnormalized {biased} != {expected}"
                        );
                        if laurent_order.is_multiple_of(2) {
                            assert!(expected.abs() * scale > 0.1, "{expected}");
                        }
                    }
                }
            }
        }
    }

    /// The radius `t s` as a Taylor series in the LU rescaling `t` around `t = 1`, to order
    /// `lu_derivative_order`.
    fn lu_rescaled(s: F<Q>, lu_derivative_order: usize) -> HyperDual<F<Q>> {
        let shape = HyperDual::new(simple_n_deriv_shape(lu_derivative_order));
        let mut values = vec![q(0.0); lu_derivative_order + 1];
        values[0] = s;
        values[1] = s;
        new_from_values(&shape, &values)
    }

    /// The damper of a threshold pole `1/Δ^k` whose hard-sliver profiles are those of the LU
    /// derivative order `profile_order`: the simple-pole damper for `k = 1`, and `D_k` of the
    /// raised-pole damper otherwise.
    fn pole_damper<X: DamperNumber<Q>>(
        pole_order: u8,
        profile_order: usize,
        radius: &X,
        radius_star: &X,
        e_cm: &F<Q>,
        settings: &UVLocalisationSettings,
    ) -> X {
        if pole_order == 1 {
            let Some(position) = SliverPosition::new(radius, radius_star, e_cm, settings) else {
                return radius.zero();
            };
            return if settings.smooth_sliver {
                position.smooth().damp
            } else {
                position.hard_damp(profile_order)
            };
        }
        let damper =
            evaluate_raised_pole_damper(radius, radius_star, e_cm, settings, profile_order);
        raised_threshold_damper(pole_order, &damper.damp, &damper.slope)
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
    /// `|ts - r*| < W`. Each comes with the scale of its undamped part.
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
        damper: impl Fn(&HyperDual<F<Q>>, &HyperDual<F<Q>>) -> HyperDual<F<Q>>,
    ) -> Vec<[f64; 2]> {
        let k = usize::from(pole_order);
        let integrand = |delta: F<Q>| {
            let radius = lu_rescaled(radius_star + delta, lu_derivative_order);
            let fixed_star = new_constant(&radius, &radius_star);
            let diff = radius.clone() - &fixed_star;
            let one = new_constant(&radius, &q(1.0));
            let pole = (0..k).fold(one.clone(), |acc, _| acc * &diff);
            let shifted = (damper(&radius, &fixed_star) - one) / pole;
            std::array::from_fn(|j| shifted.values.get(j).copied().unwrap_or(q(0.0)))
        };
        // Coarse panels around the pole keep the nodes away from the cancellation in D - 1.
        let quarter = half_line / q(4.0);
        let mut integrals = [q(0.0); 4];
        for (a, b, panels) in [
            (-half_line, -quarter, 300),
            (-quarter, quarter, 25),
            (quarter, half_line, 300),
        ] {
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

    /// The `n`-th LU derivative of a threshold counterterm moves the sliver edge, which the
    /// hyperduals differentiate through pointwise. Its damped poles are `C^(n-1)` across the edge,
    /// so the mirrored radial integral keeps its zero finite part in every Taylor coefficient, for
    /// simple and raised poles, smooth and hard slivers, small, unit and large `R = W/σ`, and widths
    /// on either side of `r*`. The profiles of a lower LU order do not: the simple pole's
    /// hard-sliver `b` keeps `b(W⁻) = exp(-R²)` at the edge and `D_2` of `b̃_1` keeps
    /// `D_2(W⁻) = 2R²/(exp(R²) - 1)`, which shift the first coefficient by `2 r* b(W⁻)/W` and
    /// `2 D_2(W⁻)/W`.
    #[test]
    fn lu_derivatives_of_damped_threshold_poles_need_no_moving_boundary_terms() {
        let radius_star = q(1.3);
        let e_cm = q(1.0);
        let hard = |sliver_width, gaussian_width| UVLocalisationSettings {
            sliver_width,
            gaussian_width,
            ..Default::default()
        };
        let reproducer = hard(1.5, 1.5);
        for settings in [
            reproducer.clone(),
            hard(0.5, 1.0),
            hard(4.0, 0.5),
            hard(0.01, 10.0),
            UVLocalisationSettings {
                sliver_width: 1.5,
                smooth_sliver: true,
                ..Default::default()
            },
            UVLocalisationSettings {
                dynamic_width: true,
                sliver_width: 0.5,
                smooth_sliver: true,
                ..Default::default()
            },
        ] {
            let scale = if settings.dynamic_width {
                radius_star
            } else {
                e_cm
            };
            let half_line = q(settings.sliver_width) * scale;
            for pole_order in 1..=3_u8 {
                // The scalar dampers, as at the zeroth LU order.
                let [scalar] = hadamard_finite_parts(half_line, [pole_order], |t| {
                    [pole_damper(
                        pole_order,
                        0,
                        &(radius_star + t),
                        &radius_star,
                        &e_cm,
                        &settings,
                    )]
                });
                let width_scale = power(half_line, pole_order - 1).into_ff64().0;
                assert!(
                    scalar.abs() * width_scale < 1.0e-12,
                    "{settings:?}: order {pole_order} has scalar finite part {scalar}"
                );

                for lu_derivative_order in 1..=3 {
                    let damper = |radius: &HyperDual<F<Q>>, radius_star: &HyperDual<F<Q>>| {
                        pole_damper(
                            pole_order,
                            lu_derivative_order,
                            radius,
                            radius_star,
                            &e_cm,
                            &settings,
                        )
                    };
                    // The simple-pole dampers are those of the runtime.
                    if pole_order == 1 {
                        for u in [-0.9, -0.2, 0.3, 0.99] {
                            let radius = lu_rescaled(radius_star + q(u) * half_line, 3);
                            let fixed_star = new_constant(&radius, &radius_star);
                            let runtime = evaluate_uv_damper_dual(
                                &radius,
                                &fixed_star,
                                &e_cm,
                                &settings,
                                lu_derivative_order,
                            );
                            let model = damper(&radius, &fixed_star);
                            for (runtime, model) in runtime.values.iter().zip(&model.values) {
                                assert!(
                                    (*runtime - *model).abs().into_ff64().0
                                        <= 1.0e-28 * model.abs().into_ff64().0.max(1.0),
                                    "{settings:?} at u={u}: {runtime} != {model}"
                                );
                            }
                        }
                    }
                    let finite_parts = lu_rescaled_finite_parts(
                        pole_order,
                        lu_derivative_order,
                        radius_star,
                        half_line,
                        damper,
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
        let half_line = q(1.5);
        let edge_damp = (-1.0_f64).exp();
        let raised_edge_damp = 2.0 / (1.0_f64.exp() - 1.0);
        assert!((2.0 * raised_edge_damp / 1.5 - 1.552).abs() < 1.0e-3);
        for (pole_order, expected) in [
            (1, 2.0 * 1.3 * edge_damp / 1.5),
            (2, 2.0 * raised_edge_damp / 1.5),
        ] {
            let finite_parts =
                lu_rescaled_finite_parts(pole_order, 1, radius_star, half_line, |radius, star| {
                    pole_damper(pole_order, 0, radius, star, &e_cm, &reproducer)
                });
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

    /// Below `R² = 1/2` the hard-sliver profiles and their slopes take the series form, and the
    /// closed form from there on. Both forms agree across the switch in the scalar path and in
    /// every dual component through fourth order, in double and quad precision: the second
    /// differences over `δ = 1e-8` are those of a smooth function, `O(δ²)`.
    #[test]
    fn hard_sliver_profiles_are_continuous_across_their_branch_switch() {
        fn check<T: FloatLike>(tolerance: f64) {
            for order in 0..=4 {
                for u in [0.0, 0.3, 0.7, 0.95, 1.0 - 1.0e-6] {
                    type DualProfile<T> =
                        Box<dyn Fn(&SliverPosition<T, HyperDual<F<T>>>) -> HyperDual<F<T>>>;
                    type ScalarProfile<T> = Box<dyn Fn(&SliverPosition<T, F<T>>) -> F<T>>;
                    let mut functions: Vec<(&str, ScalarProfile<T>, DualProfile<T>)> = vec![(
                        "damp",
                        Box::new(move |position| position.hard_damp(order)),
                        Box::new(move |position| position.hard_damp(order)),
                    )];
                    if order >= 1 {
                        functions.push((
                            "slope",
                            Box::new(move |position| position.hard_slope(order)),
                            Box::new(move |position| position.hard_slope(order)),
                        ));
                    }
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
        let simple_dual = evaluate_uv_damper_dual(&radius_dual, &star_dual, &e_cm, &settings, 1);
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

        // Raised-pole path (scalar and HyperDual) at LU derivative order 0 (b̃_1) and 1 (b̃_2).
        let raised_scalar = evaluate_raised_pole_damper(&r_val, &r_star_val, &e_cm, &settings, 0);
        let raised_dual =
            evaluate_raised_pole_damper(&radius_dual, &star_dual, &e_cm, &settings, 0);
        assert!((raised_scalar.damp.0 - 0.75).abs() < 1.0e-12);
        assert!((raised_scalar.slope.0 + 0.5).abs() < 1.0e-12);
        assert!((raised_dual.damp.values[0].0 - 0.75).abs() < 1.0e-12);
        assert!((raised_dual.slope.values[0].0 + 0.5).abs() < 1.0e-12);
        assert!(
            (raised_dual.damp.values[1].0 - expected_deriv).abs() <= 1.0e-12 * expected_deriv.abs()
        );

        let raised_n1_scalar =
            evaluate_raised_pole_damper(&r_val, &r_star_val, &e_cm, &settings, 1);
        let raised_n1 = evaluate_raised_pole_damper(&radius_dual, &star_dual, &e_cm, &settings, 1);
        // b̃_2(1/2) -> (1 - u²)² = 9/16 = 0.5625, slope -> -4 u² (1 - u²) = -3/4 = -0.75.
        assert!((raised_n1_scalar.damp.0 - 0.5625).abs() < 1.0e-12);
        assert!((raised_n1_scalar.slope.0 + 0.75).abs() < 1.0e-12);
        assert!((raised_n1.damp.values[0].0 - 0.5625).abs() < 1.0e-12);
        assert!((raised_n1.slope.values[0].0 + 0.75).abs() < 1.0e-12);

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
        let headroom_simple = evaluate_uv_damper_dual(
            &headroom_r_dual,
            &headroom_star_dual,
            &headroom_e_cm,
            &headroom_settings,
            1,
        );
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
        let dyn_simple =
            evaluate_uv_damper_dual(&dyn_radius_dual, &dyn_star_dual, &F(1.0), &dyn_settings, 1);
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
        let dyn_h_simple = evaluate_uv_damper_dual(
            &dyn_h_r_dual,
            &dyn_h_star_dual,
            &F(1.0),
            &dyn_headroom_settings,
            1,
        );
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
        // At LU derivative order 1, the raised base damper uses N = 2 (b̃_2 = (1 - u²)² + O(R²),
        // slope = -4 u² (1 - u²) + O(R²)). Multiplying u² by (1 - u²) before the constant 4
        // keeps both the slope derivative (+3 * 2^1022) and D₂ = b̃_2 - slope derivative
        // (-0.75 * 2^1022) finite instead of overflowing `-6 * 2^1022`.
        let dyn_h_raised = evaluate_raised_pole_damper(
            &dyn_h_r_dual,
            &dyn_h_star_dual,
            &F(1.0),
            &dyn_headroom_settings,
            1,
        );
        let expected_slope_deriv = 3.0 * 2.0_f64.powi(1022);
        assert!(
            dyn_h_raised.slope.values[1].0.is_finite()
                && (dyn_h_raised.slope.values[1].0 - expected_slope_deriv).abs()
                    <= 1.0e-12 * expected_slope_deriv,
            "dynamic headroom raised slope deriv: expected {expected_slope_deriv:e}, got {:e}",
            dyn_h_raised.slope.values[1].0
        );
        let dyn_h_d2 = raised_threshold_damper(2, &dyn_h_raised.damp, &dyn_h_raised.slope);
        let expected_d2_deriv = -0.75 * 2.0_f64.powi(1022);
        assert!(
            dyn_h_d2.values[1].0.is_finite()
                && (dyn_h_d2.values[1].0 - expected_d2_deriv).abs()
                    <= 1.0e-12 * expected_d2_deriv.abs(),
            "dynamic headroom D2 deriv: expected {expected_d2_deriv:e}, got {:e}",
            dyn_h_d2.values[1].0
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
        let unit_simple =
            evaluate_uv_damper_dual(&unit_r_dual, &unit_star_dual, &F(1.0), &unit_settings, 1);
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
                let damper = evaluate_uv_damper_dual(&radius, &radius_star, &F(1.0), settings, 1);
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
        // simple damper (N = 1) and the raised base damper (N = 2).
        let mid_edge_settings = UVLocalisationSettings {
            gaussian_width: 2.25,
            ..settings.clone()
        };
        let radius_gap_dual = new_from_values(&shape, &[F(radius_gap), F(radius_gap)]);
        let radius_star_dual = new_from_values(&shape, &[F(radius_star), F(1.5)]);
        let simple_mid = evaluate_uv_damper_dual(
            &radius_gap_dual,
            &radius_star_dual,
            &F(1.0),
            &mid_edge_settings,
            1,
        );
        let raised_mid = evaluate_raised_pole_damper(
            &radius_gap_dual,
            &radius_star_dual,
            &F(1.0),
            &mid_edge_settings,
            1,
        );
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
            raised_mid.damp.values[1].0.is_finite()
                && (raised_mid.damp.values[1].0 - expected_raised_mid).abs()
                    <= 1.0e-12 * expected_raised_mid,
            "mid-edge raised base damper deriv: expected {expected_raised_mid:e}, got {:e}",
            raised_mid.damp.values[1].0
        );

        // Raising r*' from 1.5 to 1.53125 pushes (gap²)' above 2 * 2^1023, so multiplying the
        // normalized gamma series by `gap` one factor at a time avoids overflowing before
        // normalization takes effect.
        let radius_star_tight = new_from_values(&shape, &[F(radius_star), F(1.53125)]);
        let raised_tight = evaluate_raised_pole_damper(
            &radius_gap_dual,
            &radius_star_tight,
            &F(1.0),
            &mid_edge_settings,
            1,
        );
        let expected_raised_tight = expected_raised_mid * (1.53125 / 1.5);
        assert!(
            raised_tight.damp.values[1].0.is_finite()
                && (raised_tight.damp.values[1].0 - expected_raised_tight).abs()
                    <= 1.0e-12 * expected_raised_tight,
            "mid-edge tight raised base damper deriv: expected {expected_raised_tight:e}, got {:e}",
            raised_tight.damp.values[1].0
        );

        // At r = r' = (523/256) r* (u = 89/128) and r*' = 3243/2048, even the first `value *= gap`
        // step would reach ~2.0009 * 2^1023 without power-of-two headroom, though the final N = 2
        // raised base derivative (~1.9910 * 2^1023) is finite.
        let radius_headroom = (523.0 / 256.0) * radius_star;
        let radius_headroom_dual =
            new_from_values(&shape, &[F(radius_headroom), F(radius_headroom)]);
        let radius_star_headroom = new_from_values(&shape, &[F(radius_star), F(3243.0 / 2048.0)]);
        let raised_headroom = evaluate_raised_pole_damper(
            &radius_headroom_dual,
            &radius_star_headroom,
            &F(1.0),
            &mid_edge_settings,
            1,
        );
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
            raised_headroom.damp.values[1].0.is_finite()
                && (raised_headroom.damp.values[1].0 - expected_raised_headroom).abs()
                    <= 1.0e-12 * expected_raised_headroom,
            "mid-edge headroom raised base damper deriv: expected {expected_raised_headroom:e}, got {:e}",
            raised_headroom.damp.values[1].0
        );
    }

    /// `b̃_N` is one at the pole and vanishes to order `N` at the sliver edge, and `u ∂_u b̃_N` of
    /// its dual derivative is the slope.
    #[test]
    fn hard_sliver_profiles_vanish_to_their_order_and_match_their_slopes() {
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
                for u in [-0.8, -0.3, 0.1, 0.5, 0.9] {
                    if order == 0 {
                        continue;
                    }
                    let position = position(u);
                    let derivative = position.hard_damp(order).values[1] * q(u);
                    let slope = position.hard_slope(order).values[0];
                    assert!(
                        (derivative - slope).abs().into_ff64().0
                            <= 1.0e-28 * slope.abs().into_ff64().0.max(1.0),
                        "{settings:?}: order {order} at u={u}: {derivative} != {slope}"
                    );
                }
            }
        }
    }

    /// The generated LU threshold helpers with the dual shape of LU order `n + 1`, evaluated at the
    /// Taylor coefficients in the LU rescaling `t` of radius `t r`, fixed `r*` and the runtime
    /// dampers of LU derivative order `n`. Each Taylor coefficient of `r² H` is that of the mirrored pole
    /// `a_{-k} [D_k(tr - r*)/(tr - r*)^k + D_k(-tr - r*)/(-tr - r*)^k]`, so its radial integral is
    /// `FP ∫_R dΔ D_k(Δ)/Δ^k / t`. It vanishes in every coefficient on hard and smooth slivers,
    /// for the simple and raised poles, while the hard-sliver profiles of the zeroth LU order
    /// leave the moving-boundary terms `2 r* b(W⁻)/W` and `2 D_2(W⁻)/W` in the first one.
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
                    // The simple-pole and raised-pole dampers at ±tr, from the profiles of
                    // `profile_order`, or none.
                    let dampers = |radius: &HyperDual<F<Q>>, profile_order: Option<usize>| {
                        let fixed_star = constant(radius_star);
                        let [plus, minus] = [radius.clone(), -radius.clone()];
                        let Some(profile_order) = profile_order else {
                            return [1.0, 1.0, 1.0, 1.0, 0.0, 0.0].map(|value| constant(q(value)));
                        };
                        let simple = |radius| {
                            evaluate_uv_damper_dual(
                                radius,
                                &fixed_star,
                                &e_cm,
                                &settings,
                                profile_order,
                            )
                        };
                        let raised = |radius| {
                            evaluate_raised_pole_damper(
                                radius,
                                &fixed_star,
                                &e_cm,
                                &settings,
                                profile_order,
                            )
                        };
                        let [raised_plus, raised_minus] = [raised(&plus), raised(&minus)];
                        [
                            simple(&plus),
                            simple(&minus),
                            raised_plus.damp,
                            raised_minus.damp,
                            raised_plus.slope,
                            raised_minus.slope,
                        ]
                    };

                    for laurent_order in 1..=pole_order {
                        let jet = usize::from(pole_order - laurent_order);
                        // The Taylor coefficients of r² H at the radius r.
                        let mut evaluate = |radius: F<Q>, profile_order: Option<usize>| {
                            let radius = lu_rescaled(radius, lu_derivative_order);
                            let [b_plus, b_minus, raised @ ..] = dampers(&radius, profile_order);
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
                                        HelperInput::Damp(0) => b_plus.clone(),
                                        HelperInput::Damp(_) => b_minus.clone(),
                                        HelperInput::HFunction => constant(q(0.0)),
                                        HelperInput::Raised(index) => raised[index].clone(),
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
                        let mut radial_finite_parts = |profile_order: Option<usize>| {
                            let mut finite_parts = [q(0.0); 3];
                            for (a, b, panels) in windows {
                                let pieces: [F<Q>; 3] = gauss_legendre(a, b, panels, |radius| {
                                    let damped = evaluate(radius, profile_order);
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
                        let finite_parts = radial_finite_parts(Some(lu_derivative_order));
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
                            let biased = radial_finite_parts(Some(0));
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
