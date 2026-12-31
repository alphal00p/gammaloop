use std::slice;

use crate::cff::Esurface;
use bincode_trait_derive::{Decode, Encode};
use eyre::Result;
use itertools::Itertools;
use linnet::half_edge::involution::EdgeVec;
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
use wide_float::{TaylorShape, WideFloat, WideSeries};

use crate::{
    GammaLoopContext,
    graph::{LmbIndex, LoopMomentumBasis},
    integrands::{
        evaluation::EvaluationMetaData,
        process::{GenericEvaluator, evaluators::evaluate_evaluator},
    },
    momentum::{
        Energy, FourMomentum, ThreeMomentum,
        sample::{LoopIndex, LoopMomenta, MomentumSample, SubspaceData},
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
mod bounded_float;
mod dyadic;
mod dyadic_ball;
pub mod lu_counterterm;
pub mod overlap;
pub mod overlap_subspace;
mod ring_series;
mod wide_float;

/// The UV damper `b(r, r*)` of a pole at `r*`, at scalar or dual radii.
///
/// A smooth sliver takes the bump [`SliverProfile::Smooth`] of the dimensionless position
/// `u = (r-r*)/W`, which is flat at the sliver edge. A hard sliver takes the Gaussian
/// `exp(-(r-r*)²/σ²)` on the closed sliver `|r-r*| ≤ W`, which is the profile `b̃_0` of
/// [`SliverProfile::Hard`], with the exact sign of the [`edge_distance`] of the scalar radius.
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
        return SliverPosition::new(radius, radius_star, e_cm, settings).map_or_else(
            || radius.zero(),
            |position| position.damp(SliverProfile::Smooth),
        );
    }

    let normalizing_scale = if settings.dynamic_width {
        radius_star.clone()
    } else {
        radius.constant(e_cm)
    };

    let distance = edge_distance(
        radius.value(),
        radius_star.value(),
        &F::from_f64(settings.sliver_width),
        normalizing_scale.value(),
    );
    if distance.is_negative() {
        return radius.zero();
    }

    let delta_r = radius.clone() - radius_star;
    let delta_r_sq = delta_r.clone() * &delta_r;
    let width = radius.constant(&F::from_f64(settings.gaussian_width)) * normalizing_scale;
    let width_sq = width.clone() * &width;
    (-delta_r_sq / width_sq).taylor_exp()
}

/// A real damper input: a float, or a hyperdual of floats whose components carry its derivatives.
pub(crate) trait DamperNumber<T: FloatLike>: Real {
    /// The Taylor coefficients `c_α` of the monomials `t^α` in the derivative variables `t`, the
    /// value first.
    fn coefficients(&self) -> &[F<T>];

    /// The Taylor coefficients of [`Self::coefficients`], for an in-place update.
    fn coefficients_mut(&mut self) -> &mut [F<T>];

    /// The exponents `α` of the monomials of [`Self::coefficients`], with one order per derivative
    /// variable: none for a float.
    fn monomials(&self) -> Vec<&[usize]>;

    /// The products `(i, j, p)` of the monomials, which take the coefficient `i` times the
    /// non-constant coefficient `j` into the coefficient `p`: none for a float.
    fn multiplication_table(&self) -> &[(usize, usize, usize)];

    /// The constant `value`, shaped like `self`.
    fn constant(&self, value: &F<T>) -> Self;

    /// The exponential, whose Taylor coefficients stay finite at every order, unlike the power
    /// series of [`Real::exp`], whose factorials overflow `usize` from order 21, see
    /// [`WideSeries::exp`].
    fn taylor_exp(&self) -> Self;

    /// The value, without its derivatives.
    fn value(&self) -> &F<T> {
        &self.coefficients()[0]
    }
}

impl<T: FloatLike> DamperNumber<T> for F<T> {
    fn coefficients(&self) -> &[F<T>] {
        slice::from_ref(self)
    }

    fn coefficients_mut(&mut self) -> &mut [F<T>] {
        slice::from_mut(self)
    }

    fn monomials(&self) -> Vec<&[usize]> {
        vec![&[]]
    }

    fn multiplication_table(&self) -> &[(usize, usize, usize)] {
        &[]
    }

    fn constant(&self, value: &F<T>) -> Self {
        value.clone()
    }

    fn taylor_exp(&self) -> Self {
        self.exp()
    }
}

impl<T: FloatLike> DamperNumber<T> for HyperDual<F<T>> {
    fn coefficients(&self) -> &[F<T>] {
        &self.values
    }

    fn coefficients_mut(&mut self) -> &mut [F<T>] {
        &mut self.values
    }

    fn monomials(&self) -> Vec<&[usize]> {
        self.get_shape()
    }

    fn multiplication_table(&self) -> &[(usize, usize, usize)] {
        self.get_multiplication_table()
    }

    fn constant(&self, value: &F<T>) -> Self {
        new_constant(self, value)
    }

    fn taylor_exp(&self) -> Self {
        let shape = TaylorShape::new(self);
        WideSeries::from_floats(&shape, &self.values)
            .exp()
            .to_damper(self)
    }
}

/// The largest argument `max(N, 1) - 1/2` at which [`gamma_series`] of order `N` is used.
fn gamma_series_bound<T: FloatLike>(order: usize, reference: &F<T>) -> F<T> {
    reference.from_usize(2 * order.max(1) - 1) / reference.from_usize(2)
}

/// The number of terms after which [`gamma_series`] of order `N` has converged at the precision
/// of its non-negative value `y₀`, in every Taylor coefficient up to the total degree `D`.
///
/// The `d`-th Taylor coefficient of `S_N` at `y₀` is `Σ_{i≥d} C(i, d) N!/(N+i)! y₀^(i-d)`. Its
/// terms `i = d + m` are `r(d, m) = Π_{k=1}^{m} (d+k) y₀/((N+d+k) k)` times the first one, so
/// they grow with `d`, and their ratio `q(d, m) = (d+m+1) y₀/((N+d+m+1)(m+1))` falls with `m`.
/// The terms `i ≥ D + M` then change every coefficient up to the degree `D` by at most
/// `r(D, M)/(1 - q(D, M))` relative to its first term, for `q(D, M) < 1`. The first `D` terms
/// carry no coefficient of degree `D` at all, so the high derivatives of a hyperdual need `D`
/// terms beyond the convergence of the value.
///
/// `None` if `y₀` is not finite, or if a bound `r(D, M)` overflows, far beyond
/// [`gamma_series_bound`]: no number of terms would then meet the criterion.
fn gamma_series_terms<T: FloatLike>(order: usize, y: &F<T>, degree: usize) -> Option<usize> {
    let epsilon = y.epsilon();
    let mut bound = y.one();
    let mut extra = 0;
    while !(y.is_nan() || y.is_infinite() || bound.is_nan() || bound.is_infinite()) {
        let ratio = y.from_usize(degree + extra + 1) * y
            / (y.from_usize(order + degree + extra + 1) * y.from_usize(extra + 1));
        if ratio < y.one() && bound <= epsilon.clone() * (y.one() - &ratio) {
            return Some(degree + extra);
        }
        bound *= ratio;
        extra += 1;
    }
    None
}

/// `S_N(y) = Σ_{i≥0} N! y^i / (N+i)!` for `0 ≤ y₀ ≤` [`gamma_series_bound`], summed over the
/// terms of [`gamma_series_terms`], or NaN in every coefficient without such a number of terms.
///
/// It writes the regularized lower incomplete gamma function as `P(N, y) = e^(-y) y^N S_N(y)/N!`,
/// without the cancellation of `1 - e^(-y) Σ_{j<N} y^j/j!` at small `y`, and `S_0(y) = e^y`. Its
/// terms are positive, and `1 ≤ S_N(y) ≤ S_N(N - 1/2) = O(√N)`. Each term divides by its integer
/// directly, not through the reciprocal series of a hyperdual, whose cost grows with its order.
fn gamma_series<'s, T: FloatLike>(order: usize, y: &WideSeries<'s, T>) -> WideSeries<'s, T> {
    let Some(terms) = gamma_series_terms(order, &y.value().to_float(), y.shape().degree()) else {
        let nan = F::from_f64(f64::NAN);
        return y.clone() * &WideFloat::new(nan);
    };
    let mut term = WideSeries::constant(y.shape(), y.value().one());
    let mut sum = term.clone();
    for i in 1..terms {
        term = term * y / &y.value().integer(order + i);
        sum += &term;
    }
    sum
}

/// The regularized upper incomplete gamma function `Q(N, y) = e^(-y) Σ_{j<N} y^j/j!` of a
/// non-negative `y`, with `Q(0, y) = 0`: a finite sum, exact in every Taylor coefficient.
///
/// Beyond `y = N - 1/2`, [`gamma_series_bound`], it is below `e^(-1/2)`, so the lower function
/// `P(N, y) = 1 - Q(N, y)` exceeds a third and is subtracted without significant cancellation.
/// Its terms are built up from `e^(-y)`, whose binary exponent keeps them where the exponential
/// underflows, and like [`gamma_series`] each term divides by its integer directly.
fn regularized_upper_gamma<'s, T: FloatLike>(
    order: usize,
    y: &WideSeries<'s, T>,
) -> WideSeries<'s, T> {
    if order == 0 {
        return WideSeries::constant(y.shape(), y.value().zero());
    }
    let mut term = (-y.clone()).exp();
    let mut sum = term.clone();
    for j in 1..order {
        term = term * y / &y.value().integer(j);
        sum += &term;
    }
    sum
}

/// The profile `φ` of the sliver position `u` that a damper takes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SliverProfile {
    /// The smooth bump `exp(-u²R² - u²/(1-u²))`, which is flat at the sliver edge.
    Smooth,
    /// The hard-sliver profile `b̃_N` of the edge order `N`, see
    /// [`TaylorPosition::hard_profile`].
    Hard(usize),
}

/// The distance `W₀ - |r₀ - r*₀|` of the scalar `radius` from the edge of the sliver of the
/// half-width `W₀ = s k` of the `setting` `s` and the `scale` `k` around `radius_star`: positive
/// strictly inside the sliver, zero on its edge and negative beyond, or NaN with a NaN input.
///
/// The sign `σ` of the offset `r₀ - r*₀` and the distance `s k - σ(r₀ - r*₀)` are the sums of
/// products `r₀·1 - r*₀·1` and `s k - σr₀·1 + σr*₀·1`, whose
/// [`WideFloat::sum_of_float_products`] carries the exact sign in every precision: double-double
/// arithmetic, which rounds more than once, takes the exact products and sums of its binary64
/// limbs, split from the inputs before any scaling. As [`WideFloat`]s the terms never overflow or
/// underflow, so the mirrored radius `r₀ = -2^1023` lies beyond the sliver of `W₀ = 2^1023` around
/// `r*₀ = 2^1023`. The rounding of neither the offset nor the width moves a radius onto, off or
/// across the edge:
/// - the interior radius `r₀ = 1` around `r*₀ = 2^-60` with `W₀ = 1` keeps the error `-2^-60` of
///   the offset `1` that binary64 rounds;
/// - the radius `r₀ = 4r*₀` around `r*₀ = 1 + 2^-52` lies on the edge of `s = 3` and the dynamic
///   scale `k = r*₀`, where binary64 rounds both the offset and the width `3r*₀` to `3 + 2^-50`;
/// - so does the radius `r₀ = 4r*₀` around `r*₀ = 1 + 2^-54 + 2^-106` in double-double
///   precision, whose width `3r*₀` takes 107 bits;
/// - the double-double radius `r₀ = 2^100 - 2^-1000` around `r*₀ = 2^99` with `W₀ = 2^99` lies at
///   the distance `2^-1000` inside the sliver, which a [`WideFloat::new`] of the radius loses:
///   scaled by `2^-100`, its low limb underflows.
fn edge_distance<T: FloatLike>(
    radius: &F<T>,
    radius_star: &F<T>,
    setting: &F<T>,
    scale: &F<T>,
) -> WideFloat<T> {
    let one = radius.one();
    let offset = WideFloat::difference_of_floats(radius, radius_star);
    let sign = if offset.is_negative() { -one } else { one };
    WideFloat::sum_of_float_products(&[
        (setting, scale),
        (radius, &-sign.clone()),
        (radius_star, &sign),
    ])
}

/// The dimensionless position `u = Δ/W` of a radius strictly inside a UV sliver of width `W`, as a
/// Taylor series in the derivative variables of the radius, with the scalar `gap = 1 - u₀²` of its
/// value `u₀`, the edge ratio `R = W/σ` of the sliver to its Gaussian width `σ`, and the
/// [`DynamicWidth`] of a width `W = s r*`.
///
/// Every intermediate of the dampers built from it is dimensionless: `u`, `R` and the finite `R²`
/// of validated settings. Each Taylor coefficient carries a binary exponent of its own, see
/// [`WideFloat`], so none overflows or underflows, whatever the scales of the radii, of their
/// derivatives and of the settings.
struct SliverPosition<'a, T: FloatLike, X> {
    /// The radius, whose Taylor shape the dampers take.
    radius: &'a X,
    /// The Taylor shape of the radius.
    shape: TaylorShape<'a>,
    /// The Taylor coefficients of `u`.
    u: Vec<WideFloat<T>>,
    /// The scalar `1 - u₀²`, from the distance of the radius to the sliver edge, see
    /// [`edge_distance`], rather than from the rounded `u₀`.
    gap: WideFloat<T>,
    ratio: F<T>,
    dynamic_width: Option<DynamicWidth<T>>,
}

/// The setting `s` of a dynamic sliver width `W = s r*`, with the scalar factor
/// `1 + su₀ = r₀/r*₀` of its threshold shift.
struct DynamicWidth<T: FloatLike> {
    setting: F<T>,
    /// The ratio `r₀/r*₀` of the scalar radii, rather than `1 + su₀` from the rounded `u₀`, which
    /// cancels where the radius `r₀` is small against the threshold `r*₀`.
    radius_ratio: WideFloat<T>,
}

impl<'a, T: FloatLike, X: DamperNumber<T>> SliverPosition<'a, T, X> {
    /// The position of `radius` around `radius_star`, or `None` on or beyond the sliver edge, and
    /// for a scalar radius, threshold or scale that is not finite.
    ///
    /// The scalar radius lies strictly inside the sliver when its [`edge_distance`]
    /// `W₀ - |r₀ - r*₀|` is positive, whose sign is exact for the exact width `W₀ = s k` of the
    /// setting `s` and the scale `k` of the scalar radii, so an interior radius never rounds onto
    /// the edge, nor an edge radius into the sliver, and the gap
    /// `1 - u₀² = (1 - |u₀|)(2 - (1 - |u₀|))` takes `1 - |u₀| = (W₀ - |r₀ - r*₀|)/W₀`, which keeps
    /// its precision at the edge.
    ///
    /// The Taylor series `u = (r - r*)/W` divides by long division, see [`WideSeries`], which
    /// never forms the powers of the derivatives of the divisor that its reciprocal series
    /// carries, and whose derivatives take the exact ratio `n₀/d₀` of the constant coefficients
    /// rather than its rounding. A dynamic width `W = s r*` first takes the ratio `(r - r*)/r*`,
    /// then divides each of its coefficients by the scalar setting `s`, so that a position
    /// `r = c r*` keeps the exactly vanishing derivatives of `c - 1` whatever the setting and
    /// whatever the binary expansion of `c`. A long division by `s r*` would subtract `u₀ (s r*)'`
    /// from `(r - r*)'` with the rounded `u₀`, which leaves `u' = 2^-53 (r - r*)'/W₀` at `s = 49`,
    /// where `49 u₀` rounds to `1 - 2^-53`.
    ///
    /// The ratio `(r - r*)/r* = r/r* - 1` has the derivatives of `r/r*`, which its division
    /// takes from the exact scaled quotient `w_p = r*₀^{|p|+1} (r/r*)_p` of the input
    /// coefficients, see [`WideSeries::float_quotient`], each component rounded once, and only
    /// its constant `(r₀ - r*₀)/r*₀` from the offset, which keeps the cancellation of `r₀ ≈ r*₀`.
    /// A series `r - r*` would first round the derivatives `r_p - r*_p` of the offset, whose
    /// error no exact quotient recovers: along `r* = 1 + 3·2^600 t` and `r = (1/4 + 2^-53) r*`,
    /// where `r₁ - r*₁ = -9·2^598 + 3·2^547` takes 55 bits, binary64 would leave `u' = 2^542` at
    /// `s = 32`.
    ///
    /// Every cancellation of the input coefficients takes their raw binary64 limbs in
    /// double-double precision, see [`WideFloat::sum_of_float_products`]: the offsets
    /// `r_p - r*_p` of a fixed width, the scalar offset `r₀ - r*₀` of a dynamic one, and the
    /// scaled quotient of its division. A [`WideFloat::new`] of a coefficient scales it into
    /// `[1, 2)` first, which flushes a low limb more than `2^1074` below its leading one: the
    /// radius `r = 2^100 - 2^-1000` around `a = 2^100` would lose its offset `-2^-1000`, and
    /// `r₁ = 1.5·2^100 + 2^-1000` against `a₀ = 2^-1000` the determinant `r₁a₀ - r₀a₁ = 2^-2000`.
    ///
    /// The constant `r₀/r*₀` of the division is the factor `1 + su₀` of the threshold shift
    /// of a dynamic width, see [`DynamicWidth`].
    fn new(
        radius: &'a X,
        radius_star: &X,
        e_cm: &F<T>,
        settings: &UVLocalisationSettings,
    ) -> Option<Self> {
        let shape = TaylorShape::new(radius);
        let sliver_width = F::from_f64(settings.sliver_width);
        let setting = WideFloat::new(sliver_width.clone());
        let (radius_values, star_values) = (radius.coefficients(), radius_star.coefficients());
        let (u, scale, radius_ratio) = if settings.dynamic_width {
            let offset = WideFloat::difference_of_floats(radius.value(), radius_star.value());
            let quotient = WideSeries::float_quotient(&shape, radius_values, star_values);
            let radius_ratio = quotient.value().clone();
            let threshold = WideFloat::new(radius_star.value().clone());
            let ratio = quotient.with_value(&offset / &threshold);
            (ratio / &setting, radius_star.value(), Some(radius_ratio))
        } else {
            let delta = WideSeries::float_difference(&shape, radius_values, star_values);
            (
                delta / &(&WideFloat::new(e_cm.clone()) * &setting),
                e_cm,
                None,
            )
        };
        let u = u.into_coefficients();
        let scale = scale.abs();
        let distance = edge_distance(radius.value(), radius_star.value(), &sliver_width, &scale);
        // A finite positive distance has a finite width and finite scalar radii.
        (distance.is_positive() && distance.is_finite()).then(|| {
            let complement = &distance / &(&WideFloat::new(scale) * &setting);
            let gap = &complement * &(&complement.integer(2) - &complement);
            let ratio = uv_sliver_edge_ratio(radius.value(), settings);
            let dynamic_width = radius_ratio.map(|radius_ratio| DynamicWidth {
                setting: ratio.one() * F::from_f64(settings.sliver_width),
                radius_ratio,
            });
            Self {
                radius,
                shape,
                u,
                gap,
                ratio,
                dynamic_width,
            }
        })
    }

    /// The damper `h_{-1} = φ(u)` of `profile` at this position, see [`Self::pole_dampers`].
    fn damp(&self, profile: SliverProfile) -> X {
        self.pole_dampers(profile, 1).remove(0)
    }

    /// The dampers `[h_{-1}, …, h_{-count}]` of `profile` at this position, with
    /// `h_{-k} = H_k(u) = Σ_{j<k} [ζ^j] g(u, ζ)` for `g = φ(m)` at the moving position
    /// `m(u, ζ) = u(1-ζ)` of a fixed width and `u(1-ζ)/(1 + suζ)` of a dynamic width, see
    /// [`ThresholdDamperProfile::raised_pole_dampers`].
    ///
    /// The values `H_k(u₀)` sum the `ζ`-coefficients of `g` at the scalar position `u₀`. Their
    /// derivatives do not: `∂_u m = (1-ζ)/(1 + suζ)²`, so `H_k' = Σ_{j<k} [ζ^j] (1-ζ) F` with
    /// `F(u, ζ) = φ'(m)/(1 + suζ)²` telescopes to the single coefficient
    /// `H_k'(u) = [ζ^(k-1)] F(u, ζ)`. Near the pole the separate terms `[ζ^j] ∂_u g` are `O(u)`,
    /// whereas `H_k' = O(u^(2k-3))` for a fixed width, so their sum would round away every digit
    /// of a representable derivative that the single coefficient keeps.
    ///
    /// Both are Taylor series at `u₀`, in the offset `δu = u - u₀` and in `ζ`, which compose with
    /// the dual offset `u(t) - u₀` of the position:
    /// `h_{-k}(t) = H_k(u₀) + Σ_{i≥1} [δu^(i-1) ζ^(k-1)] F (u(t) - u₀)^i / i`. Each Taylor
    /// coefficient carries a binary exponent of its own, see [`WideFloat`], so no intermediate
    /// overflows or underflows unless a damper coefficient does: `h_{-k}` keeps every finite
    /// derivative that the derivatives of `u` give it, where its exponential underflows at `u₀`,
    /// where the separate terms of its sum overflow, where the derivatives of `u` or of the moving
    /// position overflow, and where one derivative variable carries coefficients at very different
    /// scales.
    fn pole_dampers(&self, profile: SliverProfile, count: usize) -> Vec<X> {
        let taylor_order = self.shape.degree();
        let monomials = mixed_derivative_shape(&[taylor_order.saturating_sub(1), count - 1]);
        let zeros = vec![self.ratio.zero(); monomials.len()];
        let unit = HyperDual::from_values(monomials, zeros);
        let taylor = TaylorShape::new(&unit);
        let ProfileTaylor { value, slope } = self.taylor_coefficients(profile, &taylor);
        let zero = value.value().zero();
        let offset = WideSeries::new(&self.shape, self.u.clone()).with_value(zero.clone());
        let mut level = zero.clone();
        let mut dampers = Vec::with_capacity(count);
        for terms in 1..=count {
            level += value.coefficient(&[0, terms - 1]);
            let mut damper = WideSeries::constant(&self.shape, zero.clone());
            for order in (1..=taylor_order).rev() {
                let derivative = slope.coefficient(&[order - 1, terms - 1]) / &zero.integer(order);
                damper = damper * &offset + &derivative;
            }
            damper = damper * &offset + &level;
            dampers.push(damper.to_damper(self.radius));
        }
        dampers
    }

    /// The profile `g = φ(m)` and the derivative `F = φ'(m)/(1 + suζ)²` of
    /// [`Self::pole_dampers`] at the moving position `m(u₀ + δu, ζ)`, as Taylor series in `δu`
    /// and `ζ` of the orders of `taylor`.
    ///
    /// The position moves by `δm = m - u`, which is `-uζ` for a fixed width and
    /// `-u(1 + su)ζ/(1 + suζ)` for a dynamic one, whose factor `1 + su = r/r*` is the series
    /// `r₀/r*₀ + sδu` of the scalar [`DynamicWidth::radius_ratio`]. The gap
    /// `1 - m² = (1 - u²) - δm(2u + δm)` keeps the scalar `1 - u₀²` of the edge distance, and
    /// every term of its shift carries the factor of `δm`. From the rounded `u₀`, the
    /// `ζ`-coefficient `-u₀(1 + su₀)` of `u(1-ζ)/(1 + suζ)` cancels where `r₀` is small against
    /// `r*₀`: along `r = 2^-60 + 2^60 t` around `a = 1` at `s = g = 1`, binary64 rounds
    /// `u₀ = 2^-60 - 1` to `-1`, which leaves it zero rather than `2^-60` and the hard edge order
    /// `N = 2` the slope `h_{-2}' = 8/(e - 2)` rather than `12/(e - 2)`.
    fn taylor_coefficients<'s>(
        &self,
        profile: SliverProfile,
        taylor: &'s TaylorShape<'s>,
    ) -> ProfileTaylor<'s, T> {
        let reference = &self.ratio;
        let one = WideSeries::constant(taylor, WideFloat::new(reference.one()));
        let offset = WideSeries::variable(taylor, 0, reference);
        let u = offset.clone() + &self.u[0];
        let zeta = WideSeries::variable(taylor, 1, reference);
        let (shift, lift) = match &self.dynamic_width {
            Some(DynamicWidth {
                setting,
                radius_ratio,
            }) => {
                let setting = WideFloat::new(setting.clone());
                let radius_ratio = offset * &setting + radius_ratio;
                let lift = one.clone() + &(u.clone() * &zeta * &setting);
                (-(u.clone() * &radius_ratio * &zeta) / &lift, Some(lift))
            }
            None => (-(u.clone() * &zeta), None),
        };
        // The shift vanishes at `ζ = 0`, so the gap keeps the scalar one of the edge distance.
        let gap = (one - &(u.clone() * &u)).with_value(self.gap.clone())
            - &(shift.clone() * &(u.clone() * &WideFloat::new(reference.from_usize(2)) + &shift));
        let moved = u + &shift;
        let position = TaylorPosition {
            u: moved,
            gap,
            ratio: self.ratio.clone(),
        };
        let ProfileTaylor { value, slope } = position.profile(profile);
        let slope = match lift {
            Some(lift) => slope / &(lift.clone() * &lift),
            None => slope,
        };
        ProfileTaylor { value, slope }
    }
}

/// A sliver position `u` and its `gap = 1 - u²` as Taylor series in the variables of
/// [`SliverPosition::taylor_coefficients`], with the edge ratio `R` of the sliver.
struct TaylorPosition<'s, T: FloatLike> {
    u: WideSeries<'s, T>,
    gap: WideSeries<'s, T>,
    ratio: F<T>,
}

/// A profile `φ` and its derivative `φ'` as Taylor series at a [`TaylorPosition`].
struct ProfileTaylor<'s, T: FloatLike> {
    value: WideSeries<'s, T>,
    slope: WideSeries<'s, T>,
}

impl<'s, T: FloatLike> TaylorPosition<'s, T> {
    /// The profile `φ` and its derivative `φ'` at this position.
    ///
    /// Where an exponential of the profile vanishes even with its binary exponent taken out, see
    /// [`WideFloat::exp`], every derivative that it multiplies vanishes too rather than `0·∞`.
    fn profile(&self, profile: SliverProfile) -> ProfileTaylor<'s, T> {
        match profile {
            SliverProfile::Smooth => self.smooth_profile(),
            SliverProfile::Hard(order) => self.hard_profile(order),
        }
    }

    /// The smooth bump `φ = exp(-u²R² - u²/(1-u²))`, with `φ' = -2u (R² + 1/(1-u²)²) φ`.
    fn smooth_profile(&self) -> ProfileTaylor<'s, T> {
        let Self { u, gap, ratio } = self;
        let edge = WideFloat::new(ratio.square());
        let scaled = u.clone() * &WideFloat::new(ratio.clone());
        let gaussian = scaled.clone() * &scaled;
        let value = (-(gaussian + &(u.clone() * u / gap))).exp();
        let inverse_gap = WideSeries::constant(u.shape(), edge.one()) / gap;
        let slope = -(u.clone() * &edge.integer(2))
            * &((inverse_gap.clone() * &inverse_gap) + &edge)
            * &value;
        ProfileTaylor { value, slope }
    }

    /// The hard-sliver profile of edge order `N`,
    /// `b̃_N = exp(-u²R²) P(N, (1-u²)R²) / P(N, R²)`, with the regularized lower incomplete gamma
    /// function `P(N, y) = e^(-y) y^N S_N(y)/N! = 1 - Q(N, y)` of [`gamma_series`] and
    /// [`regularized_upper_gamma`], from the Gaussian `u²R²` of this position.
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
    /// Up to `R² = N - 1/2`, [`gamma_series_bound`], the exponentials and factorials cancel from
    /// the equivalent `(1-u²)^N S_N((1-u²)R²) / S_N(R²)`, which stays finite as `R → 0`, where
    /// `b̃_N → (1-u²)^N`, and where `P(N, R²)` underflows at a large `N`. Beyond, `P(N, R²)` exceeds
    /// a third, and so does `P(N, y)` for `y = (1-u²)R² > N - 1/2`, where `exp(-u²R²) e^(-y)` is
    /// the constant `e^(-R²)`, so that
    /// `exp(-u²R²) P(N, y) = exp(-u²R²) - e^(-R²) Σ_{j<N} y^j/j!` takes a polynomial in `y`
    /// rather than the product of the opposing exponentials `exp(-u²R²)` and `e^(-y)`. Their
    /// Taylor coefficients in the threshold shift `ζ` cancel in that product: at `R = 10`,
    /// `u = 1/2` and `N = 64` it leaves `h_{-65} = -1.5·10^17` in binary64 rather than
    /// `6168.341092043147`. Below `y = N - 1/2`, `exp(-u²R²) P(N, y) = e^(-R²) y^N S_N(y)/N!`.
    ///
    /// The derivative follows from `d(e^y P(N, y))/dy = e^y P(N, y) + y^(N-1)/(N-1)!` with
    /// `exp(-u²R²) = e^(-R²) e^y`: `φ' = -2uR² (φ + e^(-R²) y^(N-1)/((N-1)! P(N, R²)))` for
    /// `N ≥ 1`, and `φ' = -2uR² φ` for `N = 0`, which adds a term of the same polynomial to `φ`
    /// and so multiplies no opposing exponentials either. Up to `R² = N - 1/2` it is
    /// `φ' = -2u (R² φ + N (1-u²)^(N-1)/S_N(R²))`, which never divides by `R²`. Both terms are
    /// positive at the scalar position.
    fn hard_profile(&self, order: usize) -> ProfileTaylor<'s, T> {
        let Self { u, gap, ratio } = self;
        let edge = ratio.square();
        let bound = gamma_series_bound(order, &edge);
        let wide_edge = WideFloat::new(edge.clone());
        let y = gap.clone() * &wide_edge;
        let scalar = TaylorShape::scalar();
        let scalar_edge = WideSeries::constant(&scalar, wide_edge.clone());
        let one = WideSeries::constant(u.shape(), wide_edge.one());
        let minus_two_u = -(u.clone() * &wide_edge.integer(2));
        if edge <= bound {
            let normalization = gamma_series(order, &scalar_edge).value().clone();
            let series = gamma_series(order, &y) / &normalization;
            if order == 0 {
                let slope = minus_two_u * &wide_edge * &series;
                return ProfileTaylor {
                    value: series,
                    slope,
                };
            }
            let lower_power = (1..order).fold(one, |power, _| power * gap);
            let value = lower_power.clone() * gap * &series;
            let edge_term = lower_power * &(&wide_edge.integer(order) / &normalization);
            let slope = minus_two_u * &((value.clone() * &wide_edge) + &edge_term);
            return ProfileTaylor { value, slope };
        }
        let normalization = &wide_edge.one() - regularized_upper_gamma(order, &scalar_edge).value();
        // The last term `e^(-R²) y^(N-1)/(N-1)!` and the sum `e^(-R²) Σ_{j<N} y^j/j!` of the
        // terms `e^(-R²) y^j/j!`, whose binary exponents keep them where `e^(-R²)` underflows.
        let mut tail = WideSeries::constant(u.shape(), WideFloat::exp(&-edge.clone()));
        let mut upper = if order == 0 {
            WideSeries::constant(u.shape(), wide_edge.zero())
        } else {
            tail.clone()
        };
        for j in 1..order {
            tail = tail * &y / &wide_edge.integer(j);
            upper += &tail;
        }
        let numerator = if y.value().to_float() <= bound {
            let power = if order == 0 {
                tail.clone()
            } else {
                tail.clone() * &y / &wide_edge.integer(order)
            };
            power * &gamma_series(order, &y)
        } else {
            let scaled = u.clone() * &WideFloat::new(ratio.clone());
            (-(scaled.clone() * &scaled)).exp() - &upper
        };
        let value = numerator / &normalization;
        let bracket = if order == 0 {
            value.clone()
        } else {
            value.clone() + &(tail / &normalization)
        };
        let slope = minus_two_u * &wide_edge * &bracket;
        ProfileTaylor { value, slope }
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
/// A hard sliver takes the profile `b̃_N` of [`SliverProfile::Hard`]. Then `∂_a^j h_{-1}`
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
            |position| position.damp(SliverProfile::Hard(self.hard_edge_order)),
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
    /// Those coefficients are evaluated at the scalar position and composed with the dual offset
    /// of the position through `H_k'(u) = [ζ^(k-1)] φ'(m)/(1 + suζ)²`, see
    /// [`SliverPosition::pole_dampers`], exactly as the simple-pole damper of a hard sliver. Every
    /// Taylor coefficient carries a binary exponent of its own, so no intermediate overflows or
    /// underflows with the scale of the dual derivatives, of the edge ratio or of the
    /// dynamic-width setting, and the derivatives take no difference of the terms of the sum.
    /// `H_k` keeps every finite derivative that the derivatives of `u` give it, even where its
    /// exponential underflows at the scalar position or the separate terms of its sum overflow.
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
        SliverPosition::new(radius, radius_star, e_cm, self.settings).map_or_else(
            || vec![radius.zero(); count],
            |position| {
                position
                    .pole_dampers(self.sliver_profile(), self.max_pole_order)
                    .split_off(1)
            },
        )
    }

    /// The profile `φ` of this side.
    fn sliver_profile(&self) -> SliverProfile {
        if self.settings.smooth_sliver {
            SliverProfile::Smooth
        } else {
            SliverProfile::Hard(self.hard_edge_order)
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

/// The displacement `D(t)` from the center and the center `C(t)` of the counterterm ray through the
/// loop momenta `K(t) = t k + s` on a raised cut, as duals in the LU rescaling `t`. `rescaling` is
/// the index of its variable and its value `t*`. Without that variable, both are constant.
///
/// The external momentum `s` which the defining edges of the parent basis carry, `external_shift`,
/// does not scale with `t`, so the center is `C(t) = s + (t/t*)(C - s)`, with the value `C` of
/// `center` at `t*`. Then `D(t) = K(t) - C(t) = (t/t*)(K(t*) - C)` keeps the direction of the ray
/// and scales its radius by `t/t*`.
///
/// The subtracted counterterm integrates to zero at every `t` for any center inside the threshold,
/// so the integral does not depend on how the center moves, and its motion adds no Jacobian. Any
/// other motion leaves a derivative of `D(t)` which does not vanish at the center itself. The
/// derivative of the counterterm `(r*/r)^(d-1)` then has a dipole term `~ 1/r^d`, which is not
/// absolutely integrable.
///
/// Every `t`-derivative of a ray has to use this center: `α(t)` solves for the threshold on the same
/// ray on which the counterterm is evaluated. Only the coordinates of `subspace` have a center. The
/// others keep their momentum `K(t)` as the displacement.
fn comoving_ray<T: FloatLike>(
    momenta: &LoopMomenta<HyperDual<F<T>>>,
    center: &LoopMomenta<F<T>>,
    external_shift: &LoopMomenta<F<T>>,
    rescaling: Option<(usize, &F<T>)>,
    subspace: &SubspaceData,
) -> [LoopMomenta<HyperDual<F<T>>>; 2] {
    let shape = &momenta[LoopIndex(0)].px;
    let constant = |momentum: &ThreeMomentum<F<T>>| {
        momentum.map_ref(&|component| new_constant(shape, component))
    };
    // `at_t_star + (t/t* - 1) growing`.
    let moving = |at_t_star: &ThreeMomentum<F<T>>, growing: &ThreeMomentum<F<T>>| match rescaling {
        Some((t_variable, t_star)) => {
            let offset = shape.variable(t_variable, t_star.zero());
            constant(at_t_star)
                + growing.map_ref(&|component| offset.clone() * &(component / t_star))
        }
        None => constant(at_t_star),
    };
    let mut displacement = momenta.clone();
    let mut moving_center = center.iter().map(constant).collect::<LoopMomenta<_>>();
    for index in subspace.iter_lmb_indices() {
        let displacement_at_t_star =
            &momenta[index].map_ref(&|component| component.values[0].clone()) - &center[index];
        displacement[index] = moving(&displacement_at_t_star, &displacement_at_t_star);
        moving_center[index] = moving(&center[index], &(&center[index] - &external_shift[index]));
    }
    [displacement, moving_center]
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
            external_shift,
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

        let [shifted_t_dependent_momenta, dualized_overlap_center] = comoving_ray(
            &lmb_transform,
            overlap_center,
            external_shift,
            Some((1, t_star)),
            subspace,
        );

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
            .collect::<LoopMomenta<_>>();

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
    pub overlap_center: &'a LoopMomenta<F<T>>,
    /// The external momentum of the defining edges of the parent basis, see [`comoving_ray`].
    pub external_shift: &'a LoopMomenta<F<T>>,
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
        utils::{ArbPrec, hyperdual_utils::new_from_values},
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
            SliverPosition::new(radius, radius_star, e_cm, profile.settings).map_or_else(
                || radius.zero(),
                |position| position.damp(profile.sliver_profile()),
            )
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
        // Radius and r* move with their scale, so every dual component is scale-free. A power-of-two
        // scale keeps `Δ/W` exactly, whereas a decimal one rounds `r = r* + uW` differently at each
        // scale: the exact offset keeps that change of `Δ/W` by `O(ε)`, which the smooth bump
        // amplifies to `1e-12` near its edge, at `u = -0.95`.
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
                    for scale in [pow2(-500), pow2(500)] {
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

    /// `2^exponent` in binary64, subnormal or normal.
    fn pow2(exponent: i32) -> f64 {
        if exponent >= -1022 {
            f64::from_bits(((exponent + 1023) as u64) << 52)
        } else {
            f64::from_bits(1 << (exponent + 1074))
        }
    }

    /// `x` in the precision `T`, without the decimal rounding of [`F::from_f64`].
    fn exact<T: FloatLike>(x: f64) -> F<T> {
        F(T::from_f64_exact_binary(x))
    }

    /// `x` in 1000-bit precision, exactly, from every precision of at most 1000 bits.
    fn arbitrary<T: FloatLike>(x: &F<T>) -> F<ArbPrec> {
        F(ArbPrec::from(x.0.mpfr_enclosure(1000).0))
    }

    /// Asserts `|actual - expected| ≤ tolerance |expected|` in quad precision, so a vanishing
    /// `expected` requires an exact zero.
    fn assert_relative(actual: F<Q>, expected: F<Q>, tolerance: f64, context: &str) {
        assert!(
            actual.into_ff64().0.is_finite()
                && (actual - expected).abs() <= expected.abs() * q(tolerance),
            "{context}: {actual} is not {expected}"
        );
    }

    /// Asserts that `actual` is the reported `expected` up to one unit `digit` of its last digit.
    fn assert_reported(actual: f64, expected: f64, digit: f64, context: &str) {
        assert!(
            (actual - expected).abs() <= digit,
            "{context}: {actual:e} is not the reported {expected:e}"
        );
    }

    /// Asserts `|actual - expected| ≤ tolerance |expected|` in the precision `T`, so a vanishing
    /// `expected` requires an exact zero.
    fn assert_relative_in<T: FloatLike>(
        actual: &F<T>,
        expected: &F<T>,
        tolerance: f64,
        context: &str,
    ) {
        assert!(
            (actual.clone() - expected).abs() <= expected.abs() * exact::<T>(tolerance),
            "{context}: {actual} is not {expected}"
        );
    }

    /// The dampers `[h_{-1}, …, h_{-p_max}]` of a side at the LU derivative order `n > 0`, in the
    /// precision `T`, at the radius and threshold of the Taylor coefficients `radius` and
    /// `threshold` in `t`, which zeros complete to the order `n`. The simple-pole damper is that of
    /// the runtime.
    fn taylor_dampers<T: FloatLike>(
        settings: &UVLocalisationSettings,
        lu_derivative_order: usize,
        max_pole_order: usize,
        [radius, threshold]: [&[F<T>]; 2],
        e_cm: &F<T>,
    ) -> Vec<HyperDual<F<T>>> {
        let shape = HyperDual::<F<T>>::new(simple_n_deriv_shape(lu_derivative_order));
        let series = |coefficients: &[F<T>]| {
            let mut values = vec![e_cm.zero(); lu_derivative_order + 1];
            values[..coefficients.len()].clone_from_slice(coefficients);
            new_from_values(&shape, &values)
        };
        let (radius, threshold) = (series(radius), series(threshold));
        let profile = ThresholdDamperProfile::new(settings, lu_derivative_order, max_pole_order);
        let dampers = pole_dampers(&profile, &radius, &threshold, e_cm);
        assert_eq!(
            dampers[0].values,
            profile.simple_pole_damper(&radius, &threshold, e_cm).values
        );
        dampers
    }

    /// The [`taylor_dampers`] along the radius `r(t) = r₀ + r₁ t` of `line = [r₀, r₁, a]` around
    /// the fixed threshold `a`.
    fn line_dampers<T: FloatLike>(
        settings: &UVLocalisationSettings,
        lu_derivative_order: usize,
        max_pole_order: usize,
        [radius, slope, threshold]: [f64; 3],
        e_cm: f64,
    ) -> Vec<HyperDual<F<T>>> {
        taylor_dampers(
            settings,
            lu_derivative_order,
            max_pole_order,
            [&[exact(radius), exact(slope)], &[exact(threshold)]],
            &exact(e_cm),
        )
    }

    /// The dampers `[h_{-1}, …, h_{-p_max}]` of a side at the LU derivative order zero, in the
    /// precision `T`, at the scalar `radius` around `threshold`.
    fn scalar_dampers<T: FloatLike>(
        settings: &UVLocalisationSettings,
        max_pole_order: usize,
        radius: f64,
        threshold: f64,
    ) -> Vec<F<T>> {
        let (radius, threshold, e_cm) = (exact(radius), exact(threshold), exact(1.0));
        let profile = ThresholdDamperProfile::new(settings, 0, max_pole_order);
        let dampers = pole_dampers(&profile, &radius, &threshold, &e_cm);
        assert_eq!(
            dampers[0],
            profile.simple_pole_damper(&radius, &threshold, &e_cm)
        );
        dampers
    }

    /// `S_N(y) = Σ_i N! y^i/(N+i)!` in quad precision, summed to far beyond its convergence.
    fn gamma_series_reference(order: usize, y: F<Q>) -> F<Q> {
        let mut term = q(1.0);
        let mut sum = q(1.0);
        for i in 1..=400 {
            term = term * y / q((order + i) as f64);
            sum += term;
        }
        sum
    }

    /// The derivatives of a damper are those of its exponential at the scalar position, which a
    /// binary exponent keeps where the exponential itself underflows. Along `r(t) = 28.5σ + t`
    /// around `a = σ = 2^-360`, a fixed hard sliver of `W = 64σ` at `n = 3` and `p_max = 2` has
    /// the Gaussian position `v = Δ/σ = 27.5 + 2^360 t` and `φ = e^(-v²)`: the `P`-ratio of the
    /// edge order `N = 4` is one to `e^(-3339)`. With `h_{-2} = φ - uφ' = e^(-v²)(1 + 2v²)`, the
    /// coefficients of `t^m` are `2^(360m)/m!` times the `m`-th `v`-derivatives at `v₀ = 27.5`,
    /// whose `e^(-v₀²) = e^(-756.25)` underflows binary64 and double-double precision alike, while
    /// the cubic coefficients are `2^1080 e^(-v₀²)(2v₀ - 4v₀³/3) = -13.16036…` for `h_{-1}` and
    /// `2^1080 e^(-v₀²)(-36v₀ + 64v₀³ - 16v₀⁵)/6 = -19839.19772…` for `h_{-2}`.
    #[test]
    fn dampers_keep_the_derivatives_of_an_underflowing_exponential() {
        let sigma = pow2(-360);
        let reported = UVLocalisationSettings {
            sliver_width: 64.0 * sigma,
            gaussian_width: sigma,
            ..Default::default()
        };
        // A fixed width takes the scale of `e_cm` exactly, unlike the decimal settings of quad
        // precision.
        let scaled = UVLocalisationSettings {
            sliver_width: 64.0,
            gaussian_width: 1.0,
            ..Default::default()
        };
        let line = [28.5 * sigma, 1.0, sigma];
        let binary64 = line_dampers::<f64>(&scaled, 3, 2, line, sigma);
        let quad = line_dampers::<Q>(&scaled, 3, 2, line, sigma);
        let reported_dampers = line_dampers::<f64>(&reported, 3, 2, line, 1.0);
        for (damper, reported_damper) in binary64.iter().zip(&reported_dampers) {
            assert_eq!(damper.values, reported_damper.values);
        }

        let v = q(27.5);
        let ln2 = q(2.0).ln();
        // The `v`-derivatives `g^(m)/m!` of `g = e^(-v²)` and of `e^(-v²)(1 + 2v²)`, over `g`.
        let derivatives = [
            [
                -q(2.0) * v,
                (q(4.0) * power(v, 2) - q(2.0)) / q(2.0),
                (q(12.0) * v - q(8.0) * power(v, 3)) / q(6.0),
            ],
            [
                q(2.0) * v - q(4.0) * power(v, 3),
                (q(8.0) * power(v, 4) - q(16.0) * power(v, 2) + q(2.0)) / q(2.0),
                (q(64.0) * power(v, 3) - q(16.0) * power(v, 5) - q(36.0) * v) / q(6.0),
            ],
        ];
        for (index, derivatives) in derivatives.iter().enumerate() {
            let context = format!("h_-{}", index + 1);
            assert_eq!(binary64[index].values[0], F(0.0), "{context}");
            assert_eq!(quad[index].values[0], q(0.0), "{context}");
            for (order, derivative) in (1..).zip(derivatives) {
                let expected = (q(f64::from(360 * order)) * ln2 - v * v).exp() * *derivative;
                let context = format!("{context}, order {order}");
                // An exponential of `-756.25` keeps the relative precision `756.25 ε` of an
                // argument rounded to binary64.
                let binary64 = exact(binary64[index].values[order as usize].0);
                assert_relative(binary64, expected, 1.0e-13, &context);
                assert_relative(
                    quad[index].values[order as usize],
                    expected,
                    1.0e-26,
                    &context,
                );
            }
        }
        assert_reported(binary64[0].values[3].0, -13.160_36, 1.0e-5, "h_-1");
        assert_reported(binary64[1].values[3].0, -19_839.197_72, 1.0e-5, "h_-2");
    }

    /// Each Taylor coefficient of the dual position takes a binary exponent of its own, so its
    /// derivative `u' = 1/W` stays finite where `u'` or `R u' = 1/σ` overflows binary64. Along
    /// `r(t) = (v₀ + 1)σ + t` around `a = σ`, a fixed hard sliver of `W = 32σ` at `n = 1` and
    /// `p_max = 2` has `v = v₀ + t/σ`, `h_{-1} = e^(-v²)` and `h_{-2} = e^(-v²)(1 + 2v²)`, so
    /// - at `σ = 2^-1025` and `v₀ = 3`, `h_{-1} = [1, -6 · 2^1025] e^(-9)` and
    ///   `h_{-2} = [19, -102 · 2^1025] e^(-9)`, with `h_{-2}' = -4.5258003e306`;
    /// - at the subnormal `σ = 2^-1030` and `v₀ = 4`, where `u' = 2^1025`,
    ///   `h_{-1} = [1, -8 · 2^1030] e^(-16)` and `h_{-2} = [33, -248 · 2^1030] e^(-16)`, with
    ///   `h_{-2}' = -3.2109645e305`.
    #[test]
    fn dampers_keep_derivatives_beyond_the_inverse_gaussian_width() {
        let scaled = UVLocalisationSettings {
            sliver_width: 32.0,
            gaussian_width: 1.0,
            ..Default::default()
        };
        let cases = [
            (
                1025,
                3.0,
                [[1.0, -6.0], [19.0, -102.0]],
                [-4.525_800_3e306, 1.0e299],
            ),
            (
                1030,
                4.0,
                [[1.0, -8.0], [33.0, -248.0]],
                [-3.210_964_5e305, 1.0e298],
            ),
        ];
        for (exponent, position, coefficients, [reported_slope, digit]) in cases {
            let sigma = pow2(-exponent);
            let reported = UVLocalisationSettings {
                sliver_width: 32.0 * sigma,
                gaussian_width: sigma,
                ..Default::default()
            };
            let line = [(position + 1.0) * sigma, 1.0, sigma];
            let binary64 = line_dampers::<f64>(&scaled, 1, 2, line, sigma);
            let quad = line_dampers::<Q>(&scaled, 1, 2, line, sigma);
            let reported_dampers = line_dampers::<f64>(&reported, 1, 2, line, 1.0);
            for (damper, reported_damper) in binary64.iter().zip(&reported_dampers) {
                assert_eq!(damper.values, reported_damper.values, "σ = 2^-{exponent}");
            }

            let ln2 = q(2.0).ln();
            let gaussian = -q(position) * q(position);
            for (index, coefficients) in coefficients.iter().enumerate() {
                for (order, coefficient) in coefficients.iter().enumerate() {
                    let expected = (q(f64::from(exponent) * order as f64) * ln2 + gaussian).exp()
                        * q(*coefficient);
                    let context = format!("σ = 2^-{exponent}, h_-{}, order {order}", index + 1);
                    let binary64 = exact(binary64[index].values[order].0);
                    assert_relative(binary64, expected, 1.0e-14, &context);
                    assert_relative(quad[index].values[order], expected, 1.0e-28, &context);
                }
            }
            let context = format!("σ = 2^-{exponent}, h_-2'");
            assert_reported(binary64[1].values[1].0, reported_slope, digit, &context);
        }
    }

    /// [`DamperNumber::taylor_exp`] weights each term by `|j|/|p| ≤ 1` before its product, so no
    /// intermediate exceeds the terms. Along `r(t) = 1.25 + 10^154 t` around `a = 1`, a fixed hard
    /// sliver of `W = 32` and `σ = 1` at `n = 2` and `p_max = 2` has `v = 0.25 + 10^154 t`, and the
    /// exponent `x = -v² = -(0.0625 + 5·10^153 t + 10^308 t²)` has a quadratic coefficient whose
    /// double overflows binary64, whereas `[t²] e^x = e^(x₀)(x₂ + x₁²/2) = -0.875·10^308 e^(-1/16)
    /// = -8.2198643e307`. With `c = 10^154`, `h_{-1} = [1, -0.5c, -0.875c²] e^(-1/16)` and
    /// `h_{-2} = e^(-v²)(1 + 2v²) = [1.125, 0.4375c, 0.515625c²] e^(-1/16)`.
    #[test]
    fn taylor_exponentials_weight_each_term_before_its_product() {
        let slope = 1.0e154;
        let exponent = [-0.0625, -0.5 * slope, -slope * slope];
        let x = exponent.map(exact::<Q>);
        let expected = [
            x[0].exp(),
            x[0].exp() * x[1],
            x[0].exp() * (x[2] + x[1] * x[1] / q(2.0)),
        ];
        let shape = HyperDual::<F<f64>>::new(simple_n_deriv_shape(2));
        let binary64 = new_from_values(&shape, &exponent.map(F)).taylor_exp();
        let quad = new_from_values(&HyperDual::new(simple_n_deriv_shape(2)), &x).taylor_exp();
        for (order, expected) in expected.into_iter().enumerate() {
            let context = format!("e^x, order {order}");
            assert_relative(exact(binary64.values[order].0), expected, 1.0e-15, &context);
            assert_relative(quad.values[order], expected, 1.0e-30, &context);
        }
        assert_reported(binary64.values[2].0, -8.219_864_3e307, 1.0e300, "e^x");

        let settings = UVLocalisationSettings {
            sliver_width: 32.0,
            gaussian_width: 1.0,
            ..Default::default()
        };
        let line = [1.25, slope, 1.0];
        let binary64 = line_dampers::<f64>(&settings, 2, 2, line, 1.0);
        let quad = line_dampers::<Q>(&settings, 2, 2, line, 1.0);
        let c = exact::<Q>(slope);
        let gaussian = (-q(0.0625)).exp();
        let expected = [
            [q(1.0), -q(0.5) * c, -q(0.875) * c * c],
            [q(1.125), q(0.4375) * c, q(0.515_625) * c * c],
        ];
        for (index, expected) in expected.iter().enumerate() {
            for (order, expected) in expected.iter().enumerate() {
                let expected = gaussian * *expected;
                let context = format!("h_-{}, order {order}", index + 1);
                assert_relative(
                    exact(binary64[index].values[order].0),
                    expected,
                    1.0e-14,
                    &context,
                );
                assert_relative(quad[index].values[order], expected, 1.0e-28, &context);
            }
        }
        assert_reported(binary64[0].values[2].0, -8.219_864_3e307, 1.0e300, "h_-1");
    }

    /// Each Taylor coefficient takes a binary exponent of its own, so the coefficients of one
    /// variable keep their precision however far apart their scales lie. Along
    /// `r(t) = 1.25 + 2^-620 t + 2^1000 t²` around `a = 1`, a fixed hard sliver of `W = 32` and
    /// `σ = 1` at `n = 2` and `p_max = 2` has `v = 0.25 + 2^-620 t + 2^1000 t²`, so with
    /// `E = e^(-1/16)`, `h_{-1} = e^(-v²) = [1, -2^-621, -2^999 - 0.875 · 2^-1240] E` and
    /// `h_{-2} = e^(-v²)(1 + 2v²) = [1.125, 0.4375 · 2^-620, 0.4375 · 2^1000 + 0.515625 · 2^-1240] E`,
    /// with `h_{-1}' = -1.0795165e-187`. The terms in `2^-1240` lie `2^-2240` below the others.
    #[test]
    fn dampers_keep_taylor_coefficients_of_spread_scales() {
        let settings = UVLocalisationSettings {
            sliver_width: 32.0,
            gaussian_width: 1.0,
            ..Default::default()
        };
        let radius = [1.25, pow2(-620), pow2(1000)];
        let binary64 = taylor_dampers::<f64>(
            &settings,
            2,
            2,
            [&radius.map(exact), &[exact(1.0)]],
            &exact(1.0),
        );
        let quad = taylor_dampers::<Q>(
            &settings,
            2,
            2,
            [&radius.map(exact), &[exact(1.0)]],
            &exact(1.0),
        );
        let [slope, curvature] = [radius[1], radius[2]].map(exact::<Q>);
        let gaussian = (-q(0.0625)).exp();
        let expected = [
            [q(1.0), -q(0.5) * slope, -q(0.5) * curvature],
            [q(1.125), q(0.4375) * slope, q(0.4375) * curvature],
        ];
        for (index, expected) in expected.iter().enumerate() {
            for (order, expected) in expected.iter().enumerate() {
                let expected = gaussian * *expected;
                let context = format!("h_-{}, order {order}", index + 1);
                assert_relative(
                    exact(binary64[index].values[order].0),
                    expected,
                    1.0e-14,
                    &context,
                );
                assert_relative(quad[index].values[order], expected, 1.0e-28, &context);
            }
        }
        assert_reported(
            binary64[0].values[1].0,
            -1.079_516_5e-187,
            1.0e-194,
            "h_-1'",
        );
    }

    /// Each Taylor coefficient in the threshold shift `ζ` takes a binary exponent of its own, so
    /// the raised dampers of a dynamic width stay finite where the coefficients of `su(ζ)`
    /// overflow, and keep each coefficient where a common scale would underflow the others. Around
    /// the threshold `a` with the width `W = sa` and the edge ratio `R = s/g`, a hard sliver of
    /// `p_max = 3` whose `P`-ratio is one to `e^(-900)` at its edge orders has the profile
    /// `φ = e^(-R²u²)`. With `c = su = Δ/a`, `u(ζ) = u(1 - ζ)/(1 + cζ) = u(1 - (1+c)ζ + c(1+c)ζ²
    /// + …)`, so `[ζ¹] φ(u(ζ)) = 2R²u²(1+c) φ` and
    /// `[ζ²] φ(u(ζ)) = u²(1+c)((2R⁴u² - R²)(1+c) - 2R²c) φ`. The same closed forms hold along
    /// `r(t) = r + t` at `n = 1`, where `u' = 1/W`.
    /// - At `a = 2^-520`, `s = 2^525` and `g = 2^520`, so `W = 32` and `R = 32`, the radius
    ///   `r = 10` has `u = 0.3125`, `R²u² = 100` and `h_{-3} = 8.6340295e275`.
    /// - At `a = 2^-600`, `s = 2^600` and `g = 2^595`, so `W = 1` and `R = 32`, the radius
    ///   `r = 2^-300` has `u = 2^-300 - 2^-600` and `1 + c = 2^300`, so
    ///   `h_{-3} = 1 - 3R²(1 - 2^-300)² + O(2^-290) = -3071`.
    #[test]
    fn dynamic_raised_pole_dampers_keep_coefficients_beyond_their_threshold_shift() {
        // `[h_{-1}, h_{-2}, h_{-3}]` along `r(t) = radius + t` around `threshold` with the
        // settings `s` and `g`, ordered so that no intermediate overflows.
        let closed_forms = |s: F<Q>, g: F<Q>, radius: F<Q>, threshold: F<Q>| {
            let width = s * threshold;
            let u = new_from_values(
                &HyperDual::new(simple_n_deriv_shape(1)),
                &[(radius - threshold) / width, q(1.0) / width],
            );
            let one = new_constant(&u, &q(1.0));
            let r2 = s / g * (s / g);
            let u2 = u.clone() * &u;
            let gaussian = (-(u2.clone() * r2)).exp();
            let c = u.clone() * s;
            let lift = one.clone() + &c;
            let first = u2.clone() * (q(2.0) * r2) * &lift;
            let bracket = (u2.clone() * (q(2.0) * r2 * r2) - new_constant(&u, &r2)) * &lift
                - c * (q(2.0) * r2);
            let second = gaussian.clone() * &lift * &u2 * bracket;
            let h2 = gaussian.clone() + gaussian.clone() * first;
            [gaussian, h2.clone(), h2 + second]
        };
        let cases = [
            ([525, 520, -520], 10.0, [8.634_029_5e275, 1.0e268]),
            ([600, 595, -600], pow2(-300), [-3071.0, 1.0e-9]),
        ];
        for ([sliver, gaussian, threshold], radius, [reported, digit]) in cases {
            let threshold = pow2(threshold);
            let settings = UVLocalisationSettings {
                sliver_width: pow2(sliver),
                gaussian_width: pow2(gaussian),
                dynamic_width: true,
                ..Default::default()
            };
            let (s, g) = (settings.sliver_width, settings.gaussian_width);
            let exact_settings = closed_forms(exact(s), exact(g), exact(radius), exact(threshold));
            // Quad precision takes the decimal value of each setting, see [`F::from_f64`].
            let decimal_settings = closed_forms(
                F::from_f64(s),
                F::from_f64(g),
                exact(radius),
                exact(threshold),
            );

            let binary64 = scalar_dampers::<f64>(&settings, 3, radius, threshold);
            let quad = scalar_dampers::<Q>(&settings, 3, radius, threshold);
            for index in 0..3 {
                let context = format!("s = 2^{sliver}, h_-{}", index + 1);
                let expected = exact_settings[index].values[0];
                assert_relative(exact(binary64[index].0), expected, 1.0e-13, &context);
                let expected = decimal_settings[index].values[0];
                assert_relative(quad[index], expected, 1.0e-26, &context);
            }
            let context = format!("s = 2^{sliver}, h_-3");
            assert_reported(binary64[2].0, reported, digit, &context);

            let line = [radius, 1.0, threshold];
            let binary64 = line_dampers::<f64>(&settings, 1, 3, line, 1.0);
            let quad = line_dampers::<Q>(&settings, 1, 3, line, 1.0);
            for index in 0..3 {
                for order in 0..2 {
                    let context =
                        format!("s = 2^{sliver}, h_-{} at n = 1, order {order}", index + 1);
                    let expected = exact_settings[index].values[order];
                    assert_relative(
                        exact(binary64[index].values[order].0),
                        expected,
                        1.0e-13,
                        &context,
                    );
                    let expected = decimal_settings[index].values[order];
                    assert_relative(quad[index].values[order], expected, 1.0e-26, &context);
                }
            }
        }
    }

    /// The threshold shift of a dynamic width takes its factor `1 + su = r/a` from the scalar
    /// radii, see [`SliverPosition::taylor_coefficients`]. Along `r(t) = 2^-60 + 2^60 t` around
    /// `a = 1`, a dynamic hard sliver of `s = g = 1` has `u = c - 1 + 2^60 t` and `1 + su₀ = c` at
    /// `c = 2^-60`, where binary64 rounds `u₀` to `-1`. At `n = 1` and `p_max = 2`, the edge order
    /// `N = 2` and `R = 1` give `φ = e^(-1)(e^γ - 1 - γ)/(1 - 2e^(-1))` of the gap
    /// `γ = 1 - u² = c(2 - c)`, with `φ' = -2u(e^(-u²) - e^(-1))/(1 - 2e^(-1))`. The raised damper
    /// `h_{-2} = φ - u(1 + su)φ'` has the slope `h_{-2}' = -(2suφ' + u(1 + su)φ'') u'`, which is
    /// `12/(e - 2) = 16.70653429…` up to `O(2^-59)`. From the rounded `u₀`, `1 + su₀` vanished and
    /// left `h_{-2}' = -2suφ'u' = 8/(e - 2) = 11.13768953…`. Binary64 keeps every coefficient of
    /// the dampers at `n = 1` and `n = 2` up to `p_max = 3` as double-double precision does, whose
    /// `u₀` is exact.
    #[test]
    fn dynamic_threshold_shifts_keep_the_ratio_of_small_radii() {
        let settings = UVLocalisationSettings {
            sliver_width: 1.0,
            gaussian_width: 1.0,
            dynamic_width: true,
            ..Default::default()
        };
        let line = [pow2(-60), pow2(60), 1.0];
        let c = exact::<Q>(pow2(-60));
        let (u, slope) = (c - q(1.0), exact::<Q>(pow2(60)));
        let gap = c * (q(2.0) - c);
        let inverse_e = (-q(1.0)).exp();
        let normalization = q(1.0) - q(2.0) * inverse_e;
        // `e^(-u²) - e^(-1) = e^(-1)(e^γ - 1)` to `O(γ⁴)` and `φ` to `O(γ⁵)`, without their
        // cancellations.
        let excess = inverse_e * gap * (q(1.0) + gap / q(2.0) + gap * gap / q(6.0));
        let simple = inverse_e * gap * gap * (q(0.5) + gap / q(6.0) + gap * gap / q(24.0));
        let simple = simple / normalization;
        let first = -q(2.0) * u * excess / normalization;
        let second = (q(4.0) * u * u * (inverse_e + excess) - q(2.0) * excess) / normalization;
        let expected = [
            [simple, first * slope],
            [
                simple - u * c * first,
                -(q(2.0) * u * first + u * c * second) * slope,
            ],
        ];
        let binary64 = line_dampers::<f64>(&settings, 1, 2, line, 1.0);
        let quad = line_dampers::<Q>(&settings, 1, 2, line, 1.0);
        for (index, expected) in expected.into_iter().enumerate() {
            for (order, expected) in expected.into_iter().enumerate() {
                let context = format!("h_-{} at order {order}", index + 1);
                let actual = exact(binary64[index].values[order].0);
                assert_relative(actual, expected, 1.0e-14, &context);
                assert_relative(quad[index].values[order], expected, 1.0e-27, &context);
            }
        }
        assert_reported(binary64[1].values[1].0, 16.706_534_29, 1.0e-8, "h_-2'");

        for (lu_derivative_order, max_pole_order) in [(1, 3), (2, 2), (2, 3)] {
            let binary64 =
                line_dampers::<f64>(&settings, lu_derivative_order, max_pole_order, line, 1.0);
            let quad = line_dampers::<Q>(&settings, lu_derivative_order, max_pole_order, line, 1.0);
            for (index, (binary64, quad)) in binary64.iter().zip(&quad).enumerate() {
                for (order, (actual, expected)) in
                    binary64.values.iter().zip(&quad.values).enumerate()
                {
                    let context = format!(
                        "n = {lu_derivative_order}, p_max = {max_pole_order}, h_-{} at order {order}",
                        index + 1
                    );
                    assert_relative(exact(actual.0), *expected, 1.0e-14, &context);
                }
            }
        }
    }

    /// A dynamic width divides the Taylor series of `r` by that of `a` by long division, whose
    /// coefficients take binary exponents of their own, rather than multiplying by a reciprocal of
    /// `a` whose derivatives overflow, then replaces its constant `r₀/a₀` by `Δ₀/a₀` of the offset
    /// `Δ₀ = r₀ - a₀`, and only then divides by the setting `s`. Along a threshold
    /// `a(t) = a₀(1 + 2^600 t)` and the proportional radius `r(t) = c a(t)`, a dynamic
    /// hard sliver of `s = 32` or `s = 49` and `g = 1` keeps `u = (c - 1)/s` and `v = Ru = c - 1`,
    /// so at `n = 2` and `p_max = 2` the dampers `h_{-1} = φ = e^(-v²)` and
    /// `h_{-2} = φ + 2v²(1 + su) φ = (1 + 2cv²) φ` have exactly vanishing derivatives:
    /// - at `a₀ = 1` and `c = 2`, `h_{-1} = e^(-1)` and `h_{-2} = 5e^(-1)`. A long division by `sa`
    ///   would leave `u' = 2^547/49` at `s = 49`, where `49 u₀` rounds to `1 - 2^-53` in binary64,
    ///   and `h_{-1}' = -3.39·10^164`;
    /// - at `a₀ = 22` and `c = 7/22`, whose ratio `Δ₀/a₀ = -15/22` rounds in every precision. A
    ///   long division with the rounded ratio in its derivatives would leave
    ///   `u' = -5·2^547/(11s)` in binary64, and `h_{-1}' = -2.87·10^164` at `s = 49`;
    /// - at `a₀ = 1 + 2^-52` and the rounding `r₀` of `3a₀`, `c = r₀/a₀`, whose offset and threshold
    ///   fill the 53 bits of binary64. Binary64 rounds the offset `Δ₀ = 2 + 3·2^-52` to
    ///   `2 + 2^-50`, which `e^(-v²)` amplifies by `2v² = 8` to `10^-15`;
    /// - along `a(t) = 1 + 3·2^600 t` at `c = 1/4 + 2^-53`, whose `r₁ = 3c·2^600` fills the 53 bits
    ///   of binary64, while the derivative `r₁ - a₁ = -9·2^598 + 3·2^547` of the offset takes 55.
    ///   A series `Δ = r - a` would round it by `2^547`, which the exact determinant of its long
    ///   division keeps as `u' = 2^542`, and `h_{-1}' = 3.94·10^164` at `s = 32`.
    #[test]
    fn dynamic_sliver_positions_divide_their_taylor_series() {
        fn check<T: FloatLike>(tolerance: f64) {
            let one = exact::<T>(1.0);
            let line = |value: F<T>, slope: f64| [value.clone(), value * exact::<T>(slope)];
            let (slope, steep) = (pow2(600), 3.0 * pow2(600));
            for sliver_width in [32.0, 49.0] {
                let settings = UVLocalisationSettings {
                    sliver_width,
                    gaussian_width: 1.0,
                    dynamic_width: true,
                    ..Default::default()
                };
                let near_one = exact::<T>(1.0 + pow2(-52));
                for [radius, threshold] in [
                    [line(exact(2.0), slope), line(one.clone(), slope)],
                    [line(exact(7.0), slope), line(exact(22.0), slope)],
                    [
                        line(near_one.clone() * exact(3.0), slope),
                        line(near_one, slope),
                    ],
                    [
                        line(exact(0.25 + pow2(-53)), steep),
                        line(one.clone(), steep),
                    ],
                ] {
                    let dampers = taylor_dampers(&settings, 2, 2, [&radius, &threshold], &one);
                    // The reference at the exact `c = r₀/a₀`, which binary64 rounds to `3` rather
                    // than `3 + 2^-52` at `a₀ = 1 + 2^-52`.
                    let ratio = arbitrary(&radius[0]) / &arbitrary(&threshold[0]);
                    let v = ratio.clone() - &ratio.one();
                    let gaussian = (-(v.clone() * &v)).exp();
                    let raised = ratio.one() + ratio.from_usize(2) * ratio * &v * &v;
                    for (index, expected) in
                        [gaussian.clone(), raised * gaussian].iter().enumerate()
                    {
                        let context = format!(
                            "s = {sliver_width}, r = {:e} + {:e} t, a = {:e} + {:e} t, h_-{}",
                            radius[0],
                            radius[1],
                            threshold[0],
                            threshold[1],
                            index + 1
                        );
                        let values = &dampers[index].values;
                        assert_relative_in(&arbitrary(&values[0]), expected, tolerance, &context);
                        assert_eq!(values[1..], [one.zero(), one.zero()], "{context}");
                    }
                }
            }
        }
        check::<f64>(4.0e-15);
        check::<Q>(1.0e-28);
        check::<ArbPrec>(pow2(-990));
    }

    /// The derivatives of the raised dampers follow from `H_k'(u) = [ζ^(k-1)] φ'(m)/(1 + suζ)²`
    /// rather than from the sum of the derivatives of their terms, which cancel near the pole.
    /// Along `r(t) = 1 + 2^-b + 2^(3b) t` around `a = σ = 1`, a fixed hard sliver of `W = 64` at
    /// `p_max = 3` has the Gaussian position `v = 2^-b + 2^(3b) t`, where `h_{-1} = e^(-v²)`,
    /// `h_{-2} = e^(-v²)(1 + 2v²)` and `h_{-3} = e^(-v²)(1 + v² + 2v⁴)`. Their first coefficients
    /// `h_{-1}' = -2^(2b+1) e^(-v²)`, `h_{-2}' = (2^(2b+1) - 4) e^(-v²)` and
    /// `h_{-3}' = (6 - 4v²) e^(-v²) ≈ 6` hold at `n = 1` and `2`, and the second ones
    /// `[t²] h_{-k} = 2^(6b) e^(-v²) [2v² - 1, 1 - 8v² + 4v⁴, 9v² - 16v⁴ + 4v⁶]` at `n = 2`.
    /// Binary64 and double-double precision keep them at `b = 30`, and 1000-bit precision at
    /// `b = 600`, whose rate `2^(3b)` exceeds the binary64 range.
    #[test]
    fn raised_pole_dampers_keep_their_derivatives_near_the_pole() {
        /// The slope `h_{-3}'` at `n = 1`, after checking every coefficient.
        fn check<T: FloatLike>(b: i32, tolerance: f64) -> f64 {
            let settings = UVLocalisationSettings {
                sliver_width: 64.0,
                gaussian_width: 1.0,
                ..Default::default()
            };
            let one = exact::<T>(1.0);
            let int = |value: usize| one.from_usize(value);
            let v = exact::<T>(pow2(-b));
            let scale = exact::<T>(pow2(b));
            let rate = scale.clone() * &scale * &scale;
            let radius = [one.clone() + &v, rate.clone()];
            let v2 = v.clone() * &v;
            let v4 = v2.clone() * &v2;
            let v6 = v4.clone() * &v2;
            let pole = scale.clone() * &scale;
            let curvature = rate.clone() * &rate;
            let expected = [
                [
                    one.clone(),
                    -(pole.clone() * int(2)),
                    (v2.clone() * int(2) - &one) * &curvature,
                ],
                [
                    one.clone() + &(v2.clone() * int(2)),
                    pole.clone() * int(2) - &int(4),
                    (one.clone() - &(v2.clone() * int(8)) + &(v4.clone() * int(4))) * &curvature,
                ],
                [
                    one.clone() + &v2 + &(v4.clone() * int(2)),
                    int(6) - &(v2.clone() * int(4)),
                    (v2.clone() * int(9) - &(v4.clone() * int(16)) + &(v6 * int(4))) * &curvature,
                ],
            ];
            let gaussian = (-v2).exp();
            let mut slope = 0.0;
            for n in [1, 2] {
                let dampers =
                    taylor_dampers(&settings, n, 3, [&radius, std::slice::from_ref(&one)], &one);
                for (index, expected) in expected.iter().enumerate() {
                    for (order, expected) in expected.iter().enumerate().take(n + 1) {
                        let context = format!("b = {b}, n = {n}, h_-{}, order {order}", index + 1);
                        let expected = gaussian.clone() * expected;
                        let actual = &dampers[index].values[order];
                        assert_relative_in(actual, &expected, tolerance, &context);
                    }
                }
                if n == 1 {
                    slope = dampers[2].values[1].into_ff64().0;
                }
            }
            slope
        }
        assert_reported(check::<f64>(30, 1.0e-14), 6.0, 1.0e-13, "b = 30, h_-3'");
        check::<Q>(30, 1.0e-28);
        assert_reported(
            check::<ArbPrec>(600, pow2(-990)),
            6.0,
            1.0e-13,
            "b = 600, h_-3'",
        );
    }

    /// The Taylor coefficients of every raised damper are those of `H_k'(u) = [ζ^(k-1)] F(u, ζ)`
    /// with `F = φ'(m)/(1 + suζ)²`, which no cancellation between the orders of `ζ` degrades.
    /// Hard and smooth slivers with a fixed and a dynamic width at `n = 2` and `p_max = 3`, with
    /// the edge ratios `R = 1/2` and `5/2` on both branches of the hard profile and the Gaussian
    /// `R = 64`, have in binary64 the central finite differences of their 1000-bit dampers, near
    /// the pole `u = ±2^-30` and away from it. The step `2^-200` keeps the differences exact far
    /// below binary64 precision.
    #[test]
    fn raised_pole_dampers_take_the_finite_differences_of_their_profiles() {
        let one = exact::<ArbPrec>(1.0);
        let two = one.from_usize(2);
        let step = exact::<ArbPrec>(pow2(-200));
        for edge_ratio in [0.5, 2.5, 64.0] {
            for settings in sliver_combinations(edge_ratio, 1.0) {
                let profile = ThresholdDamperProfile::new(&settings, 2, 3);
                let dampers = |radius: F<ArbPrec>| pole_dampers(&profile, &radius, &one, &one);
                // At `a = σ = 1`, fixed and dynamic widths alike are `W = R`.
                for position in [pow2(-30), -pow2(-30), pow2(-8), 0.3125, 0.75] {
                    let radius = 1.0 + edge_ratio * position;
                    let binary64 = line_dampers::<f64>(&settings, 2, 3, [radius, 1.0, 1.0], 1.0);
                    let center = exact::<ArbPrec>(radius);
                    let [minus, value, plus] =
                        [center.clone() - &step, center.clone(), center + &step].map(&dampers);
                    for (index, binary64) in binary64.iter().enumerate() {
                        let slope = (plus[index].clone() - &minus[index]) / (two.clone() * &step);
                        let curvature = (plus[index].clone() - &(value[index].clone() * &two)
                            + &minus[index])
                            / (two.clone() * &step * &step);
                        for (order, expected) in
                            [&value[index], &slope, &curvature].into_iter().enumerate()
                        {
                            let context = format!(
                                "smooth = {}, dynamic = {}, R = {edge_ratio}, u = {position:e}, \
                                 h_-{}, order {order}",
                                settings.smooth_sliver,
                                settings.dynamic_width,
                                index + 1
                            );
                            let actual = binary64.values[order].0;
                            let expected = expected.into_ff64().0;
                            assert!(
                                (actual - expected).abs() <= 1.0e-13 * expected.abs(),
                                "{context}: {actual:e} is not {expected:e}"
                            );
                        }
                    }
                }
            }
        }
    }

    /// Up to `R² = N - 1/2` the hard profile takes the ratio `(1-u²)^N S_N(y)/S_N(R²)` of
    /// [`gamma_series`], whose terms stay `O(√(N ln(1/ε)))` in number, rather than a ratio of
    /// regularized gamma functions that both underflow. At `R = 1`, `u = 1/2`, `n = 0` and
    /// `p_max = 179`, so `N = 178`, `h_{-1} = 0.75^178 S_178(0.75)/S_178(1) = 5.7583145e-23` and
    /// `h_{-2} = φ - uφ' = φ + 2u²N(1-u²)^(N-1) S_(N-1)(0.75)/S_N(1)`, from
    /// `d(y^N S_N(y))/dy = N y^(N-1) S_(N-1)(y)`, and every raised damper is finite.
    #[test]
    fn hard_profiles_of_high_edge_orders_take_the_gamma_series_ratio() {
        fn terms<T: FloatLike>() {
            let one = exact::<T>(1.0);
            let digits = -one.epsilon().into_ff64().0.ln();
            for order in [1, 10, 178, 1000] {
                let terms = gamma_series_terms(order, &gamma_series_bound(order, &one), 0).unwrap();
                let bound = 16.0 + 2.0 * ((order + 1) as f64 * digits).sqrt();
                assert!(
                    terms as f64 <= bound,
                    "{terms} terms of S_{order} exceed {bound}"
                );
            }
        }
        terms::<f64>();
        terms::<Q>();

        let settings = UVLocalisationSettings {
            sliver_width: 1.0,
            gaussian_width: 1.0,
            ..Default::default()
        };
        let order = 178;
        let gap = q(0.75);
        let normalization = gamma_series_reference(order, q(1.0));
        let simple = power(gap, 178) * gamma_series_reference(order, gap) / normalization;
        let raised = simple
            + q(0.5 * order as f64) * power(gap, 177) * gamma_series_reference(order - 1, gap)
                / normalization;
        let binary64 = scalar_dampers::<f64>(&settings, order + 1, 1.5, 1.0);
        let quad = scalar_dampers::<Q>(&settings, order + 1, 1.5, 1.0);
        for (index, expected) in [simple, raised].into_iter().enumerate() {
            let context = format!("h_-{}", index + 1);
            assert_relative(exact(binary64[index].0), expected, 1.0e-13, &context);
            assert_relative(quad[index], expected, 1.0e-26, &context);
        }
        assert_reported(binary64[0].0, 5.758_314_5e-23, 1.0e-30, "h_-1");
        for (index, (binary64, quad)) in binary64.iter().zip(&quad).enumerate() {
            assert!(
                binary64.0.is_finite() && quad.into_ff64().0.is_finite(),
                "h_-{}: {binary64} and {quad}",
                index + 1
            );
        }
    }

    /// [`gamma_series`] sums as many terms as the Taylor coefficient of the highest total degree
    /// `D` of its argument needs: the derivatives `S_N^(D) ∝ S_(N+D)` converge as slowly as the
    /// order `N + D`, so the degree `D` takes its first `D` terms on top of those of the value. At
    /// `σ = a = 1` and `W = 15.921875`, so that `R² = 253.506… > N - 1/2` at the edge order
    /// `N = 254` of `n = 0` and `p_max = 255`, the radius `r = 1 + W/2`, so `u = 1/2`, has the
    /// profile `φ(m) = g^N S_N(R²g)/S_N(R²)` of `g = 1 - m² = 3/4 + ζ/2 - ζ²/4` along
    /// `m = u(1 - ζ)`, so that `h_{-255} = Σ_i N! R^(2i) Σ_(j<255) [ζ^j] g^(N+i)/((N+i)! S_N(R²))
    /// = -26.29340076`, summed here in 1000-bit precision. Its terms `[ζ^j] φ` reach `8·10^13`
    /// with `Σ_j |[ζ^j] φ| = 1.6·10^15`, a condition of `6·10^13` that leaves binary64 with
    /// `-26.70`: each precision keeps `h_{-255}` to the rounding of those terms.
    #[test]
    fn hard_profiles_sum_their_gamma_series_to_the_degree_of_their_argument() {
        let order = 254;
        let y0 = exact::<f64>(0.75 * 15.921_875 * 15.921_875);
        let value_terms = gamma_series_terms(order, &y0, 0).unwrap();
        for degree in [1, 10, 100, 254] {
            let terms = gamma_series_terms(order, &y0, degree).unwrap();
            assert!(
                terms >= degree + value_terms,
                "{terms} terms of S_{order} at the degree {degree}, {value_terms} at zero"
            );
        }

        let one = exact::<ArbPrec>(1.0);
        let edge = exact::<ArbPrec>(15.921_875);
        let y = edge.clone() * &edge;
        let gap = [0.75, 0.5, -0.25].map(exact::<ArbPrec>);
        // `g^(N+i)` up to `ζ^N`, whose coefficients stay below `1.5^(N+i)` in magnitude.
        let times_gap = |power: &[F<ArbPrec>]| -> Vec<F<ArbPrec>> {
            (0..=order)
                .map(|j| {
                    (0..=j.min(2))
                        .fold(one.zero(), |sum, l| sum + &(power[j - l].clone() * &gap[l]))
                })
                .collect()
        };
        let mut power = vec![one.zero(); order + 1];
        power[0] = one.clone();
        for _ in 0..order {
            power = times_gap(&power);
        }
        // The terms `i ≥ 1500` lie below `1.5^(N+i) N! R^(2i)/(N+i)! < 2^-1700`.
        let mut weight = one.clone();
        let mut normalization = one.zero();
        let mut coefficients = vec![one.zero(); order + 1];
        for i in 1..=1500 {
            normalization += &weight;
            for (coefficient, power) in coefficients.iter_mut().zip(&power) {
                *coefficient += &(power.clone() * &weight);
            }
            weight = weight * &y / one.from_usize(order + i);
            power = times_gap(&power);
        }
        let sum = |terms: &mut dyn Iterator<Item = F<ArbPrec>>| {
            terms.fold(one.zero(), |sum, term| sum + &term) / &normalization
        };
        let reference = sum(&mut coefficients.iter().cloned());
        let magnitude = sum(&mut coefficients.iter().map(|c| c.abs()));

        let settings = UVLocalisationSettings {
            sliver_width: 15.921_875,
            gaussian_width: 1.0,
            ..Default::default()
        };
        let radius = 1.0 + 15.921_875 / 2.0;
        let binary64 = scalar_dampers::<f64>(&settings, order + 1, radius, 1.0)[order];
        let quad = scalar_dampers::<Q>(&settings, order + 1, radius, 1.0)[order];
        let arbitrary = scalar_dampers::<ArbPrec>(&settings, order + 1, radius, 1.0)[order].clone();
        // The reference in double-double parts, far below the quad-precision rounding.
        let leading = reference.into_ff64().0;
        let trailing = (reference.clone() - &exact(leading)).into_ff64().0;
        let errors = [
            ((binary64 - exact(leading)).0, binary64.epsilon().0),
            (
                (quad - exact(leading) - exact(trailing)).into_ff64().0,
                quad.epsilon().into_ff64().0,
            ),
        ];
        let magnitude64 = magnitude.into_ff64().0;
        for (precision, (error, epsilon)) in ["binary64", "quad"].into_iter().zip(errors) {
            assert!(
                error.abs() <= 64.0 * epsilon * magnitude64,
                "{precision}: h_-255 is off by {error:e}"
            );
        }
        assert!(
            (arbitrary.clone() - &reference).abs()
                <= one.from_usize(64) * one.epsilon() * &magnitude,
            "h_-255: {arbitrary} is not {reference}"
        );
        assert_reported(quad.into_ff64().0, -26.293_400_76, 1.0e-8, "h_-255");
        assert_reported(arbitrary.into_ff64().0, -26.293_400_76, 1.0e-8, "h_-255");
    }

    /// Beyond `y = (1-u²)R² = N - 1/2` the hard profile takes
    /// `exp(-u²R²) P(N, y) = exp(-u²R²) - e^(-R²) Σ_{j<N} y^j/j!`, not the product of the
    /// opposing exponentials `exp(-u²R²)` and `e^(-y)` of `P(N, y) = 1 - e^(-y) Σ_{j<N} y^j/j!`,
    /// whose Taylor coefficients in the threshold shift `ζ` cancel. At `σ = a = 1`, `W = 10` and
    /// `r = 6`, so `R = 10` and `u = 1/2`, the edge order `N = 64` of `n = 0` and `p_max = 65` has
    /// `y = 75 + 50ζ - 25ζ²` along `m = u(1 - ζ)`, and
    /// `h_{-65} = Σ_{k≤64} [ζ^k] Σ_{j≥N} y^j/j! / Σ_{j≥N} R^(2j)/j! = 6168.341092043147`, summed
    /// here in 1000-bit precision. The terms `[ζ^k] φ` of `h_{-65}` sum with a condition of `55.7`,
    /// while the product of the exponentials gives `h_{-65} = -1.5·10^17` in binary64.
    #[test]
    fn upper_gamma_hard_profiles_multiply_no_opposing_exponentials() {
        let order = 64;
        let one = exact::<ArbPrec>(1.0);
        let y = [75.0, 50.0, -25.0].map(exact::<ArbPrec>);
        let edge = one.from_usize(100);
        // `y^j/j!` up to `ζ^N`, whose terms `j ≥ 1000` lie below `150^j/j! < e^(-900)`.
        let mut power = vec![one.zero(); order + 1];
        power[0] = one.clone();
        let mut edge_power = one.clone();
        let mut coefficients = vec![one.zero(); order + 1];
        let mut normalization = one.zero();
        for j in 0..1000 {
            if j >= order {
                normalization += &edge_power;
                for (coefficient, power) in coefficients.iter_mut().zip(&power) {
                    *coefficient += power;
                }
            }
            let next = one.from_usize(j + 1);
            power = (0..=order)
                .map(|k| {
                    (0..=k.min(2)).fold(one.zero(), |sum, l| sum + &(power[k - l].clone() * &y[l]))
                        / &next
                })
                .collect();
            edge_power = edge_power * &edge / &next;
        }
        let sum = |terms: &mut dyn Iterator<Item = F<ArbPrec>>| {
            terms.fold(one.zero(), |sum, term| sum + &term) / &normalization
        };
        let reference = sum(&mut coefficients.iter().cloned());
        let magnitude = sum(&mut coefficients.iter().map(|c| c.abs()));
        let condition = (magnitude.clone() / &reference).into_ff64().0;
        assert!((condition - 55.7).abs() < 0.05, "condition {condition}");

        let settings = UVLocalisationSettings {
            sliver_width: 10.0,
            gaussian_width: 1.0,
            ..Default::default()
        };
        let binary64 = scalar_dampers::<f64>(&settings, order + 1, 6.0, 1.0)[order];
        let quad = scalar_dampers::<Q>(&settings, order + 1, 6.0, 1.0)[order];
        let arbitrary = scalar_dampers::<ArbPrec>(&settings, order + 1, 6.0, 1.0)[order].clone();
        // The reference in double-double parts, far below the quad-precision rounding.
        let leading = reference.into_ff64().0;
        let trailing = (reference.clone() - &exact(leading)).into_ff64().0;
        let errors = [
            ((binary64 - exact(leading)).0, binary64.epsilon().0),
            (
                (quad - exact(leading) - exact(trailing)).into_ff64().0,
                quad.epsilon().into_ff64().0,
            ),
        ];
        let magnitude64 = magnitude.into_ff64().0;
        for (precision, (error, epsilon)) in ["binary64", "quad"].into_iter().zip(errors) {
            assert!(
                error.abs() <= 8.0 * epsilon * magnitude64,
                "{precision}: h_-65 is off by {error:e}"
            );
        }
        assert!(
            (arbitrary.clone() - &reference).abs()
                <= one.from_usize(64) * one.epsilon() * &magnitude,
            "h_-65: {arbitrary} is not {reference}"
        );
        assert_reported(binary64.0, 6_168.341_092_043_147, 1.0e-10, "h_-65");
        assert_reported(quad.into_ff64().0, 6_168.341_092_043_147, 1.0e-12, "h_-65");
    }

    /// A hard profile keeps the finite derivatives of its powers and regularized gamma functions
    /// where their values underflow, with no `0·∞`.
    /// - At `R = 1`, `n = 1` and `p_max = 100`, so `N = 100`, the position `u = 1 - 2^-20` with
    ///   `u' = 2^900` has the gap `1 - u² = 2^-19(1 - 2^-21)`, whose power `(1-u²)^N` underflows:
    ///   `h_{-1}' = -2uN(1-u²)^(N-1) S_(N-1)(1-u²)/S_N(1) u'`.
    /// - At `R = 16`, `n = 1` and `p_max = 178`, so `N = 178` and `R² > N - 1/2`, the position
    ///   `u = 1 - 2^-9` with `u' = 2^600` has `y = (1-u²)R² = 1 - 2^-10 ≤ N - 1/2`, where
    ///   `P(N, y) = e^(-y) y^N S_N(y)/N!` underflows: `h_{-1}' = -2uR² e^(-R²) N y^(N-1)
    ///   S_(N-1)(y)/(N! P(N, R²)) u'`.
    ///
    /// Both values `h_{-1}` vanish in binary64 and double-double precision. The rates `u'` keep
    /// every raised damper, whose derivatives grow like `2^N u'` and `R^(2N) u'/N!`, finite.
    #[test]
    fn hard_profiles_keep_the_derivatives_of_underflowing_powers() {
        let ln2 = q(2.0).ln();
        let gap = exact::<Q>(pow2(-19) * (1.0 - pow2(-21)));
        let u = exact::<Q>(1.0 - pow2(-20));
        let power_slope = -(q(99.0) * gap.ln() + q(900.0) * ln2).exp()
            * q(200.0)
            * u
            * gamma_series_reference(99, gap)
            / gamma_series_reference(100, q(1.0));

        let order = 178;
        let edge = q(256.0);
        let y = exact::<Q>(1.0 - pow2(-10));
        let u_edge = exact::<Q>(1.0 - pow2(-9));
        let mut log_factorial = q(0.0);
        let mut upper_gamma = q(0.0);
        let mut term = (-edge).exp();
        for j in 1..=order {
            log_factorial += q(j as f64).ln();
            upper_gamma += term;
            term = term * edge / q(j as f64);
        }
        let gamma_slope = -(q(600.0) * ln2 - edge - log_factorial
            + q(order as f64).ln()
            + q((order - 1) as f64) * y.ln())
        .exp()
            * gamma_series_reference(order - 1, y)
            * q(2.0)
            * u_edge
            * edge
            / (q(1.0) - upper_gamma);

        let cases = [
            (1.0, 100, [2.0 - pow2(-20), pow2(900), 1.0], power_slope),
            (16.0, 178, [17.0 - pow2(-5), pow2(604), 1.0], gamma_slope),
        ];
        for (sliver_width, max_pole_order, line, expected) in cases {
            let settings = UVLocalisationSettings {
                sliver_width,
                gaussian_width: 1.0,
                ..Default::default()
            };
            let binary64 = line_dampers::<f64>(&settings, 1, max_pole_order, line, 1.0);
            let quad = line_dampers::<Q>(&settings, 1, max_pole_order, line, 1.0);
            let context = format!("R = {sliver_width}, N = {max_pole_order}");
            assert_eq!(binary64[0].values[0], F(0.0), "{context}");
            assert_eq!(quad[0].values[0], q(0.0), "{context}");
            assert_relative(exact(binary64[0].values[1].0), expected, 1.0e-13, &context);
            assert_relative(quad[0].values[1], expected, 1.0e-26, &context);
            for (index, (binary64, quad)) in binary64.iter().zip(&quad).enumerate() {
                for (binary64, quad) in binary64.values.iter().zip(&quad.values) {
                    assert!(
                        binary64.0.is_finite() && quad.into_ff64().0.is_finite(),
                        "{context}, h_-{}: {binary64} and {quad}",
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

    /// The values and every dual component of `f` at `R² = Y - δ`, `Y` and `Y + δ` around the
    /// switch `Y` of the hard profile of edge order `order`, [`gamma_series_bound`], with
    /// `δ = 1e-8`, at the sliver position `u`: the series branch, then the closed form.
    fn across_the_branch_switch<T: FloatLike>(
        order: usize,
        u: f64,
        f: impl Fn(&SliverPosition<T, HyperDual<F<T>>>) -> HyperDual<F<T>>,
    ) -> [Vec<F<T>>; 3] {
        let e_cm = F::<T>::from_f64(1.0);
        let radius_star = F::<T>::from_f64(1.3);
        let switch = order.max(1) as f64 - 0.5;
        [switch - 1.0e-8, switch, switch + 1.0e-8].map(|edge: f64| {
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
        order: usize,
        u: f64,
        f: impl Fn(&SliverPosition<T, F<T>>) -> F<T>,
    ) -> [F<T>; 3] {
        let e_cm = F::<T>::from_f64(1.0);
        let radius_star = F::<T>::from_f64(1.3);
        let switch = order.max(1) as f64 - 0.5;
        [switch - 1.0e-8, switch, switch + 1.0e-8].map(|edge: f64| {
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

    /// Up to `R² = max(N, 1) - 1/2` the hard-sliver profiles take the series form, and the closed
    /// form from there on. Both forms agree across the switch in the scalar path and in every dual
    /// component through fourth order, in double and quad precision: the second differences over
    /// `δ = 1e-8` are those of a smooth function, `O(δ²)`.
    #[test]
    fn hard_sliver_profiles_are_continuous_across_their_branch_switch() {
        fn check<T: FloatLike>(tolerance: f64) {
            for order in 0..=4 {
                for u in [0.0, 0.3, 0.7, 0.95, 1.0 - 1.0e-6] {
                    type DualProfile<T> =
                        Box<dyn Fn(&SliverPosition<T, HyperDual<F<T>>>) -> HyperDual<F<T>>>;
                    type ScalarProfile<T> = Box<dyn Fn(&SliverPosition<T, F<T>>) -> F<T>>;
                    let profile = SliverProfile::Hard(order);
                    let functions: [(&str, ScalarProfile<T>, DualProfile<T>); 1] = [(
                        "damp",
                        Box::new(move |position| position.damp(profile)),
                        Box::new(move |position| position.damp(profile)),
                    )];
                    for (name, scalar_fn, dual_fn) in functions {
                        let [s_below, s_at, s_above] =
                            across_the_branch_switch_scalar(order, u, scalar_fn);
                        let [below, at, above] = across_the_branch_switch(order, u, dual_fn);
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
                (position.map(|position| position.u[0].to_float().0), damper)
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

    /// The dampers `[h_{-1}, h_{-2}]` of a hard sliver of `R = 1` at the edge order `N = 1` of
    /// `n = 0` and `p_max = 2`, at the distance `complement = 1 - |u|` from the edge, with the
    /// factor `lift = 1 + su` of the setting `s` of a dynamic width, and `lift = 1` for a fixed
    /// one, in quad precision.
    ///
    /// The simple-pole damper `φ = e^(-u²)(1 - e^(-(1-u²)))/(1 - e^(-1))` vanishes at the edge, and
    /// `φ' = -2u(φ + 1/(e - 1))`, so the raised damper `h_{-2} = φ - u(1 + su)φ'` does not.
    fn edge_order_one_dampers(complement: F<Q>, lift: F<Q>) -> [F<Q>; 2] {
        let u = q(1.0) - complement;
        let gap = complement * (q(2.0) - complement);
        // `1 - e^(-gap)` to `O(gap⁴)`, without its cancellation.
        let lower = gap * (q(1.0) - gap / q(2.0) + gap * gap / q(6.0));
        let normalization = q(1.0) - (-q(1.0)).exp();
        let simple = (-(u * u)).exp() * lower / normalization;
        let edge_term = (-q(1.0)).exp() / normalization;
        [
            simple,
            simple + q(2.0) * u * u * lift * (simple + edge_term),
        ]
    }

    /// The [`edge_distance`] of a radius takes the rounding error of its offset, so an interior
    /// radius whose offset rounds onto the sliver edge keeps its dampers, see
    /// [`edge_order_one_dampers`].
    /// - At `W = σ = r = 1` around `a = 2^-60`, the offset `1 - 2^-60` rounds onto the edge in
    ///   binary64, while `u = 1 - 2^-60` keeps `h_{-2} = 2/(e - 1) + O(2^-59) = 1.163953413738653`.
    ///   Around `a = -2^-60` the radius lies beyond the edge, and around `a = 0` on it, where both
    ///   dampers vanish.
    /// - A dynamic width of `s = g = 10^18`, exact in binary64 and in decimal, around `a = 1` has
    ///   `W = 10^18`, and `r = 10^18` the offset `10^18 - 1`, which rounds onto the edge in
    ///   binary64, with `u = 1 - 10^-18` and `1 + su = 10^18`. The radius `r = 10^18 + 128`, the
    ///   next binary64 number, lies beyond the edge.
    /// - The runtime Gaussian of `N = 0` takes the closed sliver, so it keeps `e^(-1)` on the edge
    ///   around `a = 0` and vanishes around `a = -2^-60`, whose offset `1 + 2^-60` rounds onto the
    ///   edge in binary64.
    #[test]
    fn interior_radii_keep_their_dampers_where_their_offset_rounds_onto_the_edge() {
        let fixed = UVLocalisationSettings {
            sliver_width: 1.0,
            gaussian_width: 1.0,
            ..Default::default()
        };
        let dynamic = UVLocalisationSettings {
            sliver_width: 1.0e18,
            gaussian_width: 1.0e18,
            dynamic_width: true,
            ..Default::default()
        };
        let fixed_complement = exact::<Q>(pow2(-60));
        let cases = [
            (
                &fixed,
                [1.0, pow2(-60)],
                edge_order_one_dampers(fixed_complement, q(1.0)),
            ),
            (
                &dynamic,
                [1.0e18, 1.0],
                edge_order_one_dampers(q(1.0) / exact::<Q>(1.0e18), exact(1.0e18)),
            ),
        ];
        for (settings, [radius, threshold], expected) in cases {
            let binary64 = scalar_dampers::<f64>(settings, 2, radius, threshold);
            let quad = scalar_dampers::<Q>(settings, 2, radius, threshold);
            for (index, expected) in expected.into_iter().enumerate() {
                let context = format!(
                    "dynamic = {}, r = {radius:e}, a = {threshold:e}, h_-{}",
                    settings.dynamic_width,
                    index + 1
                );
                assert_relative(exact(binary64[index].0), expected, 1.0e-15, &context);
                assert_relative(quad[index], expected, 1.0e-28, &context);
            }
        }
        let binary64 = scalar_dampers::<f64>(&fixed, 2, 1.0, pow2(-60));
        assert_reported(binary64[1].0, 1.163_953_413_738_653, 1.0e-15, "h_-2");

        for (settings, [radius, threshold]) in [
            (&fixed, [1.0, -pow2(-60)]),
            (&fixed, [1.0, 0.0]),
            (&dynamic, [1.0e18 + 128.0, 1.0]),
        ] {
            let context = format!("r = {radius:e}, a = {threshold:e}");
            let binary64 = scalar_dampers::<f64>(settings, 2, radius, threshold);
            let quad = scalar_dampers::<Q>(settings, 2, radius, threshold);
            assert_eq!(binary64, [F(0.0), F(0.0)], "{context}");
            assert_eq!(quad, [q(0.0), q(0.0)], "{context}");
        }

        // The Gaussian `b̃_0 = e^(-u²)` of `N = 0` takes the closed sliver, which keeps its edge
        // around `a = 0`, while the radius around `a = -2^-60` lies beyond it.
        let gaussian = ThresholdDamperProfile::new(&fixed, 0, 1);
        let u = q(1.0) - fixed_complement;
        for (threshold, expected) in [
            (pow2(-60), (-(u * u)).exp()),
            (0.0, (-q(1.0)).exp()),
            (-pow2(-60), q(0.0)),
        ] {
            let context = format!("N = 0, a = {threshold:e}");
            let binary64 = gaussian.simple_pole_damper(&F(1.0), &F(threshold), &F(1.0));
            let quad = gaussian.simple_pole_damper(&q(1.0), &exact::<Q>(threshold), &q(1.0));
            assert_relative(exact(binary64.0), expected, 1.0e-15, &context);
            assert_relative(quad, expected, 1.0e-28, &context);
        }
    }

    /// A scale, radius or threshold that is not finite has no position in a sliver, so its dampers
    /// vanish as they do beyond the edge: an infinite scale `k` of a fixed width would leave
    /// `1 - |u₀| = ∞/∞`. A [`gamma_series`] of an argument that is not finite, or whose terms
    /// overflow, ends with NaN.
    #[test]
    fn slivers_reject_arguments_that_are_not_finite() {
        fn check<T: FloatLike>() {
            let float = exact::<T>;
            let [infinity, nan] = [f64::INFINITY, f64::NAN].map(float);
            let [radius, threshold, scale] = [1.25, 1.0, 1.0].map(float);
            for (dynamic_width, smooth_sliver) in
                [(false, false), (false, true), (true, false), (true, true)]
            {
                let settings = UVLocalisationSettings {
                    sliver_width: 0.5,
                    gaussian_width: 1.0,
                    dynamic_width,
                    smooth_sliver,
                    ..Default::default()
                };
                // The hard edge order one, for a simple and for a raised pole.
                for (derivative_order, max_pole_order) in [(1, 1), (0, 2)] {
                    let profile =
                        ThresholdDamperProfile::new(&settings, derivative_order, max_pole_order);
                    let dampers = |radius: &F<T>, threshold: &F<T>, scale: &F<T>| {
                        let mut dampers =
                            vec![profile.simple_pole_damper(radius, threshold, scale)];
                        dampers.extend(profile.raised_pole_dampers(radius, threshold, scale));
                        dampers
                    };
                    let is_zero = |dampers: Vec<F<T>>| dampers.iter().all(|h| *h == h.zero());
                    assert!(!is_zero(dampers(&radius, &threshold, &scale)));
                    for value in [&infinity, &-infinity.clone(), &nan] {
                        assert!(is_zero(dampers(value, &threshold, &scale)));
                        assert!(is_zero(dampers(&radius, value, &scale)));
                        // Only a fixed width takes the scale.
                        if !dynamic_width {
                            assert!(is_zero(dampers(&radius, &threshold, value)));
                        }
                    }
                }
            }

            let shape = TaylorShape::scalar();
            for order in [0, 1, 5] {
                for value in [infinity.clone(), -infinity.clone(), nan.clone()] {
                    assert_eq!(gamma_series_terms(order, &value, 0), None);
                    let y = WideSeries::constant(&shape, WideFloat::new(value));
                    assert!(gamma_series(order, &y).value().to_float().is_nan());
                }
            }
        }
        check::<f64>();
        check::<Q>();
        check::<ArbPrec>();
        // The terms `10^(3m)/m!` of `S_0` overflow before they fall.
        assert_eq!(gamma_series_terms(0, &F(1000.0), 0), None);
    }

    /// The [`edge_distance`] takes the exact width `W₀ = s a` of a dynamic sliver as well as the
    /// exact offset `r - a`, so the rounding of neither moves a radius across the sliver edge. At
    /// `s = g = 3`, so `R = 1`, the radius `r = 4a` lies on the edge `|r - a| = 3a = W₀` around
    /// `a = 1 + 2^-52` and around `a = 1 + 3·2^-52`, where `3a` is no binary64 number: the offset
    /// and the width round alike, to `3 + 2^-50` and `3 + 2^-49`, with the errors `-2^-52` and
    /// `2^-52`. A rounded width loses its error, which took the first edge for the interior, with
    /// `h_{-2} = 4.6558`, and the second for the exterior of the closed sliver of the Gaussian of
    /// `N = 0`, which vanished rather than keeping `e^(-1)`.
    /// - On both edges, the dampers `[h_{-1}, h_{-2}]` of `n = 0` and `p_max = 2` vanish, see
    ///   [`edge_order_one_dampers`], and the Gaussian of `N = 0` is `e^(-1)`.
    /// - The radius `r = 4a - 2^-50` lies inside, at `1 - u = 2^-50/(3a)` with `1 + su = r/a`, and
    ///   `r = 4a + 2^-50` beyond the edge.
    #[test]
    fn sliver_edges_take_the_exact_dynamic_width() {
        let settings = UVLocalisationSettings {
            sliver_width: 3.0,
            gaussian_width: 3.0,
            dynamic_width: true,
            ..Default::default()
        };
        let gaussian = ThresholdDamperProfile::new(&settings, 0, 1);
        for threshold in [1.0 + pow2(-52), 1.0 + 3.0 * pow2(-52)] {
            let edge = 4.0 * threshold;
            let inside = edge - pow2(-50);
            let a = exact::<Q>(threshold);
            let complement = exact::<Q>(pow2(-50)) / (q(3.0) * a);
            let u = q(1.0) - complement;
            let cases = [
                (
                    inside,
                    edge_order_one_dampers(complement, exact::<Q>(inside) / a),
                    (-(u * u)).exp(),
                ),
                (edge, [q(0.0); 2], (-q(1.0)).exp()),
                (edge + pow2(-50), [q(0.0); 2], q(0.0)),
            ];
            for (radius, expected, expected_gaussian) in cases {
                let context = format!("r = {radius:e}, a = {threshold:e}");
                let binary64 = scalar_dampers::<f64>(&settings, 2, radius, threshold);
                let quad = scalar_dampers::<Q>(&settings, 2, radius, threshold);
                for (index, expected) in expected.into_iter().enumerate() {
                    let context = format!("{context}, h_-{}", index + 1);
                    assert_relative(exact(binary64[index].0), expected, 1.0e-15, &context);
                    assert_relative(quad[index], expected, 1.0e-28, &context);
                }
                let context = format!("{context}, N = 0");
                let binary64 = gaussian.simple_pole_damper(&F(radius), &F(threshold), &F(1.0));
                let quad = gaussian.simple_pole_damper(&exact::<Q>(radius), &a, &q(1.0));
                assert_relative(exact(binary64.0), expected_gaussian, 1.0e-15, &context);
                assert_relative(quad, expected_gaussian, 1.0e-28, &context);
            }
        }
    }

    /// The [`edge_distance`] of double-double radii takes the exact sums and products of their
    /// binary64 limbs, see [`WideFloat::sum_of_products`], since double-double arithmetic rounds
    /// more than once, in its `mul_add` too. At `s = g = 3`, the radius `r = 4a` lies on the edge
    /// `|r - a| = 3a = W₀` around `a = 1 + 2^-54 + k·2^-106` of `k = 1` and `k = 3`, whose `3a`
    /// takes 107 bits. Double-double precision rounds the width `3a` by `2^-106` and `-2^-106`,
    /// errors that a `mul_add` rounding its product lost: the edge distance `2^-106` took the first
    /// edge for the interior, with `h_{-2} ≠ 0`, and `-2^-106` the second for the exterior of the
    /// closed sliver of the Gaussian of `N = 0`, which vanished rather than keeping `e^(-1)`.
    /// - On both edges, the distance vanishes exactly, and so do the dampers `[h_{-1}, h_{-2}]` of
    ///   `n = 0` and `p_max = 2`, see [`edge_order_one_dampers`], while the Gaussian of `N = 0` is
    ///   `e^(-1)`.
    /// - The radius `r = 4a - 2^-104` lies inside, at the exact distance `2^-104` and
    ///   `1 - u = 2^-104/(3a)` with `1 + su = r/a`, and `r = 4a + 2^-104` beyond the edge, at the
    ///   exact distance `-2^-104`.
    #[test]
    fn sliver_edges_take_the_exact_double_double_width() {
        let settings = UVLocalisationSettings {
            sliver_width: 3.0,
            gaussian_width: 3.0,
            dynamic_width: true,
            ..Default::default()
        };
        let raised = ThresholdDamperProfile::new(&settings, 0, 2);
        let gaussian = ThresholdDamperProfile::new(&settings, 0, 1);
        let step = exact::<Q>(pow2(-104));
        for k in [1.0, 3.0] {
            // Double-double precision adds two binary64 numbers exactly.
            let a = q(1.0) + exact::<Q>(pow2(-54) + k * pow2(-106));
            let edge = a * q(4.0);
            let complement = step / (q(3.0) * a);
            let u = q(1.0) - complement;
            let inside = edge - step;
            let cases = [
                (
                    inside,
                    step,
                    edge_order_one_dampers(complement, inside / a),
                    (-(u * u)).exp(),
                ),
                (edge, q(0.0), [q(0.0); 2], (-q(1.0)).exp()),
                (edge + step, -step, [q(0.0); 2], q(0.0)),
            ];
            for (radius, distance, expected, expected_gaussian) in cases {
                let context = format!("k = {k}, r = {radius}");
                let computed = edge_distance(&radius, &a, &q(3.0), &a).to_float();
                assert_eq!(computed, distance, "{context}");
                let dampers = pole_dampers(&raised, &radius, &a, &q(1.0));
                for (index, (damper, expected)) in dampers.into_iter().zip(expected).enumerate() {
                    let context = format!("{context}, h_-{}", index + 1);
                    assert_relative(damper, expected, 1.0e-28, &context);
                }
                let damper = gaussian.simple_pole_damper(&radius, &a, &q(1.0));
                assert_relative(
                    damper,
                    expected_gaussian,
                    1.0e-28,
                    &format!("{context}, N = 0"),
                );
            }
        }
    }

    /// The [`edge_distance`] of double-double radii splits each into its binary64 limbs before any
    /// scaling, see [`WideFloat::sum_of_float_products`], so a low limb far below its leading one
    /// keeps its sign. A dynamic hard sliver of `s = g = 1` around `a = 2^99` has the edge
    /// `W = 2^99`, inside which the radius `r = 2^100 - 2^-1000` lies at the exact distance
    /// `2^-1000`, with `1 - u = 2^-1099` and `1 + su = r/a`, while `r = 2^100 + 2^-1000` lies as far
    /// beyond.
    /// - Inside, the dampers of `n = 0` and `p_max = 2` are `h_{-1} = O(2^-1099)`, which
    ///   underflows, and `h_{-2} = 4/(e - 1)`, see [`edge_order_one_dampers`], and the Gaussian of
    ///   `N = 0` is `e^(-1)`. Beyond the edge, all of them vanish.
    /// - A [`WideFloat::new`] of either radius scales it by `2^-100`, which flushes its low limb
    ///   to zero and left both radii on the edge, where `h_{-2}` vanished and the Gaussian of the
    ///   closed sliver kept `e^(-1)` beyond it.
    #[test]
    fn sliver_edges_keep_the_separated_limbs_of_double_double_radii() {
        let settings = UVLocalisationSettings {
            sliver_width: 1.0,
            gaussian_width: 1.0,
            dynamic_width: true,
            ..Default::default()
        };
        let raised = ThresholdDamperProfile::new(&settings, 0, 2);
        let gaussian = ThresholdDamperProfile::new(&settings, 0, 1);
        let (a, step) = (exact::<Q>(pow2(99)), exact::<Q>(pow2(-1000)));
        let leading = exact::<Q>(pow2(100));
        let edge_term = q(4.0) / (q(1.0).exp() - q(1.0));
        let cases = [
            (leading - step, -1.0, [q(0.0), edge_term], (-q(1.0)).exp()),
            (leading + step, 1.0, [q(0.0); 2], q(0.0)),
        ];
        for (radius, side, expected, expected_gaussian) in cases {
            let context = format!("r = 2^100 {} 2^-1000", if side < 0.0 { "-" } else { "+" });
            // Double-double precision adds two binary64 numbers exactly, in separate limbs.
            assert_eq!(
                radius.0.double_double_limbs(),
                Some([pow2(100), side * pow2(-1000)]),
                "{context}"
            );
            let distance = edge_distance(&radius, &a, &q(1.0), &a).to_float();
            assert_eq!(distance, exact::<Q>(-side * pow2(-1000)), "{context}");
            let dampers = pole_dampers(&raised, &radius, &a, &q(1.0));
            for (index, (damper, expected)) in dampers.into_iter().zip(expected).enumerate() {
                let context = format!("{context}, h_-{}", index + 1);
                assert_relative(damper, expected, 1.0e-28, &context);
            }
            let damper = gaussian.simple_pole_damper(&radius, &a, &q(1.0));
            assert_relative(
                damper,
                expected_gaussian,
                1.0e-28,
                &format!("{context}, N = 0"),
            );
        }
    }

    /// The fixed-width offset `r - a` of double-double radii takes the raw binary64 limbs of each
    /// coefficient, see [`WideSeries::float_difference`], so a low limb far below its leading one
    /// keeps its sign. A fixed hard sliver of `s = g = 1` and `W = E_cm = 2^-999` around
    /// `a = 2^100` puts the radius `r = 2^100 - 2^-1000` at `u = -1/2`.
    /// - At `n = 0` and `p_max = 2`, the edge order `N = 1` gives
    ///   `φ = (e^(-u²) - e^(-1))/(1 - e^(-1))` and `φ' = -2u e^(-u²)/(1 - e^(-1))`, so
    ///   `h_{-1} = φ = 0.65006799124…` and `h_{-2} = φ - uφ' = 1.26609034030…`.
    /// - Along `r(t) = (2^100 - 2^-1000)(1 + t)` around `a(t) = 2^100 (1 + t)`, the position is
    ///   `u = -(1 + t)/2`. At `n = 1` and `p_max = 2`, the edge order `N = 2` gives
    ///   `φ = (e^(-u²) - e^(-1)(2 - u²))/(1 - 2e^(-1))`, with `h_{-1}' = φ'u'` and
    ///   `h_{-2}' = -uφ''u'` of `h_{-2} = φ - uφ'`.
    /// - Both match the dampers of the radius `r = 1/2` and `r(t) = (1 + t)/2` around `a = 1` and
    ///   `a(t) = 1 + t` at `E_cm = 1`, which round nowhere.
    ///
    /// A [`WideFloat::new`] of each coefficient scales it by `2^-100`, which flushed the low limb
    /// `-2^-1000` and left `u = 0`, where the dampers are `[1, 1]`.
    #[test]
    fn fixed_offsets_keep_the_separated_limbs_of_double_double_radii() {
        let settings = UVLocalisationSettings {
            sliver_width: 1.0,
            gaussian_width: 1.0,
            dynamic_width: false,
            ..Default::default()
        };
        let (leading, step) = (exact::<Q>(pow2(100)), exact::<Q>(pow2(-1000)));
        let radius = leading - step;
        assert_eq!(
            radius.0.double_double_limbs(),
            Some([pow2(100), -pow2(-1000)])
        );
        let e_cm = exact::<Q>(pow2(-999));
        let (u, slope) = (q(-0.5), q(-0.5));
        let (inverse_e, gaussian) = ((-q(1.0)).exp(), (-(u * u)).exp());
        let excess = gaussian - inverse_e;

        let normalization = q(1.0) - inverse_e;
        let (simple, first) = (
            excess / normalization,
            -q(2.0) * u * gaussian / normalization,
        );
        let expected = [simple, simple - u * first];
        let raised = ThresholdDamperProfile::new(&settings, 0, 2);
        let dampers = pole_dampers(&raised, &radius, &leading, &e_cm);
        let reference = pole_dampers(&raised, &q(0.5), &q(1.0), &q(1.0));
        for (index, damper) in dampers.into_iter().enumerate() {
            let context = format!("n = 0, h_-{}", index + 1);
            assert_relative(damper, expected[index], 1.0e-28, &context);
            assert_relative(damper, reference[index], 1.0e-28, &context);
        }
        assert_reported(expected[0].into_ff64().0, 0.650_067_991_24, 1.0e-11, "h_-1");
        assert_reported(expected[1].into_ff64().0, 1.266_090_340_30, 1.0e-11, "h_-2");

        let normalization = q(1.0) - q(2.0) * inverse_e;
        let simple = (excess - inverse_e * (q(1.0) - u * u)) / normalization;
        let first = -q(2.0) * u * excess / normalization;
        let second = (q(4.0) * u * u * gaussian - q(2.0) * excess) / normalization;
        let expected = [
            [simple, first * slope],
            [simple - u * first, -u * second * slope],
        ];
        let dampers = taylor_dampers(&settings, 1, 2, [&[radius; 2], &[leading; 2]], &e_cm);
        let reference = taylor_dampers(&settings, 1, 2, [&[q(0.5); 2], &[q(1.0); 2]], &q(1.0));
        for (index, expected) in expected.into_iter().enumerate() {
            for (order, expected) in expected.into_iter().enumerate() {
                let context = format!("n = 1, h_-{} at order {order}", index + 1);
                let actual = dampers[index].values[order];
                assert_relative(actual, expected, 1.0e-28, &context);
                assert_relative(actual, reference[index].values[order], 1.0e-28, &context);
            }
        }
    }

    /// The division `r/a` of a dynamic width takes its scaled quotient `w₁ = r₁a₀ - r₀a₁` from
    /// the raw binary64 limbs of double-double coefficients, see [`WideSeries::float_quotient`],
    /// so a low limb far below its leading one keeps its sign. Along `a(t) = 2^-1000 + 2^100 t`
    /// and `r(t) = 1.5 a(t) + 2^-1000 t`, whose `r₁ = 1.5·2^100 + 2^-1000` has separated limbs,
    /// a dynamic hard sliver of `s = g = 1` has the position `u = r/a - 1` of `u₀ = 1/2` and
    /// `u' = (r₁a₀ - r₀a₁)/a₀² = 2^-2000/2^-2000 = 1`, with `1 + su₀ = 3/2`.
    /// - At `n = p_max = 1`, the edge order `N = 1` gives `φ' = -2u e^(-u²)/(1 - e^(-1))`, so
    ///   `h_{-1}' = φ'u' = -1.23204469811…`.
    /// - At `n = 1` and `p_max = 2`, the edge order `N = 2` gives
    ///   `φ = (e^(-u²) - e^(-1)(2 - u²))/(1 - 2e^(-1))`, with `h_{-1}' = φ'u'` and
    ///   `h_{-2}' = -(2suφ' + u(1 + su)φ'')u'` of `h_{-2} = φ - u(1 + su)φ'`.
    /// - Both match the dampers along `r(t) = 3/2 + 5t/2` around `a(t) = 1 + t`, which round
    ///   nowhere.
    ///
    /// A [`WideFloat::new`] of `r₁` scales it by `2^-100`, which flushed its low limb `2^-1000`
    /// before the determinant and left `u' = 0` and `h_{-1}' = 0`.
    #[test]
    fn dynamic_long_divisions_keep_the_separated_limbs_of_double_double_radii() {
        let settings = UVLocalisationSettings {
            sliver_width: 1.0,
            gaussian_width: 1.0,
            dynamic_width: true,
            ..Default::default()
        };
        let (step, rate) = (exact::<Q>(pow2(-1000)), exact::<Q>(pow2(100)));
        let threshold = [step, rate];
        let radius = [q(1.5) * step, q(1.5) * rate + step];
        assert_eq!(
            radius[1].0.double_double_limbs(),
            Some([1.5 * pow2(100), pow2(-1000)])
        );
        let (u, slope, lift) = (q(0.5), q(1.0), q(1.5));
        let (inverse_e, gaussian) = ((-q(1.0)).exp(), (-(u * u)).exp());
        let excess = gaussian - inverse_e;

        let normalization = q(1.0) - inverse_e;
        let simple = excess / normalization;
        let first = -q(2.0) * u * gaussian / normalization;
        let edge_order_one = vec![[simple, first * slope]];

        let normalization = q(1.0) - q(2.0) * inverse_e;
        let simple = (excess - inverse_e * (q(1.0) - u * u)) / normalization;
        let first = -q(2.0) * u * excess / normalization;
        let second = (q(4.0) * u * u * gaussian - q(2.0) * excess) / normalization;
        let edge_order_two = vec![
            [simple, first * slope],
            [
                simple - u * lift * first,
                -(q(2.0) * u * first + u * lift * second) * slope,
            ],
        ];

        for (max_pole_order, expected) in [(1, edge_order_one), (2, edge_order_two)] {
            let dampers =
                taylor_dampers(&settings, 1, max_pole_order, [&radius, &threshold], &q(1.0));
            let reference = taylor_dampers(
                &settings,
                1,
                max_pole_order,
                [&[q(1.5), q(2.5)], &[q(1.0), q(1.0)]],
                &q(1.0),
            );
            for (index, expected) in expected.into_iter().enumerate() {
                for (order, expected) in expected.into_iter().enumerate() {
                    let context = format!(
                        "p_max = {max_pole_order}, h_-{} at order {order}",
                        index + 1
                    );
                    let actual = dampers[index].values[order];
                    assert_relative(actual, expected, 1.0e-28, &context);
                    assert_relative(actual, reference[index].values[order], 1.0e-28, &context);
                }
            }
            if max_pole_order == 1 {
                let slope = dampers[0].values[1].into_ff64().0;
                assert_reported(slope, -1.232_044_698_11, 1.0e-11, "h_-1'");
            }
        }
    }

    /// The coefficient of `t²` of `h_{-1}` at `p_max = 1` of a dynamic hard sliver of `s = g = 2`
    /// at `n = 2`, along the `radius` around the `threshold`, in the precision `T`, whose dampers
    /// at `p_max = 1` and `p_max = 2` match within the relative `tolerance` those along the
    /// radius `line` around `a = 1`, the quotient `r/a` up to `O(t³)`.
    fn dynamic_quotient_coefficient<T: FloatLike>(
        [radius, threshold, line]: [[f64; 3]; 3],
        tolerance: f64,
    ) -> F<T> {
        let settings = UVLocalisationSettings {
            sliver_width: 2.0,
            gaussian_width: 2.0,
            dynamic_width: true,
            ..Default::default()
        };
        let [radius, threshold, line] =
            [radius, threshold, line].map(|series| series.map(exact::<T>));
        let one = exact::<T>(1.0);
        let mut coefficient = None;
        for max_pole_order in [1, 2] {
            let dampers = taylor_dampers(&settings, 2, max_pole_order, [&radius, &threshold], &one);
            let reference = taylor_dampers(
                &settings,
                2,
                max_pole_order,
                [&line, std::slice::from_ref(&one)],
                &one,
            );
            for (index, (damper, expected)) in dampers.iter().zip_eq(&reference).enumerate() {
                for (order, (actual, expected)) in
                    damper.values.iter().zip_eq(&expected.values).enumerate()
                {
                    let context = format!(
                        "p_max = {max_pole_order}, h_-{} at order {order}",
                        index + 1
                    );
                    assert_relative_in(actual, expected, tolerance, &context);
                }
            }
            if max_pole_order == 1 {
                coefficient = Some(dampers[0].values[2].clone());
            }
        }
        coefficient.expect("p_max = 1 has a simple-pole damper")
    }

    /// Asserts the [`dynamic_quotient_coefficient`] of `series` in binary64, double-double and
    /// 1000-bit precision, and that each is the reported `expected`.
    fn assert_dynamic_quotient_coefficient(series: [[f64; 3]; 3], expected: f64) {
        let coefficients = [
            dynamic_quotient_coefficient::<f64>(series, 1.0e-15)
                .into_ff64()
                .0,
            dynamic_quotient_coefficient::<Q>(series, 1.0e-28)
                .into_ff64()
                .0,
            dynamic_quotient_coefficient::<ArbPrec>(series, pow2(-990))
                .into_ff64()
                .0,
        ];
        for (coefficient, precision) in coefficients.into_iter().zip(["f64", "f128", "1000 bits"]) {
            let context = format!("{precision}, h_-1 at t²");
            assert_reported(coefficient, expected, 1.0e-11, &context);
        }
    }

    /// The division `r/a` of a dynamic width takes the exact scaled quotient
    /// `w_p = a₀^{|p|+1} (r/a)_p`, see [`WideSeries::float_quotient`], so the determinant
    /// `r_p a₀ - r₀ a_p` never rounds before a product `w_i a_j` of second or higher degree
    /// cancels it. Along `a(t) = 1 + 2^100 t + 2^100 t²` and `r(t) = 2^-100 + 2t + 2^100 t²`, the
    /// quotient is `r/a = 2^-100 + t - t² + O(t³)`, whose `w₂ = (2^100 - 1) - 2^100 = -1`.
    /// - A dynamic hard sliver of `s = g = 2` at `n = 2` has the dampers along the radius
    ///   `r(t) = 2^-100 + t - t²` around `a = 1`, which round nowhere, at `p_max = 1` and
    ///   `p_max = 2`, in binary64, double-double and 1000-bit precision.
    /// - At `p_max = 1`, the coefficient of `t²` of `h_{-1}` is `-0.79791105340…`.
    ///
    /// A determinant `r₂a₀ - r₀a₂ = 2^100 - 1` rounded before the term `w₁a₁ = 2^100` was `2^100` in
    /// binary64, which left `q₂ = 0` and the coefficient `-0.02036109156…` of `h_{-1}`.
    #[test]
    fn dynamic_long_divisions_round_each_remainder_once() {
        let [step, rate] = [pow2(-100), pow2(100)];
        let series = [[step, 2.0, rate], [1.0, rate, rate], [step, 1.0, -1.0]];
        assert_dynamic_quotient_coefficient(series, -0.797_911_053_40);
    }

    /// The division `r/a` of a dynamic width never rounds a lower component of its scaled quotient
    /// `w_p = a₀^{|p|+1} (r/a)_p`, see [`WideSeries::float_quotient`], nor divides it by `a₀`
    /// before the last step. Along `a(t) = 3 + 2^52 t` and
    /// `r(t) = 3·2^-104 + (3 + 2^-50) t + (2^52 + 1) t²`, the quotient is
    /// `r/a = 2^-104 + (1 + 2^-52) t + O(t³)`, whose `w₁ = 9(1 + 2^-52)` takes two binary64
    /// components and `w₂ = 9(2^52 + 1) - 2^52 w₁` vanishes exactly.
    /// - A dynamic hard sliver of `s = g = 2` at `n = 2` has the dampers along the radius
    ///   `r(t) = 2^-104 + (1 + 2^-52) t` around `a = 1`, which round nowhere, at `p_max = 1` and
    ///   `p_max = 2`, in binary64, double-double and 1000-bit precision.
    /// - At `p_max = 1`, the coefficient of `t²` of `h_{-1}` is `-0.02036109156…`.
    ///
    /// A long division that rounds the scaled quotient `u₁ = 3(1 + 2^-52)` of `u = a₀ r/a` loses
    /// the remainder `3·2^-52` of its division by `a₀ = 3` in binary64, which left `q₂ = 1/9` and
    /// the coefficient `0.06603334864…` of `h_{-1}`.
    #[test]
    fn dynamic_divisions_keep_their_scaled_quotients_exact() {
        let series = [
            [3.0 * pow2(-104), 3.0 + pow2(-50), pow2(52) + 1.0],
            [3.0, pow2(52), 0.0],
            [pow2(-104), 1.0 + pow2(-52), 0.0],
        ];
        assert_dynamic_quotient_coefficient(series, -0.020_361_091_56);
    }

    /// The exact quotient `r/a` of a dynamic width does not depend on a common scale, also beyond
    /// every binary64 exponent. In 1000-bit precision, `a(t) = K (3 + t/ε)` and
    /// `r(t) = K (3ε² + (3 + 4ε) t + (1/ε + 1) t²)` with `ε = 2^-999` have the quotient
    /// `r/a = ε² + (1 + ε) t + O(t³)` for every `K`. A rounded scaled quotient `9 + 8ε` of its first
    /// order, whose exact value is `9 + 9ε`, would leave a coefficient of `t²` near `1/9`.
    #[test]
    fn dynamic_divisions_stay_exact_at_any_scale() {
        let settings = UVLocalisationSettings {
            sliver_width: 2.0,
            gaussian_width: 2.0,
            dynamic_width: true,
            ..Default::default()
        };
        let x = exact::<ArbPrec>;
        let epsilon = x(pow2(-999));
        let inverse = x(pow2(999));
        let threshold = [x(3.0), inverse.clone(), x(0.0)];
        let radius = [
            x(3.0) * &epsilon * &epsilon,
            x(3.0) + x(4.0) * &epsilon,
            inverse + x(1.0),
        ];
        let line = [epsilon.clone() * &epsilon, x(1.0) + &epsilon, x(0.0)];
        // 2^(±(2^20 + 1))
        let far = |step: f64| (0..20).fold(x(step), |power, _| power.clone() * &power) * x(step);
        for scale in [x(1.0), far(2.0), far(0.5)] {
            let [radius, threshold] =
                [&radius, &threshold].map(|series| series.clone().map(|c| c * &scale));
            let like = HyperDual::<F<ArbPrec>>::new(simple_n_deriv_shape(2));
            let shape = TaylorShape::new(&like);
            let quotient = WideSeries::float_quotient(&shape, &radius, &threshold);
            for (actual, expected) in quotient.into_coefficients().iter().zip_eq(&line) {
                assert_eq!(actual.to_float(), *expected);
            }
            for max_pole_order in [1, 2] {
                let dampers =
                    taylor_dampers(&settings, 2, max_pole_order, [&radius, &threshold], &x(1.0));
                let reference =
                    taylor_dampers(&settings, 2, max_pole_order, [&line, &[x(1.0)]], &x(1.0));
                for (damper, expected) in dampers.iter().zip_eq(&reference) {
                    for (actual, expected) in damper.values.iter().zip_eq(&expected.values) {
                        assert_relative_in(actual, expected, pow2(-980), "scaled quotient");
                    }
                }
            }
        }
    }

    /// The [`edge_distance`] takes the offset `r - a` and the width as [`WideFloat`]s, which never
    /// overflow, so a radius whose offset leaves the binary64 range lies beyond the sliver. A
    /// dynamic hard sliver of `s = g = 1` has the edge `W = 2^1023` around `a = ±2^1023`, beyond
    /// which lie the mirrored radii `r = ∓2^1023` at the offset `∓2^1024`, and so does a fixed width
    /// `W = E_cm = f64::MAX` at `r = ∓f64::MAX` around `a = ±f64::MAX`. The dampers
    /// `[h_{-1}, h_{-2}]` of `n = 0` and `p_max = 2` and the Gaussian of `N = 0` vanish there, in
    /// binary64, double-double and 1000-bit precision. An offset rounded in binary64 or
    /// double-double precision overflows, and its infinity vanished beside the width of a larger
    /// binary exponent, which left the radius `r = -2^1023` inside, with `h_{-1} = -0.553`. At the
    /// pole `r = a = 2^1023`, the dampers `[h_{-1}, h_{-2}]` are one.
    #[test]
    fn offsets_beyond_the_binary64_range_lie_beyond_the_sliver() {
        fn check<T: FloatLike>(tolerance: f64) {
            let dynamic = UVLocalisationSettings {
                sliver_width: 1.0,
                gaussian_width: 1.0,
                dynamic_width: true,
                ..Default::default()
            };
            let fixed = UVLocalisationSettings {
                dynamic_width: false,
                ..dynamic.clone()
            };
            let cases = [
                (&dynamic, [-pow2(1023), pow2(1023)], 1.0),
                (&dynamic, [pow2(1023), -pow2(1023)], 1.0),
                (&fixed, [-f64::MAX, f64::MAX], f64::MAX),
                (&fixed, [f64::MAX, -f64::MAX], f64::MAX),
            ];
            let zero = exact::<T>(0.0);
            for (settings, [radius, threshold], e_cm) in cases {
                let context = format!(
                    "dynamic = {}, r = {radius:e}, a = {threshold:e}",
                    settings.dynamic_width
                );
                let [radius, threshold, e_cm] = [radius, threshold, e_cm].map(exact::<T>);
                let raised = ThresholdDamperProfile::new(settings, 0, 2);
                let dampers = pole_dampers(&raised, &radius, &threshold, &e_cm);
                assert_eq!(dampers, [zero.clone(), zero.clone()], "{context}");
                let gaussian = ThresholdDamperProfile::new(settings, 0, 1);
                let gaussian = gaussian.simple_pole_damper(&radius, &threshold, &e_cm);
                assert_eq!(gaussian, zero, "{context}, N = 0");
            }

            let (pole, one) = (exact::<T>(pow2(1023)), exact::<T>(1.0));
            let raised = ThresholdDamperProfile::new(&dynamic, 0, 2);
            for (index, damper) in pole_dampers(&raised, &pole, &pole, &one).iter().enumerate() {
                let context = format!("pole, h_-{}", index + 1);
                assert_relative_in(damper, &one, tolerance, &context);
            }
        }
        check::<f64>(1.0e-15);
        check::<Q>(1.0e-28);
        check::<ArbPrec>(pow2(-990));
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
            let damper = |u: f64, order: usize| {
                let shape = HyperDual::new(simple_n_deriv_shape(1));
                let radius = new_from_values(&shape, &[radius_star + q(u), q(1.0)]);
                let fixed_star = new_constant(&radius, &radius_star);
                SliverPosition::new(&radius, &fixed_star, &e_cm, &settings)
                    .expect("every sampled position lies inside the sliver")
                    .damp(SliverProfile::Hard(order))
                    .values[0]
            };
            for order in 0..=4 {
                let center = damper(0.0, order);
                assert!((center - q(1.0)).abs().into_ff64().0 < 1.0e-30, "{center}");
                if order >= 1 {
                    let [near, nearer] = [2.0e-8, 1.0e-8].map(|gap| damper(1.0 - gap, order));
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
