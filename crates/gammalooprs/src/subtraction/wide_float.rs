//! Taylor arithmetic whose coefficients each carry a binary exponent of their own, for the
//! threshold dampers of [`ThresholdDamperProfile`](super::ThresholdDamperProfile) and the
//! multichannel weights of [`OverlapGroup`](super::overlap_subspace::OverlapGroup).
//!
//! A damper keeps every representable Taylor coefficient while its intermediates leave the
//! exponent range of the precision at hand: an exponential that underflows at the scalar sliver
//! position while the derivatives of the position multiply it back up, a position derivative
//! beyond the inverse sliver width, coefficients of one variable at very different scales, or a
//! threshold shift whose coefficients grow like powers of a dynamic-width setting. Exact powers of
//! two never change a relative rounding error, so an integer exponent per coefficient removes
//! every overflow and underflow from these intermediates without changing their precision, and no
//! single scale per variable has to fit every coefficient at once.

use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

use itertools::Itertools;
use spenso::algebra::algebraic_traits::IsZero;
use symbolica::domains::float::{Numeric, Real};

use super::DamperNumber;
use crate::utils::{F, FloatLike};

/// The largest binary exponent `|k|` that [`WideFloat::exp`] takes out of an exponential.
///
/// Every `k ln2_head` is then exact with the [`LN2_HEAD_BITS`] of `ln 2`. Below `2^-(2^20)` the
/// rest `e^(x - k ln 2)` stays in the mantissa, where a wide exponent range keeps it and binary64
/// or double-double precision flush it to zero: no derivative multiplies such an exponential back
/// into their range.
const MAX_EXPONENTIAL_POW2: i32 = 1 << 20;

/// The significant bits of the head of `ln 2` in [`WideFloat::exp`]: with the 21 bits of every
/// `|k| ≤` [`MAX_EXPONENTIAL_POW2`], its products `k ln2_head` fill at most the 53 bits of a
/// binary64 significand, and so are exact in every precision.
const LN2_HEAD_BITS: i64 = 32;

/// The largest binary gap between two summands below which [`WideFloat`] always adds their
/// mantissas: beyond it, it first checks whether the smaller one is negligible at the precision
/// at hand, which saves its rescaling in arbitrary precision.
const ALIGNED_BINARY_GAP: i64 = 64;

/// The exact binary exponent `e` of a finite non-zero `f64`, such that `|x| 2^-e` lies in `[1, 2)`.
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

/// The [`binary_exponent_f64`] of `value` where binary64 represents it as a finite non-zero number.
///
/// A double-double value has the exponent of its leading part, which lies within a factor of two
/// of the value itself.
pub(super) fn binary_exponent<T: FloatLike>(value: &F<T>) -> Option<i32> {
    binary_exponent_f64(value.into_ff64().0)
}

/// Whether `value` is neither infinite nor NaN, in its own exponent range.
fn is_finite<T: FloatLike>(value: &F<T>) -> bool {
    !value.0.is_nan() && !value.0.is_infinite()
}

/// The exact power of two `2^step` for `-1022 ≤ step ≤ 1023`, normal in binary64.
fn pow2_factor<T: FloatLike>(step: i64) -> F<T> {
    debug_assert!((-1022..=1023).contains(&step));
    let bits = ((step + 1023) as u64) << 52;
    F(T::from_f64_exact_binary(f64::from_bits(bits)))
}

/// Multiplies `value` by `2^shift` in exact binary steps, each a normal binary64 power of two,
/// until the value vanishes or overflows. A value in `[1, 2)` leaves the normal range of binary64
/// only in its last step, so it rounds at most once.
pub(super) fn scale_pow2_in_place<T: FloatLike>(value: &mut F<T>, mut shift: i64) {
    while shift != 0 && !value.is_zero() && is_finite(value) {
        let step = shift.clamp(-1022, 1023);
        *value *= pow2_factor::<T>(step);
        shift -= step;
    }
}

/// The binary64 limbs `[hi, lo]` of a double-double value, whose exact sum it is, each with a
/// binary exponent of its own.
type Binary64Limbs = [WideFloat<f64>; 2];

/// A factor of an exact sum of products, see [`WideFloat::sum_of_products`]: a raw float, whose
/// double-double limbs split before any scaling, see [`WideFloat::float_limbs`], or a
/// [`WideFloat`].
enum Factor<'a, T: FloatLike> {
    Float(&'a F<T>),
    Wide(&'a WideFloat<T>),
}

// A derived `Clone` and `Copy` would require `T: Copy`, which the references never need.
impl<T: FloatLike> Clone for Factor<'_, T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T: FloatLike> Copy for Factor<'_, T> {}

impl<T: FloatLike> Factor<'_, T> {
    /// The binary64 limbs whose exact sum is this double-double factor, or `None` in a precision
    /// whose sums, products and `mul_add` round once to nearest.
    fn binary64_limbs(self) -> Option<Binary64Limbs> {
        match self {
            Self::Float(value) => WideFloat::float_limbs(value),
            Self::Wide(value) => value.binary64_limbs(),
        }
    }

    /// This factor as a [`WideFloat`], exactly outside double-double precision.
    fn wide(self) -> WideFloat<T> {
        match self {
            Self::Float(value) => WideFloat::new(value.clone()),
            Self::Wide(value) => value.clone(),
        }
    }

    /// Zero, in the precision of this factor.
    fn zero(self) -> WideFloat<T> {
        match self {
            Self::Float(value) => WideFloat::new(value.zero()),
            Self::Wide(value) => value.zero(),
        }
    }
}

/// A real number `mantissa · 2^exponent` with an integer binary exponent beyond the range of the
/// precision of its mantissa.
///
/// A finite non-zero mantissa has a magnitude in `[1, 2)`, so products and quotients round like
/// those of the mantissas and never overflow or underflow, and a sum rounds like the sum of the
/// mantissas aligned to the larger one. Zero and non-finite values take the exponent zero, and a
/// non-finite value propagates through every sum as in the precision of its mantissa, rather than
/// vanishing beside a summand of a larger exponent.
#[derive(Clone, Debug)]
pub(super) struct WideFloat<T: FloatLike> {
    mantissa: F<T>,
    exponent: i64,
}

impl<T: FloatLike> WideFloat<T> {
    /// `value` itself, exactly.
    pub(super) fn new(value: F<T>) -> Self {
        Self::normalized(value, 0)
    }

    /// `mantissa · 2^exponent`, with its mantissa normalized into `[1, 2)` by an exact power of
    /// two.
    fn normalized(mut mantissa: F<T>, mut exponent: i64) -> Self {
        if binary_exponent(&mantissa).is_none() && !mantissa.is_zero() && is_finite(&mantissa) {
            // A finite value beyond the binary64 range of a wide exponent range first takes an
            // estimate of its exponent, after which binary64 represents it.
            let ln2 = mantissa.from_usize(2).ln();
            let estimate = (mantissa.abs().ln() / ln2).floor().into_ff64().0 as i64;
            scale_pow2_in_place(&mut mantissa, -estimate);
            exponent += estimate;
        }
        let Some(pow2) = binary_exponent(&mantissa) else {
            return Self {
                mantissa,
                exponent: 0,
            };
        };
        scale_pow2_in_place(&mut mantissa, -i64::from(pow2));
        Self {
            mantissa,
            exponent: exponent + i64::from(pow2),
        }
    }

    /// Zero, in the precision of `self`.
    pub(super) fn zero(&self) -> Self {
        Self::new(self.mantissa.zero())
    }

    /// One, in the precision of `self`.
    pub(super) fn one(&self) -> Self {
        Self::new(self.mantissa.one())
    }

    /// The integer `n`, in the precision of `self`.
    pub(super) fn integer(&self, n: usize) -> Self {
        Self::new(self.mantissa.from_usize(n))
    }

    /// Whether this is zero.
    pub(super) fn is_zero(&self) -> bool {
        self.mantissa.is_zero()
    }

    /// Whether this is positive: neither zero, negative nor NaN.
    pub(super) fn is_positive(&self) -> bool {
        self.mantissa > self.mantissa.zero()
    }

    /// Whether this is negative: neither zero, positive nor NaN.
    pub(super) fn is_negative(&self) -> bool {
        self.mantissa < self.mantissa.zero()
    }

    /// The binary64 limbs whose exact sum is this double-double value, each a [`WideFloat`] of its
    /// own, or `None` in a precision whose sums, products and `mul_add` round once to nearest, see
    /// [`FloatLike::double_double_limbs`].
    fn binary64_limbs(&self) -> Option<Binary64Limbs> {
        let limbs = self.mantissa.0.double_double_limbs()?;
        Some(limbs.map(|limb| WideFloat::normalized(F(limb), self.exponent)))
    }

    /// The binary64 limbs whose exact sum is the double-double `value`, see
    /// [`Self::binary64_limbs`], split before any scaling, so that each takes a binary exponent of
    /// its own and neither underflows.
    ///
    /// A double-double mantissa in `[1, 2)` keeps no low limb below `2^-1074`, so [`Self::new`]
    /// rounds the low limb of a value whose limbs lie further apart by less than `2^-1074` of the
    /// value: far below double-double precision, but not exact. At `2^100 - 2^-1000`, it scales
    /// the low limb `-2^-1000` by `2^-100`, which flushes it to zero.
    ///
    /// Every cancellation of raw inputs therefore takes their limbs from here: through
    /// [`Self::sum_of_float_products`] the edge distance of a sliver position, the offsets
    /// `r_p - r*_p` of a fixed width and the scalar offset `r₀ - r*₀` of a dynamic one, see
    /// [`Self::difference_of_floats`] and [`WideSeries::float_difference`], and as exact
    /// [`Expansion`]s the scaled quotient of the division `r/r*` of a dynamic width, see
    /// [`WideSeries::float_quotient`]. Elsewhere, [`Self::new`] rounds a raw input only below
    /// double-double precision of the value itself, before the products and quotients that round
    /// there anyway.
    fn float_limbs(value: &F<T>) -> Option<Binary64Limbs> {
        let limbs = value.0.double_double_limbs()?;
        Some(limbs.map(|limb| WideFloat::new(F(limb))))
    }

    /// The binary64 `limb` in the precision of the mantissas, exactly.
    fn from_binary64(limb: &WideFloat<f64>) -> Self {
        Self::normalized(F(T::from_f64_exact_binary(limb.mantissa.0)), limb.exponent)
    }

    /// The error-free sum `self + rhs = s + e` of the rounded sum `s` and its rounding error `e`
    /// (TwoSum).
    ///
    /// A [`WideFloat`] sum rounds to nearest like the sum of the aligned mantissas, with no
    /// overflow or underflow, so `e` is exact wherever the mantissas round to nearest, as in
    /// binary64 and in arbitrary precision, whatever the exponents of the summands: even the
    /// finite `±f64::MAX` of binary64 have the exact sum `±2^1025 (1 - 2^-53)`. Double-double
    /// arithmetic rounds its limbs more than once, so there [`Self::sum_of_products`] takes the
    /// sums of binary64 limbs instead.
    fn two_sum(&self, rhs: &Self) -> (Self, Self) {
        let sum = self + rhs;
        let rhs_part = &sum - self;
        let self_part = &sum - &rhs_part;
        let error = &(self - &self_part) + &(rhs - &rhs_part);
        (sum, error)
    }

    /// The error-free sum of [`Self::two_sum`] where `|self| ≥ |rhs|` or `self` is zero
    /// (FastTwoSum).
    fn fast_two_sum(&self, rhs: &Self) -> (Self, Self) {
        let sum = self + rhs;
        let error = rhs - &(&sum - self);
        (sum, error)
    }

    /// The error-free product `self · rhs = p + e` of the rounded product `p` and its rounding
    /// error `e` (TwoProd), from the fused `mul_add` of the mantissas in `[1, 2)`.
    ///
    /// `e` is exact wherever `mul_add` rounds once to nearest, as for binary64 and arbitrary
    /// precision: it is a multiple of the square of the ulp of `[1, 2)`, below half an ulp of `p`,
    /// and never underflows. Double-double precision rounds the product in its `mul_add` too,
    /// which leaves `e = 0`, so there [`Self::sum_of_products`] takes the products of binary64
    /// limbs instead.
    fn two_product(&self, rhs: &Self) -> (Self, Self) {
        let product = self.mantissa.clone() * &rhs.mantissa;
        let error = self.mantissa.mul_add(&rhs.mantissa, &-&product);
        let exponent = self.exponent + rhs.exponent;
        (
            Self::normalized(product, exponent),
            Self::normalized(error, exponent),
        )
    }

    /// The nonoverlapping expansion of the exact sum of `terms`, in order of increasing magnitude,
    /// whose largest component approximates that sum within an ulp of itself: none for no terms.
    ///
    /// The terms grow a nonoverlapping expansion of their exact sum by [`Self::two_sum`]
    /// (Grow-Expansion), which Compress renormalizes, see J. R. Shewchuk, Adaptive precision
    /// floating-point arithmetic and fast robust geometric predicates, Discrete Comput. Geom. 18
    /// (1997) 305, Theorem 23. Its components are exact wherever [`Self::two_sum`] is.
    fn exact_expansion(terms: impl IntoIterator<Item = Self>) -> Vec<Self> {
        let mut expansion: Vec<Self> = Vec::new();
        for term in terms {
            let carry = expansion.iter_mut().fold(term, |carry, component| {
                let (sum, error) = carry.two_sum(component);
                *component = error;
                sum
            });
            expansion.push(carry);
        }
        let Some(mut carry) = expansion.pop() else {
            return expansion;
        };
        let mut compressed = Vec::with_capacity(expansion.len());
        for component in expansion.iter().rev() {
            let (sum, error) = carry.fast_two_sum(component);
            if error.is_zero() {
                carry = sum;
            } else {
                compressed.push(sum);
                carry = error;
            }
        }
        let mut components = Vec::with_capacity(compressed.len() + 1);
        for component in compressed.iter().rev() {
            let (sum, error) = component.fast_two_sum(&carry);
            if !error.is_zero() {
                components.push(error);
            }
            carry = sum;
        }
        components.push(carry);
        components
    }

    /// The sum of `terms` within an ulp of itself, which carries the exact sign of the exact sum:
    /// the largest component of their [`Self::exact_expansion`], which is zero only for a
    /// vanishing sum, unlike a sum rounded term by term, which can round a cancellation of the
    /// leading terms onto zero or past it.
    ///
    /// # Panics
    ///
    /// Panics if `terms` is empty.
    fn exact_sum(terms: impl IntoIterator<Item = Self>) -> Self {
        Self::exact_expansion(terms)
            .pop()
            .expect("an exact sum has at least one term")
    }

    /// The sum `Σ x y` of the products of the factors `(x, y)` of `products` within an ulp of
    /// itself, with the exact sign of the exact sum.
    ///
    /// Wherever the mantissas round once to nearest, it is the [`Self::exact_sum`] of the
    /// [`Self::two_product`]s. Double-double arithmetic rounds its limbs more than once, so
    /// neither its sums nor its products are error-free: there the factors split into their
    /// binary64 limbs, see [`FloatLike::double_double_limbs`], whose products and sums binary64
    /// keeps exactly in an [`Self::exact_expansion`]. Its components, added in order of increasing
    /// magnitude, give the sum within an ulp of double-double precision, with the sign of their
    /// largest one. At `a = 1 + 2^-54 + 2^-106`, the product `3a` takes 107 bits, so
    /// double-double precision rounds it by `2^-106`, which a `mul_add` rounding its product
    /// loses, and `3a - 3a` would not vanish.
    ///
    /// # Panics
    ///
    /// Panics if `products` is empty.
    pub(super) fn sum_of_products(products: &[(&Self, &Self)]) -> Self {
        Self::sum_of_factor_products(
            &products
                .iter()
                .map(|&(x, y)| (Factor::Wide(x), Factor::Wide(y)))
                .collect_vec(),
        )
    }

    /// The [`Self::sum_of_products`] of the floats `products`, exact in its sign for every input
    /// of the precision at hand.
    ///
    /// Double-double factors split into their binary64 limbs before any scaling, see
    /// [`Self::float_limbs`], so a low limb far below its leading one keeps every bit: the sum
    /// `(2^100 - 2^-1000) - 2^100` is `-2^-1000`, where the [`Self::new`] of its first term rounds
    /// it to zero. In every other precision, [`Self::new`] is exact.
    ///
    /// # Panics
    ///
    /// Panics if `products` is empty.
    pub(super) fn sum_of_float_products(products: &[(&F<T>, &F<T>)]) -> Self {
        Self::sum_of_factor_products(
            &products
                .iter()
                .map(|&(x, y)| (Factor::Float(x), Factor::Float(y)))
                .collect_vec(),
        )
    }

    /// The [`Self::sum_of_products`] of the [`Factor`]s `products`, raw floats or [`WideFloat`]s,
    /// whose double-double limbs split before any scaling of a raw float, see
    /// [`Self::sum_of_float_products`].
    ///
    /// # Panics
    ///
    /// Panics if `products` is empty.
    fn sum_of_factor_products(products: &[(Factor<'_, T>, Factor<'_, T>)]) -> Self {
        let (like, _) = products
            .first()
            .expect("a sum of products has at least one term");
        let limbs: Option<Vec<_>> = products
            .iter()
            .map(|(x, y)| Some((x.binary64_limbs()?, y.binary64_limbs()?)))
            .collect();
        match limbs {
            Some(limbs) => like.zero().sum_of_limb_products(&limbs),
            None => Self::exact_sum(
                products
                    .iter()
                    .flat_map(|(x, y)| <[Self; 2]>::from(x.wide().two_product(&y.wide()))),
            ),
        }
    }

    /// The difference `x - y` of the floats `x` and `y` within an ulp of itself, with the exact
    /// sign of the exact difference, see [`Self::sum_of_float_products`].
    pub(super) fn difference_of_floats(x: &F<T>, y: &F<T>) -> Self {
        let one = x.one();
        Self::sum_of_float_products(&[(x, &one), (&-y.clone(), &one)])
    }

    /// The sum of the products of the binary64 limbs `[x, y]` of each pair of factors of `limbs`,
    /// in the precision of `self`, see [`Self::sum_of_products`].
    fn sum_of_limb_products(&self, limbs: &[(Binary64Limbs, Binary64Limbs)]) -> Self {
        let terms = limbs
            .iter()
            .flat_map(|(x, y)| x.iter().cartesian_product(y))
            .flat_map(|(x, y)| <[WideFloat<f64>; 2]>::from(x.two_product(y)))
            .filter(|term| !term.is_zero());
        WideFloat::exact_expansion(terms)
            .iter()
            .fold(self.zero(), |sum, component| {
                &sum + &Self::from_binary64(component)
            })
    }

    /// The value in the precision of the mantissa, which rounds only where it leaves the exponent
    /// range of that precision.
    pub(super) fn to_float(&self) -> F<T> {
        let mut value = self.mantissa.clone();
        scale_pow2_in_place(&mut value, self.exponent);
        value
    }

    /// The square root, whose mantissa takes the parity of the exponent, so no value leaves the
    /// range of its precision.
    pub(super) fn sqrt(&self) -> Self {
        let mut mantissa = self.mantissa.clone();
        let parity = self.exponent.rem_euclid(2);
        scale_pow2_in_place(&mut mantissa, parity);
        Self::normalized(mantissa.sqrt(), (self.exponent - parity) / 2)
    }

    /// `e^x = 2^k e^(x - k ln 2)` with `k = ⌈x/ln 2⌉`, so that `e^(x - k ln 2)` lies in
    /// `(1/2, 1]`, unless `k` falls below `-`[`MAX_EXPONENTIAL_POW2`].
    ///
    /// `ln 2` takes the precision of `x`, split into a head of [`LN2_HEAD_BITS`] significant bits
    /// and its tail. Every `k ln2_head` is exact, and so is its difference to `x` within a factor
    /// of two of it, so the reduction rounds only the small `k ln2_tail`. The mantissa is then
    /// `e^(x - kδ)` for the rounding `δ` of `ln 2` itself, whose `|kδ|` stays below half an ulp of
    /// `x`: the exponential is as precise as an argument rounded to the precision of `x` allows.
    pub(super) fn exp(x: &F<T>) -> Self {
        let ln2 = x.from_usize(2).ln();
        let mut ln2_head = ln2.clone();
        scale_pow2_in_place(&mut ln2_head, LN2_HEAD_BITS);
        ln2_head = ln2_head.floor();
        scale_pow2_in_place(&mut ln2_head, -LN2_HEAD_BITS);
        let ln2_tail = ln2.clone() - &ln2_head;
        let bound = f64::from(MAX_EXPONENTIAL_POW2);
        let pow2 = (-(-x.clone() / &ln2).floor())
            .into_ff64()
            .0
            .clamp(-bound, bound) as i64;
        let k = x.from_i64(pow2);
        let remainder = (x.clone() - k.clone() * ln2_head) - k * ln2_tail;
        Self::normalized(remainder.exp(), pow2)
    }
}

impl<T: FloatLike> Neg for WideFloat<T> {
    type Output = Self;

    fn neg(self) -> Self {
        Self {
            mantissa: -self.mantissa,
            exponent: self.exponent,
        }
    }
}

impl<T: FloatLike> Add for &WideFloat<T> {
    type Output = WideFloat<T>;

    fn add(self, rhs: Self) -> WideFloat<T> {
        if rhs.is_zero() {
            return self.clone();
        }
        if self.is_zero() {
            return rhs.clone();
        }
        if !is_finite(&self.mantissa) || !is_finite(&rhs.mantissa) {
            // A non-finite summand has the exponent zero, and is never negligible.
            return WideFloat {
                mantissa: self.mantissa.clone() + &rhs.mantissa,
                exponent: 0,
            };
        }
        let (large, small) = if self.exponent >= rhs.exponent {
            (self, rhs)
        } else {
            (rhs, self)
        };
        let gap = large.exponent - small.exponent;
        // Below a quarter of an ulp of the larger mantissa, the smaller one cannot change a
        // correctly rounded sum.
        let negligible = gap > ALIGNED_BINARY_GAP
            && binary_exponent(&large.mantissa.epsilon())
                .is_some_and(|epsilon| gap >= 3 - i64::from(epsilon));
        if negligible {
            return large.clone();
        }
        let mut aligned = small.mantissa.clone();
        scale_pow2_in_place(&mut aligned, -gap);
        WideFloat::normalized(large.mantissa.clone() + aligned, large.exponent)
    }
}

impl<T: FloatLike> Sub for &WideFloat<T> {
    type Output = WideFloat<T>;

    fn sub(self, rhs: Self) -> WideFloat<T> {
        self + &-rhs.clone()
    }
}

impl<T: FloatLike> Mul for &WideFloat<T> {
    type Output = WideFloat<T>;

    fn mul(self, rhs: Self) -> WideFloat<T> {
        WideFloat::normalized(
            self.mantissa.clone() * &rhs.mantissa,
            self.exponent + rhs.exponent,
        )
    }
}

impl<T: FloatLike> Div for &WideFloat<T> {
    type Output = WideFloat<T>;

    fn div(self, rhs: Self) -> WideFloat<T> {
        WideFloat::normalized(
            self.mantissa.clone() / &rhs.mantissa,
            self.exponent - rhs.exponent,
        )
    }
}

impl<T: FloatLike> AddAssign<&WideFloat<T>> for WideFloat<T> {
    fn add_assign(&mut self, rhs: &Self) {
        *self = &*self + rhs;
    }
}

impl<T: FloatLike> SubAssign<&WideFloat<T>> for WideFloat<T> {
    fn sub_assign(&mut self, rhs: &Self) {
        *self = &*self - rhs;
    }
}

/// A real number kept exactly as the nonoverlapping expansion of its non-zero components, in
/// order of increasing magnitude, see [`WideFloat::exact_expansion`]: none for zero.
///
/// Its sums and products are exact wherever [`WideFloat::two_sum`] and [`WideFloat::two_product`]
/// are, as for binary64 and arbitrary precision, and so for the binary64 limbs of double-double
/// values, see [`WideFloat::float_limbs`].
#[derive(Clone, Debug)]
struct Expansion<U: FloatLike>(Vec<WideFloat<U>>);

impl<U: FloatLike> Expansion<U> {
    /// The exact sum of `terms`.
    fn sum(terms: impl IntoIterator<Item = WideFloat<U>>) -> Self {
        let mut components =
            WideFloat::exact_expansion(terms.into_iter().filter(|term| !term.is_zero()));
        components.retain(|component| !component.is_zero());
        Self(components)
    }

    /// Whether this is zero.
    fn is_zero(&self) -> bool {
        self.0.is_empty()
    }

    /// The exact product `self · rhs`.
    fn product(&self, rhs: &Self) -> Self {
        Self::sum(
            self.0
                .iter()
                .cartesian_product(&rhs.0)
                .flat_map(|(x, y)| <[WideFloat<U>; 2]>::from(x.two_product(y))),
        )
    }

    /// The components of `-self`.
    fn negated(&self) -> impl Iterator<Item = WideFloat<U>> + '_ {
        self.0.iter().map(|component| -component.clone())
    }

    /// The value within an ulp of the precision of `zero`, from the components `lift`ed into it
    /// and added in order of increasing magnitude: exactly zero for a vanishing expansion.
    fn approximate<T: FloatLike>(
        &self,
        zero: &WideFloat<T>,
        lift: impl Fn(&WideFloat<U>) -> WideFloat<T>,
    ) -> WideFloat<T> {
        self.0
            .iter()
            .fold(zero.clone(), |sum, component| &sum + &lift(component))
    }
}

/// The monomials `t^α` of truncated Taylor series in the variables `t`, with their multiplication
/// table.
#[derive(Clone, Debug)]
pub(super) struct TaylorShape<'a> {
    monomials: Vec<&'a [usize]>,
    degrees: Vec<usize>,
    /// The components in order of increasing total degree, the constant first.
    by_degree: Vec<usize>,
    /// The products `(i, j)` of the components `i` and `j` that contribute to each component, with
    /// a non-constant `j`: `i` has a lower degree.
    products: Vec<Vec<(usize, usize)>>,
}

impl<'a> TaylorShape<'a> {
    /// The shape of the Taylor series of `like`.
    pub(super) fn new<T: FloatLike, X: DamperNumber<T>>(like: &'a X) -> Self {
        Self::from_parts(like.monomials(), like.multiplication_table())
    }

    /// The shape of the `monomials`, the constant first, with the products `(i, j, p)` of their
    /// `multiplication_table`, which takes the component `i` times the non-constant component `j`
    /// into the component `p`.
    fn from_parts(
        monomials: Vec<&'a [usize]>,
        multiplication_table: &[(usize, usize, usize)],
    ) -> Self {
        let degrees = monomials
            .iter()
            .map(|monomial| monomial.iter().sum())
            .collect_vec();
        let by_degree = (0..monomials.len())
            .sorted_by_key(|&component| degrees[component])
            .collect();
        let mut products = vec![Vec::new(); monomials.len()];
        for &(i, j, p) in multiplication_table {
            products[p].push((i, j));
        }
        Self {
            monomials,
            degrees,
            by_degree,
            products,
        }
    }

    /// The highest total degree of the monomials.
    pub(super) fn degree(&self) -> usize {
        self.degrees.iter().copied().max().unwrap_or(0)
    }

    /// The component of the monomial `t^α` of the exponents `monomial`.
    pub(super) fn position(&self, monomial: &[usize]) -> Option<usize> {
        self.monomials
            .iter()
            .position(|component| *component == monomial)
    }
}

impl TaylorShape<'static> {
    /// The shape of a constant, which has no derivative variables.
    pub(super) fn scalar() -> Self {
        Self::from_parts(vec![&[]], &[])
    }
}

/// A truncated Taylor series in the variables of its [`TaylorShape`], whose coefficients are
/// [`WideFloat`]s.
#[derive(Clone, Debug)]
pub(super) struct WideSeries<'s, T: FloatLike> {
    shape: &'s TaylorShape<'s>,
    coefficients: Vec<WideFloat<T>>,
}

impl<'s, T: FloatLike> WideSeries<'s, T> {
    /// The series of the Taylor coefficients `coefficients` of the monomials of `shape`.
    pub(super) fn new(shape: &'s TaylorShape<'s>, coefficients: Vec<WideFloat<T>>) -> Self {
        assert_eq!(
            coefficients.len(),
            shape.monomials.len(),
            "a series has one coefficient per monomial of its shape"
        );
        Self {
            shape,
            coefficients,
        }
    }

    /// The series of the floats `coefficients`, exactly.
    pub(super) fn from_floats(shape: &'s TaylorShape<'s>, coefficients: &[F<T>]) -> Self {
        Self::new(
            shape,
            coefficients.iter().cloned().map(WideFloat::new).collect(),
        )
    }

    /// The series of the differences `x_p - y_p` of the floats `lhs` and `rhs`, each within an
    /// ulp of itself from the raw limbs of its inputs, see [`WideFloat::difference_of_floats`],
    /// rather than the difference of two [`Self::from_floats`], which round the low limb of a
    /// double-double coefficient far below its leading one before the cancellation.
    pub(super) fn float_difference(shape: &'s TaylorShape<'s>, lhs: &[F<T>], rhs: &[F<T>]) -> Self {
        Self::new(
            shape,
            lhs.iter()
                .zip_eq(rhs)
                .map(|(x, y)| WideFloat::difference_of_floats(x, y))
                .collect(),
        )
    }

    /// The quotient `q = n/d` of the series of the floats `numerator` and `denominator`, from the
    /// division-free scaled quotient `w_p = d₀^{|p|+1} q_p` of each component `p` of total degree
    /// `|p|`, kept as an exact [`Expansion`].
    ///
    /// `n = d q` gives `w₀ = n₀` and, in order of increasing degree,
    /// `w_p = d₀^{|p|} n_p - Σ_{i·j=p, j≠0} d₀^{|p|-1-|i|} d_j w_i`, whose products and sums of
    /// input coefficients and lower components are exact: neither a remainder nor a lower
    /// component rounds before a later term cancels it, and the quotient of proportional series
    /// keeps exactly vanishing derivatives. Each `q_p` then rounds once, as the quotient of the
    /// approximations of `w_p` and `d₀^{|p|+1}`, each within an ulp of itself. Double-double
    /// coefficients split into their raw binary64 limbs, see [`WideFloat::float_limbs`], whose
    /// products and sums binary64 keeps exactly, rather than the [`Self::from_floats`] of each
    /// series, which round the low limb of a double-double coefficient far below its leading one
    /// before the cancellation.
    ///
    /// A long division that rounds the scaled quotient `u = d₀ q` loses the remainders of its
    /// division by `d₀`: along `d = 3 + 2^52 t` and `n = 3·2^-104 + (3 + 2^-50) t + (2^52 + 1) t²`,
    /// with `q = 2^-104 + (1 + 2^-52) t + O(t³)`, binary64 would round `u₁ = 3(1 + 2^-52)` and
    /// leave `q₂ = 1/9`, where `w₁ = 9(1 + 2^-52)` takes two binary64 components and
    /// `w₂ = 9(2^52 + 1) - 2^52 w₁` vanishes exactly.
    pub(super) fn float_quotient(
        shape: &'s TaylorShape<'s>,
        numerator: &[F<T>],
        denominator: &[F<T>],
    ) -> Self {
        let limbs = |values: &[F<T>]| -> Option<Vec<_>> {
            values
                .iter()
                .map(|value| WideFloat::float_limbs(value).map(Expansion::sum))
                .collect()
        };
        let zero = WideFloat::new(numerator[0].zero());
        if let (Some(numerator), Some(denominator)) = (limbs(numerator), limbs(denominator)) {
            let one = WideFloat::new(F(1.0));
            return Self::scaled_quotient(
                shape,
                [&numerator, &denominator],
                &one,
                &zero,
                WideFloat::from_binary64,
            );
        }
        let exact = |values: &[F<T>]| {
            values
                .iter()
                .map(|value| Expansion::sum([WideFloat::new(value.clone())]))
                .collect_vec()
        };
        Self::scaled_quotient(
            shape,
            [&exact(numerator), &exact(denominator)],
            &zero.one(),
            &zero,
            WideFloat::clone,
        )
    }

    /// The [`Self::float_quotient`] of the exact `numerator` and `denominator`, whose components
    /// `lift` exactly into the precision of `zero`, with the `one` of their own precision.
    fn scaled_quotient<U: FloatLike>(
        shape: &'s TaylorShape<'s>,
        [numerator, denominator]: [&[Expansion<U>]; 2],
        one: &WideFloat<U>,
        zero: &WideFloat<T>,
        lift: impl Fn(&WideFloat<U>) -> WideFloat<T>,
    ) -> Self {
        let leading = &denominator[0];
        let mut powers = vec![Expansion::sum([one.clone()])];
        for degree in 0..=shape.degree() {
            powers.push(powers[degree].product(leading));
        }
        let mut scaled = vec![Expansion(Vec::new()); shape.monomials.len()];
        for &p in &shape.by_degree {
            let degree = shape.degrees[p];
            let mut terms = numerator[p].product(&powers[degree]).0;
            for &(i, j) in &shape.products[p] {
                if scaled[i].is_zero() || denominator[j].is_zero() {
                    continue;
                }
                // `i·j = p` with a non-constant `j` has `|i| < |p|`.
                let factor = powers[degree - 1 - shape.degrees[i]].product(&denominator[j]);
                terms.extend(factor.product(&scaled[i]).negated());
            }
            scaled[p] = Expansion::sum(terms);
        }
        let quotient = scaled
            .iter()
            .zip(&shape.degrees)
            .map(|(scaled, &degree)| {
                &scaled.approximate(zero, &lift) / &powers[degree + 1].approximate(zero, &lift)
            })
            .collect();
        Self::new(shape, quotient)
    }

    /// The constant `value`.
    pub(super) fn constant(shape: &'s TaylorShape<'s>, value: WideFloat<T>) -> Self {
        let mut coefficients = vec![value.zero(); shape.monomials.len()];
        coefficients[0] = value;
        Self::new(shape, coefficients)
    }

    /// The Taylor variable `index` around zero, or zero where the shape has no first order in it,
    /// in the precision of `reference`.
    pub(super) fn variable(shape: &'s TaylorShape<'s>, index: usize, reference: &F<T>) -> Self {
        let zero = WideFloat::new(reference.zero());
        let mut series = Self::constant(shape, zero);
        let linear = shape.monomials.iter().position(|monomial| {
            monomial
                .iter()
                .enumerate()
                .all(|(variable, &order)| order == usize::from(variable == index))
        });
        if let Some(component) = linear {
            series.coefficients[component] = WideFloat::new(reference.one());
        }
        series
    }

    /// The shape of this series.
    pub(super) fn shape(&self) -> &'s TaylorShape<'s> {
        self.shape
    }

    /// The constant Taylor coefficient.
    pub(super) fn value(&self) -> &WideFloat<T> {
        &self.coefficients[0]
    }

    /// The Taylor coefficient of the monomial of the exponents `monomial`.
    ///
    /// # Panics
    ///
    /// Panics if the shape lacks that monomial.
    pub(super) fn coefficient(&self, monomial: &[usize]) -> &WideFloat<T> {
        let component = self
            .shape
            .position(monomial)
            .unwrap_or_else(|| panic!("the shape lacks the monomial {monomial:?}"));
        &self.coefficients[component]
    }

    /// Replaces the constant Taylor coefficient, keeping every derivative.
    pub(super) fn with_value(mut self, value: WideFloat<T>) -> Self {
        self.coefficients[0] = value;
        self
    }

    /// `like` with the Taylor coefficients of this series, which has its shape, in the precision
    /// of their mantissas.
    pub(super) fn to_damper<X: DamperNumber<T>>(&self, like: &X) -> X {
        let mut damper = like.clone();
        for (coefficient, value) in damper.coefficients_mut().iter_mut().zip(&self.coefficients) {
            *coefficient = value.to_float();
        }
        damper
    }

    /// The coefficients, consuming the series.
    pub(super) fn into_coefficients(self) -> Vec<WideFloat<T>> {
        self.coefficients
    }

    /// The power `self^exponent`, which is one for a vanishing `exponent`.
    pub(super) fn powi(&self, exponent: usize) -> Self {
        let one = Self::constant(self.shape, self.value().one());
        (0..exponent).fold(one, |power, _| power * self)
    }

    /// The square root of a series with a positive value, whose Taylor coefficients follow from
    /// `s² = a`: `s_p = (a_p - Σ_{i·j=p, i≠0, j≠0} s_i s_j)/(2 s_0)`.
    pub(super) fn sqrt(&self) -> Self {
        let mut root = Self::constant(self.shape, self.value().sqrt());
        let one = self.value().one();
        let twice_value = &root.coefficients[0] + &root.coefficients[0];
        for &p in &self.shape.by_degree {
            if p == 0 {
                continue;
            }
            let negated = self.shape.products[p]
                .iter()
                .filter(|&&(i, _)| i != 0)
                .map(|&(i, j)| (-root.coefficients[i].clone(), j))
                .collect_vec();
            let mut remainder = vec![(&self.coefficients[p], &one)];
            remainder.extend(negated.iter().map(|(s, j)| (s, &root.coefficients[*j])));
            let coefficient = &WideFloat::sum_of_products(&remainder) / &twice_value;
            root.coefficients[p] = coefficient;
        }
        root
    }

    /// The exponential, whose Taylor coefficients follow from `D e^g = e^g D g` with the Euler
    /// operator `D`, which multiplies the coefficient of a monomial by its total degree:
    /// `e_p = Σ_{i+j=p} (|j|/|p|) g_j e_i`.
    ///
    /// Every term is a product of computed coefficients, with no factorial, so it stays exact at
    /// every order, unlike the power series of an exponential, whose factorials overflow `usize`
    /// from order 21. In one variable it is `e_m = Σ_{j=1}^{m} (j/m) g_j e_{m-j}`. The constant
    /// `e^(g₀)` takes its binary exponent out, see [`WideFloat::exp`].
    pub(super) fn exp(&self) -> Self {
        let value = self.value().to_float();
        let mut exponential = Self::constant(self.shape, WideFloat::exp(&value));
        // Every product `i·j = p` has a non-constant `j`, so `e_i` has a lower degree than `e_p`
        // and is complete once the lower degrees are.
        for &p in &self.shape.by_degree {
            let degree = self.shape.degrees[p];
            if degree == 0 {
                continue;
            }
            let mut sum = exponential.coefficients[p].zero();
            for &(i, j) in &self.shape.products[p] {
                if self.coefficients[j].is_zero() || exponential.coefficients[i].is_zero() {
                    continue;
                }
                let weight = WideFloat::new(
                    value.from_usize(self.shape.degrees[j]) / value.from_usize(degree),
                );
                sum += &(&exponential.coefficients[i] * &(&self.coefficients[j] * &weight));
            }
            exponential.coefficients[p] = sum;
        }
        exponential
    }
}

impl<'s, T: FloatLike> Neg for WideSeries<'s, T> {
    type Output = Self;

    fn neg(self) -> Self {
        Self::new(
            self.shape,
            self.coefficients.into_iter().map(Neg::neg).collect(),
        )
    }
}

impl<'s, T: FloatLike> Add<&WideSeries<'s, T>> for WideSeries<'s, T> {
    type Output = Self;

    fn add(mut self, rhs: &Self) -> Self {
        for (coefficient, rhs) in self.coefficients.iter_mut().zip(&rhs.coefficients) {
            *coefficient += rhs;
        }
        self
    }
}

impl<'s, T: FloatLike> Sub<&WideSeries<'s, T>> for WideSeries<'s, T> {
    type Output = Self;

    fn sub(mut self, rhs: &Self) -> Self {
        for (coefficient, rhs) in self.coefficients.iter_mut().zip(&rhs.coefficients) {
            *coefficient -= rhs;
        }
        self
    }
}

impl<'s, T: FloatLike> AddAssign<&WideSeries<'s, T>> for WideSeries<'s, T> {
    fn add_assign(&mut self, rhs: &Self) {
        for (coefficient, rhs) in self.coefficients.iter_mut().zip(&rhs.coefficients) {
            *coefficient += rhs;
        }
    }
}

/// `self + value`, which adds the constant `value`.
impl<'s, T: FloatLike> Add<&WideFloat<T>> for WideSeries<'s, T> {
    type Output = Self;

    fn add(mut self, value: &WideFloat<T>) -> Self {
        self.coefficients[0] += value;
        self
    }
}

/// The product of two series, which skips the vanishing coefficients of sparse factors.
impl<'s, T: FloatLike> Mul<&WideSeries<'s, T>> for WideSeries<'s, T> {
    type Output = Self;

    fn mul(self, rhs: &Self) -> Self {
        let mut product = self
            .coefficients
            .iter()
            .map(|coefficient| coefficient * &rhs.coefficients[0])
            .collect_vec();
        for (target, products) in product.iter_mut().zip(&self.shape.products) {
            for &(i, j) in products {
                if self.coefficients[i].is_zero() || rhs.coefficients[j].is_zero() {
                    continue;
                }
                *target += &(&self.coefficients[i] * &rhs.coefficients[j]);
            }
        }
        Self::new(self.shape, product)
    }
}

/// `self · factor`, coefficient by coefficient.
impl<'s, T: FloatLike> Mul<&WideFloat<T>> for WideSeries<'s, T> {
    type Output = Self;

    fn mul(mut self, factor: &WideFloat<T>) -> Self {
        for coefficient in &mut self.coefficients {
            *coefficient = &*coefficient * factor;
        }
        self
    }
}

/// The quotient `q` of two series by long division, `q_p = (n_p - Σ_{i·j=p, j≠0} q_i d_j) / d_0`
/// over the multiplication table in order of increasing degree.
///
/// Unlike a product with the reciprocal series, it divides every coefficient by the scalar `d_0`
/// directly, so `q₀ = n₀/d₀` is correctly rounded, and it never forms the powers of the
/// derivatives of the denominator that a reciprocal carries.
///
/// The term `q₀ d_p` of the constant `i = 0` takes the exact `n₀/d₀` rather than its rounding `q₀`
/// through the scaled quotient `u = d₀ q`, whose components
/// `u_p = (n_p d₀ - n₀ d_p - Σ_{i·j=p, i≠0, j≠0} u_i d_j)/d₀` take every product of the numerator
/// in one [`sum_of_products`](WideFloat::sum_of_products), which keeps the exact sign and the
/// leading digits of the cancellation. A quotient of proportional series, `n = c d`, then keeps
/// exactly vanishing derivatives wherever `n_p d₀` and `n₀ d_p` are equal products, also where
/// `c` has no finite binary expansion: along `d = 22(1 + 2^600 t)` and `n = -15(1 + 2^600 t)`, the
/// rounded `q₀ = -15/22` would leave `q₁ = 2^600 (n₀/d₀ - q₀) = -5·2^547/11` in binary64. Nor does
/// a second-order `u₂` round the determinant `n₂ d₀ - n₀ d₂` before its term `u₁ d₁` cancels it:
/// along `d = 1 + 2^100 t + 2^100 t²` and `n = 2^-100 + 2t + 2^100 t²`, binary64 would round
/// `n₂ d₀ - n₀ d₂ = 2^100 - 1` to `u₁ d₁ = 2^100`, which leaves `q₂ = 0` rather than `-1`.
///
/// Each `u_p` rounds once, after every cancellation, and keeps a single [`WideFloat`] at every
/// degree, unlike the exact components of [`WideSeries::float_quotient`], whose expansions grow
/// with the degree.
impl<'s, T: FloatLike> Div<&WideSeries<'s, T>> for WideSeries<'s, T> {
    type Output = Self;

    fn div(self, rhs: &Self) -> Self {
        let denominator = &rhs.coefficients[0];
        let numerator = self.coefficients;
        let leading = -numerator[0].clone();
        let mut scaled = numerator.clone();
        for &p in &self.shape.by_degree {
            if p == 0 {
                continue;
            }
            let products = &self.shape.products[p];
            let constant = products
                .iter()
                .find(|&&(i, _)| i == 0)
                .map(|&(_, j)| j)
                .filter(|&j| !leading.is_zero() && !rhs.coefficients[j].is_zero());
            let negated = products
                .iter()
                .filter(|&&(i, j)| i != 0 && !scaled[i].is_zero() && !rhs.coefficients[j].is_zero())
                .map(|&(i, j)| (-scaled[i].clone(), j))
                .collect_vec();
            let mut remainder = vec![(&numerator[p], denominator)];
            remainder.extend(constant.map(|j| (&leading, &rhs.coefficients[j])));
            remainder.extend(negated.iter().map(|(u, j)| (u, &rhs.coefficients[*j])));
            scaled[p] = &WideFloat::sum_of_products(&remainder) / denominator;
        }
        let quotient = scaled
            .iter()
            .map(|coefficient| coefficient / denominator)
            .collect();
        Self::new(self.shape, quotient)
    }
}

/// `self / denominator`, which divides every coefficient by the scalar directly.
impl<'s, T: FloatLike> Div<&WideFloat<T>> for WideSeries<'s, T> {
    type Output = Self;

    fn div(mut self, denominator: &WideFloat<T>) -> Self {
        for coefficient in &mut self.coefficients {
            *coefficient = &*coefficient / denominator;
        }
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::hyperdual_utils::mixed_derivative_shape;
    use crate::utils::{ArbPrec, f128};
    use symbolica::domains::dual::HyperDual;

    /// `x` in the precision `T`, without the decimal rounding of [`F::from_f64`].
    fn exact<T: FloatLike>(x: f64) -> F<T> {
        F(T::from_f64_exact_binary(x))
    }

    /// Exact binary scalings keep within the exponent range of each precision: binary64 flushes a
    /// shift by `-10^5` to zero, while the wide exponent range of [`ArbPrec`] scales there and
    /// back exactly. A [`WideFloat`] keeps a value beyond the binary64 range of [`ArbPrec`] in a
    /// normalized mantissa. [`WideFloat::exp`] clamps its binary exponent at `-2^20` and keeps
    /// the rest `e^(x₀ + 2^20 ln 2)` of `x₀ = -10^6` in its mantissa, while binary64 flushes
    /// `x₀ = -10^308`, far beyond the range of `x₀/ln 2`, to zero, and keeps `e^(-2000)` as
    /// `2^-2886 · 2e^(-2000 + 2885 ln 2)`.
    #[test]
    fn binary_scalings_respect_the_exponent_range_of_each_precision() {
        let mut flushed = F(1.5);
        scale_pow2_in_place(&mut flushed, -100_000);
        assert_eq!(flushed, F(0.0));

        let wide = exact::<ArbPrec>(1.5);
        let mut scaled = wide.clone();
        scale_pow2_in_place(&mut scaled, 100_000);
        assert_eq!(binary_exponent(&scaled), None);
        let normalized = WideFloat::new(scaled.clone());
        assert_eq!(normalized.exponent, 100_000);
        assert_eq!(normalized.mantissa, wide);
        assert_eq!(normalized.to_float(), scaled);
        scale_pow2_in_place(&mut scaled, -100_000);
        assert_eq!(scaled, wide);

        let x0 = exact::<ArbPrec>(-1.0e6);
        let value = WideFloat::exp(&x0).to_float();
        let expected = x0.exp();
        assert!(
            ((value.clone() - &expected) / &expected).abs() <= exact(1.0e-290),
            "{value} is not {expected}"
        );

        assert!(WideFloat::exp(&F(-1.0e308)).is_zero());
        let scaled = WideFloat::exp(&F(-2000.0));
        assert_eq!(scaled.exponent, -2886);
        assert!(scaled.mantissa >= F(1.0) && scaled.mantissa < F(2.0));
        let exponent = scaled.mantissa.ln() + F(scaled.exponent as f64) * F(2.0).ln();
        assert!((exponent.0 + 2000.0).abs() <= 1.0e-12, "{exponent}");
    }

    /// Sums align to the larger summand and round as in its precision, so a summand below a
    /// quarter of its ulp vanishes, while one at half an ulp of a power of two rounds to even;
    /// products and quotients keep values beyond the binary64 range.
    #[test]
    fn wide_floats_round_like_their_mantissas() {
        let one = WideFloat::new(F(1.0));
        let tiny = WideFloat::new(F(2.0_f64.powi(-60)));
        assert_eq!((&one + &tiny).to_float(), F(1.0));
        let half_ulp = WideFloat::new(F(2.0_f64.powi(-53)));
        assert_eq!((&one + &half_ulp).to_float(), F(1.0));
        assert_eq!((&one - &half_ulp).to_float(), F(1.0 - 2.0_f64.powi(-53)));
        let huge = WideFloat::new(F(2.0_f64.powi(1000)));
        let product = &huge * &huge;
        assert_eq!(product.exponent, 2000);
        assert_eq!(product.to_float(), F(f64::INFINITY));
        assert_eq!((&product / &huge).to_float(), F(2.0_f64.powi(1000)));
        let difference = &product - &(&product * &one);
        assert!(difference.is_zero());
    }

    /// Square roots take the parity of the exponent into the mantissa, and the root of a series
    /// squares back to it at every order, whatever the scale of its derivatives.
    #[test]
    fn square_roots_keep_the_exponent_range() {
        fn check<T: FloatLike>() {
            let wide = |x: f64, exponent: i64| WideFloat::<T>::normalized(exact(x), exponent);
            for exponent in [-100_000, -1075, -3, 0, 5, 2001] {
                let root = wide(2.25, 2 * exponent).sqrt();
                assert!((&root - &wide(1.5, exponent)).is_zero());
                let odd = wide(4.5, 2 * exponent + 1).sqrt();
                assert!((&odd - &wide(3.0, exponent)).is_zero());
            }
            assert!(wide(0.0, 0).sqrt().is_zero());

            let like = HyperDual::<F<T>>::new(mixed_derivative_shape(&[2, 1]));
            let shape = TaylorShape::new(&like);
            let coefficients = (0..like.values.len())
                .map(|slot| wide(2.0 + slot as f64, if slot == 0 { -3001 } else { -2990 }))
                .collect();
            let series = WideSeries::new(&shape, coefficients);
            let root = series.sqrt();
            let square = root.powi(2);
            // The derivatives exceed the value by 2^11, which each order takes once more.
            for ((actual, expected), degree) in square
                .coefficients
                .iter()
                .zip(&series.coefficients)
                .zip(&shape.degrees)
            {
                let error = &(actual - expected) / &wide(1.0, -3001 + 12 * *degree as i64);
                assert!(error.to_float().abs() < exact::<T>(64.0) * error.mantissa.epsilon());
            }
        }
        check::<f64>();
        check::<f128>();
        check::<ArbPrec>();
    }

    /// The error-free sum and product keep every bit of binary64 summands and factors whatever
    /// their exponents: `f64::MAX + f64::MAX` has no rounding error beyond the binary64 range, the
    /// sum `1 + 2^-60` the error `2^-60`, and the product `3(1 + 2^-52)` the rounding `3 + 2^-50`
    /// and the error `-2^-52`. The exact sum keeps the sign of a cancellation: summed term by term,
    /// `-(2^-53 - 2^-106) - (1 - 2^-53)` rounds to `-1`, and the sum of `1` vanishes rather than
    /// keeping `2^-106`. A non-finite summand never vanishes beside one of a larger exponent.
    #[test]
    fn error_free_transformations_keep_every_bit() {
        let wide = |x: f64| WideFloat::new(F(x));
        let pow2 = |exponent: i32| 2.0_f64.powi(exponent);
        let max = wide(f64::MAX);
        let (sum, error) = max.two_sum(&max);
        assert_eq!((sum.mantissa, sum.exponent), (F(2.0 - pow2(-52)), 1024));
        assert!(error.is_zero());
        let (sum, error) = wide(1.0).two_sum(&wide(pow2(-60)));
        assert_eq!((sum.to_float(), error.to_float()), (F(1.0), F(pow2(-60))));
        let (product, error) = wide(1.0 + pow2(-52)).two_product(&wide(3.0));
        assert_eq!(
            (product.to_float(), error.to_float()),
            (F(3.0 + pow2(-50)), F(-pow2(-52)))
        );

        let terms = [-(pow2(-53) - pow2(-106)), -(1.0 - pow2(-53)), 1.0];
        assert_eq!(terms.iter().sum::<f64>(), 0.0);
        let sum = WideFloat::exact_sum(terms.map(wide));
        assert_eq!((sum.mantissa, sum.exponent), (F(1.0), -106));
        let edge = [product.clone(), error.clone(), -product, -error];
        assert!(WideFloat::exact_sum(edge).is_zero());

        let large = wide(pow2(1000));
        assert_eq!((&large + &wide(f64::INFINITY)).to_float(), F(f64::INFINITY));
        assert!((&large - &wide(f64::NAN)).to_float().0.is_nan());
        assert_eq!(
            (&wide(f64::NEG_INFINITY) + &large).to_float(),
            F(f64::NEG_INFINITY)
        );
    }

    /// Double-double arithmetic rounds its limbs more than once, so a sum of products takes the
    /// exact products and sums of their binary64 limbs. At `a = 1 + 2^-54 + 2^-106`, the product
    /// `3a` takes 107 bits, which double-double precision rounds by `2^-106`, an error that a
    /// `mul_add` rounding its product loses, while `3a - 3a` vanishes exactly. The sum
    /// `(2^60 + 1) + (1 + 2^-60)` of sparse limbs takes 121 bits, and its rounding error is exact
    /// too. Floats split into their limbs before any scaling, so the difference
    /// `(2^100 - 2^-1000) - 2^100` is `-2^-1000`, while the [`WideFloat::new`] of its first term
    /// scales its low limb by `2^-100`, which flushes it to zero.
    #[test]
    fn double_double_sums_of_products_take_their_binary64_limbs() {
        let pow2 = |exponent: i32| 2.0_f64.powi(exponent);
        let limbs = |hi: f64, lo: f64| {
            WideFloat::new(F(f128::from_f64_exact_binary(hi)) + F(f128::from_f64_exact_binary(lo)))
        };
        let arbitrary =
            |value: &WideFloat<f128>| F(ArbPrec::from(value.to_float().0.mpfr_enclosure(1000).0));
        let one = limbs(1.0, 0.0);
        let a = limbs(1.0, pow2(-54) + pow2(-106));
        let three = limbs(3.0, 0.0);
        let product = &a * &three;
        let error = WideFloat::sum_of_products(&[(&a, &three), (&-product.clone(), &one)]);
        let expected = arbitrary(&a) * arbitrary(&three) - arbitrary(&product);
        assert_eq!(expected.abs(), exact(pow2(-106)));
        assert_eq!(arbitrary(&error), expected);
        assert!(WideFloat::sum_of_products(&[(&a, &three), (&-three.clone(), &a)]).is_zero());

        let (x, y) = (limbs(pow2(60), 1.0), limbs(1.0, pow2(-60)));
        let sum = &x + &y;
        let residual = WideFloat::sum_of_products(&[(&x, &one), (&y, &one), (&-sum.clone(), &one)]);
        let expected = arbitrary(&x) + arbitrary(&y) - arbitrary(&sum);
        assert!(!expected.is_zero());
        assert_eq!(arbitrary(&residual), expected);

        let float = |x: f64| F(f128::from_f64_exact_binary(x));
        let (leading, unit) = (float(pow2(100)), float(1.0));
        let sparse = leading - float(pow2(-1000));
        assert_eq!(
            sparse.0.double_double_limbs(),
            Some([pow2(100), -pow2(-1000)])
        );
        let difference = WideFloat::sum_of_float_products(&[(&sparse, &unit), (&-leading, &unit)]);
        assert_eq!((difference.mantissa, difference.exponent), (-unit, -1000));
        let rounded = WideFloat::new(sparse);
        assert_eq!((rounded.mantissa, rounded.exponent), (unit, 100));
    }

    /// [`WideSeries::float_quotient`] keeps its scaled quotient `w_p = d₀^{p+1} q_p` exact, so
    /// neither a determinant nor the remainder of a division by `d₀` rounds before a later term
    /// cancels it, in binary64, double-double and 1000-bit precision:
    /// - along `d = 3 + 2^52 t` and `n = 3·2^-104 + (3 + 2^-50) t + (2^52 + 1) t²`, the quotient
    ///   is `q = 2^-104 + (1 + 2^-52) t + 0 t²`, whose `w₁ = 9(1 + 2^-52)` takes two binary64
    ///   components and `w₂ = 9(2^52 + 1) - 2^52 w₁` vanishes, where a rounded `u₁ = 3(1 + 2^-52)`
    ///   left `q₂ = 1/9`;
    /// - along `d = 1 + 2^100 (t + t²)` and `n = 2^-100 + 2t + 2^100 t²`, the quotient is
    ///   `q = 2^-100 + t - t²`, where a rounded determinant `n₂d₀ - n₀d₂ = 2^100 - 1` left `q₂ = 0`.
    #[test]
    fn float_quotients_keep_their_scaled_quotients_exact() {
        fn check<T: FloatLike>(numerator: [f64; 3], denominator: [f64; 3], expected: [f64; 3]) {
            let monomials: Vec<&[usize]> = vec![&[0], &[1], &[2]];
            let shape = TaylorShape::from_parts(monomials, &[(0, 1, 1), (0, 2, 2), (1, 1, 2)]);
            let [numerator, denominator] = [numerator, denominator].map(|series| series.map(exact));
            let quotient = WideSeries::<T>::float_quotient(&shape, &numerator, &denominator);
            for (order, (actual, expected)) in quotient
                .into_coefficients()
                .iter()
                .zip_eq(expected)
                .enumerate()
            {
                assert_eq!(actual.to_float(), exact::<T>(expected), "q_{order}");
            }
        }
        fn check_all(numerator: [f64; 3], denominator: [f64; 3], expected: [f64; 3]) {
            check::<f64>(numerator, denominator, expected);
            check::<f128>(numerator, denominator, expected);
            check::<ArbPrec>(numerator, denominator, expected);
        }
        let pow2 = |exponent: i32| 2.0_f64.powi(exponent);
        check_all(
            [3.0 * pow2(-104), 3.0 + pow2(-50), pow2(52) + 1.0],
            [3.0, pow2(52), 0.0],
            [pow2(-104), 1.0 + pow2(-52), 0.0],
        );
        check_all(
            [pow2(-100), 2.0, pow2(100)],
            [1.0, pow2(100), pow2(100)],
            [pow2(-100), 1.0, -1.0],
        );
    }
}
