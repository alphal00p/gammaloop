//! The scalars sector weights are evaluated in: values or their hyper-dual jets.

use std::ops::{Add, Div, Mul, Sub};

use symbolica::domains::dual::HyperDual;

use crate::utils::hyperdual_utils::new_constant;
use crate::utils::{F, FloatLike};

/// A real scalar of the sector weights: a value at the working precision, or its truncated
/// Taylor series in the LU cut and threshold variables for a raised pole.
///
/// ```
/// use gammalooprs::subtraction::observable_sector::JetScalar;
/// use gammalooprs::utils::F;
///
/// assert!(F(1.0).is_exactly(&F(1.0)));
/// assert!(!F(f64::NAN).has_finite_coefficients());
/// assert_eq!(F(0.5).integer(3), F(3.0));
/// ```
pub trait JetScalar:
    Clone
    + PartialOrd
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
{
    /// The working precision.
    type Base: FloatLike;

    /// The constant `value` with the shape of `self`.
    #[must_use]
    fn constant(&self, value: &F<Self::Base>) -> Self;

    /// The value at the expansion point.
    #[must_use]
    fn primal(&self) -> &F<Self::Base>;

    /// The Taylor coefficients beyond the value at the expansion point.
    #[must_use]
    fn higher_coefficients(&self) -> &[F<Self::Base>];

    /// The constant zero with the shape of `self`.
    #[must_use]
    fn zero(&self) -> Self {
        self.constant(&self.primal().zero())
    }

    /// The constant one with the shape of `self`.
    #[must_use]
    fn one(&self) -> Self {
        self.constant(&self.primal().one())
    }

    /// The constant `value` with the shape of `self`.
    #[must_use]
    fn integer(&self, value: usize) -> Self {
        self.constant(&self.primal().from_usize(value))
    }

    /// The constant not-a-number with the shape of `self`.
    #[must_use]
    fn not_a_number(&self) -> Self {
        self.constant(&F::from_f64(f64::NAN))
    }

    /// Whether `self` is the constant `value`: every higher Taylor coefficient vanishes too.
    #[must_use]
    fn is_exactly(&self, value: &F<Self::Base>) -> bool {
        let zero = value.zero();
        self.primal() == value
            && self
                .higher_coefficients()
                .iter()
                .all(|coefficient| coefficient == &zero)
    }

    /// Whether the value and every Taylor coefficient are finite.
    #[must_use]
    fn has_finite_coefficients(&self) -> bool {
        let is_finite = |value: &F<Self::Base>| !value.is_nan() && !value.is_infinite();
        is_finite(self.primal()) && self.higher_coefficients().iter().all(is_finite)
    }
}

impl<T: FloatLike> JetScalar for F<T> {
    type Base = T;

    fn constant(&self, value: &F<T>) -> Self {
        value.clone()
    }

    fn primal(&self) -> &F<T> {
        self
    }

    fn higher_coefficients(&self) -> &[F<T>] {
        &[]
    }
}

impl<T: FloatLike> JetScalar for HyperDual<F<T>> {
    type Base = T;

    fn constant(&self, value: &F<T>) -> Self {
        new_constant(self, value)
    }

    fn primal(&self) -> &F<T> {
        &self.values[0]
    }

    fn higher_coefficients(&self) -> &[F<T>] {
        &self.values[1..]
    }
}
