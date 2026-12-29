use serde::{Deserialize, Serialize};
use thiserror::Error;

use crate::{FourMomentum, KinematicScalar, ThreeMomentum};

/// Cartesian axis for an exact quarter-turn rotation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Axis {
    /// X axis.
    X,
    /// Y axis.
    Y,
    /// Z axis.
    Z,
}

/// An active spatial rotation with Euler matrix `Rz(gamma) * Ry(beta) * Rx(alpha)`.
#[derive(Debug, Default, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "kind")]
pub enum Rotation<T> {
    /// No rotation.
    #[default]
    Identity,
    /// Euler angles `(alpha, beta, gamma)` without an intermediate precision conversion.
    Euler {
        /// First Euler angle.
        alpha: T,
        /// Second Euler angle.
        beta: T,
        /// Third Euler angle.
        gamma: T,
    },
    /// An exact positive `pi/2` rotation around a Cartesian axis.
    QuarterTurn {
        /// Rotation axis.
        axis: Axis,
    },
}

impl<T> Rotation<T> {
    /// Construct an Euler-angle rotation.
    pub const fn euler(alpha: T, beta: T, gamma: T) -> Self {
        Self::Euler { alpha, beta, gamma }
    }

    /// Construct an exact positive quarter turn.
    pub const fn quarter_turn(axis: Axis) -> Self {
        Self::QuarterTurn { axis }
    }

    /// Return whether this is the identity transformation.
    pub const fn is_identity(&self) -> bool {
        matches!(self, Self::Identity)
    }

    /// Transform the angle scalar type.
    pub fn map<U>(self, mut map: impl FnMut(T) -> U) -> Rotation<U> {
        match self {
            Self::Identity => Rotation::Identity,
            Self::Euler { alpha, beta, gamma } => {
                Rotation::euler(map(alpha), map(beta), map(gamma))
            }
            Self::QuarterTurn { axis } => Rotation::quarter_turn(axis),
        }
    }
}

impl<T: KinematicScalar> Rotation<T> {
    /// Rotate a spatial momentum.
    pub fn rotate_three(&self, momentum: &ThreeMomentum<T>) -> ThreeMomentum<T> {
        match self {
            Self::Identity => momentum.clone(),
            Self::QuarterTurn { axis: Axis::X } => ThreeMomentum::new(
                momentum.px.clone(),
                -momentum.pz.clone(),
                momentum.py.clone(),
            ),
            Self::QuarterTurn { axis: Axis::Y } => ThreeMomentum::new(
                momentum.pz.clone(),
                momentum.py.clone(),
                -momentum.px.clone(),
            ),
            Self::QuarterTurn { axis: Axis::Z } => ThreeMomentum::new(
                -momentum.py.clone(),
                momentum.px.clone(),
                momentum.pz.clone(),
            ),
            Self::Euler { alpha, beta, gamma } => {
                let sin_alpha = alpha.sin();
                let cos_alpha = alpha.cos();
                let sin_beta = beta.sin();
                let cos_beta = beta.cos();
                let sin_gamma = gamma.sin();
                let cos_gamma = gamma.cos();

                let px = momentum.px.clone();
                let py = momentum.py.clone();
                let pz = momentum.pz.clone();

                ThreeMomentum::new(
                    cos_gamma.clone() * cos_beta.clone() * px.clone()
                        + (-cos_alpha.clone() * sin_gamma.clone()
                            + sin_alpha.clone() * sin_beta.clone() * cos_gamma.clone())
                            * py.clone()
                        + (sin_alpha.clone() * sin_gamma.clone()
                            + cos_alpha.clone() * sin_beta.clone() * cos_gamma)
                            * pz.clone(),
                    sin_gamma.clone() * cos_beta.clone() * px.clone()
                        + (cos_alpha.clone() * gamma.cos()
                            + sin_alpha.clone() * sin_beta.clone() * sin_gamma.clone())
                            * py.clone()
                        + (-sin_alpha.clone() * gamma.cos()
                            + cos_alpha.clone() * sin_beta * sin_gamma)
                            * pz.clone(),
                    -beta.sin() * px
                        + cos_beta.clone() * sin_alpha * py
                        + cos_alpha * cos_beta * pz,
                )
            }
        }
    }

    /// Apply the inverse rotation to a spatial momentum.
    pub fn inverse_rotate_three(&self, momentum: &ThreeMomentum<T>) -> ThreeMomentum<T> {
        match self {
            Self::Identity => momentum.clone(),
            Self::QuarterTurn { axis: Axis::X } => ThreeMomentum::new(
                momentum.px.clone(),
                momentum.pz.clone(),
                -momentum.py.clone(),
            ),
            Self::QuarterTurn { axis: Axis::Y } => ThreeMomentum::new(
                -momentum.pz.clone(),
                momentum.py.clone(),
                momentum.px.clone(),
            ),
            Self::QuarterTurn { axis: Axis::Z } => ThreeMomentum::new(
                momentum.py.clone(),
                -momentum.px.clone(),
                momentum.pz.clone(),
            ),
            Self::Euler { alpha, beta, gamma } => {
                let sin_alpha = alpha.sin();
                let cos_alpha = alpha.cos();
                let sin_beta = beta.sin();
                let cos_beta = beta.cos();
                let sin_gamma = gamma.sin();
                let cos_gamma = gamma.cos();

                let px = momentum.px.clone();
                let py = momentum.py.clone();
                let pz = momentum.pz.clone();

                ThreeMomentum::new(
                    cos_gamma.clone() * cos_beta.clone() * px.clone()
                        + sin_gamma.clone() * cos_beta.clone() * py.clone()
                        - sin_beta.clone() * pz.clone(),
                    (-cos_alpha.clone() * sin_gamma.clone()
                        + sin_alpha.clone() * sin_beta.clone() * cos_gamma.clone())
                        * px.clone()
                        + (cos_alpha.clone() * cos_gamma.clone()
                            + sin_alpha.clone() * sin_beta.clone() * sin_gamma.clone())
                            * py.clone()
                        + cos_beta.clone() * sin_alpha * pz.clone(),
                    (alpha.sin() * sin_gamma
                        + cos_alpha.clone() * sin_beta.clone() * cos_gamma.clone())
                        * px
                        + (-alpha.sin() * cos_gamma + cos_alpha.clone() * sin_beta * gamma.sin())
                            * py
                        + cos_alpha * cos_beta * pz,
                )
            }
        }
    }

    /// Rotate only the spatial component of a four-momentum.
    pub fn rotate_four(&self, momentum: &FourMomentum<T>) -> FourMomentum<T> {
        FourMomentum::new(
            momentum.temporal.clone(),
            self.rotate_three(&momentum.spatial),
        )
    }

    /// Apply the inverse rotation to only the spatial component of a four-momentum.
    pub fn inverse_rotate_four(&self, momentum: &FourMomentum<T>) -> FourMomentum<T> {
        FourMomentum::new(
            momentum.temporal.clone(),
            self.inverse_rotate_three(&momentum.spatial),
        )
    }
}

/// A physical Lorentz boost with three-velocity `beta` and Lorentz factor `gamma`.
///
/// [`Self::new`] takes the velocity. [`Self::from_momentum`] takes the momentum and the mass of
/// a particle, which determine a fast frame much better.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(
    into = "BoostData<T>",
    try_from = "BoostData<T>",
    bound(
        serialize = "T: Clone + Serialize",
        deserialize = "T: KinematicScalar + Deserialize<'de>"
    )
)]
pub struct Boost<T> {
    beta: ThreeMomentum<T>,
    // Stored, because computing it from the rounded velocity amplifies the rounding by `gamma^2`.
    gamma: T,
}

/// Serialized form of a boost. Formats that name the fields can leave out `gamma`.
///
/// Boosts are also written through this type, because binary formats need the tag of the option.
#[derive(Serialize, Deserialize)]
struct BoostData<T> {
    beta: ThreeMomentum<T>,
    gamma: Option<T>,
}

/// Invalid Lorentz-boost parameters.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum BoostError {
    /// A beta component is non-finite.
    #[error("boost velocity contains a non-finite component")]
    NonFinite,
    /// Physical boosts require `|beta| < 1`.
    #[error("boost velocity must satisfy |beta| < 1")]
    Superluminal,
    /// The rest frame of a particle requires a positive, finite mass.
    #[error("boost to a rest frame requires a positive, finite mass")]
    NotTimelike,
    /// A serialized Lorentz factor does not belong to the serialized velocity.
    #[error("boost Lorentz factor does not match its velocity")]
    InconsistentGamma,
}

impl<T> From<Boost<T>> for BoostData<T> {
    fn from(boost: Boost<T>) -> Self {
        Self {
            beta: boost.beta,
            gamma: Some(boost.gamma),
        }
    }
}

impl<T: KinematicScalar> TryFrom<BoostData<T>> for Boost<T> {
    type Error = BoostError;

    fn try_from(data: BoostData<T>) -> Result<Self, Self::Error> {
        let BoostData { beta, gamma } = data;
        let Some(gamma) = gamma else {
            return Self::new(beta);
        };

        // Checked first, because dividing by zero or NaN can panic.
        let one = gamma.one();
        if !gamma.is_finite() || gamma < one {
            return Err(BoostError::InconsistentGamma);
        }

        // `1 / gamma^2 + beta^2 = 1` holds up to a few units of rounding of the least precise value,
        // or of `f64` if a text format rounds the parts of a `DoubleFloat`. The check is only as
        // sharp as the velocity allows: that of a fast frame fits many Lorentz factors.
        let mismatch = (gamma.inv().square() + beta.norm_squared() - &one).norm();
        let precision = beta
            .components()
            .into_iter()
            .chain([&gamma])
            .filter(|value| !value.is_fully_zero())
            .map(T::get_precision)
            .fold(f64::MANTISSA_DIGITS, u32::min);
        let tolerance = gamma.from_usize(2).pow_signed(6 - i64::from(precision));
        if mismatch <= tolerance {
            Ok(Self { beta, gamma })
        } else {
            Err(BoostError::InconsistentGamma)
        }
    }
}

impl<T: KinematicScalar> Boost<T> {
    /// Validate and construct a boost from its velocity.
    ///
    /// The Lorentz factor follows from `1 - |beta|^2`, which amplifies rounding errors by about
    /// `gamma^2`. Prefer [`Self::from_momentum`] if a momentum and a mass are known.
    pub fn new(beta: ThreeMomentum<T>) -> Result<Self, BoostError> {
        if beta
            .components()
            .into_iter()
            .any(|component| !component.is_finite())
        {
            return Err(BoostError::NonFinite);
        }

        let beta_squared = beta.norm_squared();
        if beta_squared >= beta_squared.one() {
            return Err(BoostError::Superluminal);
        }
        let gamma = (beta_squared.one() - beta_squared).sqrt().inv();
        Ok(Self { beta, gamma })
    }

    /// Construct the boost that takes a particle of the given mass from rest to `momentum`.
    ///
    /// [`Self::apply`] leads from the rest frame of the particle to the frame in which it has this
    /// momentum, and [`Self::apply_inverse`] leads back. The Lorentz factor follows from the sum
    /// `1 + |momentum / mass|^2`, so it is accurate at any speed.
    ///
    /// Take the mass from an independent source, such as a particle table or an invariant: for a
    /// fast particle, [`FourMomentum::mass`] has lost the digits that this constructor keeps. For a
    /// lightlike momentum it is rounding noise, which can pass as a mass.
    ///
    /// # Precision
    ///
    /// Energy and momentum still cancel if [`Self::apply_inverse`] acts on a particle that moves
    /// with the frame, or [`Self::apply`] on one emitted backwards within an angle of about
    /// `1 / gamma`. This costs a factor of about `gamma^2` in precision: in `f64`, the momentum of a
    /// particle in its own rest frame is off by up to `5e-4` of the mass at `gamma = 1e6`, and by
    /// more than the mass at `1e8`.
    ///
    /// # Errors
    ///
    /// Returns [`BoostError::NotTimelike`] unless the mass is positive and finite. This includes the
    /// NaN that [`FourMomentum::mass`] gives for a spacelike momentum. Returns
    /// [`BoostError::NonFinite`] if the velocity or the Lorentz factor is not finite.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_kinematics::{Boost, BoostError, FourMomentum, ThreeMomentum};
    ///
    /// let mass = 1.0;
    /// let momentum = ThreeMomentum::new(0.0, 0.0, 1.0e9);
    /// let boost = Boost::from_momentum(&momentum, &mass)?;
    ///
    /// let at_rest = FourMomentum::from_args(mass, 0.0, 0.0, 0.0);
    /// assert_eq!(boost.apply(&at_rest), momentum.on_shell(Some(&mass)));
    /// assert_eq!(
    ///     Boost::from_momentum(&momentum, &0.0),
    ///     Err(BoostError::NotTimelike)
    /// );
    /// # Ok::<(), BoostError>(())
    /// ```
    pub fn from_momentum(momentum: &ThreeMomentum<T>, mass: &T) -> Result<Self, BoostError> {
        if !mass.is_finite() || *mass <= mass.zero() {
            return Err(BoostError::NotTimelike);
        }

        let four_velocity = momentum.map_ref(|component| component.clone() / mass);
        let gamma = (mass.one() + four_velocity.norm_squared()).sqrt();
        if !gamma.is_finite() {
            return Err(BoostError::NonFinite);
        }
        let beta = four_velocity.map(|component| component / &gamma);
        Ok(Self { beta, gamma })
    }

    /// Borrow the boost velocity.
    ///
    /// For a fast frame its magnitude can round to one, and [`Self::new`] cannot rebuild the boost
    /// from it without loss.
    pub fn beta(&self) -> &ThreeMomentum<T> {
        &self.beta
    }

    /// Apply the boost using the mostly-minus metric convention.
    pub fn apply(&self, momentum: &FourMomentum<T>) -> FourMomentum<T> {
        let beta_squared = self.beta.norm_squared();
        let one = beta_squared.one();
        let zero = beta_squared.zero();
        let gamma = self.gamma.clone();
        let beta_dot_momentum = momentum.spatial.dot(&self.beta);
        let gamma_two = if beta_squared > zero {
            (gamma.clone() - one) / beta_squared
        } else {
            zero
        };
        let spatial_factor =
            gamma_two * beta_dot_momentum.clone() + gamma.clone() * momentum.temporal.value.clone();

        FourMomentum::from_args(
            gamma * (momentum.temporal.value.clone() + beta_dot_momentum),
            self.beta.px.clone() * spatial_factor.clone() + momentum.spatial.px.clone(),
            self.beta.py.clone() * spatial_factor.clone() + momentum.spatial.py.clone(),
            self.beta.pz.clone() * spatial_factor + momentum.spatial.pz.clone(),
        )
    }

    /// Apply the inverse boost without reconstructing configuration constants.
    pub fn apply_inverse(&self, momentum: &FourMomentum<T>) -> FourMomentum<T> {
        let inverse = Self {
            beta: -&self.beta,
            gamma: self.gamma.clone(),
        };
        inverse.apply(momentum)
    }
}

#[cfg(test)]
mod tests {
    use numerica::domains::float::{DoubleFloat, FixedFloat, Float, FloatLike, Real};

    use super::*;

    fn assert_close(lhs: f64, rhs: f64) {
        assert!((lhs - rhs).abs() < 1.0e-12, "{lhs} != {rhs}");
    }

    fn assert_momentum_close(lhs: &FourMomentum<f64>, rhs: &FourMomentum<f64>) {
        for (left, right) in lhs.into_iter().zip(rhs) {
            assert_close(*left, *right);
        }
    }

    #[test]
    fn exact_quarter_turn_matches_euler_rotation() {
        let zero = 0.0;
        let half_pi = zero.pi() / zero.from_usize(2);
        let momentum = FourMomentum::from_args(2.0, 3.0, 1.0, 2.0);

        for (axis, euler) in [
            (Axis::X, Rotation::euler(half_pi, zero, zero)),
            (Axis::Y, Rotation::euler(zero, half_pi, zero)),
            (Axis::Z, Rotation::euler(zero, zero, half_pi)),
        ] {
            let exact = Rotation::quarter_turn(axis).rotate_four(&momentum);
            let rotated = euler.rotate_four(&momentum);
            assert_momentum_close(&exact, &rotated);
            assert_momentum_close(&euler.inverse_rotate_four(&rotated), &momentum);
        }
    }

    #[test]
    fn inverse_restores_a_general_euler_rotation() {
        let momentum = FourMomentum::from_args(7.0, 3.0, -2.0, 5.0);
        let rotation = Rotation::euler(0.37, -0.28, 0.91);
        let rotated = rotation.rotate_four(&momentum);

        assert_close(rotated.mass_squared(), momentum.mass_squared());
        assert_momentum_close(&rotation.inverse_rotate_four(&rotated), &momentum);
    }

    #[test]
    fn boost_and_inverse_preserve_invariant_mass() {
        let momentum = FourMomentum::from_args(5.0, 0.0, 0.0, 0.0);
        let boost = Boost::new(ThreeMomentum::new(0.6, 0.0, 0.0)).unwrap();
        let boosted = boost.apply(&momentum);

        assert_close(boosted.temporal.value, 6.25);
        assert_close(boosted.spatial.px, 3.75);
        assert_close(boosted.mass_squared(), momentum.mass_squared());
        assert_momentum_close(&boost.apply_inverse(&boosted), &momentum);
    }

    /// A frame with `gamma = (2^42 + 1) / 2^22`. All expected components are integers divided by
    /// `2^22`, which every scalar type represents exactly.
    fn assert_fast_frame_keeps_precision<T: KinematicScalar>(one: T) {
        let integer = |value: i64| one.from_i64(value);
        let precision = one.get_precision();
        let unit = ((1 << 42) - 1) / 7;
        let momentum = ThreeMomentum::new(2 * unit, 3 * unit, 6 * unit).map(integer);
        let (energy, mass) = (integer((1 << 42) + 1), integer(1 << 22));
        let boost = Boost::from_momentum(&momentum, &mass).unwrap();

        // The spatial part is orthogonal to the frame, so no large terms cancel in the result.
        let particle = FourMomentum::from_args(7, 3, -2, 0).map(integer);
        let boosted_energy = energy * integer(7) / &mass;
        let shift = momentum * (integer(7) / &mass);
        let tolerance = boosted_energy.clone() * integer(2).pow_signed(3 - i64::from(precision));

        for (result, spatial) in [
            (
                boost.apply(&particle),
                particle.spatial.clone() + shift.clone(),
            ),
            (
                boost.apply_inverse(&particle),
                particle.spatial.clone() - shift,
            ),
        ] {
            let expected = FourMomentum::new(boosted_energy.clone().into(), spatial);
            for (component, expected) in result.into_iter().zip(expected) {
                assert!(
                    component.get_precision() + 4 >= precision,
                    "{component} has only {} of {precision} bits",
                    component.get_precision()
                );
                assert!(
                    (component.clone() - &expected).norm() <= tolerance,
                    "{component} != {expected}"
                );
            }
        }
    }

    #[test]
    fn boost_from_momentum_keeps_precision_in_fast_frames() {
        assert_fast_frame_keeps_precision(1.0);
        assert_fast_frame_keeps_precision(DoubleFloat::from(1.0));
        assert_fast_frame_keeps_precision(Float::with_val(200, 1));
    }

    #[test]
    fn boost_from_momentum_requires_a_timelike_frame() {
        let momentum = ThreeMomentum::new(3.0, 0.0, 0.0);
        let spacelike = FourMomentum::from_args(2.0, 3.0, 0.0, 0.0).mass();
        for mass in [0.0, -4.0, spacelike, f64::INFINITY] {
            assert_eq!(
                Boost::from_momentum(&momentum, &mass).unwrap_err(),
                BoostError::NotTimelike
            );
        }
        assert_eq!(
            Boost::from_momentum(&ThreeMomentum::new(f64::NAN, 0.0, 0.0), &4.0).unwrap_err(),
            BoostError::NonFinite
        );
    }

    #[test]
    fn rejects_lightlike_or_non_finite_boost_velocity() {
        assert_eq!(
            Boost::new(ThreeMomentum::new(1.0, 0.0, 0.0)).unwrap_err(),
            BoostError::Superluminal
        );
        assert_eq!(
            Boost::new(ThreeMomentum::new(f64::NAN, 0.0, 0.0)).unwrap_err(),
            BoostError::NonFinite
        );
    }

    #[test]
    fn deserialization_rejects_superluminal_boost_velocity() {
        let error = serde_json::from_str::<Boost<f64>>(r#"{"beta":{"px":1.0,"py":0.0,"pz":0.0}}"#)
            .unwrap_err();

        assert!(error.to_string().contains("|beta| < 1"));
    }

    #[test]
    fn serialization_keeps_fast_boosts_and_rejects_a_foreign_lorentz_factor() {
        let boost = Boost::from_momentum(&ThreeMomentum::new(0.0, 0.0, 1.0e9), &1.0).unwrap();
        let mut data = serde_json::to_value(&boost).unwrap();
        assert_eq!(
            serde_json::from_value::<Boost<f64>>(data.clone()).unwrap(),
            boost
        );

        for foreign in [2.0, -1.0e9] {
            data["gamma"] = foreign.into();
            let error = serde_json::from_value::<Boost<f64>>(data.clone()).unwrap_err();
            assert!(error.to_string().contains("does not match"));
        }

        // The velocity of a slow frame fixes its Lorentz factor to a few units.
        let velocity = ThreeMomentum::new(0.0, 0.0, 0.6);
        for (gamma, matches) in [(1.25, true), (1.250_000_000_000_1, false)] {
            let data = serde_json::json!({ "beta": velocity, "gamma": gamma });
            assert_eq!(serde_json::from_value::<Boost<f64>>(data).is_ok(), matches);
        }

        // `FixedFloat` panics on a division by zero.
        let fixed = |value| FixedFloat::<4>::try_from_f64(value).unwrap();
        let data = serde_json::json!({ "beta": velocity.map(fixed), "gamma": fixed(0.0) });
        assert!(serde_json::from_value::<Boost<FixedFloat<4>>>(data).is_err());

        // A zero with a single bit of precision does not weaken the check.
        let momentum = ThreeMomentum::new(Float::new(1), Float::new(1), Float::with_val(200, 3));
        let boost = Boost::from_momentum(&momentum, &Float::with_val(200, 4)).unwrap();
        let mut data = serde_json::to_value(&boost).unwrap();
        data["gamma"] = serde_json::to_value(Float::with_val(200, 2)).unwrap();
        assert!(serde_json::from_value::<Boost<Float>>(data).is_err());
    }

    #[test]
    fn deserialization_accepts_the_rounding_of_its_input() {
        // The least precise component limits how well velocity and Lorentz factor match.
        let momentum = ThreeMomentum::new(
            Float::with_val(24, 8),
            Float::with_val(200, 1),
            Float::with_val(200, 9),
        );
        let boost = Boost::from_momentum(&momentum, &Float::with_val(200, 3)).unwrap();
        let data = serde_json::to_value(&boost).unwrap();
        assert_eq!(serde_json::from_value::<Boost<Float>>(data).unwrap(), boost);

        // A text reader can miss the leading part of a `DoubleFloat` by one unit in the last place.
        let momentum = ThreeMomentum::new(1.0, 2.0, 3.0).map(DoubleFloat::from);
        let boost = Boost::from_momentum(&momentum, &DoubleFloat::from(4.0)).unwrap();
        let mut data = serde_json::to_value(&boost).unwrap();
        let leading = data["gamma"][0].as_f64().unwrap();
        data["gamma"][0] = leading.next_up().into();
        assert!(serde_json::from_value::<Boost<DoubleFloat>>(data).is_ok());
    }
}
