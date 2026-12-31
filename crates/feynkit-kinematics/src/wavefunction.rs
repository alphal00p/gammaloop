//! Numerical external states in GammaLoop's MadGraph phase convention.
//!
//! These are four-dimensional external vectors and chiral-basis spinors. The
//! dimension of internal Lorentz/Dirac algebra is a separate caller choice.
use std::array;
use std::cmp::Ordering;
use std::{fmt, str::FromStr};

use numerica::domains::float::Complex;
use thiserror::Error;

use crate::{Axis, FourMomentum, Helicity, KinematicScalar, Rotation, Sign, ThreeMomentum};

#[cfg(test)]
mod tests;

/// The existing scalar, vector and fermion external-state conventions.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum WavefunctionKind {
    Scalar,
    Epsilon,
    EpsilonBar,
    U,
    UBar,
    V,
    VBar,
}

impl WavefunctionKind {
    pub const fn bar(self) -> Self {
        match self {
            Self::Scalar => Self::Scalar,
            Self::Epsilon => Self::EpsilonBar,
            Self::EpsilonBar => Self::Epsilon,
            Self::U => Self::UBar,
            Self::UBar => Self::U,
            Self::V => Self::VBar,
            Self::VBar => Self::V,
        }
    }

    pub const fn is_spinor(self) -> bool {
        matches!(self, Self::U | Self::UBar | Self::V | Self::VBar)
    }

    pub const fn component_count(self) -> usize {
        if matches!(self, Self::Scalar) { 1 } else { 4 }
    }
}

impl fmt::Display for WavefunctionKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Scalar => "scalar",
            Self::Epsilon => "epsilon",
            Self::EpsilonBar => "epsilon_bar",
            Self::U => "u",
            Self::UBar => "u_bar",
            Self::V => "v",
            Self::VBar => "v_bar",
        })
    }
}

impl FromStr for WavefunctionKind {
    type Err = WavefunctionError;
    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value {
            "scalar" => Ok(Self::Scalar),
            "epsilon" => Ok(Self::Epsilon),
            "epsilon_bar" => Ok(Self::EpsilonBar),
            "u" => Ok(Self::U),
            "u_bar" => Ok(Self::UBar),
            "v" => Ok(Self::V),
            "v_bar" => Ok(Self::VBar),
            _ => Err(WavefunctionError::UnknownKind(value.into())),
        }
    }
}

#[derive(Clone, Debug, Error, Eq, PartialEq)]
pub enum WavefunctionError {
    #[error("unknown wavefunction kind '{0}'")]
    UnknownKind(String),
    #[error("{kind} requires {expected} components, received {actual}")]
    ComponentCount {
        kind: WavefunctionKind,
        expected: usize,
        actual: usize,
    },
    #[error("external momentum or wavefunction components are not finite")]
    NonFinite,
    #[error("{0} does not admit the requested helicity")]
    Helicity(WavefunctionKind),
    #[error("longitudinal polarization requires positive mass squared")]
    UndefinedLongitudinal,
}

/// Numerical components with their vector/spinor adjoint convention.
#[derive(Clone, Debug, PartialEq)]
pub struct Wavefunction<T: KinematicScalar> {
    kind: WavefunctionKind,
    components: Vec<Complex<T>>,
}

impl<T: KinematicScalar> Wavefunction<T> {
    /// Import a scalar factor or already constructed vector/spinor state.
    pub fn from_components(
        kind: WavefunctionKind,
        components: Vec<Complex<T>>,
    ) -> Result<Self, WavefunctionError> {
        if components.len() != kind.component_count() {
            return Err(WavefunctionError::ComponentCount {
                kind,
                expected: kind.component_count(),
                actual: components.len(),
            });
        }
        if components
            .iter()
            .any(|c| !c.re.is_finite() || !c.im.is_finite())
        {
            return Err(WavefunctionError::NonFinite);
        }
        Ok(Self { kind, components })
    }

    pub fn kind(&self) -> WavefunctionKind {
        self.kind
    }
    pub fn components(&self) -> &[Complex<T>] {
        &self.components
    }
    pub fn into_components(self) -> Vec<Complex<T>> {
        self.components
    }

    /// Complex conjugation for vectors/scalars; the chiral Dirac adjoint for spinors.
    pub fn bar(&self) -> Self {
        let mut components = self
            .components
            .iter()
            .map(Complex::conj)
            .collect::<Vec<_>>();
        if self.kind.is_spinor() {
            components.swap(0, 2);
            components.swap(1, 3);
        }
        Self {
            kind: self.kind.bar(),
            components,
        }
    }

    /// The state under an active spatial rotation of its event.
    ///
    /// Vectors rotate their spatial part. Both chiral blocks of a spinor
    /// transform with the rotation's SU(2) matrix, and adjoints with its
    /// complex conjugate.
    ///
    /// Returns an error if the rotated components are not finite.
    pub fn rotate(&self, rotation: &Rotation<T>) -> Result<Self, WavefunctionError> {
        let mut components = self.components.clone();
        match self.kind {
            WavefunctionKind::Scalar => {}
            WavefunctionKind::Epsilon | WavefunctionKind::EpsilonBar => {
                let part = |part: fn(&Complex<T>) -> T| {
                    rotation.rotate_three(&ThreeMomentum::new(
                        part(&components[1]),
                        part(&components[2]),
                        part(&components[3]),
                    ))
                };
                let (re, im) = (part(|c| c.re.clone()), part(|c| c.im.clone()));
                components[1] = Complex::new(re.px, im.px);
                components[2] = Complex::new(re.py, im.py);
                components[3] = Complex::new(re.pz, im.pz);
            }
            kind => {
                let mut matrix = spin_matrix(rotation, &components[0].re);
                if !matches!(kind, WavefunctionKind::U | WavefunctionKind::V) {
                    matrix = matrix.map(|row| row.map(|entry| entry.conj()));
                }
                for block in components.as_chunks_mut::<2>().0 {
                    let [a, b] = [block[0].clone(), block[1].clone()];
                    block[0] = matrix[0][0].clone() * a.clone() + matrix[0][1].clone() * b.clone();
                    block[1] = matrix[1][0].clone() * a + matrix[1][1].clone() * b;
                }
            }
        }
        Self::from_components(self.kind, components)
    }
}

type SpinMatrix<T> = [[Complex<T>; 2]; 2];

/// The SU(2) matrix `cos(t/2) - i sin(t/2) n.sigma` of a rotation by `t` about `n`.
fn axis_spin_matrix<T: KinematicScalar>(axis: Axis, cos: T, sin: T) -> SpinMatrix<T> {
    let zero = cos.zero();
    let c = |re: &T, im: &T| Complex::new(re.clone(), im.clone());
    let minus_sin = -sin.clone();
    match axis {
        Axis::X => [
            [c(&cos, &zero), c(&zero, &minus_sin)],
            [c(&zero, &minus_sin), c(&cos, &zero)],
        ],
        Axis::Y => [
            [c(&cos, &zero), c(&minus_sin, &zero)],
            [c(&sin, &zero), c(&cos, &zero)],
        ],
        Axis::Z => [
            [c(&cos, &minus_sin), c(&zero, &zero)],
            [c(&zero, &zero), c(&cos, &sin)],
        ],
    }
}

fn spin_matrix_product<T: KinematicScalar>(a: &SpinMatrix<T>, b: &SpinMatrix<T>) -> SpinMatrix<T> {
    array::from_fn(|i| {
        array::from_fn(|j| a[i][0].clone() * b[0][j].clone() + a[i][1].clone() * b[1][j].clone())
    })
}

/// The SU(2) matrix of a rotation, `Rz(gamma) Ry(beta) Rx(alpha)` for Euler
/// angles; `unit` supplies the scalar precision.
fn spin_matrix<T: KinematicScalar>(rotation: &Rotation<T>, unit: &T) -> SpinMatrix<T> {
    let about = |angle: &T, axis| {
        let half = angle.clone() / angle.from_usize(2);
        axis_spin_matrix(axis, half.cos(), half.sin())
    };
    match rotation {
        Rotation::Identity => axis_spin_matrix(Axis::Z, unit.one(), unit.zero()),
        Rotation::QuarterTurn { axis } => {
            let half = unit.from_usize(2).sqrt().inv();
            axis_spin_matrix(*axis, half.clone(), half)
        }
        Rotation::Euler { alpha, beta, gamma } => spin_matrix_product(
            &spin_matrix_product(&about(gamma, Axis::Z), &about(beta, Axis::Y)),
            &about(alpha, Axis::X),
        ),
    }
}

/// Scale `values` by one power of two that brings `largest`, their largest
/// magnitude, into `[2^-562, 2^512]` for `f64` and double-double values.
///
/// A double-double divides through the reciprocal of the divisor, which
/// overflows for a subnormal divisor and loses its lower half next to the
/// largest normal number. Scaling by `shift`, a power of two, is exact and
/// keeps every ratio of the values. Only the shifted values are multiplied,
/// so the test itself neither overflows nor underflows.
fn balanced<T: KinematicScalar, const N: usize>(values: [T; N], largest: &T, shift: &T) -> [T; N] {
    let inverse = shift.inv();
    if *largest < inverse {
        values.map(|value| value * shift)
    } else if largest > shift {
        values.map(|value| value * &inverse)
    } else {
        values
    }
}

/// A positive finite value as `(mantissa + residual * 2^-1074) * 2^exponent`,
/// so products and comparisons of values far outside the exponent range of the
/// scalar type neither overflow nor underflow.
///
/// The exponent is `floor(log2(value))`, so it orders values with different
/// exponents. Scaling by powers of two is exact for `f64` and arbitrary
/// precision. A double-double scaled down to `mantissa` rounds the subnormal
/// bits of its lower half once to the spacing `2^-1074`, which can take
/// `mantissa` to two. `residual` is the exact rest in units of that spacing,
/// at most one half, and stays the same under [`Self::shifted`]. Products are
/// rounded like any product of the scalar type, far above a residual, so they
/// have none.
#[derive(Clone, Debug)]
struct Binary<T> {
    mantissa: T,
    exponent: i64,
    residual: T,
}

/// The order of two values that are not NaN.
fn order<T: KinematicScalar>(a: &T, b: &T) -> Ordering {
    if a < b {
        Ordering::Less
    } else if a > b {
        Ordering::Greater
    } else {
        Ordering::Equal
    }
}

/// `value * 2^exponent` for `exponent` up to 1074, in two exact steps, if the
/// result is finite.
fn scaled_up<T: KinematicScalar>(value: T, exponent: u64) -> T {
    let two = value.from_usize(2);
    let half = exponent / 2;
    value * two.pow(half) * two.pow(exponent - half)
}

impl<T: KinematicScalar> Binary<T> {
    /// Split `value`, or `None` if it is not positive and finite.
    ///
    /// It is scaled by `2^256` and `2^16` towards one, then halved or doubled,
    /// which is exact unless the value is scaled down. No step leaves the
    /// normal range of its upper half. A value of a type with the exponent
    /// range of binary64 that is scaled down is then scaled again from the
    /// start, by `2^-exponent` at once, and its residual kept.
    fn of(value: &T) -> Option<Self> {
        let zero = value.zero();
        if !value.is_finite() || *value <= zero {
            return None;
        }
        let two = value.from_usize(2);
        let mut binary = Self {
            mantissa: value.clone(),
            exponent: 0,
            residual: zero,
        };
        for (power, bits) in [(256, 256), (16, 16)] {
            let up = two.pow(power);
            let down = up.inv();
            while binary.mantissa >= up {
                binary.mantissa *= &down;
                binary.exponent += bits;
            }
            while binary.mantissa < down {
                binary.mantissa *= &up;
                binary.exponent -= bits;
            }
        }
        let mut binary = binary.normalized();
        if subnormal_spacing(value).is_some() && binary.exponent > 0 {
            // The upper half is scaled exactly, so the exponent is at most
            // one too large, where dropped bits of a negative lower half left
            // a mantissa of one.
            if *value < two.pow(binary.exponent.unsigned_abs()) {
                binary.exponent -= 1;
            }
            let exponent = binary.exponent.unsigned_abs();
            // `2^-exponent` is a power of two of binary64, at worst the
            // subnormal `2^-1023`, so the lower half is rounded once.
            let half = two.inv();
            let shift = half.pow(exponent / 2) * half.pow(exponent - exponent / 2);
            let mantissa = value.clone() * shift;
            // A mantissa of two needs a value within a spacing of
            // `2^(exponent + 1)`, so not at exponent 1023, and this does not
            // overflow.
            let kept = mantissa.clone() * two.pow(exponent);
            // The upper halves agree, so the difference is exact.
            let residual = scaled_up(value.clone() - kept, 1074 - exponent);
            binary.mantissa = mantissa;
            binary.residual = residual;
        }
        Some(binary)
    }

    /// Bring a positive mantissa into `[1, 2)` by halving and doubling.
    fn normalized(mut self) -> Self {
        let one = self.mantissa.one();
        let two = self.mantissa.from_usize(2);
        let half = two.inv();
        while self.mantissa >= two {
            self.mantissa *= &half;
            self.exponent += 1;
        }
        while self.mantissa < one {
            self.mantissa *= &two;
            self.exponent -= 1;
        }
        self
    }

    /// A rounded product `mantissa * 2^exponent`, without a residual.
    fn rounded(mantissa: T, exponent: i64) -> Self {
        Self {
            residual: mantissa.zero(),
            mantissa,
            exponent,
        }
        .normalized()
    }

    /// The product with `factor`, a positive value of moderate size.
    fn times(&self, factor: &T) -> Self {
        Self::rounded(self.mantissa.clone() * factor, self.exponent)
    }

    /// The product with another split value.
    fn product(&self, other: &Self) -> Self {
        Self::rounded(
            self.mantissa.clone() * &other.mantissa,
            self.exponent + other.exponent,
        )
    }

    /// The product with `2^exponent`, which is exact.
    fn shifted(&self, exponent: i64) -> Self {
        Self {
            mantissa: self.mantissa.clone(),
            exponent: self.exponent + exponent,
            residual: self.residual.clone(),
        }
    }

    /// The order of two split values.
    ///
    /// Within an exponent, a mantissa is the value rounded once to the
    /// spacing `2^-1074`, which never reverses an order, and the residual is
    /// the rest, of at most half a spacing. A product has no residual. So a
    /// smaller mantissa is a smaller value, also after shifts that rounded
    /// the values at different exponents, and equal mantissas are ordered by
    /// their residuals.
    fn compare(&self, other: &Self) -> Ordering {
        self.exponent
            .cmp(&other.exponent)
            .then_with(|| order(&self.mantissa, &other.mantissa))
            .then_with(|| order(&self.residual, &other.residual))
    }

    /// Whether this value is at most `other`.
    fn is_at_most(&self, other: &Self) -> bool {
        self.compare(other) != Ordering::Greater
    }
}

/// `cos(phi)` and `sin(phi)` of a momentum off the z axis.
#[derive(Clone, Debug)]
struct Azimuth<T> {
    cos: T,
    sin: T,
}

/// The direction of a nonzero spatial momentum, with its scale removed.
///
/// No component is squared or inverted outside a balanced exponent range, so
/// tiny, subnormal and huge momenta keep their direction in every precision.
#[derive(Clone, Debug)]
struct Direction<T> {
    /// `max(|p_x|, |p_y|)`.
    in_plane: T,
    /// The larger of `in_plane` and `|p_z|`.
    scale: T,
    /// `p_T / in_plane`, between one and `sqrt(2)`, and zero on the z axis.
    radius: T,
    /// `p_T / scale`.
    transverse: T,
    /// `p_z / scale`.
    longitudinal: T,
    /// `|p| / scale`, between one and `sqrt(3)`.
    norm: T,
    /// Absent on the z axis.
    azimuth: Option<Azimuth<T>>,
}

/// The larger of two finite values.
fn larger<T: KinematicScalar>(a: T, b: T) -> T {
    if a > b { a } else { b }
}

/// A NaN in the precision of a momentum with a component that is not finite.
fn not_a_number<T: KinematicScalar>(momentum: &ThreeMomentum<T>) -> T {
    (momentum.px.clone() + &momentum.py + &momentum.pz) * momentum.pz.zero()
}

impl<T: KinematicScalar> Direction<T> {
    /// The direction of `momentum`, or `None` if it is zero.
    ///
    /// Returns an error if a component is not finite.
    fn of(momentum: &ThreeMomentum<T>) -> Result<Option<Self>, WavefunctionError> {
        if momentum.components().iter().any(|x| !x.is_finite()) {
            return Err(WavefunctionError::NonFinite);
        }
        let zero = momentum.pz.zero();
        let in_plane = larger(momentum.px.norm(), momentum.py.norm());
        let scale = larger(in_plane.clone(), momentum.pz.norm());
        if scale == zero {
            return Ok(None);
        }
        let shift = scale.from_usize(2).pow(512);
        let (azimuth, radius) = if in_plane == zero {
            (None, zero)
        } else {
            // The larger of x and y is one, so no square underflows.
            let [x, y, divisor] = balanced(
                [momentum.px.clone(), momentum.py.clone(), in_plane.clone()],
                &in_plane,
                &shift,
            );
            let (x, y) = (x / &divisor, y / divisor);
            let radius = (x.clone() * &x + y.clone() * &y).sqrt();
            let azimuth = Azimuth {
                cos: x / &radius,
                sin: y / &radius,
            };
            (Some(azimuth), radius)
        };
        let [transverse, pz, divisor] = balanced(
            [in_plane.clone(), momentum.pz.clone(), scale.clone()],
            &scale,
            &shift,
        );
        let transverse = transverse / &divisor * &radius;
        let longitudinal = pz / divisor;
        let norm = (transverse.clone() * &transverse + longitudinal.clone() * &longitudinal).sqrt();
        Ok(Some(Self {
            in_plane,
            radius,
            scale,
            transverse,
            longitudinal,
            norm,
            azimuth,
        }))
    }

    /// Whether `momentum`, of this direction, lies on the z axis up to the
    /// rounding noise that undoing `rotations` leaves in `p_x` and `p_y`.
    ///
    /// The noise is 16 units in the last place of `|p|` per unit of tilt.
    /// For `f64` and double-doubles it is also up to 16 subnormal spacings per
    /// tilting step that reaches the subnormal range, if `p_x` and `p_y` are
    /// smaller than `|p_z|` and within two spacings per step of those of the
    /// same round trip of `(0, 0, p_z)`. Only `p_x` and `p_y` that the rotations
    /// do not keep exactly, as marked in `kept`, are matched: a kept component
    /// is no noise, and only the others are zeroed. A momentum without `p_z`
    /// has nothing to leak, and angles that are not finite give no tilt. The
    /// products are split into powers of two, so none of them under- or
    /// overflows.
    fn is_rotation_noise(
        &self,
        momentum: &ThreeMomentum<T>,
        rotations: &[Rotation<T>],
        kept: [bool; 2],
    ) -> bool {
        let zero = momentum.pz.zero();
        let along = momentum.pz.norm();
        let (Some(in_plane), Some(binary_along), Some(scale)) = (
            Binary::of(&self.in_plane),
            Binary::of(&along),
            Binary::of(&self.scale),
        ) else {
            return false;
        };
        let spacing = subnormal_spacing(&self.scale);
        let Some(tilt) = Tilt::of(rotations, &binary_along, spacing.as_ref()) else {
            return false;
        };
        let Some(weight) = Binary::of(&tilt.weight) else {
            return false;
        };
        // p_T <= 16 * weight * 2^-precision * |p|.
        let precision = i64::from(self.norm.get_precision());
        let noise = weight
            .product(&scale)
            .times(&self.norm)
            .shifted(4 - precision);
        if in_plane.times(&self.radius).is_at_most(&noise) {
            return true;
        }
        let steps = tilt.subnormal_steps;
        let Some(spacing) = spacing.filter(|_| steps > 0) else {
            return false;
        };
        if self.in_plane >= along || self.in_plane > spacing.from_usize(16 * steps) * &spacing {
            return false;
        }
        let on_axis = ThreeMomentum::new(zero.clone(), zero, momentum.pz.clone());
        let turned = rotations
            .iter()
            .fold(on_axis, |p, rotation| rotation.rotate_three(&p));
        let echo = rotations
            .iter()
            .rev()
            .fold(turned, |p, rotation| rotation.inverse_rotate_three(&p));
        let tolerance = spacing.from_usize(2 * steps) * spacing;
        let [keep_x, keep_y] = kept;
        (keep_x || (momentum.px.clone() - echo.px).norm() <= tolerance)
            && (keep_y || (momentum.py.clone() - echo.py).norm() <= tolerance)
    }
}

/// The spacing `2^-1074` of subnormal values, for a type that has the exponent
/// range of binary64, like `f64` and double-doubles.
fn subnormal_spacing<T: KinematicScalar>(like: &T) -> Option<T> {
    let half = like.from_usize(2).inv();
    // Both factors are normal, so their product is exact.
    let spacing = half.pow(537) * half.pow(537);
    (!spacing.is_zero() && (spacing.clone() * half).is_zero()).then_some(spacing)
}

/// The index of the largest component of a finite vector.
fn dominant<T: KinematicScalar>(vector: &[T; 3]) -> usize {
    (1..3).fold(0, |best, i| {
        if vector[i].norm() > vector[best].norm() {
            i
        } else {
            best
        }
    })
}

/// The larger magnitude of the two components besides the largest one.
fn off_axis<T: KinematicScalar>(vector: &[T; 3]) -> T {
    let axis = dominant(vector);
    (0..3)
        .filter(|&i| i != axis)
        .map(|i| vector[i].norm())
        .fold(vector[0].zero(), larger)
}

/// `vector` turned about the coordinate axis `axis` by the angle with `cos`
/// and `sin`.
fn turn_about<T: KinematicScalar>(vector: &[T; 3], axis: Axis, cos: &T, sin: &T) -> [T; 3] {
    let turn = |a: &T, b: &T| {
        (
            cos.clone() * a - sin.clone() * b,
            sin.clone() * a + cos.clone() * b,
        )
    };
    let [x, y, z] = vector;
    match axis {
        Axis::X => {
            let (y, z) = turn(y, z);
            [x.clone(), y, z]
        }
        Axis::Y => {
            let (z, x) = turn(z, x);
            [x, y.clone(), z]
        }
        Axis::Z => {
            let (x, y) = turn(x, y);
            [x, y, z.clone()]
        }
    }
}

/// How far rotations move the image of the z axis, which bounds the rounding
/// noise that they and their inverses leave transverse to a momentum on it.
#[derive(Clone, Debug)]
struct Tilt<T> {
    /// One per elementary rotation that changes the coordinate axis nearest to
    /// the image, and otherwise the larger off-axis component of the image
    /// before and after it.
    weight: T,
    /// Elementary rotations before or after which the image of a momentum of
    /// the given scale on the z axis is off its axis by at least half the
    /// given subnormal spacing.
    subnormal_steps: usize,
}

impl<T: KinematicScalar> Tilt<T> {
    /// The tilt of `rotations` for a momentum with `|p_z| = along`, or `None`
    /// if an angle is not finite.
    ///
    /// Each Euler rotation is followed through `Rx(alpha)`, `Ry(beta)` and
    /// `Rz(gamma)`. Identities and quarter turns are exact. A step can round a
    /// momentum on the z axis to the subnormal spacing `subnormal` where the
    /// image has an off-axis component of at least half a spacing at `along`,
    /// before or after it. This includes the sine or cosine of a turn that
    /// moves the image off its axis, and off-axis components that a turn about
    /// the axis combines. A turn about an image on its axis, or by `pi/2` with
    /// a cosine below that, is exact.
    fn of(rotations: &[Rotation<T>], along: &Binary<T>, subnormal: Option<&T>) -> Option<Self> {
        let zero = along.mantissa.zero();
        let half_spacing = subnormal
            .and_then(Binary::of)
            .map(|spacing| spacing.shifted(-1));
        let reaches = |factor: &T| {
            half_spacing.as_ref().is_some_and(|half_spacing| {
                Binary::of(factor)
                    .is_some_and(|factor| half_spacing.is_at_most(&factor.product(along)))
            })
        };
        let mut image = [zero.clone(), zero.clone(), zero.one()];
        let mut tilt = Self {
            weight: zero,
            subnormal_steps: 0,
        };
        for rotation in rotations {
            let Rotation::Euler { alpha, beta, gamma } = rotation else {
                let [x, y, z] = image;
                let turned = rotation.rotate_three(&ThreeMomentum::new(x, y, z));
                image = [turned.px, turned.py, turned.pz];
                continue;
            };
            for (angle, axis) in [(alpha, Axis::X), (beta, Axis::Y), (gamma, Axis::Z)] {
                if !angle.is_finite() {
                    return None;
                }
                if angle.is_zero() {
                    continue;
                }
                let turned = turn_about(&image, axis, &angle.cos(), &angle.sin());
                let off = larger(off_axis(&image), off_axis(&turned));
                if reaches(&off) {
                    tilt.subnormal_steps += 1;
                }
                tilt.weight += if dominant(&turned) == dominant(&image) {
                    off
                } else {
                    along.mantissa.one()
                };
                image = turned;
            }
        }
        Some(tilt)
    }
}

/// The axis that a quarter turn about `turn` takes the coordinate axis `axis` to.
fn quarter_turn_image(axis: Axis, turn: Axis) -> Axis {
    match (axis, turn) {
        _ if axis == turn => axis,
        (Axis::X, Axis::Y) | (Axis::Y, Axis::X) => Axis::Z,
        (Axis::X, Axis::Z) | (Axis::Z, Axis::X) => Axis::Y,
        _ => Axis::X,
    }
}

/// Whether `rotations` and their inverses keep the component along `axis`
/// exactly.
///
/// Identities and quarter turns move a coordinate axis onto another exactly,
/// and an Euler rotation keeps it if all its nonzero angles turn about its
/// current image. Then neither direction mixes other components into it, and
/// a nonzero component along `axis` after undoing the rotations is not noise.
fn keeps_axis<T: KinematicScalar>(rotations: &[Rotation<T>], axis: Axis) -> bool {
    let mut image = axis;
    for rotation in rotations {
        match rotation {
            Rotation::Identity => {}
            Rotation::QuarterTurn { axis: turn } => image = quarter_turn_image(image, *turn),
            Rotation::Euler { alpha, beta, gamma } => {
                let keeps = [(alpha, Axis::X), (beta, Axis::Y), (gamma, Axis::Z)]
                    .into_iter()
                    .all(|(angle, about)| about == image || angle.is_zero());
                if !keeps {
                    return false;
                }
            }
        }
    }
    true
}

impl<T: KinematicScalar> FourMomentum<T> {
    /// GammaLoop's two real transverse basis vectors, in `(E,x,y,z)` order.
    ///
    /// The beam-axis branches and phases are inherited from its HELAS/MadGraph
    /// implementation. This basis also fixes the convention at zero momentum.
    /// A momentum that is not finite gives NaN vectors.
    pub fn transverse_basis(&self) -> [[T; 4]; 2] {
        let zero = self.spatial.pz.zero();
        let one = zero.one();
        match Direction::of(&self.spatial) {
            Ok(Some(Direction {
                transverse,
                longitudinal,
                norm,
                azimuth: Some(Azimuth { cos, sin }),
                ..
            })) => {
                let sin_theta = transverse / &norm;
                let cos_theta = longitudinal / norm;
                [
                    [
                        zero.clone(),
                        cos_theta.clone() * &cos,
                        cos_theta * &sin,
                        -sin_theta,
                    ],
                    [zero.clone(), -sin, cos, zero],
                ]
            }
            Ok(_) => [
                [zero.clone(), one.clone(), zero.clone(), zero.clone()],
                [
                    zero.clone(),
                    zero.clone(),
                    if self.spatial.pz > zero { one } else { -one },
                    zero,
                ],
            ],
            Err(_) => {
                let invalid = not_a_number(&self.spatial);
                array::from_fn(|_| array::from_fn(|_| invalid.clone()))
            }
        }
    }

    /// The two-component helicity spinor used by both `u` and `v`.
    ///
    /// The larger of `cos(theta/2)` and `sin(theta/2)` is the square root of
    /// `(|p| + |p_z|) / (2|p|)`, and the smaller follows from it and `p_T`. No
    /// difference of `|p|` and `|p_z|` cancels, so the azimuth is kept next to
    /// the negative z axis. The momentum is scaled first, so tiny, subnormal
    /// and huge components keep the state in every precision. A momentum that
    /// is not finite gives a NaN spinor.
    pub fn helicity_spinor(&self, helicity: Sign) -> [Complex<T>; 2] {
        let zero = self.temporal.value.zero();
        let direction = match Direction::of(&self.spatial) {
            Ok(direction) => direction
                .filter(|direction| direction.azimuth.is_some() || direction.longitudinal > zero),
            Err(_) => {
                let invalid = not_a_number(&self.spatial);
                let invalid = Complex::new(invalid.clone(), invalid);
                return [invalid.clone(), invalid];
            }
        };
        // At rest and on the negative z axis.
        let Some(Direction {
            transverse,
            longitudinal,
            norm,
            azimuth,
            ..
        }) = direction
        else {
            let z = Complex::new(zero.clone(), zero);
            let one = z.one();
            return match helicity {
                Sign::Positive => [z, -one],
                Sign::Negative => [one, z],
            };
        };
        let sum = norm.clone() + longitudinal.norm();
        let major = (sum.clone() / (norm.from_usize(2) * norm)).sqrt();
        let minor = transverse * &major / sum;
        let (cosine, sine) = if longitudinal < zero {
            (minor, major)
        } else {
            (major, minor)
        };
        let Azimuth { cos, sin } = azimuth.unwrap_or_else(|| Azimuth {
            cos: zero.one(),
            sin: zero.clone(),
        });
        let mut xi = [
            Complex::new(cosine, zero),
            Complex::new(cos * &sine, sin * sine),
        ];
        if helicity == Sign::Negative {
            xi.swap(0, 1);
            xi[0].re = -xi[0].re.clone();
        }
        xi
    }

    /// GammaLoop's principal square root of `E ± |p|`.
    pub fn spinor_energy_factor(&self, sign: Sign) -> Complex<T> {
        let p = self.spatial.norm();
        let value = self.temporal.value.clone() + if sign == Sign::Positive { p } else { -p };
        if value > value.zero() {
            Complex::new(value.sqrt(), value.zero())
        } else {
            Complex::new(value.zero(), (-value).sqrt())
        }
    }

    /// Construct one fixed external state, without averaging or summing helicities.
    ///
    /// Vectors use signature `+---`. Fermions use GammaLoop's chiral gamma-matrix
    /// basis and MadGraph phases, including the negative-z axis limit. All states
    /// are four-dimensional; keep the internal regulator dimension separately.
    /// Longitudinal states require positive mass squared. At zero spatial
    /// momentum the longitudinal state is HELAS's rest-frame `(0,0,0,1)`, the
    /// `|p| -> 0` limit of the moving state for momentum along `+z`.
    pub fn wavefunction(
        &self,
        kind: WavefunctionKind,
        helicity: Helicity,
    ) -> Result<Wavefunction<T>, WavefunctionError> {
        if [
            &self.temporal.value,
            &self.spatial.px,
            &self.spatial.py,
            &self.spatial.pz,
        ]
        .iter()
        .any(|x| !x.is_finite())
        {
            return Err(WavefunctionError::NonFinite);
        }
        if matches!(
            kind,
            WavefunctionKind::EpsilonBar | WavefunctionKind::UBar | WavefunctionKind::VBar
        ) {
            return Ok(self.wavefunction(kind.bar(), helicity)?.bar());
        }
        let zero = self.temporal.value.zero();
        let components = match kind {
            WavefunctionKind::Scalar => {
                if !helicity.is_zero() {
                    return Err(WavefunctionError::Helicity(kind));
                }
                vec![Complex::new(self.temporal.value.one(), zero)]
            }
            WavefunctionKind::Epsilon if helicity.is_zero() => {
                let mass2 = self.mass_squared();
                if mass2 <= zero {
                    return Err(WavefunctionError::UndefinedLongitudinal);
                }
                // A tiny nonzero momentum still fixes a longitudinal axis.
                let components = match Direction::of(&self.spatial)? {
                    None => [zero.clone(), zero.clone(), zero.clone(), zero.one()],
                    Some(Direction {
                        scale,
                        transverse,
                        longitudinal,
                        norm,
                        azimuth,
                        ..
                    }) => {
                        let mass = mass2.sqrt();
                        let energy_over_mass = self.temporal.value.clone() / &mass;
                        let along = |part: T| part / &norm * &energy_over_mass;
                        let (x, y) = match azimuth {
                            Some(Azimuth { cos, sin }) => {
                                (along(transverse.clone() * cos), along(transverse * sin))
                            }
                            None => (zero.clone(), zero.clone()),
                        };
                        let z = along(longitudinal);
                        [scale * &norm / mass, x, y, z]
                    }
                };
                components
                    .into_iter()
                    .map(|x| Complex::new(x, zero.clone()))
                    .collect()
            }
            WavefunctionKind::Epsilon => {
                let [a, b] = self.transverse_basis();
                let scale = self.temporal.value.from_usize(2).sqrt().inv();
                a.into_iter()
                    .zip(b)
                    .map(|(a, b)| {
                        Complex::new(
                            (if helicity.is_plus() { -a } else { a }) * scale.clone(),
                            -b * scale.clone(),
                        )
                    })
                    .collect()
            }
            WavefunctionKind::U | WavefunctionKind::V => {
                let sign = if helicity.is_plus() {
                    Sign::Positive
                } else if helicity.is_minus() {
                    Sign::Negative
                } else {
                    return Err(WavefunctionError::Helicity(kind));
                };
                let xi = self.helicity_spinor(if kind == WavefunctionKind::U {
                    sign
                } else {
                    -sign
                });
                let (lower, upper) = if kind == WavefunctionKind::U {
                    (
                        self.spinor_energy_factor(-sign),
                        self.spinor_energy_factor(sign),
                    )
                } else {
                    let a = self.spinor_energy_factor(sign);
                    let b = self.spinor_energy_factor(-sign);
                    if sign == Sign::Positive {
                        (-a, b)
                    } else {
                        (a, -b)
                    }
                };
                vec![
                    lower.clone() * xi[0].clone(),
                    lower * xi[1].clone(),
                    upper.clone() * xi[0].clone(),
                    upper * xi[1].clone(),
                ]
            }
            _ => unreachable!("adjoints returned above"),
        };
        Wavefunction::from_components(kind, components)
    }

    /// The external state of this momentum after active rotations of its event.
    ///
    /// `rotations` were applied to the event in order and `self` is the rotated
    /// momentum. The result is the state of the unrotated momentum transformed
    /// by each rotation, so a state at rest keeps its rotated quantization axis.
    /// For a moving state it differs from [`Self::wavefunction`] of the rotated
    /// momentum only by a phase.
    ///
    /// Undoing the rotations leaves rounding noise where a rotation tilts the
    /// z axis. A transverse momentum within 16 units in the last place of `|p|`
    /// per unit of tilt is then taken as zero, so a momentum on the z axis
    /// keeps the phase of its transverse or spinor state. For `f64` and
    /// double-doubles, so is one below `|p_z|` within 16 subnormal spacings per
    /// tilting step that reaches the subnormal range, if it matches the same
    /// round trip of `(0, 0, p_z)` within two spacings per step. A `p_x` or
    /// `p_y` that the rotations keep exactly is no noise and stays, and only
    /// the other component is zeroed. Longitudinal states have no such phase
    /// and are kept, as are momenta without `p_z` and states with a component
    /// or angle that is not finite.
    pub fn wavefunction_after_rotations(
        &self,
        kind: WavefunctionKind,
        helicity: Helicity,
        rotations: &[Rotation<T>],
    ) -> Result<Wavefunction<T>, WavefunctionError> {
        let mut reference = rotations
            .iter()
            .rev()
            .fold(self.clone(), |p, rotation| rotation.inverse_rotate_four(&p));
        // Rounding must not give a momentum on the z axis an azimuth.
        let kept = [Axis::X, Axis::Y].map(|axis| keeps_axis(rotations, axis));
        if !helicity.is_zero()
            && kept.contains(&false)
            && let Ok(Some(direction)) = Direction::of(&reference.spatial)
            && direction.is_rotation_noise(&reference.spatial, rotations, kept)
        {
            // Not the zero of p_x or p_y: `Float` gives it the few bits of the noise.
            let zero = direction.norm.zero();
            let [keep_x, keep_y] = kept;
            if !keep_x {
                reference.spatial.px = zero.clone();
            }
            if !keep_y {
                reference.spatial.py = zero;
            }
        }
        rotations.iter().try_fold(
            reference.wavefunction(kind, helicity)?,
            |state, rotation| state.rotate(rotation),
        )
    }
}
