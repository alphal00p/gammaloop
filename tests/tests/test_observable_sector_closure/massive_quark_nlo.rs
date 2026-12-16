//! Exact `O(alpha_s)` angular distribution of the top in `e+ e- -> Z -> t t~ (g)`.
//!
//! The vector and axial currents of a massive quark pair produce the top, at an angle `theta`
//! to the electron, with
//! `d sigma / d cos = T (1 + cos^2) + L (1 - cos^2) + 2 P cos`. `T` and `L` have
//! vector-vector and axial-axial parts, and the parity-odd `P` interferes the two currents.
//!
//! - The inclusive vector and axial rates are the closed forms of Källén-Sabry/Schwinger and of
//!   Jersák, Laermann and Zerwas, Phys. Rev. D 25 (1982) 1218.
//! - The separate structures, and with them the forward-backward asymmetry about the top axis
//!   (Arbuzov, Bardin and Leike, Mod. Phys. Lett. A 7 (1992) 2029), differ from the vector rate
//!   by infrared-finite terms: the Pauli form factor and the difference of the `t t~ g` tensors.
//!   The antitop energy is integrated analytically and the top energy by Gauss-Legendre
//!   quadrature, to better than `1e-7` for `beta >= 0.5`. Cancellations at the soft and
//!   threshold ends limit smaller velocities.
//!
//! The top mass is on shell and `gamma_5` anticommutes, so the axial current is the physical
//! non-singlet one. Nothing here uses GammaLoop.

use std::array;
use std::f64::consts::PI;
use std::ops::{Add, Mul};

const QUARK_CASIMIR: f64 = 4.0 / 3.0;
const COLORS: f64 = 3.0;
const GEV_SQUARED_TO_PICOBARN: f64 = 3.89379372171859372125651613062e8;

/// `T (1 + x^2) + L (1 - x^2) + 2 P x` in `x = cos theta`.
#[derive(Clone, Copy, Debug)]
pub struct AngularDistribution {
    transverse: f64,
    longitudinal: f64,
    parity_odd: f64,
}

impl AngularDistribution {
    /// The integral over `[lower, upper]`.
    pub fn bin(&self, lower: f64, upper: f64) -> f64 {
        let primitive = |x: f64| {
            self.transverse * (x + x.powi(3) / 3.0)
                + self.longitudinal * (x - x.powi(3) / 3.0)
                + self.parity_odd * x * x
        };
        primitive(upper) - primitive(lower)
    }

    /// The total rate `D = F + B`.
    pub fn inclusive(&self) -> f64 {
        self.bin(-1.0, 1.0)
    }

    /// The odd rate `N = F - B`.
    pub fn forward_minus_backward(&self) -> f64 {
        self.bin(0.0, 1.0) - self.bin(-1.0, 0.0)
    }
}

impl Add for AngularDistribution {
    type Output = Self;

    fn add(self, other: Self) -> Self {
        Self {
            transverse: self.transverse + other.transverse,
            longitudinal: self.longitudinal + other.longitudinal,
            parity_odd: self.parity_odd + other.parity_odd,
        }
    }
}

impl Mul<f64> for AngularDistribution {
    type Output = Self;

    fn mul(self, factor: f64) -> Self {
        Self {
            transverse: self.transverse * factor,
            longitudinal: self.longitudinal * factor,
            parity_odd: self.parity_odd * factor,
        }
    }
}

/// The structure functions of unit vector and axial couplings, times the two-body phase space
/// factor `beta`. The Born values are `1`, `1 - beta^2`, `beta^2`, `0` and `beta`.
#[derive(Clone, Copy, Debug)]
struct CurrentStructures {
    vector_transverse: f64,
    vector_longitudinal: f64,
    axial_transverse: f64,
    axial_longitudinal: f64,
    interference: f64,
}

impl CurrentStructures {
    fn from_array(values: [f64; 5]) -> Self {
        let [
            vector_transverse,
            vector_longitudinal,
            axial_transverse,
            axial_longitudinal,
            interference,
        ] = values;
        Self {
            vector_transverse,
            vector_longitudinal,
            axial_transverse,
            axial_longitudinal,
            interference,
        }
    }

    fn to_array(self) -> [f64; 5] {
        [
            self.vector_transverse,
            self.vector_longitudinal,
            self.axial_transverse,
            self.axial_longitudinal,
            self.interference,
        ]
    }

    fn born(beta: f64) -> Self {
        Self::from_array([
            beta,
            beta * (1.0 - beta * beta),
            beta.powi(3),
            0.0,
            beta * beta,
        ])
    }

    /// The derivative of [`Self::born`] with respect to the logarithm of the quark mass, at fixed
    /// energy: `d beta / d ln m = -(1 - beta^2) / beta`.
    fn born_mass_derivative(beta: f64) -> Self {
        let beta_slope = -(1.0 - beta * beta) / beta;
        Self::from_array(
            [
                1.0,
                1.0 - 3.0 * beta * beta,
                3.0 * beta * beta,
                0.0,
                2.0 * beta,
            ]
            .map(|derivative| derivative * beta_slope),
        )
    }

    /// The total vector rate, up to a factor `4/3`.
    fn vector_rate(&self) -> f64 {
        2.0 * self.vector_transverse + self.vector_longitudinal
    }

    /// The total axial rate, up to a factor `4/3`.
    fn axial_rate(&self) -> f64 {
        2.0 * self.axial_transverse + self.axial_longitudinal
    }

    /// The `O(alpha_s)` correction for an on-shell mass, in units of `C_F alpha_s / pi`.
    fn on_shell_correction(beta: f64) -> Self {
        let born = Self::born(beta);
        let mass_ratio = (1.0 - beta * beta).sqrt() / 2.0;
        // Re F_2 in units of C_F alpha_s / pi. The transverse vector, longitudinal vector and
        // axial amplitudes are F_1 + F_2, F_1 + F_2 / (1 - beta^2) and F_1 - F_2 times Born.
        let pauli = (1.0 - beta * beta) / (4.0 * beta) * ((1.0 - beta) / (1.0 + beta)).ln();
        let without_dirac_form_factor = Self::from_array([
            2.0 * pauli * born.vector_transverse,
            2.0 * pauli / (1.0 - beta * beta) * born.vector_longitudinal,
            -2.0 * pauli * born.axial_transverse,
            0.0,
            0.0,
        ]);

        // F_1 and the soft gluons multiply the Born structures by one common factor, which the
        // closed vector rate fixes. Only infrared-finite differences are left to integrate.
        let common =
            vector_rate_factor(beta) - without_dirac_form_factor.vector_rate() / born.vector_rate();
        let subtracted_emission = |log_t: f64| {
            // x_1 = 2 E_t / sqrt(s) = (m / sqrt(s)) (t + 1 / t) rationalizes the top momentum.
            let t = log_t.exp();
            let emission = Self::gluon_emission(mass_ratio * (t + 1.0 / t), mass_ratio);
            let soft = emission.vector_rate() / born.vector_rate();
            let jacobian = mass_ratio * (1.0 / t - t);
            let emission = emission.to_array();
            let born = born.to_array();
            array::from_fn(|index| (emission[index] - soft * born[index]) * jacobian)
        };
        let emission = integrate(
            subtracted_emission,
            ((1.0 - beta) / (2.0 * mass_ratio)).ln(),
            0.0,
        );

        let born = born.to_array();
        let virtual_part = without_dirac_form_factor.to_array();
        Self::from_array(array::from_fn(|index| {
            common * born[index] + virtual_part[index] + emission[index]
        }))
    }

    /// The `t t~ g` structures at the top energy fraction `x_1`, integrated over the antitop
    /// energy fraction `x_2`, in units of `C_F alpha_s / pi`.
    fn gluon_emission(x1: f64, mass_ratio: f64) -> Self {
        let mass_squared = mass_ratio * mass_ratio;
        let recoil_squared = 1.0 - x1 + mass_squared;
        let center = (2.0 - x1) * (recoil_squared + mass_squared) / (2.0 * recoil_squared);
        let half_width = (x1 * x1 / 4.0 - mass_squared).sqrt() * (1.0 - x1) / recoil_squared;
        let (lower, upper) = (center - half_width, center + half_width);

        // The tensors are linear in 1, x_2, d_1 and d_1^2, with d_1 = 1 / (1 - x_2).
        let tensor = |x2, d1| Self::gluon_emission_tensor(x1, x2, d1, mass_ratio);
        let constant = tensor(0.0, 0.0);
        let with_x2 = tensor(1.0, 0.0);
        let with_d1 = tensor(0.0, 1.0);
        let with_minus_d1 = tensor(0.0, -1.0);
        let moments = [
            upper - lower,
            (upper * upper - lower * lower) / 2.0,
            ((1.0 - lower) / (1.0 - upper)).ln(),
            (1.0 - upper).recip() - (1.0 - lower).recip(),
        ];
        Self::from_array(array::from_fn(|index| {
            let coefficients = [
                constant[index],
                with_x2[index] - constant[index],
                (with_d1[index] - with_minus_d1[index]) / 2.0,
                (with_d1[index] + with_minus_d1[index]) / 2.0 - constant[index],
            ];
            coefficients
                .iter()
                .zip(moments)
                .map(|(coefficient, moment)| coefficient * moment)
                .sum::<f64>()
                / 8.0
        }))
    }

    /// The squared `t t~ g` amplitude projected on the top axis, for `s = 1`.
    ///
    /// Each `metric`, `top_top`, `top_total` and `total_total` contracts the hadronic tensor with
    /// `g`, `p_t p_t`, the symmetrized `p_t q` and `q q`; `levi_civita` contracts the interference
    /// with `epsilon(mu, nu, q, p_t)`. The traces were computed with FORM.
    fn gluon_emission_tensor(x1: f64, x2: f64, d1: f64, mass_ratio: f64) -> [f64; 5] {
        let m2 = mass_ratio.powi(2);
        let m4 = m2 * m2;
        let m6 = m4 * m2;
        let d2 = (1.0 - x1).recip();
        let emitters = (d1 + d2).powi(2);
        let squares = d1 * d1 + d2 * d2;

        let shared_metric =
            8.0 * (d1 + d2) - 16.0 * d1 * d2 + 16.0 * m2 * squares + 8.0 * (x2 * d2 + x1 * d1);
        let vector_metric = shared_metric + 32.0 * m2 * (d1 + d2) + 32.0 * m4 * emitters;
        let axial_metric =
            shared_metric - 96.0 * m2 * (d1 + d2) + 128.0 * m2 * d1 * d2 - 96.0 * m4 * emitters;
        let shared_top_top = -4.0 + 8.0 * m2 + 4.0 * (x1 + x2) + 8.0 * m2 * d1 * d2
            - 12.0 * m2 * d1
            - 12.0 * x1 * m2 * d1
            + 8.0 * m4 * (d1 * d1 - d2 * d2)
            - 16.0 * x1 * m4 * d1 * d1;
        let vector_top_top =
            shared_top_top - 12.0 * m2 * d2 + 4.0 * x2 * m2 * d2 + 48.0 * m4 * d2 + 64.0 * m4 * d1
                - 48.0 * m4 * d1 * d2
                + 32.0 * m6 * emitters;
        let axial_top_top =
            shared_top_top + 4.0 * m2 * d2 - 12.0 * x2 * m2 * d2 + 16.0 * m4 * d2 + 32.0 * m4 * d1
                - 16.0 * m4 * d1 * d2;
        let axial_top_total =
            32.0 * m2 - 16.0 * m2 * d1 + 16.0 * m2 * d1 * d2 + 16.0 * m4 * d2 + 32.0 * m4 * d1
                - 16.0 * m4 * d2 * d2
                - 32.0 * m4 * d1 * d2
                - 16.0 * m2 * (x1 * d1 + x2 * d2)
                - 16.0 * x1 * m4 * d1 * d1;
        let axial_total_total = 32.0 * m2 - 16.0 * m2 * (d1 + d2) + 32.0 * m2 * d1 * d2
            - 32.0 * m4 * emitters
            - 16.0 * m2 * (x1 * d1 + x2 * d2);
        let levi_civita = -4.0 + 4.0 * d2 + 8.0 * d1 - 8.0 * d1 * d2 - 40.0 * m2 * d2
            + 8.0 * m2 * d2 * d2
            - 48.0 * m2 * d1
            + 48.0 * m2 * d1 * d2
            - 32.0 * m4 * emitters
            + 4.0 * x2
            + 4.0 * x2 * d2
            + 4.0 * x1 * d1
            + 8.0 * x1 * m2 * d1 * d1
            + 4.0 * x1 * x1 * d1;

        // The vector current is conserved, and the spatial top axis is (p_t - E_t q) / |p_t|.
        let energy = x1 / 2.0;
        let momentum_squared = energy * energy - m2;
        let vector_longitudinal = vector_top_top / momentum_squared;
        let axial_longitudinal = (axial_top_top - 2.0 * energy * axial_top_total
            + energy * energy * axial_total_total)
            / momentum_squared;
        [
            (-vector_metric - vector_longitudinal) / 2.0,
            vector_longitudinal,
            (axial_total_total - axial_metric - axial_longitudinal) / 2.0,
            axial_longitudinal,
            -levi_civita / (2.0 * momentum_squared.sqrt()),
        ]
    }
}

/// `Li_2(x)` for `0 <= x < 1`.
fn dilogarithm(x: f64) -> f64 {
    if x > 0.5 {
        return PI * PI / 6.0 - x.ln() * (1.0 - x).ln() - dilogarithm(1.0 - x);
    }
    (1..=60)
        .map(|order| x.powi(order) / f64::from(order * order))
        .sum()
}

/// The soft and collinear functions `A` and `B` shared by the inclusive rates.
fn inclusive_logarithms(beta: f64) -> (f64, f64) {
    let p = (1.0 - beta) / (1.0 + beta);
    let logarithm = 2.0 * (1.0 - p).ln() + (1.0 + p).ln();
    (
        2.0 * dilogarithm(p) + dilogarithm(p * p) + p.ln() * logarithm,
        logarithm,
    )
}

/// The relative correction to the vector rate, in units of `C_F alpha_s / pi`.
fn vector_rate_factor(beta: f64) -> f64 {
    let (a, b) = inclusive_logarithms(beta);
    let p = (1.0 - beta) / (1.0 + beta);
    let beta2 = beta * beta;
    let correction = (3.0 - beta2) * (1.0 + beta2) / 2.0 * a
        - beta * (3.0 - beta2) * b
        - (1.0 - beta) * (33.0 - 39.0 * beta - 17.0 * beta2 + 7.0 * beta2 * beta) / 16.0 * p.ln()
        + 3.0 * beta * (5.0 - 3.0 * beta2) / 8.0;
    correction / (beta * (3.0 - beta2) / 2.0)
}

/// The relative correction to the axial rate, in units of `C_F alpha_s / pi`.
fn axial_rate_factor(beta: f64) -> f64 {
    let (a, b) = inclusive_logarithms(beta);
    let p = (1.0 - beta) / (1.0 + beta);
    let beta2 = beta * beta;
    let polynomial =
        -21.0 - 59.0 * beta2 + 96.0 * beta2 * beta - 19.0 * beta2 * beta2 + 3.0 * beta2.powi(3);
    let correction = beta2 * (1.0 + beta2) * a - 2.0 * beta2 * beta * b
        + polynomial / 32.0 * p.ln()
        + 3.0 * beta * (beta2 * beta2 + 10.0 * beta2 - 7.0) / 16.0;
    correction / (beta2 * beta)
}

/// Composite Gauss-Legendre quadrature of a vector-valued integrand.
fn integrate(integrand: impl Fn(f64) -> [f64; 5], lower: f64, upper: f64) -> [f64; 5] {
    const PANELS: u32 = 16;
    const NODES: u32 = 16;
    let half_panel = (upper - lower) / f64::from(2 * PANELS);
    let mut total = [0.0; 5];
    for node in 0..NODES {
        // Newton iteration on the Legendre polynomial P_16, from the Chebyshev estimate.
        let mut abscissa = (PI * (f64::from(node) + 0.75) / (f64::from(NODES) + 0.5)).cos();
        let mut slope = 1.0;
        for _ in 0..8 {
            let (mut previous, mut current) = (1.0, abscissa);
            for degree in 2..=NODES {
                let degree = f64::from(degree);
                (previous, current) = (
                    current,
                    ((2.0 * degree - 1.0) * abscissa * current - (degree - 1.0) * previous)
                        / degree,
                );
            }
            slope =
                f64::from(NODES) * (abscissa * current - previous) / (abscissa * abscissa - 1.0);
            abscissa -= current / slope;
        }
        let weight = 2.0 / ((1.0 - abscissa * abscissa) * slope * slope) * half_panel;
        for panel in 0..PANELS {
            let center = lower + half_panel * f64::from(2 * panel + 1);
            let values = integrand(center + half_panel * abscissa);
            for (sum, value) in total.iter_mut().zip(values) {
                *sum += weight * value;
            }
        }
    }
    total
}

/// The parameters of `e- e+ -> Z -> t t~` for a left-handed electron and massless leptons.
#[derive(Clone, Copy, Debug)]
pub struct LeftHandedBeams {
    pub center_of_mass_energy: f64,
    pub top_mass: f64,
    pub z_mass: f64,
    pub fermi_constant: f64,
    pub inverse_alpha_qed: f64,
    pub alpha_s: f64,
}

impl LeftHandedBeams {
    fn beta(&self) -> f64 {
        (1.0 - (2.0 * self.top_mass / self.center_of_mass_energy).powi(2)).sqrt()
    }

    /// `C_F alpha_s / (4 pi)`.
    fn loop_factor(&self) -> f64 {
        QUARK_CASIMIR * self.alpha_s / (4.0 * PI)
    }

    /// The cross section in picobarn of hadronic `structures`, for a zero-width `Z`.
    fn cross_section(&self, structures: CurrentStructures) -> AngularDistribution {
        let z_mass_squared = self.z_mass.powi(2);
        let alpha = self.inverse_alpha_qed.recip();
        let w_mass_squared = z_mass_squared / 2.0
            + (z_mass_squared.powi(2) / 4.0
                - PI * alpha * z_mass_squared / (2.0_f64.sqrt() * self.fermi_constant))
                .sqrt();
        let sin_squared = 1.0 - w_mass_squared / z_mass_squared;
        // The Z couples as g_Z gamma^mu (v - a gamma_5), with v = T_3 / 2 - Q sin^2 and
        // a = T_3 / 2.
        let coupling_squared = 4.0 * PI * alpha / (sin_squared * (1.0 - sin_squared));
        let electron_left = -0.5 + sin_squared;
        let top_axial = 0.25;
        let top_vector = top_axial - 2.0 / 3.0 * sin_squared;

        let s = self.center_of_mass_energy.powi(2);
        let normalization = COLORS * coupling_squared.powi(2) * electron_left.powi(2) * s
            / (16.0 * PI * (s - z_mass_squared).powi(2))
            * GEV_SQUARED_TO_PICOBARN;
        AngularDistribution {
            transverse: top_vector.powi(2) * structures.vector_transverse
                + top_axial.powi(2) * structures.axial_transverse,
            longitudinal: top_vector.powi(2) * structures.vector_longitudinal
                + top_axial.powi(2) * structures.axial_longitudinal,
            parity_odd: 2.0 * top_vector * top_axial * structures.interference,
        } * normalization
    }

    /// The Born cross section.
    pub fn leading_order(&self) -> AngularDistribution {
        self.cross_section(CurrentStructures::born(self.beta()))
    }

    /// The `O(alpha_s)` correction for an on-shell top mass.
    pub fn on_shell_correction(&self) -> AngularDistribution {
        self.cross_section(CurrentStructures::on_shell_correction(self.beta()))
            * (4.0 * self.loop_factor())
    }

    /// What locally UV-subtracted graphs without integrated UV counterterms add to
    /// [`Self::on_shell_correction`].
    ///
    /// The local counterterms are the leading UV expansions with mass `uv_mass` `M` in every
    /// denominator, in Feynman gauge. With `a = C_F alpha_s / (4 pi)`, `L = ln(mu^2 / M^2)` and
    /// the pole `1 / epsilon` removed, they integrate to
    ///
    /// - `a (L - 2) Gamma^mu` for either vertex, `gamma_5` anticommuting with the massless
    ///   numerator;
    /// - `a [(1 - L) p-slash + (4 L - 2) m]` for the self-energy.
    ///
    /// They would multiply the rate by `1 - 2 a` and shift the pole mass by `a m (3 L - 1)`.
    /// The complete MSbar result is the on-shell one with the pole mass
    /// `m [1 + a (4 + 3 ln(mu^2 / m^2))]`. The difference, independent of `mu`, is returned.
    pub fn local_uv_remainder(&self, uv_mass: f64) -> AngularDistribution {
        let mass_shift = 5.0 + 6.0 * (uv_mass / self.top_mass).ln();
        (self.leading_order() * 2.0
            + self.cross_section(CurrentStructures::born_mass_derivative(self.beta())) * mass_shift)
            * self.loop_factor()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn relative_corrections(beta: f64) -> [f64; 3] {
        let born = CurrentStructures::born(beta);
        let correction = CurrentStructures::on_shell_correction(beta);
        [
            correction.vector_rate() / born.vector_rate(),
            correction.axial_rate() / born.axial_rate(),
            correction.interference / born.interference,
        ]
    }

    fn assert_close(actual: f64, expected: f64, tolerance: f64) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{actual:.12e} differs from {expected:.12e} by more than {tolerance:.1e}",
        );
    }

    /// The quadrature reproduces the closed axial rate, which it does not use.
    #[test]
    fn analytic_structures_reproduce_the_closed_axial_rate() {
        for beta in [0.5, 0.65, 0.816_98, 0.95] {
            let [_, axial, _] = relative_corrections(beta);
            assert_close(axial, axial_rate_factor(beta), 1.0e-7 * axial.abs());
        }
    }

    /// `D -> 1 + alpha_s / pi`, `N -> 1` and `A_FB -> 1 - alpha_s / pi`, with the linear mass
    /// correction of the asymmetry, `1 - (alpha_s / pi) (1 - 8/3 * 2 m / sqrt(s))`.
    #[test]
    fn analytic_corrections_have_the_massless_limit() {
        let mass_over_beam_energy = 1.0e-3_f64;
        let beta = (1.0 - mass_over_beam_energy.powi(2)).sqrt();
        let [vector, axial, interference] =
            relative_corrections(beta).map(|correction| QUARK_CASIMIR * correction);
        assert_close(vector, 1.0, 1.0e-4);
        assert_close(axial, 1.0, 1.0e-4);
        assert_close(interference, 0.0, 3.0e-3);
        assert_close(
            (interference - vector) / mass_over_beam_energy + mass_over_beam_energy.recip(),
            8.0 / 3.0,
            0.05,
        );
    }

    /// The Coulomb-enhanced threshold: `pi^2 / (2 beta)` in every channel, next to the static
    /// corrections `-4`, `-2` and their mean of the vector S wave and axial P wave.
    #[test]
    fn analytic_corrections_have_the_schwinger_threshold_limit() {
        let beta = 0.1;
        for (correction, static_part) in relative_corrections(beta)
            .into_iter()
            .zip([-4.0, -2.0, -3.0])
        {
            assert_close(correction - PI * PI / (2.0 * beta), static_part, 5.0 * beta);
        }
    }

    /// The MSbar mass shift reproduces the published `gamma* -> t t~` ratio of the top acceptance,
    /// `0.201520 / 2.876302` at `sqrt(s) = mu = 600 GeV` and `m = 173 GeV` (arXiv:2203.11038).
    #[test]
    fn analytic_mass_shift_reproduces_the_published_msbar_ratio() {
        let (energy, mass) = (600.0_f64, 173.0_f64);
        let beta = (1.0 - (2.0 * mass / energy).powi(2)).sqrt();
        let derivative = CurrentStructures::born_mass_derivative(beta).vector_rate()
            / CurrentStructures::born(beta).vector_rate();
        let loop_factor = QUARK_CASIMIR * 0.118 / (4.0 * PI);
        let ratio = loop_factor
            * (4.0 * vector_rate_factor(beta) + (4.0 + 6.0 * (energy / mass).ln()) * derivative);
        assert_close(ratio, 0.201520 / 2.876302, 1.0e-4);
    }
}
