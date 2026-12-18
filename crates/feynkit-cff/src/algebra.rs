//! Symbolic lowering and generalized residues shared by FeynKit and GammaLoop.

use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function,
    id::Replacement,
    symbol,
};

use crate::{CffError, CffExpression, EdgeId, EnergySurface, HSurface, Surface, SurfaceCache};

impl EnergySurface {
    /// Lower a surface using the caller's on-shell and external energy coordinates.
    pub fn to_atom_with(
        &self,
        energy: impl Fn(EdgeId) -> Atom,
        external_energy: impl Fn(EdgeId) -> Atom,
    ) -> Atom {
        Self::terms_to_atom_with(
            &self.energies,
            self.external_shift.iter(),
            energy,
            external_energy,
        )
    }

    /// Lower borrowed energy occurrences and raw external-shift terms.
    ///
    /// Terms are visited in order, including duplicate energies and zero or
    /// cancelling shift coefficients. No shift normalization is performed.
    ///
    /// ```
    /// use feynkit_cff::{EdgeId, EnergySurface};
    /// use symbolica::atom::Atom;
    /// let edge = EdgeId::new(0);
    /// let shifts = [(edge, 0), (edge, 1), (edge, -1)];
    /// let atom = EnergySurface::terms_to_atom_with(
    ///     &[edge, edge], shifts.iter().map(|(e, c)| (e, c)),
    ///     |_| Atom::num(3), |_| Atom::num(5),
    /// );
    /// assert_eq!(atom, Atom::num(6));
    /// ```
    pub fn terms_to_atom_with<'a>(
        energies: impl IntoIterator<Item = &'a EdgeId>,
        external_shift: impl IntoIterator<Item = (&'a EdgeId, &'a i64)>,
        energy: impl Fn(EdgeId) -> Atom,
        external_energy: impl Fn(EdgeId) -> Atom,
    ) -> Atom {
        energies
            .into_iter()
            .fold(Atom::Zero, |sum, edge| sum + energy(*edge))
            + external_shift
                .into_iter()
                .fold(Atom::Zero, |sum, (edge, sign)| {
                    sum + Atom::num(*sign) * external_energy(*edge)
                })
    }
}

impl HSurface {
    /// Lower positive/negative energies and the external shift without changing their signs.
    pub fn to_atom_with(
        &self,
        energy: impl Fn(EdgeId) -> Atom,
        external_energy: impl Fn(EdgeId) -> Atom,
    ) -> Atom {
        Self::terms_to_atom_with(
            &self.positive_energies,
            &self.negative_energies,
            self.external_shift.iter(),
            energy,
            external_energy,
        )
    }

    /// Lower borrowed positive, negative, then raw shift terms in their given order.
    ///
    /// Like [`EnergySurface::terms_to_atom_with`], this retains duplicate and zero
    /// terms without constructing a normalized external shift.
    ///
    /// ```
    /// use feynkit_cff::{EdgeId, HSurface};
    /// use symbolica::atom::Atom;
    /// let edge = EdgeId::new(0);
    /// let atom = HSurface::terms_to_atom_with(
    ///     &[edge, edge], &[edge], [], |_| Atom::num(3), |_| Atom::num(5),
    /// );
    /// assert_eq!(atom, Atom::num(3));
    /// ```
    pub fn terms_to_atom_with<'a>(
        positive_energies: impl IntoIterator<Item = &'a EdgeId>,
        negative_energies: impl IntoIterator<Item = &'a EdgeId>,
        external_shift: impl IntoIterator<Item = (&'a EdgeId, &'a i64)>,
        energy: impl Fn(EdgeId) -> Atom,
        external_energy: impl Fn(EdgeId) -> Atom,
    ) -> Atom {
        positive_energies
            .into_iter()
            .fold(Atom::Zero, |sum, edge| sum + energy(*edge))
            - negative_energies
                .into_iter()
                .fold(Atom::Zero, |sum, edge| sum + energy(*edge))
            + external_shift
                .into_iter()
                .fold(Atom::Zero, |sum, (edge, sign)| {
                    sum + Atom::num(*sign) * external_energy(*edge)
                })
    }
}

impl Surface {
    pub fn to_atom_with(
        &self,
        energy: impl Fn(EdgeId) -> Atom,
        external_energy: impl Fn(EdgeId) -> Atom,
    ) -> Atom {
        match self {
            Self::Energy(surface) => surface.to_atom_with(energy, external_energy),
            Self::H(surface) => surface.to_atom_with(energy, external_energy),
            Self::Unit => Atom::num(1),
            Self::Infinite => crate::SurfaceId::Infinite.into(),
        }
    }
}

impl SurfaceCache {
    /// Replace the canonical eta/H placeholders by their energy expressions.
    pub fn replacements_with(
        &self,
        energy: impl Fn(EdgeId) -> Atom,
        external_energy: impl Fn(EdgeId) -> Atom,
    ) -> Vec<Replacement> {
        self.energy_surfaces()
            .iter()
            .enumerate()
            .map(|(i, surface)| {
                Replacement::new(
                    Atom::from(crate::EnergySurfaceId(i)),
                    surface.to_atom_with(&energy, &external_energy),
                )
            })
            .chain(self.h_surfaces().iter().enumerate().map(|(i, surface)| {
                Replacement::new(
                    Atom::from(crate::HSurfaceId(i)),
                    surface.to_atom_with(&energy, &external_energy),
                )
            }))
            .collect()
    }
}

impl CffExpression {
    /// Bare denominator expression in canonical eta/H coordinates, without energy or measure factors.
    pub fn to_atom(&self) -> Atom {
        self.orientations
            .iter()
            .fold(Atom::Zero, |sum, orientation| sum + orientation.to_atom())
    }

    /// GammaLoop's loop-energy integration phase and remaining spatial measure.
    pub fn measure_normalization(loop_number: usize) -> Atom {
        (-Atom::i()).pow(loop_number as i64)
            / (Atom::var(Symbol::PI) * 2).pow(3 * loop_number as i64)
    }

    /// Each uncontracted internal propagator contributes -1/(2 E).
    pub fn inverse_energy_product(energies: impl IntoIterator<Item = Atom>) -> Atom {
        energies
            .into_iter()
            .fold(Atom::num(1), |product, energy| product / (-2 * energy))
    }
}

/// A regular coefficient divided by a positive integer power of a simple surface zero.
///
/// The supplied root is assumed to be a simple zero of `surface`. Derivatives of
/// an implicit surface at that root are retained, exactly as in GammaLoop's
/// higher-order LU residues.
pub struct SurfacePole {
    pub surface: Atom,
    pub order: usize,
}

impl SurfacePole {
    /// Laurent coefficient of `coefficient / surface^order` about `variable=root`.
    /// Only negative Laurent powers down to the pole order are supported.
    ///
    /// With `delta = variable - root`, the simple zero factors the surface as
    /// `surface = delta Q(delta)`, where `Q(delta) = sum_k c_k delta^(k-1)`,
    /// `c_k = surface^(k)(root)/k!` and `Q(0) = c_1 != 0`. The coefficient of
    /// `delta^laurent_power` is the Taylor coefficient of order
    /// `m = order + laurent_power` of `coefficient(root + delta) Q(delta)^(-order)`,
    /// the Cauchy product of the Taylor coefficients of both factors at the root.
    /// Cancelling `delta^order` before differentiating leaves no removable
    /// singularity: the result needs no expansion variable, and `coefficient`
    /// is differentiated without being expanded.
    pub fn laurent_coefficient(
        &self,
        coefficient: &Atom,
        variable: Symbol,
        root: &Atom,
        laurent_power: i64,
    ) -> Result<Atom, CffError> {
        if self.order == 0 || laurent_power >= 0 || laurent_power.unsigned_abs() > self.order as u64
        {
            return Err(CffError::Invariant(
                "a Laurent power must lie between minus the positive pole order and -1".into(),
            ));
        }
        if root.contains_symbol(variable) {
            return Err(CffError::Invariant(
                "a residue root must not depend on its integration variable".into(),
            ));
        }
        let order = i64::try_from(self.order)
            .map_err(|_| CffError::Invariant("pole order exceeds i64".into()))?;
        // The bounds above give `0 <= order + laurent_power < order`.
        let taylor_order = (order + laurent_power) as usize;
        let surface = Self::taylor_coefficients(&self.surface, variable, root, taylor_order + 1);
        let (root_value, quotient) = surface
            .split_first()
            .expect("a Taylor expansion to order one has two coefficients");
        if matches!(root_value.as_view(), AtomView::Num(_)) && *root_value != Atom::Zero {
            return Err(CffError::Invariant(
                "the supplied residue root is not a zero of the surface".into(),
            ));
        }
        if quotient[0].expand() == Atom::Zero {
            return Err(CffError::Invariant(
                "the supplied residue root must be simple".into(),
            ));
        }
        let inverse_power = Self::inverse_power_coefficients(quotient, order);
        Ok(
            Self::taylor_coefficients(coefficient, variable, root, taylor_order)
                .iter()
                .rev()
                .zip(&inverse_power)
                .fold(Atom::Zero, |sum, (coefficient, inverse)| {
                    sum + coefficient * inverse
                }),
        )
    }

    /// Taylor coefficients `atom^(k)(root)/k!` for `k = 0..=max_order`.
    ///
    /// Each exact derivative is evaluated by direct substitution, so a factored
    /// `atom` keeps its factorization.
    fn taylor_coefficients(
        atom: &Atom,
        variable: Symbol,
        root: &Atom,
        max_order: usize,
    ) -> Vec<Atom> {
        let mut derivative = atom.clone();
        let mut factorial = Atom::num(1);
        let mut coefficients = Vec::with_capacity(max_order + 1);
        for k in 0..=max_order {
            if k > 0 {
                derivative = derivative.derivative(variable);
                factorial *= Atom::num(k as i64);
            }
            coefficients.push(derivative.replace(variable).with(root.to_pattern()) / &factorial);
        }
        coefficients
    }

    /// Taylor coefficients `g_0..g_n` of `Q^(-power)` from the coefficients
    /// `q_0..q_n` of `Q = sum_i q_i delta^i`, where `q_0 != 0`.
    ///
    /// `Q g' + power Q' g = 0` gives J. C. P. Miller's recurrence
    /// `j q_0 g_j = -sum_{i=1}^{j} (j - i + power i) q_i g_{j-i}` with
    /// `g_0 = q_0^(-power)`, which never divides by anything but `q_0`.
    fn inverse_power_coefficients(quotient: &[Atom], power: i64) -> Vec<Atom> {
        let leading = &quotient[0];
        let mut inverse = Vec::with_capacity(quotient.len());
        inverse.push(leading.pow(-power));
        for j in 1..quotient.len() {
            let j = j as i64;
            let sum = (1..=j).fold(Atom::Zero, |sum, i| {
                sum + Atom::num(j - i + power * i)
                    * &quotient[i as usize]
                    * &inverse[(j - i) as usize]
            });
            inverse.push(-sum / (Atom::num(j) * leading));
        }
        inverse
    }

    pub fn residue(
        &self,
        coefficient: &Atom,
        variable: Symbol,
        root: &Atom,
    ) -> Result<Atom, CffError> {
        self.laurent_coefficient(coefficient, variable, root, -1)
    }
}

/// An oriented cut of `(energy^2 - on_shell_energy^2 + i prescription 0)^(-power)`.
///
/// `on_shell_energy` is the positive mass-shell energy, including the mass.
/// The generalized distribution Delta(n,x) acts as f^(n-1)(0)/(n-1)!,
/// not as an ordinary derivative of a Dirac delta. See arXiv:2203.11038,
/// equations (2.24) and (2.29).
#[derive(Clone, Debug)]
pub struct CutPropagator {
    pub energy: Atom,
    pub on_shell_energy: Atom,
    pub power: usize,
    pub orientation: i8,
    pub prescription: i8,
    /// Overall replacement factor; -2 pi i gives reciprocal-propagator cuts.
    pub normalization: Atom,
}

impl CutPropagator {
    pub fn validate(&self) -> Result<(), CffError> {
        if self.power == 0 || self.power > i64::MAX as usize {
            return Err(CffError::Invariant(
                "cut propagator power must be a positive integer representable as i64".into(),
            ));
        }
        if self.on_shell_energy == Atom::Zero {
            return Err(CffError::Invariant(
                "cut on-shell energy must be nonzero so the energy roots are distinct".into(),
            ));
        }
        if ![-1, 1].contains(&self.orientation) || ![-1, 1].contains(&self.prescription) {
            return Err(CffError::Invariant(
                "cut orientation and prescription must be +1 or -1".into(),
            ));
        }
        Ok(())
    }

    /// Covariant generalized mass-shell distribution with explicit energy orientation.
    pub fn to_atom(&self) -> Result<Atom, CffError> {
        self.validate()?;
        Ok(&self.normalization
            * Atom::num(self.prescription as i64)
            * function!(
                symbol!("CutDelta"),
                self.power as i64,
                self.energy.pow(2) - self.on_shell_energy.pow(2),
                &self.energy,
                self.orientation as i64
            ))
    }

    /// Energy-space form; the uncut factor must remain inside the derivative action.
    pub fn to_energy_atom(&self) -> Result<Atom, CffError> {
        self.validate()?;
        let root = Atom::num(self.orientation as i64) * &self.on_shell_energy;
        Ok(&self.normalization
            * Atom::num((self.prescription * self.orientation) as i64)
            * function!(symbol!("Delta"), self.power as i64, &self.energy - &root)
            / (&self.energy + root).pow(self.power as i64))
    }

    /// Act on the complete remaining coefficient before setting the energy on shell.
    /// The integration variable must equal the propagator's energy; explicitly
    /// route to that coordinate before applying sequential cut distributions.
    pub fn apply(&self, coefficient: &Atom, variable: Symbol) -> Result<Atom, CffError> {
        self.validate()?;
        if self.energy != Atom::var(variable) || self.on_shell_energy.contains_symbol(variable) {
            return Err(CffError::Invariant("cut action requires an independent energy variable and an on-shell energy independent of it".into()));
        }
        let root = Atom::num(self.orientation as i64) * &self.on_shell_energy;
        let mut regular = coefficient / (&self.energy + &root).pow(self.power as i64);
        for order in 1..self.power {
            regular = regular.derivative(variable) / Atom::num(order as i64);
        }
        Ok(&self.normalization
            * Atom::num((self.prescription * self.orientation) as i64)
            * regular.replace(variable).with(root.to_pattern()))
    }
}

#[cfg(test)]
mod tests {
    use std::cell::RefCell;

    use super::*;
    use symbolica::parse;

    #[test]
    fn residue_rejects_invalid_orders_and_non_simple_roots() {
        let x = symbol!("cut_test::invalid_x");
        let pole = SurfacePole {
            surface: Atom::var(x).pow(2),
            order: 1,
        };
        assert!(pole.residue(&Atom::num(1), x, &Atom::Zero).is_err());
        assert!(pole.residue(&Atom::num(1), x, &Atom::num(1)).is_err());
        assert!(
            pole.laurent_coefficient(&Atom::num(1), x, &Atom::Zero, 0)
                .is_err()
        );
    }

    #[test]
    fn energy_lowering_and_normalization_preserve_runtime_signs() {
        let h = HSurface {
            positive_energies: vec![EdgeId::new(0)],
            negative_energies: vec![EdgeId::new(1)],
            external_shift: vec![(EdgeId::new(2), -1)].into(),
            vertex_set: crate::VertexSet::default(),
        };
        let e = |edge: EdgeId| function!(symbol!("cut_test::E"), edge.index() as i64);
        let p = |edge: EdgeId| function!(symbol!("cut_test::P"), edge.index() as i64);
        assert_eq!(
            h.to_atom_with(e, p),
            e(EdgeId::new(0)) - e(EdgeId::new(1)) - p(EdgeId::new(2))
        );
        assert_eq!(
            CffExpression::inverse_energy_product([Atom::num(2), Atom::num(3)]),
            Atom::num(1) / 24
        );
        assert_eq!(CffExpression::inverse_energy_product([]), Atom::num(1));
        assert_eq!(CffExpression::measure_normalization(0), Atom::num(1));
        assert_eq!(
            CffExpression::measure_normalization(1),
            -Atom::i() / (Atom::num(2) * Atom::var(Symbol::PI)).pow(3)
        );
    }

    #[test]
    fn borrowed_lowering_preserves_duplicate_energies_and_raw_shifts() {
        let a = EdgeId::new(0);
        let b = EdgeId::new(1);
        let zero = EdgeId::new(2);
        let cancelled = EdgeId::new(3);
        let shifted = EdgeId::new(4);
        // Combining these coefficients as i64 would overflow before cancelling.
        let shifts = [
            (zero, 0),
            (cancelled, i64::MAX),
            (cancelled, 1),
            (cancelled, -i64::MAX),
            (cancelled, -1),
            (shifted, -2),
        ];
        let visits = RefCell::new(Vec::new());
        let e = |edge: EdgeId| {
            visits.borrow_mut().push((false, edge));
            function!(symbol!("cut_test::borrowed_E"), edge.index() as i64)
        };
        let p = |edge: EdgeId| {
            visits.borrow_mut().push((true, edge));
            function!(symbol!("cut_test::borrowed_P"), edge.index() as i64)
        };
        let expected = 2 * e(a) + e(b) - 2 * p(shifted);
        visits.borrow_mut().clear();
        let atom = EnergySurface::terms_to_atom_with(
            &[a, a, b],
            shifts.iter().map(|(edge, sign)| (edge, sign)),
            e,
            p,
        );
        assert_eq!(atom, expected);
        let mut expected_visits = vec![(false, a), (false, a), (false, b)];
        expected_visits.extend(shifts.iter().map(|(edge, _)| (true, *edge)));
        assert_eq!(*visits.borrow(), expected_visits);

        let expected = expected - e(b) - e(b);
        visits.borrow_mut().clear();
        let atom = HSurface::terms_to_atom_with(
            &[a, a, b],
            &[b, b],
            shifts.iter().map(|(edge, sign)| (edge, sign)),
            e,
            p,
        );
        assert_eq!(atom, expected);
        expected_visits.insert(3, (false, b));
        expected_visits.insert(3, (false, b));
        assert_eq!(*visits.borrow(), expected_visits);
    }

    #[test]
    fn raised_cut_action_equals_energy_residue_for_both_orientations() {
        let x = symbol!("cut_test::x");
        let energy = parse!("sqrt(cut_test::k^2+cut_test::m^2)");
        let coefficient = (Atom::var(x) + 3).pow(4);
        for power in 1..=6 {
            for orientation in [-1, 1] {
                let cut = CutPropagator {
                    energy: Atom::var(x),
                    on_shell_energy: energy.clone(),
                    power,
                    orientation,
                    prescription: 1,
                    normalization: -2 * Atom::var(Symbol::PI) * Atom::i(),
                };
                let pole = SurfacePole {
                    surface: Atom::var(x).pow(2) - energy.pow(2),
                    order: power,
                };
                let root = Atom::num(orientation as i64) * &energy;
                let residue = pole.residue(&coefficient, x, &root).unwrap();
                let expected = &cut.normalization * Atom::num(orientation as i64) * residue;
                assert_eq!(
                    (cut.apply(&coefficient, x).unwrap() - expected)
                        .together()
                        .expand(),
                    Atom::Zero
                );

                // x^2 - E^2 = (x - root)(x + root): the reference expands the
                // regular quotient directly.
                let order = power as i64;
                let regular = &coefficient * (Atom::var(x) + &root).pow(-order);
                let reference = SurfacePole::taylor_coefficients(&regular, x, &root, power - 1);
                for laurent_power in -order..=-1 {
                    let laurent = pole
                        .laurent_coefficient(&coefficient, x, &root, laurent_power)
                        .unwrap();
                    assert!(
                        !laurent.contains_symbol(residue_delta()),
                        "order {power}, power {laurent_power}: {laurent}"
                    );
                    assert_eq!(
                        (laurent - &reference[(order + laurent_power) as usize])
                            .together()
                            .expand(),
                        Atom::Zero,
                        "order {power}, power {laurent_power}, orientation {orientation}"
                    );
                }
            }
        }
    }

    /// The expansion variable of the former removable-singularity evaluation,
    /// which must never survive in a Laurent coefficient.
    fn residue_delta() -> Symbol {
        symbol!("feynkit_cff::residue_delta")
    }

    #[test]
    fn triple_cut_differentiates_the_uncut_factor_and_coefficient() {
        let x = symbol!("cut_test::q0");
        let cut = CutPropagator {
            energy: Atom::var(x),
            on_shell_energy: Atom::num(2),
            power: 3,
            orientation: 1,
            prescription: 1,
            normalization: Atom::num(1),
        };
        assert_eq!(
            cut.apply(&Atom::var(x).pow(2), x).unwrap(),
            Atom::num(-1) / 128
        );
        let mut opposite = cut.clone();
        opposite.prescription = -1;
        assert_eq!(
            opposite.apply(&Atom::var(x).pow(2), x).unwrap(),
            Atom::num(1) / 128
        );
    }

    #[test]
    fn implicit_surface_laurent_coefficients_keep_surface_derivatives() {
        let x = symbol!("cut_test::t");
        let root_symbol = symbol!("cut_test::root");
        let root = Atom::var(root_symbol);
        let surface = function!(symbol!("cut_test::eta"), x);
        let coefficient = function!(symbol!("cut_test::f"), x);
        let pole = SurfacePole {
            surface: surface.clone(),
            order: 2,
        };
        let derivative = surface.derivative(x).replace(x).with(root.to_pattern());
        let expected = coefficient.derivative(x).replace(x).with(root.to_pattern())
            / derivative.pow(2)
            - coefficient.replace(x).with(root.to_pattern())
                * surface
                    .derivative(x)
                    .derivative(x)
                    .replace(x)
                    .with(root.to_pattern())
                / derivative.pow(3);
        assert_eq!(
            (pole.residue(&coefficient, x, &root).unwrap() - expected)
                .together()
                .expand(),
            Atom::Zero
        );

        // Substituting the derivatives of a concrete surface with the simple
        // root 1, eta = (t - 1) Q(t), must give the Laurent coefficients of
        // the explicit expansion of f Q^(-order) about t = 1.
        let t = Atom::var(x);
        let quotient = (&t + 2) * (t.pow(2) + 3);
        let concrete_surface = (&t - 1) * &quotient;
        let concrete_coefficient = (Atom::num(2) * &t + 1).pow(5) + t.pow(7);
        let one = Atom::num(1);
        let max_derivative = 7;
        let substitutions = |implicit: &Atom, concrete: &Atom| {
            let implicit = SurfacePole::taylor_coefficients(implicit, x, &root, max_derivative);
            let concrete = SurfacePole::taylor_coefficients(concrete, x, &one, max_derivative);
            // Higher derivatives contain the lower ones as arguments, so they
            // are replaced first.
            implicit
                .into_iter()
                .zip(concrete)
                .enumerate()
                .rev()
                .map(|(k, (implicit, concrete))| {
                    let factorial = (1..=k as i64)
                        .fold(Atom::num(1), |product, factor| product * Atom::num(factor));
                    (implicit * &factorial, concrete * factorial)
                })
                .collect::<Vec<_>>()
        };
        let substitutions: Vec<_> = substitutions(&surface, &concrete_surface)
            .into_iter()
            .chain(substitutions(&coefficient, &concrete_coefficient))
            .collect();
        for order in 1..=6 {
            let pole = SurfacePole {
                surface: surface.clone(),
                order,
            };
            let regular = &concrete_coefficient * quotient.pow(-(order as i64));
            let reference = SurfacePole::taylor_coefficients(&regular, x, &one, order - 1);
            for laurent_power in -(order as i64)..=-1 {
                let mut laurent = pole
                    .laurent_coefficient(&coefficient, x, &root, laurent_power)
                    .unwrap();
                assert!(
                    !laurent.contains_symbol(residue_delta()),
                    "order {order}, power {laurent_power}: {laurent}"
                );
                for (implicit, concrete) in &substitutions {
                    laurent = laurent
                        .replace(implicit.to_pattern())
                        .with(concrete.to_pattern());
                }
                assert!(
                    !laurent.contains_symbol(root_symbol),
                    "order {order}, power {laurent_power}: {laurent}"
                );
                assert_eq!(
                    (laurent - &reference[(order as i64 + laurent_power) as usize])
                        .together()
                        .expand(),
                    Atom::Zero,
                    "order {order}, power {laurent_power}"
                );
            }
        }
    }

    #[test]
    fn laurent_coefficients_keep_a_factored_coefficient_unexpanded() {
        let x = symbol!("cut_test::factored_x");
        let a = symbol!("cut_test::factored_a");
        let b = symbol!("cut_test::factored_b");
        let root = Atom::var(symbol!("cut_test::factored_root"));
        let prefactor = (Atom::var(a) + Atom::var(b)).pow(20);
        let bare = function!(symbol!("cut_test::factored_f"), x);
        let coefficient = &prefactor * &bare;
        let pole = SurfacePole {
            surface: function!(symbol!("cut_test::factored_eta"), x),
            order: 4,
        };
        let placeholder = Atom::var(symbol!("cut_test::factored_placeholder"));
        for laurent_power in -4..=-1 {
            let laurent = pole
                .laurent_coefficient(&coefficient, x, &root, laurent_power)
                .unwrap();
            assert!(!laurent.contains_symbol(residue_delta()));
            // Every occurrence of a and b lies inside the unexpanded prefactor.
            let collected = laurent
                .replace(prefactor.to_pattern())
                .with(placeholder.to_pattern());
            assert!(
                !collected.contains_symbol(a) && !collected.contains_symbol(b),
                "power {laurent_power}: {laurent}"
            );
            let unscaled = pole
                .laurent_coefficient(&bare, x, &root, laurent_power)
                .unwrap();
            assert_eq!(
                (collected - &placeholder * unscaled).expand(),
                Atom::Zero,
                "power {laurent_power}"
            );
        }
    }
}
