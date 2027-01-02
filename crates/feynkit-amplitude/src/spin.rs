//! External-state completeness relations shared by FeynKit and GammaLoop.

use feynkit_graph::symbols;
use feynkit_model::{Model, Particle};
use idenso::{dirac::AGS, representations::Bispinor};
use spenso::network::library::symbolic::ETS;
use spenso::structure::{
    abstract_index::AbstractIndex,
    dimension::{Dimension, DimensionError},
    representation::{Minkowski, RepName},
    slot::{DummyAind, ParseableAind},
};
use symbolica::atom::{Atom, AtomCore};
use symbolica::id::Replacement;
use symbolica::{function, symbol};
use thiserror::Error;

/// Invalid or unsupported external-state polarization sum.
#[derive(Debug, Error)]
pub enum SpinSumError {
    #[error("polarization sums for UFO spin {0} are not implemented")]
    UnsupportedSpin(i64),
    #[error("expected UFO spin {expected}, got {actual}")]
    WrongSpin { expected: i64, actual: i64 },
    #[error("the axial reference must have nonzero momentum contraction")]
    OrthogonalReference,
    #[error("a momentum must be an unindexed symbol or function call")]
    InvalidMomentum,
    #[error("a spin vector requires a massive Dirac fermion")]
    SpinVectorRequiresMassiveFermion,
    #[error("a selected spin state cannot also be spin averaged")]
    PolarizedAverage,
    #[error(transparent)]
    Dimension(#[from] DimensionError),
    #[error("Lorentz dimension {dimension} is below the minimum {minimum} for this particle")]
    InvalidDimension { dimension: usize, minimum: usize },
    #[error(
        "cannot average over the states of a vector in the subspace {0}: they are not counted there"
    )]
    SubspaceAverage(Atom),
    #[error("a selected Dirac spin vector requires four Lorentz dimensions")]
    PolarizedDimension,
}

/// An axial-gauge reference contracted with the two open Lorentz slots.
///
/// The reference need not be null. All contractions use the same Lorentz
/// metric as the momentum and open slots.
pub struct AxialReference {
    pub left: Atom,
    pub right: Atom,
    pub momentum_dot_reference: Atom,
    pub norm_squared: Atom,
}

/// Completeness relations for scalars, Dirac fermions, and vector particles.
///
/// Inputs and outputs are ordinary Symbolica expressions in Spenso notation.
/// Kinematics, on-shell assumptions, and the choice of axial reference stay
/// with the caller. A covariant massless vector sum requires a gauge-invariant
/// amplitude and the corresponding Ward identity. Multiple covariant colored
/// vector sums can retain unphysical contributions that require ghosts.
/// A physical sum requires an explicit reference. This low-level builder leaves
/// the choice and its physical assumptions with the caller.
pub struct SpinSum {
    spin: i64,
    mass: Atom,
    massless: bool,
    antiparticle: bool,
    average: bool,
    covariant: bool,
    dimension: Dimension,
}

impl SpinSum {
    pub fn new(particle: &Particle, model: &Model) -> Result<Self, SpinSumError> {
        if !(1..=3).contains(&particle.spin) {
            return Err(SpinSumError::UnsupportedSpin(particle.spin));
        }
        let massless = particle.is_massless(model);
        Ok(Self {
            spin: particle.spin,
            mass: Self::normalized_mass(particle.symbolic_mass(model)),
            massless,
            antiparticle: particle.is_antiparticle(),
            average: false,
            covariant: false,
            dimension: Dimension::Concrete(4),
        })
    }

    /// Use `mass` in place of the particle's model mass, such as the mass override of an
    /// external leg's edge. A zero mass, written as `0` or as the model's `UFO::ZERO`,
    /// selects the massless completeness relation and its state count.
    ///
    /// ```
    /// use feynkit_amplitude::SpinSum;
    /// use feynkit_model::Model;
    /// use symbolica::atom::Atom;
    /// use symbolica::parse;
    /// let model = Model::standard_model();
    /// let z = model.particle_by_pdg(23)?;
    /// // In four dimensions a massless Z boson averages over two states instead of three.
    /// let massive = SpinSum::new(z, &model)?.averaged(true);
    /// assert_eq!(massive.averaging_factor()?, Atom::num(1) / Atom::num(3));
    /// let massless = SpinSum::new(z, &model)?.with_mass(parse!("UFO::ZERO"))?.averaged(true);
    /// assert!(massless.is_massless());
    /// assert_eq!(massless.averaging_factor()?, Atom::num(1) / Atom::num(2));
    /// // A dimension already chosen must still admit the massless states.
    /// let two = SpinSum::new(z, &model)?.with_dimension(&Atom::num(2))?;
    /// assert!(two.with_mass(Atom::Zero).is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`SpinSumError::InvalidDimension`] when the chosen Lorentz dimension is
    /// below the minimum for a particle of this mass, such as two dimensions for a
    /// massless vector.
    pub fn with_mass(mut self, mass: Atom) -> Result<Self, SpinSumError> {
        self.mass = Self::normalized_mass(mass);
        self.massless = self.mass.is_zero();
        self.check_dimension(self.dimension)?;
        Ok(self)
    }

    /// Whether the completeness relation is massless: the particle's model mass or the
    /// mass chosen with [`Self::with_mass`], whose example shows it, is zero.
    pub fn is_massless(&self) -> bool {
        self.massless
    }

    /// Choose an integer, symbolic or composite Lorentz dimension using Spenso's dimension type.
    ///
    /// Dirac spinor slots retain dimension four. Vector state counts become
    /// `D - 2` for massless particles and `D - 1` for massive particles.
    pub fn with_dimension(mut self, dimension: &Atom) -> Result<Self, SpinSumError> {
        let dimension = Dimension::try_from(dimension.as_view())?;
        self.check_dimension(dimension)?;
        self.dimension = dimension;
        Ok(self)
    }

    /// Refuse a concrete Lorentz `dimension` that leaves no physical state for a
    /// particle of this spin and mass.
    fn check_dimension(&self, dimension: Dimension) -> Result<(), SpinSumError> {
        let minimum = match (self.spin, self.massless) {
            (3, true) => 3,
            (3, false) => 2,
            _ => 1,
        };
        match dimension {
            Dimension::Concrete(dimension) if dimension < minimum => {
                Err(SpinSumError::InvalidDimension { dimension, minimum })
            }
            _ => Ok(()),
        }
    }

    /// `mass` with the model's `ZERO` parameter written as `0`, as
    /// [`Particle::symbolic_mass`] writes a massless particle's mass.
    fn normalized_mass(mass: Atom) -> Atom {
        mass.replace(symbol!("UFO::ZERO")).with(Atom::Zero)
    }

    /// Divide by the number of physical states in the chosen dimension.
    /// Dirac fermions retain two states and scalars one. The states of a vector are not
    /// counted in a subspace `slice(D, offset, length)`: an average over them is refused.
    pub fn averaged(mut self, average: bool) -> Self {
        self.average = average;
        self
    }

    /// Use `-g` for vector sums, including massive vectors in Feynman gauge.
    pub fn covariant(mut self, covariant: bool) -> Self {
        self.covariant = covariant;
        self
    }

    /// Build a completeness tensor in the chosen Lorentz dimension from unindexed momenta.
    ///
    /// The two indices are bare Symbolica indices, not Spenso slots. Fermions
    /// use `bis(4, index)` and vectors use `mink(D, index)`. A momentum may be
    /// a symbol (`p`) or a labeled function (`Q(1)`). For massless vectors,
    /// omitting the reference selects the covariant sum. A massive Dirac spin
    /// vector selects one physical state, with `p.s = 0` and `s.s = -1` imposed
    /// by the caller. It uses `(slash(p) +/- m)(1 + gamma5 slash(s))/2` for
    /// particles and antiparticles alike, requires four Lorentz dimensions, and
    /// cannot be combined with averaging.
    pub fn expression(
        &self,
        momentum: &Atom,
        indices: [Atom; 2],
        reference: Option<&Atom>,
        spin_vector: Option<&Atom>,
    ) -> Result<Atom, SpinSumError> {
        use symbolica::atom::AtomView;
        if !matches!(momentum.as_view(), AtomView::Var(_) | AtomView::Fun(_))
            || [reference, spin_vector]
                .into_iter()
                .flatten()
                .any(|vector| !matches!(vector.as_view(), AtomView::Var(_) | AtomView::Fun(_)))
        {
            return Err(SpinSumError::InvalidMomentum);
        }
        if spin_vector.is_some() {
            if self.spin != 2 || self.massless {
                return Err(SpinSumError::SpinVectorRequiresMassiveFermion);
            }
            if self.average {
                return Err(SpinSumError::PolarizedAverage);
            }
            if self.dimension != Dimension::Concrete(4) {
                return Err(SpinSumError::PolarizedDimension);
            }
        }
        let lorentz = Minkowski {}.new_rep(self.dimension);
        match self.spin {
            1 => Ok(Atom::one()),
            2 => {
                let spinor = Bispinor {}.new_rep(4);
                let [left, right] = indices.map(|index| spinor.pattern(index));
                let end = if spin_vector.is_some() {
                    spinor.pattern(AbstractIndex::new_dummy().to_atom())
                } else {
                    right.clone()
                };
                let slash = function!(
                    AGS.gamma,
                    &left,
                    &end,
                    lorentz.vector(momentum.as_view(), [])
                );
                let completeness = self.fermion(slash, &left, &end)?;
                Ok(if let Some(spin) = spin_vector {
                    let middle = spinor.pattern(AbstractIndex::new_dummy().to_atom());
                    let projection = function!(ETS.metric, &end, &right)
                        + function!(AGS.gamma5, &end, &middle)
                            * function!(
                                AGS.gamma,
                                &middle,
                                &right,
                                lorentz.vector(spin.as_view(), [])
                            );
                    completeness * projection / Atom::num(2)
                } else {
                    completeness
                })
            }
            3 => {
                let components = indices
                    .clone()
                    .map(|index| lorentz.vector(momentum.as_view(), [index]));
                let reference = reference.map(|reference| AxialReference {
                    left: lorentz.vector(reference.as_view(), [indices[0].clone()]),
                    right: lorentz.vector(reference.as_view(), [indices[1].clone()]),
                    momentum_dot_reference: lorentz.inner_product(momentum, reference),
                    norm_squared: lorentz.inner_product(reference, reference),
                });
                let [left, right] = indices.map(|index| lorentz.pattern(index));
                self.vector(
                    [&components[0], &components[1]],
                    &left,
                    &right,
                    reference.as_ref(),
                )
            }
            spin => Err(SpinSumError::UnsupportedSpin(spin)),
        }
    }

    /// The factor of the average: one over the number of states, or one without an average.
    ///
    /// # Errors
    /// Returns [`SpinSumError::SubspaceAverage`] for the average over a vector in a subspace.
    pub fn averaging_factor(&self) -> Result<Atom, SpinSumError> {
        let states = match (self.average, self.spin, self.massless) {
            (false, _, _) | (_, 1, _) => Atom::one(),
            (_, 2, _) => Atom::num(2),
            _ if matches!(self.dimension, Dimension::Slice(_)) => {
                return Err(SpinSumError::SubspaceAverage(self.dimension.to_symbolic()));
            }
            (_, 3, true) => self.dimension.to_symbolic() - Atom::num(2),
            _ => self.dimension.to_symbolic() - Atom::one(),
        };
        Ok(Atom::one() / states)
    }

    /// Sum this particle's paired wavefunctions on one labeled edge.
    ///
    /// Unpaired wavefunctions and other edge labels are left unchanged. The
    /// momentum and reference conventions are those of [`Self::expression`].
    /// Vector wavefunction slots must match the configured Lorentz dimension.
    pub fn apply(
        &self,
        expression: &Atom,
        momentum: &Atom,
        edge: usize,
        reference: Option<&Atom>,
        spin_vector: Option<&Atom>,
    ) -> Result<Atom, SpinSumError> {
        let indices = [
            symbolica::symbol!("feynkit::spin_left_").into(),
            symbolica::symbol!("feynkit::spin_right_").into(),
        ];
        let tensor = self.expression(momentum, indices.clone(), reference, spin_vector)?;
        let slots = indices.map(|index| match self.spin {
            2 => Bispinor {}.new_rep(4).pattern(index),
            _ => Minkowski {}.new_rep(self.dimension).pattern(index),
        });
        Ok(match self.replacement(edge, slots, tensor) {
            Some(replacement) => expression.replace_multiple(&[replacement]),
            None => expression.clone(),
        })
    }

    /// Replace a paired external wavefunction with its completeness tensor.
    ///
    /// `indices` are full Spenso slots (possibly patterns) appearing in `tensor`.
    /// Keeping the tensor supplied by the caller lets symbolic calculations
    /// and GammaLoop's runtime gauge reference share the same wavefunction rule.
    /// Scalars have no wavefunctions and require no replacement.
    pub fn replacement(
        &self,
        edge: usize,
        indices: [Atom; 2],
        tensor: Atom,
    ) -> Option<Replacement> {
        let (ket, bra) = match (self.spin, self.antiparticle) {
            (1, _) => return None,
            (2, false) => (symbols::u(), symbols::ubar()),
            (2, true) => (symbols::v(), symbols::vbar()),
            (3, _) => (symbols::epsilon(), symbols::epsilonbar()),
            _ => unreachable!("SpinSum::new validates the spin"),
        };
        let pair = function!(ket, edge, &indices[0]) * function!(bra, edge, &indices[1]);
        Some(Replacement::new(pair.to_pattern(), tensor))
    }

    /// Return `(slash(p) +/- m identity)` with optional spin averaging.
    ///
    /// `slashed_momentum` must have the supplied open spinor slots. Passing
    /// an already contracted slash lets callers use their own dummy indices.
    pub fn fermion(
        &self,
        slashed_momentum: Atom,
        left: &Atom,
        right: &Atom,
    ) -> Result<Atom, SpinSumError> {
        if self.spin != 2 {
            return Err(SpinSumError::WrongSpin {
                expected: 2,
                actual: self.spin,
            });
        }
        let sign = if self.antiparticle { -1 } else { 1 };
        Ok(
            (slashed_momentum + Atom::num(sign) * &self.mass * function!(ETS.metric, left, right))
                * self.averaging_factor()?,
        )
    }

    /// Return the covariant massless, massive Proca, or axial projector.
    ///
    /// `momentum` contains the momentum components in `left` and `right`.
    /// A supplied axial reference is used only for a massless particle.
    pub fn vector(
        &self,
        momentum: [&Atom; 2],
        left: &Atom,
        right: &Atom,
        reference: Option<&AxialReference>,
    ) -> Result<Atom, SpinSumError> {
        if self.spin != 3 {
            return Err(SpinSumError::WrongSpin {
                expected: 3,
                actual: self.spin,
            });
        }
        let mut projector = -function!(ETS.metric, left, right);
        if !self.covariant {
            if !self.massless {
                projector += momentum[0] * momentum[1] / self.mass.clone().pow(2);
            } else if let Some(reference) = reference {
                if reference.momentum_dot_reference.is_zero() {
                    return Err(SpinSumError::OrthogonalReference);
                }
                projector += (momentum[0] * &reference.right + &reference.left * momentum[1])
                    / &reference.momentum_dot_reference
                    - &reference.norm_squared * momentum[0] * momentum[1]
                        / reference.momentum_dot_reference.clone().pow(2);
            }
        }
        Ok(projector * self.averaging_factor()?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use idenso::tensor::{ContractSettings, SymbolicTensor};
    use spenso::vector_symbol;
    use symbolica::parse;

    #[test]
    fn polarized_density_has_one_state_and_shared_wavefunction_replacement() {
        let model =
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
        let p = vector_symbol!("polarized::p").to_atom();
        let spin = vector_symbol!("polarized::s").to_atom();
        let opposite = vector_symbol!("polarized::opposite").to_atom();
        let a = parse!("polarized::a");
        let b = parse!("polarized::b");
        let rep = Bispinor {}.new_rep(4);
        let lorentz = Minkowski {}.new_rep(4);
        for (pdg, ket, bra, sign) in [
            (15, symbols::u(), symbols::ubar(), 1),
            (-15, symbols::v(), symbols::vbar(), -1),
        ] {
            let particle = model
                .particle_by_id(model.particle_id_by_pdg(pdg).unwrap())
                .unwrap();
            let sum = SpinSum::new(particle, &model).unwrap();
            let plus = sum
                .expression(&p, [a.clone(), b.clone()], None, Some(&spin))
                .unwrap();
            let minus = sum
                .expression(&p, [a.clone(), b.clone()], None, Some(&opposite))
                .unwrap()
                .replace(lorentz.vector(opposite.as_view(), []).to_pattern())
                .with(-lorentz.vector(spin.as_view(), []));
            let ordinary = sum
                .expression(&p, [a.clone(), b.clone()], None, None)
                .unwrap();
            assert!(
                idenso::tensor::SymbolicTensor::infer(
                    ((plus.clone() + minus - ordinary).expand())
                        .as_atom_view()
                        .to_owned()
                )
                .unwrap()
                .simplify_algebra(&idenso::tensor::AlgebraSettings {
                    gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                    epsilon: true,
                    ..Default::default()
                })
                .unwrap()
                .contract(idenso::tensor::ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap()
                .into_expression()
                .expand()
                .is_zero()
            );
            let trace = sum
                .expression(&p, [a.clone(), a.clone()], None, Some(&spin))
                .unwrap();
            assert_eq!(
                idenso::tensor::SymbolicTensor::infer((trace.expand()).as_atom_view().to_owned())
                    .unwrap()
                    .simplify_algebra(&idenso::tensor::AlgebraSettings {
                        gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                        epsilon: true,
                        ..Default::default()
                    })
                    .unwrap()
                    .contract(idenso::tensor::ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        ..Default::default()
                    })
                    .unwrap()
                    .into_expression()
                    .expand(),
                Atom::num(2 * sign) * particle.symbolic_mass(&model)
            );
            let pair = function!(ket, 7, rep.pattern(&a)) * function!(bra, 7, rep.pattern(&b));
            let unpaired = function!(ket, 7, rep.pattern(&a));
            let spectator = function!(ket, 8, rep.pattern(parse!("polarized::spectator")));
            let expression = &pair * &spectator + &unpaired;
            let replaced = sum.apply(&expression, &p, 7, None, Some(&spin)).unwrap();
            assert!(
                idenso::tensor::SymbolicTensor::infer(
                    ((replaced.clone() - plus * spectator - unpaired).expand())
                        .as_atom_view()
                        .to_owned()
                )
                .unwrap()
                .simplify_algebra(&idenso::tensor::AlgebraSettings {
                    gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                    epsilon: true,
                    ..Default::default()
                })
                .unwrap()
                .contract(idenso::tensor::ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap()
                .into_expression()
                .expand()
                .is_zero()
            );
            assert_eq!(
                sum.apply(&replaced, &p, 7, None, Some(&spin)).unwrap(),
                replaced
            );
        }
    }

    #[test]
    fn spin_vector_rejects_incompatible_states_and_averaging() {
        let mut model =
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
        // This fixture needs genuinely massless states, rather than adjustable
        // mass parameters whose current numerical value happens to be zero.
        model.simplify_zero_values().unwrap();
        let p = parse!("p");
        let spin = parse!("s");
        let indices = [parse!("i"), parse!("j")];
        for pdg in [12, 13, 22, 23, 25] {
            let particle = model
                .particle_by_id(model.particle_id_by_pdg(pdg).unwrap())
                .unwrap();
            assert!(matches!(
                SpinSum::new(particle, &model).unwrap().expression(
                    &p,
                    indices.clone(),
                    None,
                    Some(&spin)
                ),
                Err(SpinSumError::SpinVectorRequiresMassiveFermion)
            ));
        }
        let particle = model
            .particle_by_id(model.particle_id_by_pdg(15).unwrap())
            .unwrap();
        assert!(matches!(
            SpinSum::new(particle, &model)
                .unwrap()
                .averaged(true)
                .expression(&p, indices.clone(), None, Some(&spin)),
            Err(SpinSumError::PolarizedAverage)
        ));
        assert!(matches!(
            SpinSum::new(particle, &model).unwrap().expression(
                &p,
                indices,
                None,
                Some(&Atom::num(0))
            ),
            Err(SpinSumError::InvalidMomentum)
        ));
    }

    #[test]
    fn wavefunction_pairs_preserve_species_edges_and_unpaired_states() {
        let model =
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
        let p = parse!("p");
        let indices = [parse!("i"), parse!("j")];
        for (pdg, ket, bra) in [
            (11, symbols::u(), symbols::ubar()),
            (-11, symbols::v(), symbols::vbar()),
            (22, symbols::epsilon(), symbols::epsilonbar()),
            (23, symbols::epsilon(), symbols::epsilonbar()),
        ] {
            let particle = model
                .particle_by_id(model.particle_id_by_pdg(pdg).unwrap())
                .unwrap();
            let sum = SpinSum::new(particle, &model).unwrap().averaged(true);
            let slots = indices.clone().map(|index| match particle.spin {
                2 => Bispinor {}.new_rep(4).pattern(index),
                _ => Minkowski {}.new_rep(4).pattern(index),
            });
            let pair = function!(ket, 7, &slots[0]) * function!(bra, 7, &slots[1]);
            let spectator = function!(ket, 8, &slots[0]) * function!(bra, 8, &slots[1]);
            let unpaired = function!(ket, 7, &slots[0]);
            let input = &pair * &spectator + &unpaired;
            let tensor = sum.expression(&p, indices.clone(), None, None).unwrap();
            let output = sum.apply(&input, &p, 7, None, None).unwrap();
            assert!(
                (output.clone() - tensor * spectator - unpaired)
                    .expand()
                    .is_zero()
            );
            assert_eq!(sum.apply(&output, &p, 7, None, None).unwrap(), output);
            let wrong =
                function!(symbols::v(), 7, &slots[0]) * function!(symbols::ubar(), 7, &slots[1]);
            assert_eq!(sum.apply(&wrong, &p, 7, None, None).unwrap(), wrong);
        }
        let scalar = model
            .particle_by_id(model.particle_id_by_pdg(25).unwrap())
            .unwrap();
        let input = parse!("a+b");
        assert_eq!(
            SpinSum::new(scalar, &model)
                .unwrap()
                .apply(&input, &p, 7, None, None)
                .unwrap(),
            input
        );
    }

    #[test]
    fn fermion_and_antifermion_have_opposite_mass_terms() {
        let model =
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
        let p = parse!("p");
        let indices = [parse!("i"), parse!("j")];
        let particle = model
            .particle_by_id(model.particle_id_by_pdg(13).unwrap())
            .unwrap();
        let antiparticle = model.particle_by_id(particle.antiparticle).unwrap();
        let u = SpinSum::new(particle, &model)
            .unwrap()
            .expression(&p, indices.clone(), None, None)
            .unwrap();
        let v = SpinSum::new(antiparticle, &model)
            .unwrap()
            .expression(&p, indices.clone(), None, None)
            .unwrap();
        let identity = Bispinor {}.new_rep(4).id(&indices[0], &indices[1]);
        assert!(
            (u.clone() - v - Atom::num(2) * particle.symbolic_mass(&model) * identity)
                .expand()
                .is_zero()
        );
        let averaged = SpinSum::new(particle, &model)
            .unwrap()
            .averaged(true)
            .expression(&p, indices, None, None)
            .unwrap();
        assert!((Atom::num(2) * averaged - u).expand().is_zero());
    }

    #[test]
    fn vector_projectors_are_transverse_and_count_physical_states() {
        let model =
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
        let p = vector_symbol!("spin_test::p").to_atom();
        let n = vector_symbol!("spin_test::n").to_atom();
        let mu = parse!("mu");
        let nu = parse!("nu");
        let rep = Minkowski {}.new_rep(4);
        let p2 = rep.inner_product(&p, &p);
        for (pdg, states, reference) in [(22, 2, Some(&n)), (23, 3, None)] {
            let particle = model
                .particle_by_id(model.particle_id_by_pdg(pdg).unwrap())
                .unwrap();
            let projector = SpinSum::new(particle, &model)
                .unwrap()
                .expression(&p, [mu.clone(), nu.clone()], reference, None)
                .unwrap();
            let mass_squared = if pdg == 22 {
                Atom::Zero
            } else {
                particle.symbolic_mass(&model).pow(2)
            };
            let longitudinal = SymbolicTensor::infer(
                (projector.clone() * rep.vector(p.as_view(), [mu.clone()])).expand(),
            )
            .unwrap()
            .contract(ContractSettings {
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })
            .unwrap()
            .to_dots()
            .unwrap()
            .into_expression()
            .replace(p2.to_pattern())
            .with(mass_squared.to_pattern())
            .together();
            assert!(longitudinal.is_zero(), "{longitudinal}");
            if let Some(reference) = reference {
                let axial = SymbolicTensor::infer(
                    (projector.clone() * rep.vector(reference.as_view(), [mu.clone()])).expand(),
                )
                .unwrap()
                .contract(ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap()
                .to_dots()
                .unwrap()
                .into_expression()
                .together();
                assert!(axial.is_zero(), "{axial}");
            }
            let trace = SymbolicTensor::infer((projector * rep.id(&mu, &nu)).expand())
                .unwrap()
                .contract(ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap()
                .to_dots()
                .unwrap()
                .into_expression()
                .replace(p2.to_pattern())
                .with(mass_squared.to_pattern())
                .together();
            assert_eq!(trace, Atom::num(-states));
        }
    }

    #[test]
    fn dimensional_vector_sums_count_states_and_sew_matching_slots() {
        let model =
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
        let p = vector_symbol!("dimension_spin::p").to_atom();
        let n = vector_symbol!("dimension_spin::n").to_atom();
        let mu = parse!("mu");
        let nu = parse!("nu");
        for dimension in [Atom::num(4), Atom::num(6), parse!("dimension_spin::D")] {
            let rep = Minkowski {}.new_rep(Dimension::try_from(dimension.as_view()).unwrap());
            let p2 = rep.inner_product(&p, &p);
            for (pdg, reference, missing) in [(22, Some(&n), 2), (23, None, 1)] {
                let particle = model
                    .particle_by_id(model.particle_id_by_pdg(pdg).unwrap())
                    .unwrap();
                let mass_squared = if pdg == 22 {
                    Atom::Zero
                } else {
                    particle.symbolic_mass(&model).pow(2)
                };
                for average in [false, true] {
                    let sum = SpinSum::new(particle, &model)
                        .unwrap()
                        .with_dimension(&dimension)
                        .unwrap()
                        .averaged(average);
                    let projector = sum
                        .expression(&p, [mu.clone(), nu.clone()], reference, None)
                        .unwrap();
                    let trace =
                        SymbolicTensor::infer((projector.clone() * rep.id(&mu, &nu)).expand())
                            .unwrap()
                            .contract(ContractSettings {
                                collect_chains: false,
                                collect_traces: false,
                                ..Default::default()
                            })
                            .unwrap()
                            .to_dots()
                            .unwrap()
                            .into_expression()
                            .replace(p2.to_pattern())
                            .with(mass_squared.to_pattern())
                            .together();
                    let expected = if average {
                        -Atom::one()
                    } else {
                        Atom::num(missing) - &dimension
                    };
                    assert!((trace - expected).together().is_zero());
                    let longitudinal = SymbolicTensor::infer(
                        (projector.clone() * rep.vector(p.as_view(), [mu.clone()])).expand(),
                    )
                    .unwrap()
                    .contract(ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        ..Default::default()
                    })
                    .unwrap()
                    .to_dots()
                    .unwrap()
                    .into_expression()
                    .replace(p2.to_pattern())
                    .with(mass_squared.to_pattern())
                    .together();
                    assert!(longitudinal.is_zero());
                    if let Some(reference) = reference {
                        let axial = SymbolicTensor::infer(
                            (projector.clone() * rep.vector(reference.as_view(), [mu.clone()]))
                                .expand(),
                        )
                        .unwrap()
                        .contract(ContractSettings {
                            collect_chains: false,
                            collect_traces: false,
                            ..Default::default()
                        })
                        .unwrap()
                        .to_dots()
                        .unwrap()
                        .into_expression()
                        .together();
                        assert!(axial.is_zero());
                    }
                    let pair = function!(symbols::epsilon(), 7, rep.pattern(&mu))
                        * function!(symbols::epsilonbar(), 7, rep.pattern(&nu));
                    let other_edge = function!(symbols::epsilon(), 8, rep.pattern(&mu));
                    let sewn = sum
                        .apply(&(&pair + &other_edge), &p, 7, reference, None)
                        .unwrap();
                    assert!((sewn - projector - other_edge).expand().is_zero());
                }
            }
        }
    }

    /// The number of vector states is used in an average only. Every other sum in a barred or hatted
    /// subspace is the usual expression with slots of the subspace.
    #[test]
    fn vector_averages_in_a_subspace_are_refused() {
        let model =
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
        let p = vector_symbol!("subspace_spin::p");
        let indices = [parse!("subspace_spin::a"), parse!("subspace_spin::b")];
        let [i, j] = indices
            .clone()
            .map(|index| Bispinor {}.new_rep(4).pattern(index));
        let dimension = Dimension::from(symbols::dimension());
        let hat_dimension = symbol!("subspace_spin::dim_hat");
        for subspace in [dimension.slice(0, 4), dimension.slice(4, hat_dimension)] {
            let subspace = subspace.unwrap();
            let space = Minkowski {}.new_rep(subspace);
            let sum = |pdg: i64, average: bool| {
                let id = model.particle_id_by_pdg(pdg).unwrap();
                SpinSum::new(model.particle_by_id(id).unwrap(), &model)
                    .unwrap()
                    .with_dimension(&subspace.to_symbolic())
                    .unwrap()
                    .averaged(average)
            };
            let tensor = |pdg: i64, average: bool| {
                sum(pdg, average).expression(&Atom::var(p), indices.clone(), None, None)
            };
            // A fermion has two states and a scalar one, in any dimension.
            let slash = function!(AGS.gamma, &i, &j, function!(p, space.to_symbolic([])));
            let mass = parse!("UFO::MTA") * function!(ETS.metric, &i, &j);
            assert_eq!(tensor(15, true).unwrap(), (slash + mass) / 2);
            assert_eq!(tensor(25, true).unwrap(), Atom::one());
            assert_eq!(sum(25, true).averaging_factor().unwrap(), Atom::one());
            let [mu, nu] = indices.clone().map(|index| space.pattern(index));
            let metric = function!(ETS.metric, &mu, &nu);
            assert_eq!(tensor(22, false).unwrap(), -&metric);
            let momenta = function!(p, &mu) * function!(p, &nu);
            let massive = momenta / parse!("UFO::MZ").pow(2) - metric;
            assert_eq!(tensor(23, false).unwrap(), massive);
            for pdg in [22, 23] {
                let applied = sum(pdg, true).apply(&Atom::one(), &Atom::var(p), 7, None, None);
                let factor = sum(pdg, true).averaging_factor();
                for outcome in [tensor(pdg, true), applied, factor] {
                    let refused = outcome.unwrap_err().to_string();
                    assert!(refused.contains("average"), "{refused}");
                }
            }
        }
    }

    #[test]
    fn dimensional_spin_sums_reject_invalid_dimensions_and_polarized_dirac_states() {
        let momentum = vector_symbol!("dimension_spin_rejection::p").to_atom();
        let spin = vector_symbol!("dimension_spin_rejection::s").to_atom();
        let model =
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
        let photon = model
            .particle_by_id(model.particle_id_by_pdg(22).unwrap())
            .unwrap();
        for dimension in [
            parse!("0"),
            parse!("2"),
            parse!("-1"),
            parse!("3/2"),
            parse!("D^(1/2)"),
        ] {
            assert!(
                SpinSum::new(photon, &model)
                    .unwrap()
                    .with_dimension(&dimension)
                    .is_err()
            );
        }
        // An algebraic composite dimension is a valid symbolic dimension.
        assert!(
            SpinSum::new(photon, &model)
                .unwrap()
                .with_dimension(&parse!("4-2*eps"))
                .is_ok()
        );
        let tau = model
            .particle_by_id(model.particle_id_by_pdg(15).unwrap())
            .unwrap();
        let sum = SpinSum::new(tau, &model)
            .unwrap()
            .with_dimension(&parse!("D"))
            .unwrap();
        assert!(matches!(
            sum.expression(&momentum, [parse!("i"), parse!("j")], None, Some(&spin)),
            Err(SpinSumError::PolarizedDimension)
        ));
        let unpolarized = sum
            .expression(&momentum, [parse!("i"), parse!("i")], None, None)
            .unwrap();
        assert_eq!(
            idenso::tensor::SymbolicTensor::infer((unpolarized).as_atom_view().to_owned())
                .unwrap()
                .simplify_algebra(&idenso::tensor::AlgebraSettings {
                    gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                    epsilon: true,
                    ..Default::default()
                })
                .unwrap()
                .contract(idenso::tensor::ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap()
                .into_expression()
                .expand(),
            4 * tau.symbolic_mass(&model)
        );
    }

    #[test]
    fn spinor_trace_and_scalar_sum() {
        let momentum = vector_symbol!("spinor_trace_test::p").to_atom();
        let model =
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
        for (pdg, expected) in [(13, 4), (-13, -4)] {
            let particle = model
                .particle_by_id(model.particle_id_by_pdg(pdg).unwrap())
                .unwrap();
            let projector = SpinSum::new(particle, &model)
                .unwrap()
                .expression(&momentum, [parse!("i"), parse!("i")], None, None)
                .unwrap();
            assert_eq!(
                idenso::tensor::SymbolicTensor::infer((projector).as_atom_view().to_owned())
                    .unwrap()
                    .simplify_algebra(&idenso::tensor::AlgebraSettings {
                        gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
                        epsilon: true,
                        ..Default::default()
                    })
                    .unwrap()
                    .contract(idenso::tensor::ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        ..Default::default()
                    })
                    .unwrap()
                    .into_expression()
                    .expand(),
                expected * particle.symbolic_mass(&model)
            );
        }
        let scalar = model
            .particle_by_id(model.particle_id_by_pdg(25).unwrap())
            .unwrap();
        assert_eq!(
            SpinSum::new(scalar, &model)
                .unwrap()
                .averaged(true)
                .expression(&momentum, [parse!("i"), parse!("j")], None, None)
                .unwrap(),
            Atom::one()
        );
    }

    #[test]
    fn mass_overrides_select_the_relation_and_keep_a_valid_dimension() {
        let model =
            Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
        let particle = |pdg| {
            model
                .particle_by_id(model.particle_id_by_pdg(pdg).unwrap())
                .unwrap()
        };
        let [photon, z, neutrino] = [22, 23, 12].map(particle);
        let sum = |particle, mass: Atom| {
            SpinSum::new(particle, &model)
                .unwrap()
                .with_mass(mass)
                .unwrap()
        };
        let p = vector_symbol!("mass_override::p").to_atom();
        let n = vector_symbol!("mass_override::n").to_atom();
        let lorentz = [parse!("mu"), parse!("nu")];
        let spinor = [parse!("i"), parse!("j")];
        let dimension = parse!("mass_override::d");

        // A mass changing the state count must keep the chosen dimension valid.
        assert!(matches!(
            SpinSum::new(z, &model)
                .unwrap()
                .with_dimension(&Atom::num(2))
                .unwrap()
                .with_mass(Atom::Zero),
            Err(SpinSumError::InvalidDimension {
                dimension: 2,
                minimum: 3
            })
        ));
        // A massive vector keeps one physical state in two dimensions.
        assert!(
            SpinSum::new(z, &model)
                .unwrap()
                .with_dimension(&Atom::num(2))
                .unwrap()
                .with_mass(parse!("UFO::MW"))
                .is_ok()
        );

        // The model's `ZERO` and `0` are the same mass.
        for averaged in [false, true] {
            let [zero, literal] = [parse!("UFO::ZERO"), Atom::Zero].map(|mass| {
                let sum = sum(z, mass)
                    .with_dimension(&dimension)
                    .unwrap()
                    .averaged(averaged);
                assert!(sum.is_massless());
                (
                    sum.averaging_factor().unwrap(),
                    sum.expression(&p, lorentz.clone(), Some(&n), None).unwrap(),
                )
            });
            assert_eq!(zero, literal);
        }

        // A massless Z boson averages over `D - 2` states and takes the photon's axial
        // relation, without the model mass.
        let massless_z = sum(z, Atom::Zero).with_dimension(&dimension).unwrap();
        assert_eq!(
            massless_z.averaged(true).averaging_factor().unwrap(),
            Atom::num(1) / (dimension.clone() - Atom::num(2))
        );
        assert_eq!(
            SpinSum::new(z, &model)
                .unwrap()
                .with_dimension(&dimension)
                .unwrap()
                .averaged(true)
                .averaging_factor()
                .unwrap(),
            Atom::num(1) / (dimension.clone() - Atom::num(1))
        );
        for averaged in [false, true] {
            let axial = |sum: SpinSum| {
                sum.averaged(averaged)
                    .expression(&p, lorentz.clone(), Some(&n), None)
                    .unwrap()
            };
            let massless = axial(sum(z, Atom::Zero).with_dimension(&dimension).unwrap());
            assert_eq!(
                massless,
                axial(
                    SpinSum::new(photon, &model)
                        .unwrap()
                        .with_dimension(&dimension)
                        .unwrap()
                )
            );
            assert!(!massless.contains(z.symbolic_mass(&model).as_view()));
        }

        // A massless fermion given a mass gains the mass term of its completeness relation.
        let massless = SpinSum::new(neutrino, &model)
            .unwrap()
            .expression(&p, spinor.clone(), None, None)
            .unwrap();
        let massive = sum(neutrino, Atom::num(1))
            .expression(&p, spinor.clone(), None, None)
            .unwrap();
        assert!(!sum(neutrino, Atom::num(1)).is_massless());
        assert!(
            (massive - massless - Bispinor {}.new_rep(4).id(&spinor[0], &spinor[1]))
                .expand()
                .is_zero()
        );
    }
}
