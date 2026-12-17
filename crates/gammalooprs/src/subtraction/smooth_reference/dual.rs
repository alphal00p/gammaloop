//! Taylor jets of the smooth reference observable along the maps of raised poles.
//!
//! A raised pole differentiates its weighted integrand `O(k(eps)) f(eps)` in the
//! variables `eps` of its residue. The jet of `O` is evaluated directly on the jet of
//! the loop momenta: each cut edge carries `p_e(eps) = sum_i s_ei k_i(eps) + p_e^ext`
//! with the on-shell energy `sqrt(|p_e|^2 + m_e^2)`, and no LU root is re-solved.
//! Since the residues are linear in the pass-one jet `f`, the weighted residue is
//! `sum_r O^(r) R[u_r f]` over the unit monomials `u_r` of the jet shape, see
//! [`contract`].

use crate::momentum::{Rotation, ThreeMomentum};
use crate::utils::hyperdual_utils::{CutCFFVariableIndices, MonomialOrder, new_constant};
use crate::utils::{F, FloatLike};
use feynkit_observables::{FilterQuantity, HistogramBinPosition, MomentBasis, ParticleMomentsSpec};
use spenso::algebra::complex::Complex;
use std::mem;
use symbolica::domains::dual::HyperDual;
use symbolica::domains::float::{Real, SingleFloat};

/// A Taylor jet of a real quantity in the variables of one residue.
pub(crate) type Jet<T> = HyperDual<F<T>>;

/// One outgoing particle of a cut, with the jet of its unrotated spatial momentum.
#[derive(Debug, Clone)]
pub(crate) struct DualParticle<T: FloatLike> {
    pub(crate) pdg: isize,
    /// Real mass of the cut edge, which fixes the on-shell energy.
    pub(crate) mass: F<T>,
    pub(crate) momentum: ThreeMomentum<Jet<T>>,
}

impl<T: FloatLike> DualParticle<T> {
    fn energy(&self) -> Jet<T> {
        (self.momentum.norm_squared() + self.mass.clone() * &self.mass).sqrt()
    }
}

/// The final state of one cut as jets, in the frame of the observables.
#[derive(Debug, Clone)]
pub(crate) struct DualCutEvent<T: FloatLike> {
    pub(crate) incoming_pdgs: Vec<isize>,
    /// Unrotated incoming spatial momenta, which do not depend on the loop momenta.
    pub(crate) incoming: Vec<ThreeMomentum<F<T>>>,
    pub(crate) outgoing: Vec<DualParticle<T>>,
}

/// The inverse of a probe rotation as the columns `R^-1 e_i` of its matrix, applied
/// linearly to jets.
#[derive(Debug, Clone)]
pub(crate) struct InverseRotation<T: FloatLike> {
    /// `None` for the identity.
    columns: Option<[ThreeMomentum<F<T>>; 3]>,
}

impl<T: FloatLike> InverseRotation<T> {
    pub(crate) fn new(rotation: &Rotation, one: &F<T>) -> Self {
        let columns = (!rotation.is_identity()).then(|| {
            let zero = one.zero();
            let unit = |axis: usize| {
                let mut components = [zero.clone(), zero.clone(), zero.clone()];
                components[axis] = one.clone();
                let [px, py, pz] = components;
                rotation.inverse_rotate_three(&ThreeMomentum::new(px, py, pz))
            };
            [unit(0), unit(1), unit(2)]
        });
        Self { columns }
    }

    pub(crate) fn apply(&self, momentum: ThreeMomentum<Jet<T>>) -> ThreeMomentum<Jet<T>> {
        let Some([x, y, z]) = &self.columns else {
            return momentum;
        };
        let row = |pick: fn(&ThreeMomentum<F<T>>) -> &F<T>| {
            momentum.px.clone() * pick(x)
                + momentum.py.clone() * pick(y)
                + momentum.pz.clone() * pick(z)
        };
        ThreeMomentum::new(row(|c| &c.px), row(|c| &c.py), row(|c| &c.pz))
    }
}

/// The jet of `quantity` of `particle`, or `None` for `CosTheta` without a beam,
/// which fills no entry, as for real events. The conventions follow
/// [`FilterQuantity`]; branches of a real quantity at a coordinate singularity are
/// replaced by one analytic form, whose derivatives are then nonfinite.
pub(crate) fn project<T: FloatLike>(
    quantity: FilterQuantity,
    particle: &DualParticle<T>,
    beam: Option<&ThreeMomentum<F<T>>>,
) -> Option<Jet<T>> {
    let momentum = &particle.momentum;
    let transverse_squared =
        || momentum.px.clone() * &momentum.px + momentum.py.clone() * &momentum.py;
    // The sign of `pz` at the base point selects equivalent analytic forms of the
    // rapidities that are well conditioned for either sign.
    let sign = || {
        let pz = &momentum.pz.values[0];
        if *pz < pz.zero() { -pz.one() } else { pz.one() }
    };
    Some(match quantity {
        FilterQuantity::Energy => particle.energy(),
        FilterQuantity::CosThetaP => {
            let beam = beam?;
            let dot = momentum.px.clone() * &beam.px
                + momentum.py.clone() * &beam.py
                + momentum.pz.clone() * &beam.pz;
            let beam_norm = beam.norm_squared().sqrt();
            dot / (momentum.norm_squared().sqrt() * &beam_norm)
        }
        FilterQuantity::PT => transverse_squared().sqrt(),
        FilterQuantity::Rapidity => {
            // y = -s ln((pT^2 + m^2) / (E + s pz)^2) / 2.
            let sign = sign();
            let energy = particle.energy() + momentum.pz.clone() * &sign;
            let half = sign.one() / sign.from_usize(2);
            let ratio = (transverse_squared() + particle.mass.clone() * &particle.mass)
                / (energy.clone() * &energy);
            ratio.log() * &(-sign * half)
        }
        FilterQuantity::PseudoRapidity => {
            // eta = s ln((|p| + s pz) / pT).
            let sign = sign();
            let norm = momentum.norm_squared().sqrt();
            ((norm + momentum.pz.clone() * &sign) / transverse_squared().sqrt()).log() * &sign
        }
        FilterQuantity::Px => momentum.px.clone(),
        FilterQuantity::Py => momentum.py.clone(),
        FilterQuantity::Pz => momentum.pz.clone(),
        // Every particle is on shell with its edge mass, so its mass is constant.
        FilterQuantity::Mass => new_constant(&momentum.px, &particle.mass),
    })
}

/// The jets of the moments of `basis` at the jet `x`, in basis order.
pub(crate) fn moments<T: FloatLike>(basis: &MomentBasis, x: &Jet<T>) -> Vec<Jet<T>> {
    let scalar = &x.values[0];
    let one = new_constant(x, &scalar.one());
    match basis {
        MomentBasis::Monomial { count } => {
            let mut power = one;
            (0..*count)
                .map(|index| {
                    if index > 0 {
                        power = power.clone() * x;
                    }
                    power.clone()
                })
                .collect()
        }
        MomentBasis::Legendre { count } => {
            // (n + 1) P_{n+1}(x) = (2n + 1) x P_n(x) - n P_{n-1}(x).
            let mut previous = new_constant(x, &scalar.zero());
            let mut current = one;
            let mut moments = Vec::with_capacity(*count);
            for degree in 0..*count {
                moments.push(current.clone());
                if degree + 1 < *count {
                    let next = (x.clone() * &current * &scalar.from_usize(2 * degree + 1)
                        - previous * &scalar.from_usize(degree))
                        / &scalar.from_usize(degree + 1);
                    previous = mem::replace(&mut current, next);
                }
            }
            moments
        }
        MomentBasis::Polynomials(polynomials) => polynomials
            .iter()
            .map(|coefficients| {
                let (leading, lower) = coefficients
                    .split_last()
                    .expect("compiled moment polynomials are nonempty");
                lower.iter().rev().fold(
                    new_constant(x, &scalar.from_rational(leading)),
                    |value, coefficient| value * x + scalar.from_rational(coefficient),
                )
            })
            .collect(),
    }
}

/// The jets of the canonical bins of `spec` for `event`, summed over its matching
/// outgoing particles, or `None` if any coefficient of any bin is not finite.
/// `bin_count` includes underflow and overflow, and `shape` is any jet of the
/// residue's shape.
pub(crate) fn moment_bins<T: FloatLike>(
    spec: &ParticleMomentsSpec,
    event: &DualCutEvent<T>,
    bin_count: usize,
    shape: &Jet<T>,
) -> Option<Vec<Jet<T>>> {
    let n_bins = bin_count - 2;
    let mut bins = vec![new_constant(shape, &shape.values[0].zero()); bin_count];
    let beam = spec
        .beam
        .and_then(|beam| beam.find_in(&event.incoming_pdgs, &event.incoming));
    for particle in event
        .outgoing
        .iter()
        .filter(|particle| spec.pdgs.contains(&particle.pdg))
    {
        let Some(x) = project(spec.quantity, particle, beam) else {
            continue;
        };
        if !x.values.iter().all(SingleFloat::is_finite) {
            return None;
        }
        for (moment, position) in moments(&spec.basis, &x).into_iter().zip(&spec.positions) {
            let index = match position {
                HistogramBinPosition::InRange(index) => *index,
                HistogramBinPosition::Underflow => n_bins,
                HistogramBinPosition::Overflow => n_bins + 1,
            };
            bins[index] += moment;
        }
    }
    bins.iter()
        .all(|bin| bin.values.iter().all(SingleFloat::is_finite))
        .then_some(bins)
}

/// The jet weights `sum_g (O_owner - O_g)` of the owner's bin jets `owner` against
/// the bin jets of the reference groups `references`, divided by `active_groups`
/// for the mean over that many active cut groups. See
/// [`super::reference_differences`] for the scalar weights.
pub(crate) fn jet_reference_differences<T: FloatLike>(
    owner: &[Jet<T>],
    references: &[Vec<Jet<T>>],
    active_groups: Option<usize>,
) -> Vec<Jet<T>> {
    let mut weights = owner
        .iter()
        .map(|bin| new_constant(bin, &bin.values[0].zero()))
        .collect::<Vec<_>>();
    for reference in references {
        for ((weight, owner), bin) in weights.iter_mut().zip(owner).zip(reference) {
            *weight += owner.clone() - bin;
        }
    }
    if let Some(count) = active_groups {
        for weight in &mut weights {
            let count = weight.values[0].from_usize(count);
            *weight = weight.clone() / &count;
        }
    }
    weights
}

/// The bin jets of one weight in the jet shape whose variables are `axes`.
#[derive(Debug, Clone)]
pub(crate) struct WeightJets<T: FloatLike> {
    pub(crate) axes: CutCFFVariableIndices,
    pub(crate) bins: Vec<Jet<T>>,
}

/// The weighted residue `sum_r W^(r) C_r` of every bin, where `C_r` is the residue
/// of the unit monomial `r` times the pass-one jet. Each coefficient `W^(r)` is read
/// from the first of `weights` whose shape contains `r`; every shape is a jet of
/// the same function of the canonical variables. Returns `None` if no shape
/// contains a monomial of `basis_totals`.
pub(crate) fn contract<T: FloatLike>(
    weights: &[WeightJets<T>],
    basis_totals: &[(MonomialOrder, Complex<F<T>>)],
    zero: &F<T>,
) -> Option<Vec<Complex<F<T>>>> {
    let bin_count = weights.first()?.bins.len();
    let mut totals = vec![Complex::new_re(zero.clone()); bin_count];
    for (monomial, residue) in basis_totals {
        let (jets, position) = weights.iter().find_map(|jets| {
            let position = monomial.position_in(jets.bins.first()?, jets.axes)?;
            Some((jets, position))
        })?;
        for (total, bin) in totals.iter_mut().zip(&jets.bins) {
            *total += residue.clone() * Complex::new_re(bin.values[position].clone());
        }
    }
    Some(totals)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::momentum::RotationMethod;
    use crate::utils::ArbPrec;
    use crate::utils::hyperdual_utils::{mixed_derivative_shape, simple_n_deriv_shape};
    use feynkit_observables::BeamReference;
    use symbolica::domains::rational::Rational;

    type A = ArbPrec;

    fn f(value: f64) -> F<A> {
        F::<A>::from_f64(value)
    }

    /// The jet of `eps` about `at` in `shape`, constant for a shape without `eps`.
    fn eps(shape: &[Vec<usize>], at: &F<A>) -> Jet<A> {
        if shape.len() == 1 {
            HyperDual::from_values(shape.to_vec(), vec![at.clone()])
        } else {
            HyperDual::<F<A>>::new(shape.to_vec()).variable(0, at.clone())
        }
    }

    /// The particle with momentum `base + eps direction` and mass `mass`.
    fn particle(
        shape: &[Vec<usize>],
        at: &F<A>,
        base: [f64; 3],
        direction: [f64; 3],
        mass: f64,
    ) -> DualParticle<A> {
        let eps = eps(shape, at);
        let component =
            |axis: usize| new_constant(&eps, &f(base[axis])) + eps.clone() * &f(direction[axis]);
        DualParticle {
            pdg: 1,
            mass: f(mass),
            momentum: ThreeMomentum::new(component(0), component(1), component(2)),
        }
    }

    /// Taylor coefficients `g(0), g'(0), g''(0) / 2` of `g` by central differences.
    fn taylor(g: impl Fn(&F<A>) -> F<A>) -> [F<A>; 3] {
        let h = f(1e-60);
        let zero = h.zero();
        let center = g(&zero);
        let plus = g(&h);
        let minus = g(&(-h.clone()));
        let two = h.from_usize(2);
        [
            center.clone(),
            (plus.clone() - &minus) / &(two.clone() * &h),
            (plus + &minus - &(two.clone() * &center)) / &(two * &h * &h),
        ]
    }

    fn assert_close(jet: &Jet<A>, expected: &[F<A>; 3], what: &str) {
        for (order, (value, expected)) in jet.values.iter().zip(expected).enumerate() {
            let scale = expected.abs().max(f(1.0));
            let error = (value.clone() - expected).abs() / &scale;
            assert!(
                error < f(1e-50),
                "{what}: coefficient {order} is {value}, expected {expected}"
            );
        }
    }

    const QUANTITIES: [FilterQuantity; 9] = [
        FilterQuantity::Energy,
        FilterQuantity::CosThetaP,
        FilterQuantity::PT,
        FilterQuantity::Rapidity,
        FilterQuantity::PseudoRapidity,
        FilterQuantity::Px,
        FilterQuantity::Py,
        FilterQuantity::Pz,
        FilterQuantity::Mass,
    ];

    /// The quantity of the real momentum `p` with mass `mass`, from its textbook form.
    fn real_quantity(quantity: FilterQuantity, p: [F<A>; 3], mass: &F<A>, beam: [F<A>; 3]) -> F<A> {
        let [px, py, pz] = p;
        let half = f(0.5);
        let transverse = (px.clone() * &px + &(py.clone() * &py)).sqrt();
        let norm = (px.clone() * &px + &(py.clone() * &py) + &(pz.clone() * &pz)).sqrt();
        let energy = (norm.clone() * &norm + &(mass.clone() * mass)).sqrt();
        match quantity {
            FilterQuantity::Energy => energy,
            FilterQuantity::CosThetaP => {
                let [bx, by, bz] = beam;
                let beam_norm =
                    (bx.clone() * &bx + &(by.clone() * &by) + &(bz.clone() * &bz)).sqrt();
                (px * &bx + &(py * &by) + &(pz * &bz)) / &(norm * &beam_norm)
            }
            FilterQuantity::PT => transverse,
            FilterQuantity::Rapidity => ((energy.clone() + &pz) / &(energy - &pz)).log() * &half,
            FilterQuantity::PseudoRapidity => ((norm.clone() + &pz) / &(norm - &pz)).log() * &half,
            FilterQuantity::Px => px,
            FilterQuantity::Py => py,
            FilterQuantity::Pz => pz,
            FilterQuantity::Mass => mass.clone(),
        }
    }

    #[test]
    fn every_quantity_jet_matches_arbitrary_precision_finite_differences() {
        let shape = simple_n_deriv_shape(2);
        let beam = [0.2, -0.3, 1.1];
        let beam_momentum = ThreeMomentum::new(f(beam[0]), f(beam[1]), f(beam[2]));
        let direction = [0.4, -0.7, 0.9];
        // Both signs of `pz` select the two analytic forms of the rapidities.
        for base in [[1.3, 0.6, 0.8], [-0.5, 1.2, -1.7]] {
            for quantity in QUANTITIES {
                let jet = project(
                    quantity,
                    &particle(&shape, &f(0.0), base, direction, 0.75),
                    Some(&beam_momentum),
                )
                .expect("a beam is given");
                let expected = taylor(|at| {
                    let p =
                        [0, 1, 2].map(|axis| f(base[axis]) + &(at.clone() * &f(direction[axis])));
                    real_quantity(quantity, p, &f(0.75), beam.map(f))
                });
                assert_close(&jet, &expected, &format!("{quantity:?} at {base:?}"));
            }
        }
    }

    #[test]
    fn cos_theta_without_its_beam_fills_no_entry() {
        let shape = simple_n_deriv_shape(1);
        let particle = particle(&shape, &f(0.0), [1.0, 0.0, 1.0], [0.0, 1.0, 0.0], 0.0);
        assert!(project(FilterQuantity::CosThetaP, &particle, None).is_none());
    }

    #[test]
    fn every_moment_basis_jet_matches_arbitrary_precision_finite_differences() {
        let shape = simple_n_deriv_shape(2);
        let x0 = f(0.37);
        let x = eps(&shape, &f(0.0)) + x0.clone();
        let polynomials = vec![
            vec![Rational::from(1), Rational::from(2)],
            vec![Rational::from(0), Rational::new(-1, 3), Rational::from(5)],
        ];
        type RealMoment = fn(&F<A>, usize) -> F<A>;
        let cases: [(MomentBasis, RealMoment); 3] = [
            (MomentBasis::Monomial { count: 4 }, |x, n| {
                (0..n).fold(f(1.0), |power, _| power * x)
            }),
            (MomentBasis::Legendre { count: 5 }, |x, n| {
                let x2 = x.clone() * x;
                match n {
                    0 => f(1.0),
                    1 => x.clone(),
                    2 => (f(3.0) * &x2 - &f(1.0)) / &f(2.0),
                    3 => (f(5.0) * &x2 - &f(3.0)) * x / &f(2.0),
                    4 => (f(35.0) * &x2 * &x2 - &(f(30.0) * &x2) + &f(3.0)) / &f(8.0),
                    _ => unreachable!(),
                }
            }),
            (MomentBasis::Polynomials(polynomials), |x, n| match n {
                0 => f(1.0) + &(f(2.0) * x),
                1 => x.clone() * x * &f(5.0) - &(x.clone() / &f(3.0)),
                _ => unreachable!(),
            }),
        ];
        for (basis, real) in cases {
            let jets = moments(&basis, &x);
            assert_eq!(jets.len(), basis.count());
            for (degree, jet) in jets.iter().enumerate() {
                let expected = taylor(|at| real(&(x0.clone() + at), degree));
                assert_close(jet, &expected, &format!("{basis:?} moment {degree}"));
            }
        }
    }

    fn spec(quantity: FilterQuantity, positions: Vec<HistogramBinPosition>) -> ParticleMomentsSpec {
        ParticleMomentsSpec {
            pdgs: vec![1],
            quantity,
            beam: Some(BeamReference::Pdg(11)),
            basis: MomentBasis::Monomial {
                count: positions.len(),
            },
            positions,
        }
    }

    fn event(particles: Vec<DualParticle<A>>) -> DualCutEvent<A> {
        DualCutEvent {
            incoming_pdgs: vec![11],
            incoming: vec![ThreeMomentum::new(f(0.0), f(0.0), f(2.0))],
            outgoing: particles,
        }
    }

    #[test]
    fn moment_bins_sum_matching_particles_into_their_positions() {
        let shape = simple_n_deriv_shape(1);
        let zero = f(0.0);
        let mut other = particle(&shape, &zero, [0.0, 3.0, 0.5], [1.0, 0.0, 0.0], 0.0);
        other.pdg = 2;
        let event = event(vec![
            particle(&shape, &zero, [1.0, 0.0, 1.0], [0.0, 1.0, 0.0], 0.0),
            particle(&shape, &zero, [0.0, 2.0, -1.0], [0.0, 0.0, 1.0], 0.0),
            other,
        ]);
        let positions = vec![
            HistogramBinPosition::Underflow,
            HistogramBinPosition::InRange(0),
            HistogramBinPosition::Overflow,
        ];
        let bins = moment_bins(
            &spec(FilterQuantity::Pz, positions),
            &event,
            3,
            &eps(&shape, &zero),
        )
        .expect("finite jets");
        // pz = 1 and -1 + eps: the monomials 1, pz and pz^2 fill the underflow (bin 1),
        // the only bin (0) and the overflow (bin 2), summed over both particles.
        assert_eq!(bins[0].values, vec![f(0.0), f(1.0)]);
        assert_eq!(bins[1].values, vec![f(2.0), f(0.0)]);
        assert_eq!(bins[2].values, vec![f(2.0), f(-2.0)]);
    }

    #[test]
    fn nonfinite_jet_coefficients_reject_the_bins() {
        let shape = simple_n_deriv_shape(1);
        let zero = f(0.0);
        // pT = |eps| has no derivative at eps = 0.
        let event = event(vec![particle(
            &shape,
            &zero,
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            0.0,
        )]);
        let spec = spec(
            FilterQuantity::PT,
            vec![
                HistogramBinPosition::InRange(0),
                HistogramBinPosition::Overflow,
            ],
        );
        assert!(moment_bins(&spec, &event, 3, &eps(&shape, &zero)).is_none());
    }

    #[test]
    fn inverse_rotation_of_jets_matches_the_real_inverse_rotation() {
        let shape = simple_n_deriv_shape(1);
        let rotation = Rotation::new(RotationMethod::EulerAngles(0.3, -1.1, 0.7));
        let inverse = InverseRotation::<A>::new(&rotation, &f(1.0));
        let base = [0.4, -1.2, 2.5];
        let direction = [1.5, 0.25, -0.6];
        let rotated = inverse.apply(particle(&shape, &f(0.0), base, direction, 0.0).momentum);
        let real = |v: [f64; 3]| {
            rotation.inverse_rotate_three(&ThreeMomentum::new(f(v[0]), f(v[1]), f(v[2])))
        };
        let (base, direction) = (real(base), real(direction));
        for (jet, (b, d)) in [
            (&rotated.px, (&base.px, &direction.px)),
            (&rotated.py, (&base.py, &direction.py)),
            (&rotated.pz, (&base.pz, &direction.pz)),
        ] {
            assert!((jet.values[0].clone() - b).abs() < f(1e-12));
            assert!((jet.values[1].clone() - d).abs() < f(1e-12));
        }
    }

    #[test]
    fn mean_jet_reference_differences_divide_by_the_active_groups() {
        let shape = simple_n_deriv_shape(1);
        let x = eps(&shape, &f(0.0));
        let owner = vec![x.clone() * &f(3.0) + f(1.0)];
        let references = vec![vec![x.clone() + f(2.0)], vec![x.clone() * &f(-1.0)]];
        let weights = jet_reference_differences(&owner, &references, Some(3));
        // ((1 + 3x) - (2 + x) + (1 + 3x) - (-x)) / 3 = 6x / 3.
        assert_eq!(weights[0].values[0], f(0.0));
        assert_eq!(weights[0].values[1], f(2.0));
    }

    #[test]
    fn contraction_reads_each_monomial_from_a_shape_containing_it() {
        // An LU and a left-threshold jet that share only their constant term.
        let lu = CutCFFVariableIndices::LU_RESIDUE;
        let left = CutCFFVariableIndices {
            lu_cut: None,
            left_threshold: Some(0),
            right_threshold: None,
        };
        let lu_jet = HyperDual::from_values(simple_n_deriv_shape(2), vec![f(1.0), f(2.0), f(3.0)]);
        let left_jet = HyperDual::from_values(mixed_derivative_shape(&[1]), vec![f(1.0), f(5.0)]);
        let weights = [
            WeightJets {
                axes: lu,
                bins: vec![lu_jet],
            },
            WeightJets {
                axes: left,
                bins: vec![left_jet],
            },
        ];
        let residue = |value: f64| Complex::new(f(value), f(-value));
        let monomial = |lu, left| MonomialOrder { lu, left, right: 0 };
        let basis = [
            (MonomialOrder::CONSTANT, residue(7.0)),
            (monomial(1, 0), residue(11.0)),
            (monomial(2, 0), residue(13.0)),
            (monomial(0, 1), residue(17.0)),
        ];
        let total = contract(&weights, &basis, &f(0.0)).expect("every monomial is present");
        // 7 + 2 * 11 + 3 * 13 + 5 * 17.
        assert_eq!(total, vec![residue(153.0)]);
        assert!(contract(&weights, &[(monomial(1, 1), residue(1.0))], &f(0.0)).is_none());
    }

    #[test]
    fn degree_zero_moments_reject_nonfinite_quantity_jets() {
        let shape = simple_n_deriv_shape(1);
        let t = eps(&shape, &f(0.0));
        // Particle along the beam axis with nonzero transverse jet derivative:
        // pT has a nonfinite first derivative (`d pT / dt = 0 / 0 = NaN`).
        let particle = DualParticle {
            pdg: 1001,
            momentum: ThreeMomentum::new(
                t.clone(),
                new_constant(&t, &f(0.0)),
                new_constant(&t, &f(1.5)),
            ),
            mass: f(1.0),
        };
        let event = DualCutEvent {
            incoming_pdgs: vec![],
            incoming: vec![],
            outgoing: vec![particle],
        };
        for basis in [
            MomentBasis::Monomial { count: 1 },
            MomentBasis::Legendre { count: 1 },
            MomentBasis::Polynomials(vec![vec![Rational::one()]]),
        ] {
            let spec = ParticleMomentsSpec {
                pdgs: vec![1001],
                quantity: FilterQuantity::PT,
                beam: None,
                basis,
                positions: vec![HistogramBinPosition::InRange(0)],
            };
            assert!(
                moment_bins(&spec, &event, 3, &t).is_none(),
                "degree-0 moment must reject nonfinite quantity jet"
            );
        }
    }
}
