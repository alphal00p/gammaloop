//! The boundary guard: a smooth Bernoulli partition of unity over the observable sectors of a
//! counterterm's projected point.
//!
//! A cut `i` belongs to the sector `b` of a residue when its event at the projected point has
//! the residue's key, `s_i = b`. Sharp membership jumps where a cut's event crosses a selector
//! bound or a bin edge, which moves a threshold counterterm between sectors discontinuously. The
//! guard replaces it with the membership probability
//!
//! `u_{i,b} = 1{s_i = b} prod_c u(d_{i,c} / rho_i)`,
//!
//! where `d_{i,c}` are the individual dimensionless boundary distances of the event of cut `i`
//! (see [`PartitionClassification`](crate::observables::PartitionClassification)), `u` is
//! the septic ramp of [`BoundaryGuard::ramp`] over the band `[delta_0, delta_1]`, and
//!
//! `rho_i = prod_{j ~ i} h((eta_i^2 + eta_j^2) / Q^2)`, `h(s) = s / (s + kappa^2)`,
//! `kappa = 1/20`,
//!
//! shrinks the band near every IR neighbour `j` of `i`, so that the guard is sharp on the
//! pinches where IR-connected cuts share their events. The residue of cut `k` then weights the
//! sector `I` by
//!
//! `P^{(k)}_{I,b} = p_{I,b} + (1 - u_{k,b}) 1{I = {k}}`, with
//! `p_{I,b} = prod_{i in I} u_{i,b} prod_{j not in I} (1 - u_{j,b})`,
//!
//! summed over `I` containing `k` only, so `sum_{I ∋ k} P^{(k)}_{I,b} = 1`. Only transitional cuts
//! with `0 < u < 1` branch; cuts with `u` exactly zero or one, and every constant factor, keep
//! constant hyper-dual jets.
//!
//! The residue of a pole of order `M` takes `M - 1` derivatives of the weights, so the weights
//! must be `C^{M-1}` for the residues to stay continuous across the band edges. The ramp is
//! `C^3`, which is exact through `M = 4`; a pole of higher order would jump at `delta_0` and
//! `delta_1`.
//!
//! A boundary distance or shrink that is not finite leaves the membership undefined, whatever
//! the key comparison says: the membership is then not a number, in a sharp band too, and
//! [`residue_sector_distribution`] reports it instead of expanding sectors.

use thiserror::Error;
use typed_index_collections::TiSlice;

use crate::utils::{F, FloatLike};

use super::cut_mask::{CutMask, FamilyCutId};
use super::jet_scalar::JetScalar;
use super::sector_plan::IrConnectivity;

/// The largest number of transitional cuts whose sectors one counterterm expands.
pub const MAX_TRANSITIONAL_CUTS: usize = 16;

/// The inverse squared width `1 / kappa^2` of the IR shrink `h(s) = s / (s + kappa^2)`.
const INVERSE_KAPPA_SQUARED: usize = 400;

/// Why the sector distribution of a counterterm cannot be expanded.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum BoundaryGuardError {
    #[error(
        "{count} cuts lie inside the boundary-guard band at one counterterm point, more than the \
         {MAX_TRANSITIONAL_CUTS} whose sectors are expanded"
    )]
    TooManyTransitionalCuts { count: usize },
    #[error("the sector membership of cut {cut} is not finite", cut = cut.0)]
    NonFiniteMembership { cut: FamilyCutId },
}

/// The boundary-guard band, IR shrink and multichannel scale at the working precision.
#[derive(Clone, Debug)]
pub(crate) struct BoundaryGuard<T: FloatLike> {
    lower: F<T>,
    upper: F<T>,
    q_squared: F<T>,
}

impl<T: FloatLike> BoundaryGuard<T> {
    /// The guard of the validated user band `[delta_0, delta_1]` and multichannel scale `Q`.
    pub(crate) fn new(band: [f64; 2], scale: f64) -> Self {
        // User settings enter the working precision here, at their boundary.
        let [lower, upper] = band.map(F::<T>::from_f64);
        let scale = F::<T>::from_f64(scale);
        Self {
            lower,
            upper,
            q_squared: &scale * &scale,
        }
    }

    /// Whether the band is `[0, 0]`, so sector membership is the sharp key comparison.
    pub(crate) fn is_sharp(&self) -> bool {
        self.upper == self.upper.zero()
    }

    /// The septic ramp `u(t)`: zero for `t <= delta_0`, one for `t >= delta_1` and
    /// `s^4 (35 - 84 s + 70 s^2 - 20 s^3)` with `s = (t - delta_0) / (delta_1 - delta_0)` between,
    /// which is three times continuously differentiable. A sharp band gives one. A `t` that is
    /// not a number stays not a number in every band.
    pub(crate) fn ramp<S: JetScalar<Base = T>>(&self, t: &S) -> S {
        if t.primal().is_nan() {
            return t.not_a_number();
        }
        if self.is_sharp() || t.primal() >= &self.upper {
            return t.one();
        }
        if t.primal() <= &self.lower {
            return t.zero();
        }
        let s = (t.clone() - t.constant(&self.lower)) / t.constant(&(&self.upper - &self.lower));
        let s_squared = s.clone() * s.clone();
        let polynomial = t.integer(35) - t.integer(84) * s.clone()
            + t.integer(70) * s_squared.clone()
            - t.integer(20) * s_squared.clone() * s;
        s_squared.clone() * s_squared * polynomial
    }

    /// The band shrink `rho_i = prod_{j ~ i} h((eta_i^2 + eta_j^2) / Q^2)` of a cut with E-surface
    /// value `eta` and IR neighbours of values `neighbour_etas`; one without IR neighbours.
    pub(crate) fn shrink<'a, S: JetScalar<Base = T> + 'a>(
        &self,
        eta: &S,
        neighbour_etas: impl IntoIterator<Item = &'a S>,
    ) -> S {
        let q_squared = eta.constant(&self.q_squared);
        let kappa_squared = eta.one() / eta.integer(INVERSE_KAPPA_SQUARED);
        let eta_squared = eta.clone() * eta.clone();
        neighbour_etas
            .into_iter()
            .fold(eta.one(), |product, neighbour| {
                let s = (eta_squared.clone() + neighbour.clone() * neighbour.clone())
                    / q_squared.clone();
                product * (s.clone() / (s + kappa_squared.clone()))
            })
    }

    /// [`Self::shrink`] for `cut` of a family with E-surface values `etas`.
    pub(crate) fn shrink_at<S: JetScalar<Base = T>>(
        &self,
        connectivity: &IrConnectivity,
        etas: &TiSlice<FamilyCutId, S>,
        cut: FamilyCutId,
    ) -> S {
        self.shrink(
            &etas[cut],
            connectivity
                .neighbours(cut)
                .iter()
                .map(|neighbour| &etas[neighbour]),
        )
    }

    /// Whether the membership with these values varies around them: the key matches, no distance
    /// puts the cut outside the sector, and some `d_{i,c} / rho_i` lies inside the band.
    ///
    /// The membership itself cannot decide this, as a product of ramps inside the band can round
    /// to zero or one.
    pub(crate) fn is_transitional(
        &self,
        key_matches: bool,
        distances: &[F<T>],
        rho: &F<T>,
    ) -> bool {
        key_matches
            && !self.is_sharp()
            && rho > &rho.zero()
            && distances.iter().all(|distance| distance / rho > self.lower)
            && distances.iter().any(|distance| distance / rho < self.upper)
    }

    /// Indices of distances strictly inside the non-saturated part of the guard band
    /// (`d / rho < delta_1`). Any omitted distance has `ramp(d / rho) === 1` with zero derivatives.
    pub(crate) fn transitional_distance_indices(
        &self,
        distances: &[F<T>],
        rho: &F<T>,
    ) -> Vec<usize> {
        distances
            .iter()
            .enumerate()
            .filter_map(|(index, distance)| (distance / rho < self.upper).then_some(index))
            .collect()
    }

    /// The membership `u_{i,b} = 1{s_i = b} prod_c u(d_{i,c} / rho_i)` of a cut whose key
    /// comparison is `key_matches`, with boundary distances `distances` and band shrink `rho`.
    ///
    /// On a pinch, `rho = 0`, a cut away from every boundary is in the sector and a cut on one
    /// is not. A nonfinite distance or shrink gives a membership that is not a number.
    pub(crate) fn membership<S: JetScalar<Base = T>>(
        &self,
        key_matches: bool,
        distances: &[S],
        rho: &S,
    ) -> S {
        if !rho.has_finite_coefficients()
            || distances
                .iter()
                .any(|distance| !distance.has_finite_coefficients())
        {
            return rho.not_a_number();
        }
        if !key_matches {
            return rho.zero();
        }
        if self.is_sharp() {
            return rho.one();
        }
        let zero = rho.primal().zero();
        let mut product = rho.one();
        for distance in distances {
            let factor = if rho.primal() == &zero {
                if distance.primal() > &zero {
                    rho.one()
                } else {
                    rho.zero()
                }
            } else {
                self.ramp(&(distance.clone() / rho.clone()))
            };
            if factor.is_exactly(&zero) {
                return factor;
            }
            product = product * factor;
        }
        product
    }
}

/// The sectors `I ∋ k` of the residue of cut `position` and their weights `P^{(k)}_{I,b}`, from
/// the membership `u_{i,b}` of every family cut.
///
/// # Errors
///
/// Returns [`BoundaryGuardError::TooManyTransitionalCuts`] when more than
/// [`MAX_TRANSITIONAL_CUTS`] cuts other than `position` have `0 < u < 1`, and
/// [`BoundaryGuardError::NonFiniteMembership`] when a membership or its jet is not finite.
pub(crate) fn residue_sector_distribution<S: JetScalar>(
    position: FamilyCutId,
    memberships: &TiSlice<FamilyCutId, S>,
) -> Result<Vec<(CutMask, S)>, BoundaryGuardError> {
    if let Some((cut, _)) = memberships
        .iter_enumerated()
        .find(|(_, membership)| !membership.has_finite_coefficients())
    {
        return Err(BoundaryGuardError::NonFiniteMembership { cut });
    }
    let reference = &memberships[position];
    let zero = reference.primal().zero();
    let one = reference.primal().one();
    let alone: CutMask = [position].into_iter().collect();
    let own = reference.clone();
    if own.is_exactly(&zero) {
        return Ok(vec![(alone, own.one())]);
    }
    let mut certain = alone;
    let mut transitional = CutMask::EMPTY;
    for (cut, membership) in memberships.iter_enumerated() {
        if cut == position || membership.is_exactly(&zero) {
            continue;
        }
        if membership.is_exactly(&one) {
            certain.insert(cut);
        } else {
            transitional.insert(cut);
        }
    }
    if transitional.len() > MAX_TRANSITIONAL_CUTS {
        return Err(BoundaryGuardError::TooManyTransitionalCuts {
            count: transitional.len(),
        });
    }
    let own_is_one = own.is_exactly(&one);
    let mut distribution = Vec::with_capacity(1 << transitional.len());
    for chosen in transitional.supersets_within(CutMask::EMPTY) {
        let mut weight = own.clone();
        for cut in transitional.iter() {
            weight = if chosen.contains(cut) {
                weight * memberships[cut].clone()
            } else {
                weight * (own.one() - memberships[cut].clone())
            };
        }
        let sector = certain.union(chosen);
        if sector == alone && !own_is_one {
            weight = weight + (own.one() - own.clone());
        }
        distribution.push((sector, weight));
    }
    if certain != alone && !own_is_one {
        distribution.push((alone, own.one() - own));
    }
    Ok(distribution)
}

#[cfg(test)]
mod tests {
    use symbolica::domains::dual::HyperDual;
    use typed_index_collections::TiVec;

    use crate::utils::F;
    use crate::utils::hyperdual_utils::{new_constant, simple_n_deriv_shape};

    use super::super::cut_mask::{CutMask, FamilyCutId};
    use super::super::jet_scalar::JetScalar;
    use super::{BoundaryGuard, BoundaryGuardError, residue_sector_distribution};

    fn guard() -> BoundaryGuard<f64> {
        BoundaryGuard::new([0.005, 0.02], 1.0)
    }

    fn mask(positions: &[usize]) -> CutMask {
        positions.iter().copied().map(FamilyCutId).collect()
    }

    fn dual_variable(value: f64, order: usize) -> HyperDual<F<f64>> {
        HyperDual::<F<f64>>::new(simple_n_deriv_shape(order)).variable(0, F(value))
    }

    #[test]
    fn observable_sector_ramp_is_three_times_continuously_differentiable() {
        let guard = guard();
        let (lower, upper) = (0.005, 0.02);
        // Derivatives of u(t) through third order vanish at both band edges and match the
        // outside constants; the jet agrees with finite differences inside the band.
        for (edge, value) in [(lower, 0.0), (upper, 1.0)] {
            // The third derivative vanishes linearly at the edges.
            let jet = guard.ramp(&dual_variable(edge + 1e-17, 3));
            assert!((jet.values[0].0 - value).abs() < 1e-9);
            for derivative in &jet.values[1..] {
                assert!(derivative.0.abs() < 1e-6, "{jet:?}");
            }
        }
        let t = 0.011;
        let jet = guard.ramp(&dual_variable(t, 2));
        let h = 1e-6;
        let at = |x: f64| guard.ramp(&F(x)).0;
        let first = (at(t + h) - at(t - h)) / (2.0 * h);
        let second = (at(t + h) - 2.0 * at(t) + at(t - h)) / (h * h);
        assert!((jet.values[0].0 - at(t)).abs() < 1e-15);
        assert!((jet.values[1].0 - first).abs() < 1e-6 * first.abs());
        // Taylor coefficient of order two is half the second derivative.
        assert!((2.0 * jet.values[2].0 - second).abs() < 1e-3 * second.abs());
        assert_eq!(guard.ramp(&F(0.001)), F(0.0));
        assert_eq!(guard.ramp(&F(0.5)), F(1.0));
        let sharp = BoundaryGuard::<f64>::new([0.0, 0.0], 1.0);
        assert_eq!(sharp.ramp(&F(0.0)), F(1.0));
    }

    #[test]
    fn observable_sector_shrink_vanishes_on_ir_pinches_only() {
        let guard = guard();
        assert_eq!(guard.shrink(&F(0.3), [].iter()), F(1.0));
        let neighbours = [F(0.0)];
        assert_eq!(guard.shrink(&F(0.0), neighbours.iter()), F(0.0));
        let far = guard.shrink(&F(1.0), neighbours.iter()).0;
        assert!((far - 1.0 / (1.0 + 1.0 / 400.0)).abs() < 1e-15);
        // A shrinking band keeps a cut away from the boundary in its sector.
        let rho = guard.shrink(&F(1e-3), neighbours.iter());
        assert!(rho.0 < 1e-3);
        assert_eq!(guard.membership(true, &[F(1e-4)], &rho), F(1.0));
        assert_eq!(guard.membership(true, &[F(1e-4)], &F(0.0)), F(1.0));
        assert_eq!(guard.membership(true, &[F(0.0)], &F(0.0)), F(0.0));
        assert_eq!(guard.membership(false, &[F(1.0)], &F(1.0)), F(0.0));
    }

    #[test]
    fn observable_sector_nonfinite_distances_fail_closed() {
        let sharp = BoundaryGuard::<f64>::new([0.0, 0.0], 1.0);
        for guard in [guard(), sharp] {
            assert!(guard.ramp(&F(f64::NAN)).0.is_nan());
            for key_matches in [true, false] {
                for rho in [0.7, 0.0] {
                    for distance in [f64::NAN, f64::INFINITY] {
                        // Neither a vanishing nor a certain factor next to it hides the value.
                        for other in [0.0, 1.0] {
                            let distances = [F(other), F(distance)];
                            let membership = guard.membership(key_matches, &distances, &F(rho));
                            assert!(membership.0.is_nan(), "{distances:?} at rho = {rho}");
                        }
                        let jet = dual_variable(distance, 2);
                        let rho = new_constant(&jet, &F(rho));
                        assert!(
                            guard.membership(key_matches, &[jet], &rho).values[0]
                                .0
                                .is_nan()
                        );
                    }
                }
                let membership = guard.membership(key_matches, &[F(1.0)], &F(f64::NAN));
                assert!(membership.0.is_nan());
            }
        }
        let memberships: TiVec<FamilyCutId, F<f64>> =
            [1.0, 0.0, f64::NAN].map(F).into_iter().collect();
        for position in [0, 1, 2].map(FamilyCutId) {
            assert_eq!(
                residue_sector_distribution(position, &memberships),
                Err(BoundaryGuardError::NonFiniteMembership {
                    cut: FamilyCutId(2)
                })
            );
        }
    }

    #[test]
    fn observable_sector_exact_memberships_have_vanishing_jets() {
        // A jet whose value rounds to one still branches while its derivatives do not vanish.
        let mut almost_one = dual_variable(1.0, 2);
        assert!(!almost_one.is_exactly(&F(1.0)));
        let memberships: TiVec<FamilyCutId, HyperDual<F<f64>>> =
            [new_constant(&almost_one, &F(1.0)), almost_one.clone()]
                .into_iter()
                .collect();
        let distribution = residue_sector_distribution(FamilyCutId(0), &memberships).unwrap();
        assert_eq!(distribution.len(), 2);
        for order in 0..3 {
            let total: f64 = distribution
                .iter()
                .map(|(_, weight)| weight.values[order].0)
                .sum();
            assert_eq!(total, if order == 0 { 1.0 } else { 0.0 });
        }
        almost_one.values[1] = F(0.0);
        assert!(almost_one.is_exactly(&F(1.0)));
    }

    #[test]
    fn observable_sector_distribution_is_a_partition_of_unity() {
        let memberships: TiVec<FamilyCutId, F<f64>> =
            [0.3, 1.0, 0.0, 0.6, 0.9].map(F).into_iter().collect();
        let distribution = residue_sector_distribution(FamilyCutId(0), &memberships).unwrap();
        let total = distribution
            .iter()
            .fold(F(0.0), |total, (_, weight)| total + *weight);
        assert!((total.0 - 1.0).abs() < 1e-15);
        // Every sector holds the residue and excludes the cut outside the key; the certain cut
        // joins every sector but the residue alone.
        assert!(distribution.iter().all(|(sector, _)| {
            sector.contains(FamilyCutId(0))
                && !sector.contains(FamilyCutId(2))
                && (*sector == mask(&[0]) || sector.contains(FamilyCutId(1)))
        }));
        // The residue cut falls out of its sector with probability 0.7, reassigned to {0}.
        let alone = distribution
            .iter()
            .find(|(sector, _)| *sector == mask(&[0]))
            .unwrap();
        assert!((alone.1.0 - 0.7).abs() < 1e-15);
        let full = distribution
            .iter()
            .find(|(sector, _)| *sector == mask(&[0, 1, 3, 4]))
            .unwrap();
        assert!((full.1.0 - 0.3 * 0.6 * 0.9).abs() < 1e-15);

        let excluded: TiVec<FamilyCutId, F<f64>> = [0.0, 0.5].map(F).into_iter().collect();
        assert_eq!(
            residue_sector_distribution(FamilyCutId(0), &excluded).unwrap(),
            vec![(mask(&[0]), F(1.0))]
        );
        let many: TiVec<FamilyCutId, F<f64>> = (0..20).map(|_| F(0.5)).collect();
        assert_eq!(
            residue_sector_distribution(FamilyCutId(0), &many),
            Err(BoundaryGuardError::TooManyTransitionalCuts { count: 19 })
        );
    }

    #[test]
    fn observable_sector_distribution_jets_match_finite_differences() {
        // The memberships of a residue and two transitional cuts as functions of one variable.
        let guard = guard();
        let memberships_at = |x: HyperDual<F<f64>>| -> TiVec<FamilyCutId, HyperDual<F<f64>>> {
            let offset = |value: f64| x.clone() + new_constant(&x, &F(value));
            [
                guard.ramp(&offset(0.01)),
                guard.ramp(&offset(0.004)),
                guard.ramp(&offset(-0.003)),
            ]
            .into_iter()
            .collect()
        };
        let x = 0.002;
        let jets =
            residue_sector_distribution(FamilyCutId(0), &memberships_at(dual_variable(x, 2)))
                .unwrap();
        let h = 1e-6;
        for (sector, jet) in &jets {
            let value = |x: f64| {
                residue_sector_distribution(FamilyCutId(0), &memberships_at(dual_variable(x, 2)))
                    .unwrap()
                    .into_iter()
                    .find(|(other, _)| other == sector)
                    .map_or(0.0, |(_, weight)| weight.primal().0)
            };
            let first = (value(x + h) - value(x - h)) / (2.0 * h);
            let second = (value(x + h) - 2.0 * value(x) + value(x - h)) / (h * h);
            assert!((jet.values[1].0 - first).abs() < 1e-5 * (1.0 + first.abs()));
            assert!((2.0 * jet.values[2].0 - second).abs() < 1e-2 * (1.0 + second.abs()));
        }
        let total = jets
            .iter()
            .fold(new_constant(&jets[0].1, &F(0.0)), |total, (_, weight)| {
                total + weight.clone()
            });
        assert!((total.values[0].0 - 1.0).abs() < 1e-14);
        assert!(total.values[1..].iter().all(|value| value.0.abs() < 1e-10));
    }
}
