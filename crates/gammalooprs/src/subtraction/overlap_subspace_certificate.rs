//! Exact infeasibility certificates for threshold overlap SOCPs.
//!
//! Clarabel solves `A x + s = b` with `s` in a product cone `K`. A vector `z` in the dual cone
//! `K*` with `Aᵀz = 0` and `bᵀz < 0` proves that no `x` exists, since a feasible `x` would give
//! `0 <= zᵀs = bᵀz - (Aᵀz)ᵀx = bᵀz`. A threshold overlap problem is feasible exactly when the
//! closed interiors of its E-surfaces intersect, so such a vector proves that they are disjoint.
//!
//! Clarabel can stop short of its own infeasibility tolerances while its dual iterate is already
//! such a ray up to rounding. [`ThresholdSocp::certifies_separation`] repairs that ray in exact
//! rational arithmetic, using the `construct_problem` layout, and then checks the three conditions
//! exactly on the literal `f64` data. Only this check carries the proof: neither the solver status
//! nor the origin of the ray nor the repair is trusted. The check also demands that the proof
//! survive moving every E-surface constant and propagator shift by the strict interior tolerance
//! of [`esurface::esurface_value_is_strictly_inside`], the margin below which no overlap center is
//! accepted either.
//!
//! Near the separation of two E-surfaces, Clarabel can also stop at an approximate optimum whose
//! dual iterate is no such ray. [`ThresholdSocp::proposed_pair_separation`] refines that iterate
//! into a candidate ray in binary64, and the same exact check decides whether it proves anything.
//!
//! With three or more E-surfaces, an iterate can combine a disjoint pair with E-surfaces that
//! overlap both, so the initial repair can miss the separation. Two disjoint E-surfaces
//! leave the whole group without a common point. [`ThresholdSocp::separated_pair`] therefore
//! repairs the ray on the problem of each pair alone, and the same exact check on the whole
//! problem checks each repair after extending it by zeros. If no repair certifies separation,
//! [`ThresholdSocp::refined_separated_pair`] applies the two-surface Newton proposal to each
//! pair. Acceptance still requires an exact certificate for the whole problem.
//!
//! A numerical failure on every scale can leave iterates too wrong to refine. As a last resort,
//! [`ThresholdSocp::supporting_plane_separated_pair`] proposes for each pair of E-surfaces with
//! two energies of a single loop momentum a ray from the plane between their spheroidal regions,
//! without any iterate. The same exact check on the whole problem decides again.
//!
//! A thin common interior can also leave every iterate just outside it. Once no separation is
//! proved, [`ThresholdSocp::proposed_centers`] proposes primal centers instead, from the iterates
//! towards the foci of the energies of a single loop momentum. Only the strict physical-center
//! test on all E-surfaces can accept one.

use std::array;
use std::iter;
use std::ops::Range;

use clarabel::solver::SupportedConeT;
use itertools::Itertools;
use symbolica::domains::rational::{Q, Rational};
use symbolica::tensors::matrix::Matrix;

use super::ThresholdSocp;
use crate::cff::esurface;
use crate::momentum::ThreeMomentum;
use crate::utils::F;

/// Newton steps that refine a failed iterate before it proposes a separation.
const PROPOSAL_NEWTON_STEPS: usize = 2;

/// The most loop-momentum columns of a separation proposal. Physical problems have three per loop
/// momentum; the bound caps the exact column selection and the dense Newton systems.
const MAX_PROPOSAL_LOOP_COLUMNS: usize = 48;

/// Halvings of the dyadic line search of a proposed center. Its last step is `2^-41` of the
/// segment.
const CENTER_PROPOSAL_HALVINGS: usize = 40;

/// The exponent bits of a binary64 value. Masking a positive normal value with them gives the
/// largest power of two that does not exceed it.
const EXPONENT_BITS: u64 = 0x7ff0_0000_0000_0000;

/// The rows and columns of a threshold SOCP in the `construct_problem` layout.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Layout {
    /// The E-surface rows `sum_p c_ip x_p - r <= b_i`.
    surfaces: Range<usize>,
    /// The head row and the tail rows of the cone of each auxiliary energy `x_p`, whose column
    /// is `1 + p`.
    cones: Vec<(usize, Range<usize>)>,
    /// The loop-momentum columns.
    loops: Range<usize>,
}

impl Layout {
    fn tails(&self) -> impl Iterator<Item = usize> {
        self.cones.iter().flat_map(|(_, tails)| tails.clone())
    }
}

impl ThresholdSocp {
    /// Whether Clarabel's dual `ray` repairs to an exact certificate that the closed interiors of
    /// the E-surfaces are disjoint, by a margin above the strict interior tolerance at `e_cm`.
    /// Data outside the `construct_problem` layout, non-finite input and a ray of the wrong
    /// length are never certified.
    pub(super) fn certifies_separation(&self, ray: &[f64], e_cm: f64) -> bool {
        if !e_cm.is_finite() || e_cm < 0.0 {
            return false;
        }
        let Some(layout) = self.layout() else {
            return false;
        };
        self.repaired_ray(&layout, ray)
            .is_some_and(|certificate| self.verifies(&layout, &certificate, e_cm))
    }

    /// The first pair of E-surfaces, as positions among the E-surface rows, that Clarabel's dual
    /// `ray` proves disjoint on its own by [`Self::certifies_separation_of`]. Only problems with
    /// three or more E-surfaces have such proper pairs. Each pair is checked at most once.
    pub(super) fn separated_pair(&self, ray: &[f64], e_cm: f64) -> Option<[usize; 2]> {
        self.find_separated_pair(ray, e_cm, |layout, pair| {
            self.certifies_separation_of(layout, &pair, ray, e_cm)
        })
    }

    /// Validate the complete input before trying any subset of its E-surface rows.
    fn find_separated_pair(
        &self,
        ray: &[f64],
        e_cm: f64,
        certifies: impl Fn(&Layout, [usize; 2]) -> bool,
    ) -> Option<[usize; 2]> {
        let layout = self.layout()?;
        let count = layout.surfaces.len();
        if count < 3
            || !e_cm.is_finite()
            || e_cm < 0.0
            || ray.len() != self.b.len()
            || !ray.iter().all(|entry| entry.is_finite())
        {
            return None;
        }
        (0..count)
            .tuple_combinations()
            .map(|(first, second)| [first, second])
            .find(|&pair| certifies(&layout, pair))
    }

    /// Whether a dual `ray` of the whole problem, restricted to the E-surfaces at the
    /// distinct positions `surfaces`, repairs to an exact certificate that their closed interiors
    /// are disjoint, by a margin above the strict interior tolerance at `e_cm`.
    ///
    /// The ray is repaired on the problem of these E-surfaces alone. Extended by zeros, the repair
    /// must then pass [`Self::verifies`] on the whole problem. The omitted energies occur in
    /// none of `surfaces`, so the zeros preserve `Aᵀz = 0`, `bᵀz` and the weight. The caller
    /// checks the layout, ray and collision energy once for all pairs.
    fn certifies_separation_of(
        &self,
        layout: &Layout,
        surfaces: &[usize],
        ray: &[f64],
        e_cm: f64,
    ) -> bool {
        let surface_rows = layout
            .surfaces
            .clone()
            .filter(|row| surfaces.contains(&(row - layout.surfaces.start)))
            .collect::<Vec<_>>();
        if surface_rows.len() != surfaces.len() {
            return false;
        }
        let (restricted, rows) = self.restricted(layout, &surface_rows);
        let Some(restricted_layout) = restricted.layout() else {
            return false;
        };
        let restricted_ray = rows.iter().map(|&row| ray[row]).collect::<Vec<_>>();
        let Some(repaired) = restricted.repaired_ray(&restricted_layout, &restricted_ray) else {
            return false;
        };
        let mut certificate = vec![Rational::zero(); self.b.len()];
        for (row, value) in rows.into_iter().zip(repaired) {
            certificate[row] = value;
        }
        self.verifies(layout, &certificate, e_cm)
    }

    /// The problem of the E-surface rows `surface_rows` alone, as `construct_problem` would build
    /// it up to the order of its energies, and the rows of this problem that it keeps, in its
    /// order. It keeps `r <= 0`, `surface_rows` and the cones of the energies that occur in them,
    /// with the columns of `r`, of these energies and of every loop momentum.
    fn restricted(&self, layout: &Layout, surface_rows: &[usize]) -> (Self, Vec<usize>) {
        let cones = (0..layout.cones.len())
            .filter(|&cone| surface_rows.iter().any(|&row| self.a[row][1 + cone] != 0.0))
            .collect::<Vec<_>>();
        let rows = iter::once(0)
            .chain(surface_rows.iter().copied())
            .chain(cones.iter().flat_map(|&cone| {
                let (head, tails) = &layout.cones[cone];
                iter::once(*head).chain(tails.clone())
            }))
            .collect::<Vec<_>>();
        let columns = iter::once(0)
            .chain(cones.iter().map(|cone| 1 + cone))
            .chain(layout.loops.clone())
            .collect::<Vec<_>>();
        let restricted = Self {
            a: rows
                .iter()
                .map(|&row| columns.iter().map(|&column| self.a[row][column]).collect())
                .collect(),
            b: rows.iter().map(|&row| self.b[row]).collect(),
            q: columns.iter().map(|&column| self.q[column]).collect(),
            cones: [
                SupportedConeT::NonnegativeConeT(1),
                SupportedConeT::NonnegativeConeT(surface_rows.len()),
            ]
            .into_iter()
            .chain(cones.iter().map(|&cone| self.cones[2 + cone].clone()))
            .collect(),
            verbose: self.verbose,
        };
        (restricted, rows)
    }

    /// Recognises the `construct_problem` layout in finite data.
    fn layout(&self) -> Option<Layout> {
        let (rows, columns) = (self.b.len(), self.q.len());
        if self.a.len() != rows
            || self.a.iter().any(|row| row.len() != columns)
            || self
                .a
                .iter()
                .flatten()
                .chain(&self.b)
                .any(|value| !value.is_finite())
        {
            return None;
        }
        let [
            SupportedConeT::NonnegativeConeT(1),
            SupportedConeT::NonnegativeConeT(surface_count),
            propagators @ ..,
        ] = self.cones.as_slice()
        else {
            return None;
        };
        let surfaces = 1..1 + *surface_count;
        let loops = 1 + propagators.len()..columns;
        if surfaces.is_empty() || loops.start > columns {
            return None;
        }
        let mut cones = Vec::with_capacity(propagators.len());
        let mut head = surfaces.end;
        for cone in propagators {
            let &SupportedConeT::SecondOrderConeT(dimension) = cone else {
                return None;
            };
            if dimension < 2 {
                return None;
            }
            cones.push((head, head + 1..head + dimension));
            head += dimension;
        }
        if head != rows {
            return None;
        }

        let is_unit_row = |row: usize, column: usize, value: f64| {
            self.a[row]
                .iter()
                .enumerate()
                .all(|(index, entry)| *entry == if index == column { value } else { 0.0 })
        };
        // `r <= 0`.
        if !is_unit_row(0, 0, 1.0) || self.b[0] != 0.0 {
            return None;
        }
        // `sum_p c_ip x_p - r <= b_i` with multiplicities `c_ip >= 0`.
        if surfaces.clone().any(|row| {
            let entries = &self.a[row];
            entries[0] != -1.0
                || entries[1..loops.start].iter().any(|entry| *entry < 0.0)
                || entries[loops.clone()].iter().any(|entry| *entry != 0.0)
        }) {
            return None;
        }
        // Each head selects its own auxiliary energy, and the tails depend on loop momenta only.
        for (cone, (head, tails)) in cones.iter().enumerate() {
            if !is_unit_row(*head, 1 + cone, -1.0)
                || self.b[*head] != 0.0
                || tails
                    .clone()
                    .any(|row| self.a[row][..loops.start].iter().any(|entry| *entry != 0.0))
            {
                return None;
            }
        }
        Some(Layout {
            surfaces,
            cones,
            loops,
        })
    }

    /// Repairs `ray` in exact arithmetic. It clips the E-surface multipliers at zero, projects the
    /// cone tails onto the kernel of the loop-momentum columns, and raises a multiplier wherever
    /// the head it implies falls short of its tail. Stationarity in `r` and in the auxiliary
    /// energies then fixes `z_r` and the heads.
    fn repaired_ray(&self, layout: &Layout, ray: &[f64]) -> Option<Vec<Rational>> {
        if ray.len() != self.b.len() {
            return None;
        }
        let mut z = ray
            .iter()
            .map(|value| Rational::try_from(*value).ok())
            .collect::<Option<Vec<_>>>()?;
        for multiplier in &mut z[layout.surfaces.clone()] {
            if multiplier.is_negative() {
                *multiplier = Rational::zero();
            }
        }
        self.project_tails(layout, &mut z);

        let multiplicity = |row: usize, cone: usize| exact(self.a[row][1 + cone]);
        let mut heads = (0..layout.cones.len())
            .map(|cone| {
                sum(layout
                    .surfaces
                    .clone()
                    .filter(|row| self.a[*row][1 + cone] != 0.0)
                    .map(|row| &multiplicity(row, cone) * &z[row]))
            })
            .collect::<Vec<_>>();
        for (cone, (_, tails)) in layout.cones.iter().enumerate() {
            let tail_square = sum(tails.clone().map(|row| &z[row] * &z[row]));
            if &heads[cone] * &heads[cone] >= tail_square {
                continue;
            }
            let root = verified_upper_bound(tail_square.to_f64().sqrt(), |root| {
                root * root >= tail_square
            })?;
            // Raising a multiplier never lowers a head. The E-surface with the least constant per
            // occurrence of this energy raises `bᵀz` least.
            let (owner, occurrences) = layout
                .surfaces
                .clone()
                .map(|row| (row, multiplicity(row, cone)))
                .filter(|(_, occurrences)| !occurrences.is_zero())
                .min_by(|(left, left_occurrences), (right, right_occurrences)| {
                    (&exact(self.b[*left]) / left_occurrences)
                        .cmp(&(&exact(self.b[*right]) / right_occurrences))
                })?;
            let raise = &(&exact(root) - &heads[cone]) / &occurrences;
            for (other, head) in heads.iter_mut().enumerate() {
                *head += &multiplicity(owner, other) * &raise;
            }
            z[owner] += raise;
        }
        for ((head_row, _), head) in layout.cones.iter().zip(heads) {
            z[*head_row] = head;
        }
        z[0] = layout.surfaces.clone().map(|row| &z[row]).sum();
        Some(z)
    }

    /// Subtracts from the cone tails their least-squares component along the loop-momentum
    /// columns, so that `Aᵀz` vanishes exactly on these columns. The normal equations are
    /// consistent and are solved by exact elimination, also when they are singular.
    fn project_tails(&self, layout: &Layout, z: &mut [Rational]) {
        let tails = layout.tails().collect::<Vec<_>>();
        let entry = |row: usize, column: usize| exact(self.a[row][column]);
        // Most tail entries vanish; their products contribute nothing to the exact sums.
        let nonzero = |row: &usize, column: usize| self.a[*row][column] != 0.0;
        let residual = layout
            .loops
            .clone()
            .map(|column| {
                sum(tails
                    .iter()
                    .filter(|row| nonzero(row, column))
                    .map(|&row| &entry(row, column) * &z[row]))
            })
            .collect::<Vec<_>>();
        if residual.iter().all(Rational::is_zero) {
            return;
        }
        let gram = layout
            .loops
            .clone()
            .flat_map(|left| layout.loops.clone().map(move |right| (left, right)))
            .map(|(left, right)| {
                sum(tails
                    .iter()
                    .filter(|row| nonzero(row, left) && nonzero(row, right))
                    .map(|&row| &entry(row, left) * &entry(row, right)))
            })
            .collect::<Vec<_>>();
        let size = u32::try_from(layout.loops.len()).expect("loop-momentum columns fit in u32");
        let correction = Matrix::from_linear(gram, size, size, Q)
            .expect("the Gram matrix is square")
            .solve_any(&Matrix::new_vec(residual, Q))
            .expect("normal equations are consistent in exact arithmetic")
            .into_vec();
        for &row in &tails {
            z[row] -= sum(layout
                .loops
                .clone()
                .zip(&correction)
                .filter(|(column, _)| nonzero(&row, *column))
                .map(|(column, component)| &entry(row, column) * component));
        }
    }

    /// Checks exactly on the literal data that `z` lies in the dual cone, that `Aᵀz = 0`, and
    /// that `bᵀz < 0` persists when every E-surface constant and propagator shift moves by the
    /// strict interior tolerance at `e_cm`.
    fn verifies(&self, layout: &Layout, z: &[Rational], e_cm: f64) -> bool {
        // Nonnegative and second-order cones are self-dual.
        let mut start = 0;
        for cone in &self.cones {
            let (dimension, in_cone) = match *cone {
                SupportedConeT::NonnegativeConeT(dimension) => (
                    dimension,
                    z[start..start + dimension]
                        .iter()
                        .all(|value| !value.is_negative()),
                ),
                SupportedConeT::SecondOrderConeT(dimension) => {
                    let Some((head, tail)) = z[start..start + dimension].split_first() else {
                        return false;
                    };
                    (
                        dimension,
                        !head.is_negative()
                            && head * head >= sum(tail.iter().map(|value| value * value)),
                    )
                }
                _ => return false,
            };
            if !in_cone {
                return false;
            }
            start += dimension;
        }

        let stationary = (0..self.q.len()).all(|column| {
            sum(self
                .a
                .iter()
                .zip(z)
                .filter(|(row, value)| row[column] != 0.0 && !value.is_zero())
                .map(|(row, value)| &exact(row[column]) * value))
            .is_zero()
        });
        if !stationary {
            return false;
        }
        let b_dot_z = sum(self
            .b
            .iter()
            .zip(z)
            .filter(|(constant, value)| **constant != 0.0 && !value.is_zero())
            .map(|(constant, value)| &exact(*constant) * value));
        if !b_dot_z.is_negative() {
            return false;
        }

        // Moving each of these constants by `tau` raises `bᵀz` by at most `tau` times the weight
        // of their multipliers, so `bᵀz / weight < -tau` keeps the proof valid.
        let weight = sum(layout
            .surfaces
            .clone()
            .chain(layout.tails())
            .map(|row| z[row].abs()));
        if weight.is_zero() {
            return false;
        }
        let ratio = &b_dot_z / &weight;
        verified_upper_bound(ratio.to_f64(), |bound| *bound >= ratio)
            .is_some_and(|bound| esurface::esurface_value_is_strictly_inside(&F(bound), &F(e_cm)))
    }

    /// Proposes a dual ray that separates the two E-surfaces of a pair problem by
    /// [`Self::proposed_separation_of`], refined from the physical primal coordinates `x` and the
    /// dual vector `z` of a failed solve. Problems with other than two E-surfaces propose nothing.
    pub(super) fn proposed_pair_separation(&self, x: &[f64], z: &[f64]) -> Option<Vec<f64>> {
        let layout = self.layout()?;
        if layout.surfaces.len() != 2 {
            return None;
        }
        self.proposed_separation_of(&layout, [0, 1], x, z)
    }

    /// The first pair of E-surfaces, as positions among the E-surface rows, that a ray refined by
    /// [`Self::proposed_separation_of`] from the physical primal coordinates `x` and the dual
    /// vector `z` of a failed solve proves disjoint. Repair only on the selected pair so no
    /// omitted multiplier can become positive. The zero extension must pass the exact check
    /// on the whole problem, as in [`Self::separated_pair`].
    pub(super) fn refined_separated_pair(
        &self,
        x: &[f64],
        z: &[f64],
        e_cm: f64,
    ) -> Option<[usize; 2]> {
        if x.len() != self.q.len() || !x.iter().all(|entry| entry.is_finite()) {
            return None;
        }
        self.find_separated_pair(z, e_cm, |layout, pair| {
            self.proposed_separation_of(layout, pair, x, z)
                .is_some_and(|ray| self.certifies_separation_of(layout, &pair, &ray, e_cm))
        })
    }

    /// The first pair of E-surfaces, as positions among the E-surface rows, that a ray from
    /// [`Self::supporting_plane_ray`] proves disjoint by [`Self::certifies_separation_of`]. It
    /// uses no solver iterate, so it also applies to a pair problem whose iterates are unusable.
    /// As in [`Self::separated_pair`], the repair is restricted to the pair and its zero extension
    /// must pass the exact check on the whole problem. Malformed data and a negative or non-finite
    /// `e_cm` certify nothing.
    pub(super) fn supporting_plane_separated_pair(&self, e_cm: f64) -> Option<[usize; 2]> {
        if !e_cm.is_finite() || e_cm < 0.0 {
            return None;
        }
        let layout = self.layout()?;
        let unit = power_of_two_unit(&self.b)?;
        (0..layout.surfaces.len())
            .tuple_combinations()
            .map(|(first, second)| [first, second])
            .find(|&pair| {
                self.supporting_plane_ray(&layout, pair, unit)
                    .is_some_and(|ray| self.certifies_separation_of(&layout, &pair, &ray, e_cm))
            })
    }

    /// For a single loop momentum, search the segments from each failed iterate to each distinct
    /// energy minimum [`Self::focus`]. Return candidates in decreasing order of [`Self::depth`].
    /// Only the final three coordinates are meaningful. The solver's auxiliary variables are
    /// unchanged and play no part in the caller's strict physical test on all E-surfaces.
    ///
    /// Every `η_i(k) = sum_p c_ip ‖u_p(k)‖ - b_i` is convex, so the depth is concave on each
    /// segment. A dyadic search halves its step [`CENTER_PROPOSAL_HALVINGS`] times around the
    /// deepest point found. Only finite candidates with positive estimated depth proceed to the
    /// physical test. The segments can miss an overlap.
    pub(super) fn proposed_centers<'a>(
        &self,
        iterates: impl IntoIterator<Item = &'a [f64]>,
    ) -> Vec<Vec<f64>> {
        let Some(layout) = self.layout().filter(|layout| layout.loops.len() == 3) else {
            return Vec::new();
        };
        let loops = layout.loops.clone();
        // Use a common physical scale for ranking. A divergent iterate must not rescale the
        // energies of another iterate into underflow.
        let Some(unit) = power_of_two_unit(&self.b) else {
            return Vec::new();
        };
        let mut foci = Vec::new();
        for cone in 0..layout.cones.len() {
            if let Some((focus, _)) = self.focus(&layout, cone, unit)
                && !foci.contains(&focus)
            {
                foci.push(focus);
            }
        }

        let mut proposals = Vec::new();
        for x in iterates {
            if x.len() != self.q.len() || !x.iter().all(|value| value.is_finite()) {
                continue;
            }
            let start: [f64; 3] = array::from_fn(|axis| x[loops.start + axis] / unit);
            if !start.iter().all(|value| value.is_finite()) {
                continue;
            }
            let start = ThreeMomentum::from(start);
            for &focus in &foci {
                let segment = focus - start;
                let depth = |step: f64| {
                    let point = start + segment * step;
                    self.depth(&layout, &<[f64; 3]>::from(point), unit)
                };
                let (mut step, mut deepest) = (0.5, depth(0.5));
                let mut width = 0.5;
                for _ in 0..CENTER_PROPOSAL_HALVINGS {
                    width /= 2.0;
                    for candidate in [step - width, step + width] {
                        if let Some(value) = depth(candidate)
                            && deepest.is_none_or(|deepest| value > deepest)
                        {
                            (step, deepest) = (candidate, Some(value));
                        }
                    }
                }
                let Some(deepest) = deepest.filter(|&deepest| deepest > 0.0) else {
                    continue;
                };
                let mut center = x.to_vec();
                for (coordinate, value) in center[loops.clone()]
                    .iter_mut()
                    .zip(<[f64; 3]>::from(start + segment * step))
                {
                    *coordinate = value * unit;
                }
                if center[loops.clone()].iter().all(|value| value.is_finite()) {
                    proposals.push((deepest, center));
                }
            }
        }
        proposals.sort_by(|(left, _), (right, _)| right.total_cmp(left));
        proposals.into_iter().map(|(_, center)| center).collect()
    }

    /// Proposes a dual ray that separates the E-surfaces at the distinct positions `surfaces`
    /// among the E-surface rows, refined from the physical primal coordinates `x` and the dual
    /// vector `z` of a failed solve. The ray vanishes on the rows of the other E-surfaces and of
    /// the cones whose energy occurs in neither of `surfaces`.
    ///
    /// With `η_i(k) = sum_p c_ip ‖u_p(k)‖ - b_i` and `u_p(k) = b_p - A_p k`, the depth
    /// `min_k max_i η_i` is positive exactly when the E-surfaces are disjoint. At its minimizer,
    /// `λ ∇η_1 + (1 - λ) ∇η_2 = 0` and `η_1 = η_2`. Its multipliers `(λ, 1 - λ)` with the heads
    /// `μ_p = λ c_1p + (1 - λ) c_2p` and the tails `-μ_p u_p / ‖u_p‖` form a dual ray with
    /// `Aᵀz = 0` and `bᵀz` equal to minus the depth. Starting from the loop momenta of `x` and the
    /// normalized E-surface multipliers of `z`, a fixed number of binary64 Newton steps on these
    /// conditions proposes that ray. Only the exact certificate checks can establish separation.
    ///
    /// Malformed or non-finite input, a vanishing energy, a singular or overflowing Newton system,
    /// and a refined `λ` outside `[0, 1]` propose nothing.
    fn proposed_separation_of(
        &self,
        layout: &Layout,
        surfaces: [usize; 2],
        x: &[f64],
        z: &[f64],
    ) -> Option<Vec<f64>> {
        if layout.loops.len() > MAX_PROPOSAL_LOOP_COLUMNS
            || x.len() != self.q.len()
            || z.len() != self.b.len()
            || surfaces[0] == surfaces[1]
            || surfaces
                .iter()
                .any(|&position| position >= layout.surfaces.len())
        {
            return None;
        }
        let surfaces = surfaces.map(|surface| layout.surfaces.start + surface);
        let [first, second] = surfaces.map(|row| z[row]);
        let total = first + second;
        let normalizable = first >= 0.0 && second >= 0.0 && total.is_finite() && total > 0.0;
        if !normalizable {
            return None;
        }
        let start = &x[layout.loops.clone()];
        if start.iter().any(|value| !value.is_finite()) {
            return None;
        }
        // An exact power-of-two unit keeps every square finite and the proposal independent of
        // the units of energy.
        let unit = power_of_two_unit(self.b.iter().chain(start))?;

        let cones = (0..layout.cones.len())
            .filter(|&cone| surfaces.iter().any(|&row| self.a[row][1 + cone] != 0.0))
            .collect::<Vec<_>>();
        let tails = cones
            .iter()
            .flat_map(|&cone| layout.cones[cone].1.clone())
            .collect::<Vec<_>>();
        let columns = self.spanning_loop_columns(layout, &tails)?;
        let proposal = PairProposal {
            problem: self,
            layout,
            surfaces,
            cones,
            columns,
            unit,
        };
        let mut momenta = start.iter().map(|value| value / unit).collect::<Vec<_>>();
        let mut multiplier = first / total;
        for _ in 0..PROPOSAL_NEWTON_STEPS {
            proposal.newton_step(&mut momenta, &mut multiplier)?;
        }
        proposal.ray(&momenta, multiplier)
    }

    /// The loop-momentum columns of the pivots of an exact elimination of the `rows`: their
    /// restrictions to these rows form a basis of the span of all loop-momentum columns.
    fn spanning_loop_columns(&self, layout: &Layout, rows: &[usize]) -> Option<Vec<usize>> {
        let width = u32::try_from(layout.loops.len()).ok()?;
        let entries = rows
            .iter()
            .flat_map(|&row| {
                layout
                    .loops
                    .clone()
                    .map(move |column| exact(self.a[row][column]))
            })
            .collect();
        let mut echelon =
            Matrix::from_linear(entries, u32::try_from(rows.len()).ok()?, width, Q).ok()?;
        let rank = echelon.partial_row_reduce(width) as usize;
        Some(
            echelon
                .row_iter()
                .take(rank)
                .filter_map(|row| row.iter().position(|entry| !entry.is_zero()))
                .map(|offset| layout.loops.start + offset)
                .collect(),
        )
    }

    /// The norm and the direction of `u_p = b_p / unit - A_p k` of `cone` at the loop momenta
    /// `momenta` in units of `unit`, or `None` if the energy vanishes or overflows.
    fn energy(
        &self,
        layout: &Layout,
        cone: usize,
        momenta: &[f64],
        unit: f64,
    ) -> Option<(f64, Vec<f64>)> {
        let shift = self.shift(layout, cone, momenta, unit);
        let norm = shift.iter().map(|value| value * value).sum::<f64>().sqrt();
        (norm.is_finite() && norm > 0.0)
            .then(|| (norm, shift.iter().map(|value| value / norm).collect()))
    }

    /// `u_p = b_p / unit - A_p k` of `cone` at the loop momenta `momenta` in units of `unit`.
    fn shift(&self, layout: &Layout, cone: usize, momenta: &[f64], unit: f64) -> Vec<f64> {
        layout.cones[cone]
            .1
            .clone()
            .map(|row| {
                self.b[row] / unit
                    - layout
                        .loops
                        .clone()
                        .zip(momenta)
                        .map(|(column, momentum)| self.a[row][column] * momentum)
                        .sum::<f64>()
            })
            .collect()
    }

    /// The smallest depth `b_i - sum_p c_ip ‖u_p‖ = -η_i` of the E-surfaces at the loop momenta
    /// `momenta`, in units of `unit`, or `None` if a depth is not finite.
    fn depth(&self, layout: &Layout, momenta: &[f64], unit: f64) -> Option<f64> {
        let norms = (0..layout.cones.len())
            .map(|cone| {
                let shift = self.shift(layout, cone, momenta, unit);
                shift.iter().map(|value| value * value).sum::<f64>().sqrt()
            })
            .collect::<Vec<_>>();
        layout
            .surfaces
            .clone()
            .try_fold(f64::INFINITY, |smallest, row| {
                let energies = norms
                    .iter()
                    .enumerate()
                    .map(|(cone, norm)| self.a[row][1 + cone] * norm)
                    .sum::<f64>();
                let depth = self.b[row] / unit - energies;
                depth.is_finite().then(|| smallest.min(depth))
            })
    }

    /// Proposes a dual ray that separates the E-surfaces at the distinct positions `surfaces` by a
    /// plane between their regions, in units of `unit`. The ray vanishes on the rows of the other
    /// E-surfaces and of the cones whose energy occurs in neither of `surfaces`.
    ///
    /// The problem must have a single loop momentum `k`, and each E-surface must be a
    /// [`Spheroid`]. With `u` the unit direction from the first center to the second, the support
    /// point `s_1` of the first region in direction `u` and `s_2` of the second in direction `-u`
    /// have outward gradients `g_i = ∇η_i(s_i)` along `u` and `-u`. The multipliers
    /// `λ = (‖g_2‖, ‖g_1‖)`, the heads `μ_p = sum_i c_ip λ_i` and the tails
    /// `-sum_i c_ip λ_i u_p(s_i) / ‖u_p(s_i)‖` then give `Aᵀz = 0` and
    /// `bᵀz = -λ_1 ‖g_1‖ (s_2 - s_1)·u`, negative when the plane separates the regions. An energy
    /// shared by both E-surfaces sums the tails at both support points. Only the exact certificate
    /// checks can establish separation.
    ///
    /// Other layouts and multiplicities, coinciding centers, degenerate regions and vanishing or
    /// non-finite intermediate values propose nothing.
    fn supporting_plane_ray(
        &self,
        layout: &Layout,
        surfaces: [usize; 2],
        unit: f64,
    ) -> Option<Vec<f64>> {
        if layout.loops.len() != 3
            || surfaces[0] == surfaces[1]
            || surfaces
                .iter()
                .any(|&position| position >= layout.surfaces.len())
        {
            return None;
        }
        let rows = surfaces.map(|surface| layout.surfaces.start + surface);
        let [first, second] = rows.map(|row| self.spheroid(layout, row, unit));
        let regions = [first?, second?];
        let offset = regions[1].center - regions[0].center;
        let distance = offset.norm();
        if !distance.is_finite() || distance <= 0.0 {
            return None;
        }
        let direction = offset * distance.recip();
        let supports = [
            regions[0].support(direction),
            regions[1].support(-direction),
        ];

        // The direction of each energy at the support point of its E-surface, and the gradient
        // `sum_p c_ip ∇‖u_p‖ = -sum_p A_pᵀ u_p / ‖u_p‖` of each E-surface there.
        let mut directions = Vec::with_capacity(4);
        let mut gradients = [[0.0; 3]; 2];
        for (surface, (region, support)) in regions.iter().zip(supports).enumerate() {
            let momenta = [support.px, support.py, support.pz];
            for &cone in &region.energies {
                let (_, unit_shift) = self.energy(layout, cone, &momenta, unit)?;
                let tails = layout.cones[cone].1.clone();
                for (axis, column) in layout.loops.clone().enumerate() {
                    gradients[surface][axis] -= tails
                        .clone()
                        .zip(&unit_shift)
                        .map(|(row, component)| self.a[row][column] * component)
                        .sum::<f64>();
                }
                directions.push((surface, cone, unit_shift));
            }
        }
        let [first_norm, second_norm] =
            gradients.map(|gradient| ThreeMomentum::from(gradient).norm());
        let multipliers = [second_norm, first_norm];
        if multipliers
            .iter()
            .any(|multiplier| !multiplier.is_finite() || *multiplier <= 0.0)
        {
            return None;
        }

        let mut ray = vec![0.0; self.b.len()];
        ray[0] = multipliers.iter().sum();
        for (row, multiplier) in rows.into_iter().zip(multipliers) {
            ray[row] = multiplier;
        }
        // Each energy occurs once in its E-surface.
        for (surface, cone, unit_shift) in directions {
            let (head, tails) = &layout.cones[cone];
            ray[*head] += multipliers[surface];
            for (row, component) in tails.clone().zip(unit_shift) {
                ray[row] -= multipliers[surface] * component;
            }
        }
        Some(ray)
    }

    /// The region of the E-surface `row` in units of `unit`, if it has exactly two energies, each
    /// occurring once and of the form of [`Self::focus`], and its region has an interior.
    fn spheroid(&self, layout: &Layout, row: usize, unit: f64) -> Option<Spheroid> {
        let mut cones = (0..layout.cones.len()).filter(|&cone| self.a[row][1 + cone] != 0.0);
        let (Some(first), Some(second), None) = (cones.next(), cones.next(), cones.next()) else {
            return None;
        };
        let energies = [first, second];
        if energies.iter().any(|&cone| self.a[row][1 + cone] != 1.0) {
            return None;
        }
        let [first, second] = energies.map(|cone| self.focus(layout, cone, unit));
        let [(first_focus, first_mass), (second_focus, second_mass)] = [first?, second?];
        let bound = self.b[row] / unit;
        let axis = second_focus - first_focus;
        let reduced = bound * bound - axis.norm_squared();
        let along =
            (reduced + first_mass * first_mass - second_mass * second_mass) / (2.0 * reduced);
        let radius_squared = along * along - first_mass * first_mass / reduced;
        let masses = first_mass.abs() + second_mass.abs();
        if !bound.is_finite()
            || bound <= 0.0
            || !reduced.is_finite()
            || reduced <= masses * masses
            || !radius_squared.is_finite()
            || radius_squared <= 0.0
        {
            return None;
        }
        Some(Spheroid {
            energies,
            center: first_focus + axis * along,
            axis,
            reduced,
            radius: radius_squared.sqrt(),
        })
    }

    /// The focus `p` and the mass `m` of the energy `‖u‖ = sqrt(‖k - p‖² + m²)` of `cone` in
    /// units of `unit`, if its tails are the three spatial components `u = b - σ k` with a common
    /// sign `σ = ±1`, optionally followed by a mass row that does not depend on `k`. The caller
    /// checks that `k` is the single loop momentum.
    fn focus(&self, layout: &Layout, cone: usize, unit: f64) -> Option<(ThreeMomentum<f64>, f64)> {
        let tails = layout.cones[cone].1.clone();
        if !(3..=4).contains(&tails.len()) {
            return None;
        }
        let sign = self.a[tails.start][layout.loops.start];
        let routed = (0..3).all(|axis| {
            layout
                .loops
                .clone()
                .enumerate()
                .all(|(column_axis, column)| {
                    self.a[tails.start + axis][column]
                        == if column_axis == axis { sign } else { 0.0 }
                })
        });
        if sign.abs() != 1.0 || !routed {
            return None;
        }
        let mass = match tails.len() {
            4 => {
                let row = tails.end - 1;
                if layout
                    .loops
                    .clone()
                    .any(|column| self.a[row][column] != 0.0)
                {
                    return None;
                }
                self.b[row] / unit
            }
            _ => 0.0,
        };
        let focus: [f64; 3] = array::from_fn(|axis| sign * self.b[tails.start + axis] / unit);
        Some((ThreeMomentum::from(focus), mass))
    }
}

/// The region `‖k - p_1‖_{m_1} + ‖k - p_2‖_{m_2} <= B` of an E-surface with two energies, where
/// `‖v‖_m = sqrt(v·v + m²)`. With `d = p_2 - p_1` and `a = B² - d·d`, squaring twice gives
/// the quadric `yᵀ(B² - d dᵀ) y = a B² r²` in `y = k - C` with center `C = p_1 + t d`,
/// `t = (a + m_1² - m_2²) / 2a` and `r² = t² - m_1² / a`. It also contains the branches
/// `|‖k - p_1‖_{m_1} - ‖k - p_2‖_{m_2}| = B`, which are empty when `a > (m_1 - m_2)²`. The
/// region has an interior exactly when `a > (|m_1| + |m_2|)²`, the only case accepted, and is
/// then the spheroid bounded by the quadric.
#[derive(Debug, Clone, PartialEq)]
struct Spheroid {
    /// The cones of the two energies.
    energies: [usize; 2],
    center: ThreeMomentum<f64>,
    /// `d = p_2 - p_1`.
    axis: ThreeMomentum<f64>,
    /// `a = B² - d·d`.
    reduced: f64,
    /// `sqrt(r²)`.
    radius: f64,
}

impl Spheroid {
    /// The point of the region that maximizes `k·u` for the unit `direction` `u`,
    /// `C + r (a u + (d·u) d) / sqrt(a + (d·u)²)`.
    fn support(&self, direction: ThreeMomentum<f64>) -> ThreeMomentum<f64> {
        let along = self.axis * direction;
        let scale = self.radius / (self.reduced + along * along).sqrt();
        self.center + (direction * self.reduced + self.axis * along) * scale
    }
}

/// The binary64 data of [`ThresholdSocp::proposed_separation_of`]. Energies and loop momenta
/// are in units of `unit`.
struct PairProposal<'a> {
    problem: &'a ThresholdSocp,
    layout: &'a Layout,
    /// The rows of the two E-surfaces.
    surfaces: [usize; 2],
    /// The cones whose energy enters an E-surface. The other cones keep zero multipliers.
    cones: Vec<usize>,
    /// Loop-momentum columns that span every change of `A_p k` on the tails of `cones`. The other
    /// columns keep their starting values.
    columns: Vec<usize>,
    unit: f64,
}

impl PairProposal<'_> {
    /// The occurrences `c_1p` and `c_2p` of the energy of `cone` in the two E-surfaces.
    fn occurrences(&self, cone: usize) -> [f64; 2] {
        self.surfaces.map(|row| self.problem.a[row][1 + cone])
    }

    /// The head `μ_p = λ c_1p + (1 - λ) c_2p` of `cone` for the multiplier `λ`.
    fn weight(&self, cone: usize, multiplier: f64) -> f64 {
        let [first, second] = self.occurrences(cone);
        multiplier * first + (1.0 - multiplier) * second
    }

    /// The norm and the direction of each `u_p` of `cones` at `momenta`, the loop-momentum
    /// columns, or `None` if an energy vanishes or overflows.
    fn energies(&self, momenta: &[f64]) -> Option<Vec<(f64, Vec<f64>)>> {
        self.cones
            .iter()
            .map(|&cone| self.problem.energy(self.layout, cone, momenta, self.unit))
            .collect()
    }

    /// One Newton step on `λ ∇η_1 + (1 - λ) ∇η_2 = 0` and `η_1 = η_2` in the spanning columns of
    /// `momenta` and in `multiplier`, or `None` if the step does not exist.
    fn newton_step(&self, momenta: &mut [f64], multiplier: &mut f64) -> Option<()> {
        let ThresholdSocp { a, b, .. } = self.problem;
        let size = self.columns.len();
        // Rows and columns of the spanning loop momenta, then `η_1 - η_2` and `λ`.
        let mut jacobian = vec![vec![0.0; size + 1]; size + 1];
        let mut residual = vec![0.0; size + 1];
        let constants = self.surfaces.map(|row| b[row] / self.unit);
        residual[size] = constants[1] - constants[0];
        for (&cone, (norm, direction)) in self.cones.iter().zip(self.energies(momenta)?) {
            let [first, second] = self.occurrences(cone);
            let difference = first - second;
            let weight = self.weight(cone, *multiplier);
            let tails = &self.layout.cones[cone].1;
            // `∇‖u_p‖ = -A_pᵀ u_p / ‖u_p‖`, with Hessian `(A_pᵀ A_p - ∇‖u_p‖ ∇‖u_p‖ᵀ) / ‖u_p‖`.
            let gradient = self
                .columns
                .iter()
                .map(|&column| {
                    -tails
                        .clone()
                        .zip(&direction)
                        .map(|(row, component)| a[row][column] * component)
                        .sum::<f64>()
                })
                .collect::<Vec<_>>();
            for (left, &left_column) in self.columns.iter().enumerate() {
                for (right, &right_column) in self.columns.iter().enumerate() {
                    let gram = tails
                        .clone()
                        .map(|row| a[row][left_column] * a[row][right_column])
                        .sum::<f64>();
                    jacobian[left][right] +=
                        weight * (gram - gradient[left] * gradient[right]) / norm;
                }
                jacobian[left][size] += difference * gradient[left];
                jacobian[size][left] += difference * gradient[left];
                residual[left] += weight * gradient[left];
            }
            residual[size] += difference * norm;
        }
        let step = solve_dense(jacobian, residual.iter().map(|value| -value).collect())?;
        for (&column, change) in self.columns.iter().zip(&step) {
            momenta[column - self.layout.loops.start] += change;
        }
        *multiplier += step[size];
        Some(())
    }

    /// The dual ray of `multiplier` with the unit tails of the energies at `momenta`, in the rows
    /// of the problem, or `None` if `multiplier` lies outside `[0, 1]` or an energy vanishes.
    fn ray(&self, momenta: &[f64], multiplier: f64) -> Option<Vec<f64>> {
        if !(0.0..=1.0).contains(&multiplier) {
            return None;
        }
        let multipliers = [multiplier, 1.0 - multiplier];
        let mut ray = vec![0.0; self.problem.b.len()];
        ray[0] = multipliers.iter().sum();
        for (row, value) in self.surfaces.into_iter().zip(multipliers) {
            ray[row] = value;
        }
        for (&cone, (_, direction)) in self.cones.iter().zip(self.energies(momenta)?) {
            let weight = self.weight(cone, multiplier);
            let (head, tails) = &self.layout.cones[cone];
            ray[*head] = weight;
            for (row, component) in tails.clone().zip(direction) {
                ray[row] = -weight * component;
            }
        }
        Some(ray)
    }
}

/// The exact value of data that the layout check found finite.
fn exact(value: f64) -> Rational {
    Rational::try_from(value).expect("threshold SOCP data is finite")
}

/// The largest power of two that does not exceed the largest magnitude of `values`, or `None` if
/// that magnitude is zero, subnormal or not finite. Dividing by it is exact for normal values.
fn power_of_two_unit<'a>(values: impl IntoIterator<Item = &'a f64>) -> Option<f64> {
    let largest = values
        .into_iter()
        .fold(0.0, |largest: f64, value| largest.max(value.abs()));
    largest
        .is_normal()
        .then(|| f64::from_bits(largest.to_bits() & EXPONENT_BITS))
}

fn sum(terms: impl Iterator<Item = Rational>) -> Rational {
    terms.fold(Rational::zero(), |mut total, term| {
        total += term;
        total
    })
}

/// Steps a floating-point `estimate` upwards until its exact value satisfies `bounds`. Estimates
/// accurate to a few units in the last place need at most a few steps; anything else fails.
fn verified_upper_bound(mut estimate: f64, bounds: impl Fn(&Rational) -> bool) -> Option<f64> {
    for _ in 0..8 {
        if bounds(&Rational::try_from(estimate).ok()?) {
            return Some(estimate);
        }
        estimate = estimate.next_up();
    }
    None
}

/// Solves the square system `matrix · solution = rhs` by Gaussian elimination with partial
/// pivoting. A vanishing or non-finite pivot and a non-finite solution give `None`.
fn solve_dense(mut matrix: Vec<Vec<f64>>, mut rhs: Vec<f64>) -> Option<Vec<f64>> {
    let size = rhs.len();
    for column in 0..size {
        let pivot = (column..size).max_by(|&left, &right| {
            matrix[left][column]
                .abs()
                .total_cmp(&matrix[right][column].abs())
        })?;
        if !matrix[pivot][column].is_finite() || matrix[pivot][column] == 0.0 {
            return None;
        }
        matrix.swap(column, pivot);
        rhs.swap(column, pivot);
        let (eliminated, pending) = matrix.split_at_mut(column + 1);
        let pivot_row = &eliminated[column];
        for (offset, row) in pending.iter_mut().enumerate() {
            let factor = row[column] / pivot_row[column];
            for (entry, pivot_entry) in row[column..].iter_mut().zip(&pivot_row[column..]) {
                *entry -= factor * pivot_entry;
            }
            rhs[column + 1 + offset] -= factor * rhs[column];
        }
    }
    let mut solution = vec![0.0; size];
    for row in (0..size).rev() {
        let known = (row + 1..size)
            .map(|column| matrix[row][column] * solution[column])
            .sum::<f64>();
        solution[row] = (rhs[row] - known) / matrix[row][row];
    }
    solution
        .iter()
        .all(|value| value.is_finite())
        .then_some(solution)
}

#[cfg(test)]
mod tests {
    use clarabel::solver::{IPSolver, NonnegativeConeT, SecondOrderConeT, ZeroConeT};
    use serde::Deserialize;
    use serde_json::Value;
    use symbolica::domains::rational::Rational;

    use super::super::{OverlapInput, ThresholdSocp, ThresholdSocpMemo};
    use super::power_of_two_unit;
    use crate::integrands::process::sampling::maps::SamplingEvaluationError;

    /// E-surfaces `sum_p c_ip ‖u_p‖ <= b_i` in the `construct_problem` layout, where each cone
    /// `(s_p, r_p)` has `u_p = s_p + sum_j r_pj k_j` in the loop momenta `k_1..k_loops`. A fourth
    /// entry of `s_p` is a mass.
    fn conic(
        surfaces: &[(&[f64], f64)],
        cones: &[(&[f64], &[f64])],
        loops: usize,
    ) -> ThresholdSocp {
        let columns = 1 + cones.len() + 3 * loops;
        let mut a = vec![vec![0.0; columns]; 1 + surfaces.len()];
        let mut b = vec![0.0; 1 + surfaces.len()];
        a[0][0] = 1.0;
        for (surface, (multiplicities, constant)) in surfaces.iter().enumerate() {
            a[1 + surface][0] = -1.0;
            a[1 + surface][1..=cones.len()].copy_from_slice(multiplicities);
            b[1 + surface] = *constant;
        }
        let mut cone_kinds = vec![NonnegativeConeT(1), NonnegativeConeT(surfaces.len())];
        for (cone, (shift, routing)) in cones.iter().enumerate() {
            let mut head = vec![0.0; columns];
            head[1 + cone] = -1.0;
            a.push(head);
            b.push(0.0);
            for (axis, constant) in shift.iter().enumerate() {
                let mut tail = vec![0.0; columns];
                for (momentum, coefficient) in routing.iter().enumerate() {
                    if axis < 3 && *coefficient != 0.0 {
                        tail[1 + cones.len() + 3 * momentum + axis] = -coefficient;
                    }
                }
                a.push(tail);
                b.push(*constant);
            }
            cone_kinds.push(SecondOrderConeT(1 + shift.len()));
        }
        let mut q = vec![0.0; columns];
        q[0] = 1.0;
        ThresholdSocp {
            a,
            b,
            q,
            cones: cone_kinds,
            verbose: false,
        }
    }

    /// E-surfaces `sum_p c_ip |k - f_p| <= b_i` of massless propagators with foci `f_p` and one
    /// loop momentum `k`, in the `construct_problem` layout.
    fn focal(surfaces: &[(&[f64], f64)], foci: &[[f64; 3]]) -> ThresholdSocp {
        let shifts = foci
            .iter()
            .map(|focus| focus.map(|coordinate| -coordinate))
            .collect::<Vec<_>>();
        let cones = shifts
            .iter()
            .map(|shift| (&shift[..], &[1.0][..]))
            .collect::<Vec<_>>();
        conic(surfaces, &cones, 1)
    }

    /// The dual vector of a `focal` problem with E-surface multipliers `multipliers` and cone
    /// tails `tails`, whose `z_r` and heads follow from stationarity.
    fn ray(problem: &ThresholdSocp, multipliers: &[f64], tails: &[[f64; 3]]) -> Vec<f64> {
        let mut ray = vec![multipliers.iter().sum()];
        ray.extend(multipliers);
        for (cone, tail) in tails.iter().enumerate() {
            ray.push(
                multipliers
                    .iter()
                    .enumerate()
                    .map(|(surface, multiplier)| problem.a[1 + surface][1 + cone] * multiplier)
                    .sum(),
            );
            ray.extend(tail);
        }
        ray
    }

    fn exact(ray: &[f64]) -> Vec<Rational> {
        ray.iter()
            .map(|value| Rational::try_from(*value).unwrap())
            .collect()
    }

    /// Ellipsoids `|k| + |k - 2x| <= 4` and `|k - (4 + gap)x| + |k - (6 + gap)x| <= 4`, which span
    /// `[-1, 3]` and `[3 + gap, 7 + gap]` on the x axis and touch at `x = 3` when `gap = 0`.
    fn ellipsoids(gap: f64) -> ThresholdSocp {
        focal(
            &[(&[1.0, 1.0, 0.0, 0.0], 4.0), (&[0.0, 0.0, 1.0, 1.0], 4.0)],
            &[
                [0.0; 3],
                [2.0, 0.0, 0.0],
                [4.0 + gap, 0.0, 0.0],
                [6.0 + gap, 0.0, 0.0],
            ],
        )
    }

    /// The plane `x = 3` between the `ellipsoids`, with `bᵀz = -gap` and weight 3.
    fn separating_ray(problem: &ThresholdSocp) -> Vec<f64> {
        ray(
            problem,
            &[0.5, 0.5],
            &[
                [-0.5, 0.0, 0.0],
                [-0.5, 0.0, 0.0],
                [0.5, 0.0, 0.0],
                [0.5, 0.0, 0.0],
            ],
        )
    }

    /// The `ellipsoids(0.25)` at positions 0 and 2, bridged by `|k - 2x| + |k - 4.25x| <= 4`,
    /// which overlaps both and shares an energy with each.
    fn bridged_ellipsoids() -> ThresholdSocp {
        focal(
            &[
                (&[1.0, 1.0, 0.0, 0.0], 4.0),
                (&[0.0, 1.0, 1.0, 0.0], 4.0),
                (&[0.0, 0.0, 1.0, 1.0], 4.0),
            ],
            &[
                [0.0; 3],
                [2.0, 0.0, 0.0],
                [4.25, 0.0, 0.0],
                [6.25, 0.0, 0.0],
            ],
        )
    }

    fn clarabel_ray(problem: &ThresholdSocp) -> Vec<f64> {
        let mut solver = problem.solver();
        solver.solve();
        solver.solution.z
    }

    /// A failed iterate at `momenta` with multipliers for the first two E-surfaces and
    /// zero elsewhere.
    fn iterate(
        problem: &ThresholdSocp,
        momenta: &[f64],
        multipliers: [f64; 2],
    ) -> (Vec<f64>, Vec<f64>) {
        let mut x = vec![0.0; problem.q.len() - momenta.len()];
        x.extend(momenta);
        let mut z = vec![0.0; problem.b.len()];
        z[1..3].copy_from_slice(&multipliers);
        (x, z)
    }

    /// The vectors `u_p = b_p - A_p k` of every cone at the loop momenta `momenta`.
    fn shifts(problem: &ThresholdSocp, momenta: &[f64]) -> Vec<Vec<f64>> {
        let layout = problem.layout().unwrap();
        layout
            .cones
            .iter()
            .map(|(_, tails)| {
                tails
                    .clone()
                    .map(|row| {
                        problem.b[row]
                            - layout
                                .loops
                                .clone()
                                .zip(momenta)
                                .map(|(column, momentum)| problem.a[row][column] * momentum)
                                .sum::<f64>()
                    })
                    .collect()
            })
            .collect()
    }

    fn norm(vector: &[f64]) -> f64 {
        vector.iter().map(|value| value * value).sum::<f64>().sqrt()
    }

    /// The values `η_i = sum_p c_ip ‖u_p‖ - b_i` of the E-surfaces at the loop momenta `momenta`.
    fn depths(problem: &ThresholdSocp, momenta: &[f64]) -> Vec<f64> {
        let energies = shifts(problem, momenta)
            .iter()
            .map(|shift| norm(shift))
            .collect::<Vec<_>>();
        problem
            .layout()
            .unwrap()
            .surfaces
            .map(|row| {
                energies
                    .iter()
                    .enumerate()
                    .map(|(cone, energy)| problem.a[row][1 + cone] * energy)
                    .sum::<f64>()
                    - problem.b[row]
            })
            .collect()
    }

    /// The dual ray of the pair multipliers `(λ, 1 - λ)` with the unit tails at `momenta`, as a
    /// proposal would build it without refining the iterate.
    fn unrefined_ray(problem: &ThresholdSocp, momenta: &[f64], multiplier: f64) -> Vec<f64> {
        let multipliers = [multiplier, 1.0 - multiplier];
        let mut ray = vec![0.0; problem.b.len()];
        ray[0] = 1.0;
        ray[1..3].copy_from_slice(&multipliers);
        let layout = problem.layout().unwrap();
        for (cone, ((head, tails), shift)) in layout
            .cones
            .iter()
            .zip(shifts(problem, momenta))
            .enumerate()
        {
            let weight = multipliers
                .iter()
                .enumerate()
                .map(|(surface, value)| problem.a[1 + surface][1 + cone] * value)
                .sum::<f64>();
            ray[*head] = weight;
            for (row, component) in tails.clone().zip(&shift) {
                ray[row] = -weight * component / norm(&shift);
            }
        }
        ray
    }

    /// Off-axis E-surfaces `|k| + |k - (2, 1, 0)| <= b_1` and
    /// `2 sqrt(|k - (4, -1, 1/2)|^2 + 1/4) + |k - (5, 3/2, -1/2)| <= b_2`. Without `offset`, they
    /// are separated by `d = 1e-6` at `k* ≈ (3.0701, 0.0205, 0.1609)`; raising both `b_i` by
    /// `offset` lowers `d` by as much.
    fn off_axis(offset: f64) -> ThresholdSocp {
        conic(
            &[
                (&[1.0, 1.0, 0.0, 0.0], 4.533994061200676 + offset),
                (&[0.0, 0.0, 2.0, 1.0], 5.533994061200676 + offset),
            ],
            &[
                (&[0.0; 3], &[1.0]),
                (&[-2.0, -1.0, 0.0], &[1.0]),
                (&[-4.0, 1.0, -0.5, 0.5], &[1.0]),
                (&[-5.0, -1.5, 0.5], &[1.0]),
            ],
            1,
        )
    }

    /// E-surfaces in the loop momenta `k`, `l` and `m` that share the energy `|k|`:
    /// `|k| + |l + (1, -2, 1/2)| + sqrt(|k + l + (-3, 1, 1)|^2 + 9/16) <= b_1` and
    /// `|k| + 2 sqrt(|k + (-4, 1/2, -1)|^2 + 25/16) + |(2, 2, -1) - l| <= b_2`, separated by
    /// `d = 1e-6 - offset`. Only a sixth energy, which neither E-surface contains, depends on `m`.
    fn two_loops(offset: f64) -> ThresholdSocp {
        conic(
            &[
                (&[1.0, 1.0, 1.0, 0.0, 0.0, 0.0], 6.194460947478526 + offset),
                (&[1.0, 0.0, 0.0, 2.0, 1.0, 0.0], 8.194460947478527 + offset),
            ],
            &[
                (&[0.0; 3], &[1.0, 0.0, 0.0]),
                (&[1.0, -2.0, 0.5], &[0.0, 1.0, 0.0]),
                (&[-3.0, 1.0, 1.0, 0.75], &[1.0, 1.0, 0.0]),
                (&[-4.0, 0.5, -1.0, 1.25], &[1.0, 0.0, 0.0]),
                (&[2.0, 2.0, -1.0], &[0.0, -1.0, 0.0]),
                (&[7.0, 7.0, 7.0, 3.0], &[0.0, 0.0, 1.0]),
            ],
            3,
        )
    }

    #[test]
    fn recorded_gl151_rays_certify_exactly_the_disjoint_pairs() {
        let fixtures: Vec<Value> = serde_json::from_str(include_str!(
            "../../../../tests/resources/graphs/ir_safe_thresholds/GL151_socp_separations.json"
        ))
        .unwrap();
        let rays = fixtures
            .iter()
            .flat_map(|fixture| fixture["rays"].as_array().unwrap())
            .map(|ray| serde_json::from_value::<Vec<f64>>(ray["z"].clone()).unwrap())
            .collect::<Vec<_>>();
        for fixture in &fixtures {
            let problem = ThresholdSocp::recorded(fixture);
            let e_cm = fixture["e_cm"].as_f64().unwrap();
            let disjoint = fixture["expected"] == "disjoint";
            // Rays of either scale are checked against the physical problem.
            for ray in fixture["rays"].as_array().unwrap() {
                let z: Vec<f64> = serde_json::from_value(ray["z"].clone()).unwrap();
                assert_eq!(
                    problem.certifies_separation(&z, e_cm),
                    disjoint,
                    "{} {}",
                    fixture["strategy"],
                    ray["status"]
                );
            }
            if !disjoint {
                // No ray certifies a separation of overlapping regions, not even one that proves
                // the neighbouring pairs disjoint, or its reversal.
                for ray in &rays {
                    let reversed = ray.iter().map(|value| -value).collect::<Vec<_>>();
                    assert!(!problem.certifies_separation(ray, e_cm));
                    assert!(!problem.certifies_separation(&reversed, e_cm));
                }
            }
        }
    }

    #[test]
    fn exact_tangency_is_never_certified_but_a_separation_beyond_the_tolerance_is() {
        let touching = ellipsoids(0.0);
        let separated = ellipsoids(0.25);
        // At tangency the separating plane only reaches `bᵀz = 0`. Neither it nor Clarabel's own
        // rays for the touching or the separated pair can prove the touching pair disjoint.
        for ray in [
            separating_ray(&touching),
            clarabel_ray(&touching),
            clarabel_ray(&separated),
        ] {
            assert!(!touching.certifies_separation(&ray, 0.0));
        }
        for ray in [separating_ray(&separated), clarabel_ray(&separated)] {
            assert!(separated.certifies_separation(&ray, 1e3));
        }
        // A gap of 2^-40 is resolved exactly, but bᵀz / weight = -2^-40 / 3 lies within the
        // strict interior tolerance 8 ε e_cm at e_cm = 1e3.
        let thin = ellipsoids(2f64.powi(-40));
        assert!(thin.certifies_separation(&separating_ray(&thin), 0.0));
        assert!(thin.certifies_separation(&separating_ray(&thin), 1.0));
        assert!(!thin.certifies_separation(&separating_ray(&thin), 1e3));
    }

    #[test]
    fn overlapping_spheres_keep_their_center_and_reject_every_ray() {
        let spheres = |distance: f64| {
            focal(
                &[(&[1.0, 0.0], 2.0), (&[0.0, 1.0], 2.0)],
                &[[0.0; 3], [distance, 0.0, 0.0]],
            )
        };
        let solve = |problem: &ThresholdSocp| {
            OverlapInput::solve_with_rescaling(
                &mut ThresholdSocpMemo::disabled(),
                "spheres",
                &problem.surfaces(),
                1.0,
                |scale| Some(problem.rescaled(scale)),
                |coordinates| problem.center_is_interior(coordinates, 1.0),
            )
        };
        // `|k| <= 2` and `|k - 3x| <= 2` overlap on `1 <= x <= 2`.
        let overlapping = spheres(3.0);
        let center = solve(&overlapping)
            .unwrap()
            .expect("overlapping spheres keep their ordinary center");
        assert!(overlapping.center_is_interior(&center, 1.0));
        let along_x = |problem: &ThresholdSocp| {
            ray(problem, &[0.5, 0.5], &[[-0.5, 0.0, 0.0], [0.5, 0.0, 0.0]])
        };
        let reversed = along_x(&overlapping)
            .iter()
            .map(|value| -value)
            .collect::<Vec<_>>();
        for ray in [clarabel_ray(&overlapping), along_x(&overlapping), reversed] {
            assert!(!overlapping.certifies_separation(&ray, 0.0));
        }
        // Tightening `r <= 0` to `r <= -1` shrinks both spheres to radius 1. Raising the first
        // head to `x_1 - 3/2 >= |k|`, or lowering its coefficient to `x_1 / 4 >= |k|`, shrinks
        // the first one to radius 1/2. These rays prove each tightened conic problem infeasible
        // although the E-surfaces still overlap, so only the layout check may reject them.
        let layout = overlapping.layout().unwrap();
        let mut quartered = ray(
            &overlapping,
            &[0.125, 0.5],
            &[[-0.5, 0.0, 0.0], [0.5, 0.0, 0.0]],
        );
        // Stationarity in `x_1` then asks for the head `4 z_1`.
        quartered[3] = 0.5;
        let tightenings: [fn(&mut ThresholdSocp); 3] = [
            |problem| problem.b[0] = -1.0,
            |problem| problem.b[3] = -1.5,
            |problem| problem.a[3][1] = -0.25,
        ];
        let rays = [along_x(&overlapping), along_x(&overlapping), quartered];
        for (tighten, ray) in tightenings.into_iter().zip(rays) {
            let mut problem = spheres(3.0);
            tighten(&mut problem);
            assert!(problem.verifies(&layout, &exact(&ray), 0.0));
            assert_eq!(problem.layout(), None);
            assert!(!problem.certifies_separation(&ray, 0.0));
        }
        // Moved apart to `|k - 5x| <= 2`, the plane `x = 5/2` separates them.
        let apart = spheres(5.0);
        assert!(apart.certifies_separation(&along_x(&apart), 1e3));
        assert!(matches!(solve(&apart), Ok(None)));
    }

    #[test]
    fn shared_cones_and_double_occurrences_raise_multipliers_to_an_exact_certificate() {
        // `2|k| <= 2` and `|k| + 2|k - 4x| <= 6` share the energy `|k|`, and the second region has
        // `|k| >= 2`. Multipliers (1/2, 1) and tails `-2x`, `2x` prove it with bᵀz = -1.
        let problem = focal(
            &[(&[2.0, 0.0], 2.0), (&[1.0, 2.0], 6.0)],
            &[[0.0; 3], [4.0, 0.0, 0.0]],
        );
        let layout = problem.layout().unwrap();
        let tails = [[-2.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        let certificate = ray(&problem, &[0.5, 1.0], &tails);
        assert!(problem.certifies_separation(&certificate, 1e3));
        // A lower first multiplier leaves the shared head 2^-9 short of its tail. The repair
        // raises the owner with the least constant per occurrence, `2|k| <= 2`, by exactly
        // 2^-10 and recovers the certificate.
        let short = ray(&problem, &[0.5 - 2f64.powi(-10), 1.0], &tails);
        assert!(!problem.verifies(&layout, &exact(&short), 0.0));
        let repaired = problem.repaired_ray(&layout, &short).unwrap();
        assert_eq!(repaired, exact(&certificate));
        assert!(problem.certifies_separation(&short, 1e3));
    }

    #[test]
    fn rank_deficient_loop_columns_are_projected_exactly() {
        for duplicate in [false, true] {
            // A second loop momentum that no energy depends on, or that enters every energy along
            // with the first, makes the normal equations of the projection singular.
            let mut problem = ellipsoids(0.25);
            for entries in &mut problem.a {
                let second = if duplicate {
                    entries[5..8].to_vec()
                } else {
                    vec![0.0; 3]
                };
                entries.extend(second);
            }
            problem.q.extend([0.0; 3]);
            let layout = problem.layout().unwrap();
            // Rounding-sized tail residuals break stationarity in the loop momenta and the cone
            // bound of the third propagator.
            let mut noisy = separating_ray(&problem);
            noisy[4] += 2f64.powi(-30);
            noisy[13] -= 2f64.powi(-31);
            assert!(!problem.verifies(&layout, &exact(&noisy), 0.0));
            assert!(problem.certifies_separation(&noisy, 1e3));
        }
    }

    #[test]
    fn malformed_rays_and_layouts_are_never_certified() {
        let certificate = separating_ray(&ellipsoids(0.25));
        assert!(ellipsoids(0.25).certifies_separation(&certificate, 1e3));

        let mut rays = vec![
            certificate[1..].to_vec(),
            [certificate.as_slice(), &[0.0][..]].concat(),
        ];
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut ray = certificate.clone();
            ray[5] = value;
            rays.push(ray);
        }
        for ray in rays {
            assert!(!ellipsoids(0.25).certifies_separation(&ray, 1e3));
        }
        for e_cm in [f64::NAN, f64::INFINITY, -1.0] {
            assert!(!ellipsoids(0.25).certifies_separation(&certificate, e_cm));
        }

        // Each change breaks one structural condition of the layout.
        let changes: [fn(&mut ThresholdSocp); 11] = [
            |problem| problem.b[0] = 1.0,
            |problem| problem.a[1][0] = -2.0,
            |problem| problem.a[1][5] = 1.0,
            |problem| problem.a[2][1] = -1.0,
            |problem| problem.a[3][2] = -1.0,
            |problem| problem.b[3] = 1.0,
            |problem| problem.a[4][1] = 1.0,
            |problem| problem.b[4] = f64::NAN,
            |problem| {
                problem.a[6].pop();
            },
            |problem| problem.cones[5] = SecondOrderConeT(3),
            |problem| problem.cones[0] = ZeroConeT(1),
        ];
        for change in changes {
            let mut problem = ellipsoids(0.25);
            change(&mut problem);
            assert!(!problem.certifies_separation(&certificate, 0.0));
        }
    }

    #[test]
    fn refined_off_axis_iterates_certify_only_the_disjoint_pair() {
        // `d = 1e-6` is 5.6e5 times the strict interior tolerance at `e_cm = 1e3`. Raising both
        // constants by 2e-6 makes the regions overlap around the same point.
        let (disjoint, overlapping) = (off_axis(0.0), off_axis(2e-6));
        let witness = [3.070119659825163, 0.020527584597725385, 0.16090441728502916];
        assert!(
            depths(&overlapping, &witness)
                .iter()
                .all(|depth| *depth < -9e-7)
        );
        // Starts off by up to 0.06 in `k` and 0.1 in `λ`, with unnormalized multipliers, fail as
        // they are and certify after refinement.
        let starts = [
            ([3.06, 0.01, 0.17], 0.6),
            ([3.08, 0.03, 0.15], 0.5),
            ([3.07, 0.0, 0.2], 0.4),
            ([3.1, 0.05, 0.1], 0.6),
        ];
        for (momenta, multiplier) in starts {
            let (x, z) = iterate(
                &disjoint,
                &momenta,
                [3.0 * multiplier, 3.0 * (1.0 - multiplier)],
            );
            let unrefined = unrefined_ray(&disjoint, &momenta, multiplier);
            assert!(!disjoint.certifies_separation(&unrefined, 1e3));
            let proposal = disjoint.proposed_pair_separation(&x, &z).unwrap();
            assert!(disjoint.certifies_separation(&proposal, 1e3), "{momenta:?}");
            // The same iterate proposes a ray for the overlapping pair, which nothing certifies.
            let proposal = overlapping.proposed_pair_separation(&x, &z).unwrap();
            assert!(!overlapping.certifies_separation(&proposal, 0.0));
        }
        // Two steps from a start 0.16 away do not reach a certificate.
        let (x, z) = iterate(&disjoint, &[3.0, 0.0, 0.0], [0.5, 0.5]);
        let proposal = disjoint.proposed_pair_separation(&x, &z).unwrap();
        assert!(!disjoint.certifies_separation(&proposal, 1e3));
    }

    #[test]
    fn two_loop_proposals_leave_unused_energies_and_momenta_at_zero_weight() {
        let (disjoint, overlapping) = (two_loops(0.0), two_loops(2e-6));
        let witness = [
            1.7147823633188972,
            -0.6662803334405089,
            0.3356516975837891,
            1.2408532306774862,
            1.4496180260739693,
            -0.9807308651233502,
            0.0,
            0.0,
            0.0,
        ];
        assert!(
            depths(&overlapping, &witness)
                .iter()
                .all(|depth| *depth < -9e-7)
        );
        // The unused momentum `m` may take any value.
        let start = [1.72, -0.66, 0.34, 1.24, 1.45, -0.98, 5.0, -5.0, 5.0];
        let (x, z) = iterate(&disjoint, &start, [2.8, 4.2]);
        assert!(!disjoint.certifies_separation(&unrefined_ray(&disjoint, &start, 0.4), 1e3));
        let proposal = disjoint.proposed_pair_separation(&x, &z).unwrap();
        assert!(disjoint.certifies_separation(&proposal, 1e3));
        let (head, tails) = &disjoint.layout().unwrap().cones[5];
        assert!(proposal[*head..tails.end].iter().all(|value| *value == 0.0));
        let proposal = overlapping.proposed_pair_separation(&x, &z).unwrap();
        assert!(!overlapping.certifies_separation(&proposal, 0.0));
        // A start about 1.6 away stays undecided.
        let far = [2.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0];
        let (x, z) = iterate(&disjoint, &far, [0.5, 0.5]);
        let proposal = disjoint.proposed_pair_separation(&x, &z).unwrap();
        assert!(!disjoint.certifies_separation(&proposal, 1e3));
    }

    #[test]
    fn proposals_never_certify_tangency_or_separations_within_the_margin() {
        let propose = |problem: &ThresholdSocp, momenta: [f64; 3], multiplier: f64| {
            let (x, z) = iterate(problem, &momenta, [multiplier, 1.0 - multiplier]);
            problem.proposed_pair_separation(&x, &z).unwrap()
        };
        // Even the exact touching point `(3, 0, 0)` only gives `bᵀz = 0`.
        let touching = ellipsoids(0.0);
        for (momenta, multiplier) in [
            ([3.0, 0.0, 0.0], 0.5),
            ([2.9, -0.1, 0.1], 0.5),
            ([3.2, 0.3, -0.2], 0.3),
        ] {
            let proposal = propose(&touching, momenta, multiplier);
            assert!(!touching.certifies_separation(&proposal, 0.0));
        }
        let separated = ellipsoids(0.25);
        for (momenta, multiplier) in [([3.2, 0.3, -0.2], 0.3), ([3.5, 1.0, 0.5], 0.8)] {
            let proposal = propose(&separated, momenta, multiplier);
            assert!(separated.certifies_separation(&proposal, 1e3));
        }
        // A gap of 2^-40 is certified unless the strict interior tolerance exceeds it.
        let thin = ellipsoids(2f64.powi(-40));
        let proposal = propose(&thin, [3.0, 0.0, 0.0], 0.5);
        assert!(thin.certifies_separation(&proposal, 1.0));
        assert!(!thin.certifies_separation(&proposal, 1e3));
    }

    #[test]
    fn proposals_ignore_dependent_momenta_and_units_of_energy() {
        let start = [3.2, 0.3, -0.2];
        let reference = ellipsoids(0.25);
        let (x, z) = iterate(&reference, &start, [0.3, 0.7]);
        let expected = reference.proposed_pair_separation(&x, &z).unwrap();
        for duplicate in [false, true] {
            // A second loop momentum that no energy depends on, or that enters every energy along
            // with the first, adds columns that no Newton step can use.
            let mut problem = ellipsoids(0.25);
            for entries in &mut problem.a {
                let second = if duplicate {
                    entries[5..8].to_vec()
                } else {
                    vec![0.0; 3]
                };
                entries.extend(second);
            }
            problem.q.extend([0.0; 3]);
            let (x, z) = iterate(&problem, &[start, [0.0; 3]].concat(), [0.3, 0.7]);
            let proposal = problem.proposed_pair_separation(&x, &z).unwrap();
            assert_eq!(proposal, expected);
            assert!(problem.certifies_separation(&proposal, 1e3));
        }
        // Without the power-of-two unit, the squares would overflow or underflow.
        for exponent in [-600, 600] {
            let scale = 2f64.powi(exponent);
            let mut problem = ellipsoids(0.25);
            problem.b.iter_mut().for_each(|value| *value *= scale);
            let (x, z) = iterate(&problem, &start.map(|value| value * scale), [0.3, 0.7]);
            let proposal = problem.proposed_pair_separation(&x, &z).unwrap();
            assert_eq!(proposal, expected);
            assert!(problem.certifies_separation(&proposal, 1e3 * scale));
        }
    }

    #[test]
    fn unusable_iterates_layouts_and_non_pairs_propose_nothing() {
        let problem = ellipsoids(0.25);
        let (x, z) = iterate(&problem, &[1.0, 0.5, 0.0], [0.5, 0.5]);
        assert!(problem.proposed_pair_separation(&x, &z).is_some());

        let mut iterates = vec![
            (x[1..].to_vec(), z.clone()),
            (x.clone(), z[1..].to_vec()),
            // The refined `λ` leaves `[0, 1]`.
            iterate(&problem, &[1.0, 0.5, 0.0], [0.0, 1.0]),
            // The start sits on the focus of the massless energy `|k|`.
            iterate(&problem, &[0.0; 3], [0.5, 0.5]),
        ];
        for value in [f64::NAN, f64::INFINITY] {
            let mut momenta = x.clone();
            momenta[6] = value;
            iterates.push((momenta, z.clone()));
        }
        for multipliers in [
            [f64::NAN, 0.5],
            [f64::INFINITY, 0.5],
            [-0.25, 1.0],
            [0.0, 0.0],
            [f64::MAX, f64::MAX],
        ] {
            iterates.push(iterate(&problem, &[1.0, 0.5, 0.0], multipliers));
        }
        for (x, z) in &iterates {
            assert_eq!(problem.proposed_pair_separation(x, z), None, "{x:?} {z:?}");
        }

        let changes: [fn(&mut ThresholdSocp); 4] = [
            |problem| problem.b[0] = 1.0,
            |problem| problem.b[4] = f64::NAN,
            |problem| problem.cones[0] = ZeroConeT(1),
            // Without energies, no loop momentum and no data sets a scale.
            |problem| problem.b.iter_mut().for_each(|value| *value = 0.0),
        ];
        for change in changes {
            let mut malformed = ellipsoids(0.25);
            change(&mut malformed);
            let (x, z) = iterate(&malformed, &[0.0; 3], [0.5, 0.5]);
            assert_eq!(malformed.proposed_pair_separation(&x, &z), None);
        }

        // Identical E-surfaces and energies that do not depend on the loop momentum make the
        // Newton system singular.
        let twins = focal(
            &[(&[1.0, 1.0], 4.0), (&[1.0, 1.0], 4.0)],
            &[[0.0; 3], [2.0, 0.0, 0.0]],
        );
        let constant = conic(
            &[(&[1.0, 0.0], 1.0), (&[0.0, 1.0], 1.0)],
            &[(&[2.0, 0.0, 0.0], &[0.0]), (&[0.0, 2.0, 0.0], &[0.0])],
            1,
        );
        for singular in [twins, constant] {
            let (x, z) = iterate(&singular, &[1.0, 0.5, 0.0], [0.5, 0.5]);
            assert_eq!(singular.proposed_pair_separation(&x, &z), None);
        }

        // Only pairs propose.
        let foci = [[0.0; 3], [2.0, 0.0, 0.0], [5.0, 0.0, 0.0]];
        let single = focal(&[(&[1.0, 1.0, 0.0], 4.0)], &foci);
        let triple = focal(
            &[
                (&[1.0, 1.0, 0.0], 4.0),
                (&[0.0, 1.0, 1.0], 4.0),
                (&[1.0, 0.0, 1.0], 6.0),
            ],
            &foci,
        );
        for group in [single, triple] {
            let mut x = vec![0.0; group.q.len() - 3];
            x.extend([1.0, 0.5, 0.0]);
            let mut z = vec![0.0; group.b.len()];
            for multiplier in &mut z[group.layout().unwrap().surfaces] {
                *multiplier = 1.0;
            }
            assert_eq!(group.proposed_pair_separation(&x, &z), None);
        }
    }

    #[test]
    fn failed_solves_of_overlapping_regions_keep_their_error_whatever_is_proposed() {
        // `|k| <= 2` and `|k - 3x| <= 2` overlap on `1 <= x <= 2`, and so does
        // `|k - (3/2, 1, 0)| <= 2`. Refusing every center emulates two failed solves.
        let foci = [[0.0; 3], [3.0, 0.0, 0.0], [1.5, 1.0, 0.0]];
        let pair = focal(&[(&[1.0, 0.0, 0.0], 2.0), (&[0.0, 1.0, 0.0], 2.0)], &foci);
        let triple = focal(
            &[
                (&[1.0, 0.0, 0.0], 2.0),
                (&[0.0, 1.0, 0.0], 2.0),
                (&[0.0, 0.0, 1.0], 2.0),
            ],
            &foci,
        );
        // The first pair has a smooth minimax point inside both spheres. Newton succeeds,
        // but the proposed ray must fail the restricted certificate check.
        let layout = triple.layout().unwrap();
        let (x, z) = iterate(&triple, &[1.5, 0.0, 0.0], [0.5, 0.5]);
        let proposal = triple
            .proposed_separation_of(&layout, [0, 1], &x, &z)
            .unwrap();
        assert!(!triple.certifies_separation_of(&layout, &[0, 1], &proposal, 1.0));
        assert_eq!(triple.refined_separated_pair(&x, &z, 1.0), None);
        for (problem, proposes) in [(&pair, true), (&triple, false)] {
            let mut centers = Vec::new();
            let result = OverlapInput::solve_with_rescaling(
                &mut ThresholdSocpMemo::disabled(),
                "spheres",
                &problem.surfaces(),
                1.0,
                |scale| Some(problem.rescaled(scale)),
                |coordinates| {
                    centers.push(coordinates.to_vec());
                    false
                },
            );
            // The pair's optimum proposes its minimax point, whose ray only the exact check can
            // reject. Accepting it unverified would remove the overlap.
            let mut solver = problem.solver();
            solver.solve();
            let proposal = problem.proposed_pair_separation(&solver.solution.x, &solver.solution.z);
            assert_eq!(proposal.is_some(), proposes);
            assert!(proposal.is_none_or(|ray| !problem.certifies_separation(&ray, 0.0)));
            // No pair of the overlapping triple, refined alone, proves anything either.
            let (x, z) = (&solver.solution.x, &solver.solution.z);
            assert_eq!(problem.refined_separated_pair(x, z, 0.0), None);
            assert!(problem.center_is_interior(&centers[0], 1.0));
            // After both solves, the refused centers proposed from their iterates, which the
            // strict test alone would accept.
            assert_eq!(centers.len(), 2 + 2 * foci.len());
            assert!(
                centers[2..]
                    .iter()
                    .all(|center| problem.center_is_interior(center, 1.0))
            );
            let error = result.unwrap_err();
            let Some(SamplingEvaluationError::UncertifiedOverlap { detail }) =
                error.downcast_ref::<SamplingEvaluationError>()
            else {
                panic!("unexpected error {error}");
            };
            let prefix = format!(
                "Threshold SOCP for graph 'spheres' and E-surfaces {:?}: scale=1: ",
                problem.surfaces()
            );
            assert!(detail.starts_with(&prefix), "{detail}");
            assert_eq!(detail.matches("; retry scale=2: ").count(), 1, "{detail}");
        }
    }

    #[test]
    fn pairs_sharing_energies_with_an_overlapping_surface_are_certified_alone() {
        // Its middle E-surface's multiplier 1/8 raises the `bᵀz = -1/4` of the separating plane
        // to 1/4, yet the plane alone still proves the outer pair disjoint.
        let triple = bridged_ellipsoids();
        let tails = [
            [-0.5, 0.0, 0.0],
            [-0.5, 0.0, 0.0],
            [0.5, 0.0, 0.0],
            [0.5, 0.0, 0.0],
        ];
        let mixed = ray(&triple, &[0.5, 0.125, 0.5], &tails);
        assert!(!triple.certifies_separation(&mixed, 1e3));
        assert_eq!(triple.separated_pair(&mixed, 1e3), Some([0, 2]));
        // Refinement of this same pair must also work with energies shared with the third row.
        let (x, _) = iterate(&triple, &[3.125, 0.0, 0.0], [0.5, 0.0]);
        assert_eq!(triple.refined_separated_pair(&x, &mixed, 1e3), Some([0, 2]));
        // Removing the middle surface leaves the two shared tails longer than their heads.
        // The pair repair must raise both outer multipliers from 31/64 to 1/2.
        let mut shared = tails;
        shared[0][0] = -31.0 / 64.0;
        shared[3][0] = 31.0 / 64.0;
        let lifted = ray(&triple, &[31.0 / 64.0, 0.125, 31.0 / 64.0], &shared);
        assert!(!triple.certifies_separation(&lifted, 1e3));
        assert_eq!(triple.separated_pair(&lifted, 1e3), Some([0, 2]));
        // Overlapping pairs, repeated or missing positions, and no E-surface prove nothing.
        let layout = triple.layout().unwrap();
        for surfaces in [vec![0, 1], vec![1, 2], vec![0, 0, 2], vec![0, 3], vec![]] {
            assert!(!triple.certifies_separation_of(&layout, &surfaces, &mixed, 1e3));
        }
        // A pair problem has no proper pair to fall back on.
        let pair = ellipsoids(0.25);
        assert_eq!(pair.separated_pair(&separating_ray(&pair), 1e3), None);
    }

    #[test]
    fn pair_fallback_rejects_malformed_inputs_even_on_omitted_rows() {
        let fixture = recorded_gl025();
        let mut triple = ThresholdSocp::recorded(&fixture);
        let z: Vec<f64> = serde_json::from_value(fixture["rays"][0]["z"].clone()).unwrap();
        let energy = fixture["e_cm"].as_f64().unwrap();
        assert_eq!(triple.separated_pair(&z, energy), Some([0, 2]));
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(triple.separated_pair(&z, bad), None);
            for row in 0..z.len() {
                let mut damaged = z.clone();
                damaged[row] = bad;
                assert_eq!(triple.separated_pair(&damaged, energy), None);
            }
        }
        assert_eq!(triple.separated_pair(&z, -1.0), None);
        assert_eq!(triple.separated_pair(&z[1..], energy), None);
        let mut extended = z.clone();
        extended.push(0.0);
        assert_eq!(triple.separated_pair(&extended, energy), None);
        triple.a[0].pop();
        assert_eq!(triple.separated_pair(&z, energy), None);
    }

    /// The single recorded problem of the fixture file `json`.
    fn first_fixture(json: &str) -> Value {
        let [fixture]: [Value; 1] = serde_json::from_str(json).unwrap();
        fixture
    }

    fn recorded_gl025() -> Value {
        first_fixture(include_str!(
            "../../../../tests/resources/graphs/ir_safe_thresholds/GL025_socp_triple_separation.json"
        ))
    }

    fn recorded_gl105() -> Value {
        first_fixture(include_str!(
            "../../../../tests/resources/graphs/ir_safe_thresholds/GL105_socp_triple_separation.json"
        ))
    }

    fn recorded_gl102() -> [Value; 3] {
        serde_json::from_str(include_str!(
            "../../../../tests/resources/graphs/ir_safe_thresholds/GL102_socp_pair_separation.json"
        ))
        .unwrap()
    }

    /// Off-axis massive E-surfaces with spatial routings of both signs,
    /// `sqrt(|k|^2 + 1/4) + |k - (2, 1, 0)| <= b_1` and
    /// `sqrt(|(4, -1, 1/2) - k|^2 + 1) + |k - (5, 3/2, -1/2)| <= b_2`. With `b = (3, 7/2)` the
    /// plane between their supports along the line of their centers leaves a gap of about 1.39.
    /// With `b = (9/2, 5)` they share the point `k ≈ (2.9062, 0.4755, 0.0119)`.
    fn spheroids(bounds: [f64; 2]) -> ThresholdSocp {
        conic(
            &[
                (&[1.0, 1.0, 0.0, 0.0], bounds[0]),
                (&[0.0, 0.0, 1.0, 1.0], bounds[1]),
            ],
            &[
                (&[0.0, 0.0, 0.0, 0.5], &[1.0]),
                (&[-2.0, -1.0, 0.0], &[1.0]),
                (&[4.0, -1.0, 0.5, 1.0], &[-1.0]),
                (&[-5.0, -1.5, 0.5], &[1.0]),
            ],
            1,
        )
    }

    /// Whether the supporting-plane ray of the E-surfaces at `surfaces` alone proves them disjoint
    /// in `problem` at `e_cm`.
    fn supporting_plane_certifies(
        problem: &ThresholdSocp,
        surfaces: [usize; 2],
        e_cm: f64,
    ) -> bool {
        let layout = problem.layout().unwrap();
        let unit = power_of_two_unit(&problem.b).unwrap();
        problem
            .supporting_plane_ray(&layout, surfaces, unit)
            .is_some_and(|ray| problem.certifies_separation_of(&layout, &surfaces, &ray, e_cm))
    }

    /// The physical primal coordinates `x` and dual vectors `z` of the recorded solves.
    fn recorded_iterates(fixture: &Value) -> Vec<(Vec<f64>, Vec<f64>)> {
        fixture["rays"]
            .as_array()
            .unwrap()
            .iter()
            .map(|solve| {
                (
                    Vec::deserialize(&solve["x"]).unwrap(),
                    Vec::deserialize(&solve["z"]).unwrap(),
                )
            })
            .collect()
    }

    /// The E-surface triple of GL025 fixed-gl025 point 1 (epem_z_bbx NNLO) with the rays `z` of
    /// its two recorded solves, which both stop at `AlmostSolved` without a center. E-surfaces 0
    /// and 2 are disjoint by `d_certified >= 1.28e-5` GeV. E-surface 1 overlaps both. Its
    /// multiplier prevents the first repair from proving separation, which used to end in
    /// `UncertifiedOverlap`. Restricted to the disjoint pair, either ray proves the separation.
    #[test]
    fn recorded_gl025_triple_is_separated_by_its_disjoint_pair_alone() {
        let fixture = recorded_gl025();
        let recorded = ThresholdSocp::recorded(&fixture);
        let layout = recorded.layout().unwrap();
        let e_cm = fixture["e_cm"].as_f64().unwrap();
        let separated: [usize; 2] = serde_json::from_value(fixture["separated"].clone()).unwrap();
        let (mut scales, mut centers) = (Vec::new(), 0);
        let result = OverlapInput::solve_with_rescaling(
            &mut ThresholdSocpMemo::disabled(),
            "GL025",
            &recorded.surfaces(),
            e_cm,
            |scale| {
                scales.push(scale);
                Some(recorded.rescaled(scale))
            },
            |coordinates| {
                centers += 1;
                recorded.center_is_interior(coordinates, e_cm)
            },
        );
        assert!(matches!(result, Ok(None)), "{result:?}");
        // As recorded, both solves stop without a center before the pairs are checked.
        assert_eq!(scales, [1.0, 2.0]);
        assert_eq!(centers, 2);

        // Listed in the order 2, 0, 1, the same E-surfaces separate at positions 0 and 1.
        let order = [0, 3, 1, 2]
            .into_iter()
            .chain(4..recorded.b.len())
            .collect::<Vec<_>>();
        let permuted = ThresholdSocp {
            a: order.iter().map(|&row| recorded.a[row].clone()).collect(),
            b: order.iter().map(|&row| recorded.b[row]).collect(),
            ..recorded.clone()
        };
        for solve in fixture["rays"].as_array().unwrap() {
            let z: Vec<f64> = serde_json::from_value(solve["z"].clone()).unwrap();
            let reversed = z.iter().map(|value| -value).collect::<Vec<_>>();
            assert!(!recorded.certifies_separation(&z, e_cm));
            assert_eq!(recorded.separated_pair(&z, e_cm), Some(separated));
            for pair in [[0, 1], [0, 2], [1, 2]] {
                assert_eq!(
                    recorded.certifies_separation_of(&layout, &pair, &z, e_cm),
                    pair == separated
                );
                assert!(!recorded.certifies_separation_of(&layout, &pair, &reversed, e_cm));
            }
            // Its `bᵀz / weight ≈ -1.9e-6` lies within the strict interior tolerance from
            // `e_cm ≈ 1.1e9` on.
            assert!(!recorded.certifies_separation_of(&layout, &separated, &z, 2e9));
            let z = order.iter().map(|&row| z[row]).collect::<Vec<_>>();
            assert!(!permuted.certifies_separation(&z, e_cm));
            assert_eq!(permuted.separated_pair(&z, e_cm), Some([0, 1]));
        }
    }

    /// The E-surface triple of GL105 (epem_z_bbx NNLO) in the first failed overlap of UBELIX job
    /// 25024886 task 4, with the physical iterates `(x, z)` of its two `AlmostSolved` solves.
    /// E-surface 2 is disjoint from E-surfaces 0 and 1, which overlap. Neither the rays nor their
    /// repairs on the disjoint pairs prove anything, which used to end in `UncertifiedOverlap`.
    /// Refined on either disjoint pair alone, either iterate proposes a ray that the exact check
    /// on the whole problem accepts.
    #[test]
    fn recorded_gl105_triple_is_separated_by_refining_its_disjoint_pairs() {
        let fixture = recorded_gl105();
        let recorded = ThresholdSocp::recorded(&fixture);
        let layout = recorded.layout().unwrap();
        let e_cm = fixture["e_cm"].as_f64().unwrap();
        let separated: [[usize; 2]; 2] = Deserialize::deserialize(&fixture["separated"]).unwrap();
        let (mut scales, mut centers) = (Vec::new(), 0);
        let result = OverlapInput::solve_with_rescaling(
            &mut ThresholdSocpMemo::disabled(),
            "GL105",
            &recorded.surfaces(),
            e_cm,
            |scale| {
                scales.push(scale);
                Some(recorded.rescaled(scale))
            },
            |coordinates| {
                centers += 1;
                recorded.center_is_interior(coordinates, e_cm)
            },
        );
        assert!(matches!(result, Ok(None)), "{result:?}");
        // As recorded, both solves stop without a center before the pairs are checked.
        assert_eq!(scales, [1.0, 2.0]);
        assert_eq!(centers, 2);

        for (x, z) in recorded_iterates(&fixture) {
            assert!(!recorded.certifies_separation(&z, e_cm));
            assert_eq!(recorded.separated_pair(&z, e_cm), None);
            assert_eq!(recorded.proposed_pair_separation(&x, &z), None);
            // Whatever the overlapping pair (0, 1) proposes, nothing certifies it.
            for pair in [[0, 1], [0, 2], [1, 2]] {
                let certified = recorded
                    .proposed_separation_of(&layout, pair, &x, &z)
                    .is_some_and(|ray| {
                        recorded.certifies_separation_of(&layout, &pair, &ray, e_cm)
                    });
                assert_eq!(certified, separated.contains(&pair), "{pair:?}");
            }
            assert_eq!(
                recorded.refined_separated_pair(&x, &z, e_cm),
                Some(separated[0])
            );
        }
    }

    #[test]
    fn recorded_gl105_pair_table_finds_one_overlap_and_two_separations() {
        let fixture = recorded_gl105();
        let triple = ThresholdSocp::recorded(&fixture);
        let layout = triple.layout().unwrap();
        let e_cm = fixture["e_cm"].as_f64().unwrap();
        // After rejecting a common center, overlap construction solves each pair anew.
        for pair in [[0, 1], [0, 2], [1, 2]] {
            let rows = pair.map(|i| layout.surfaces.start + i);
            let (problem, _) = triple.restricted(&layout, &rows);
            let center = OverlapInput::solve_with_rescaling(
                &mut ThresholdSocpMemo::disabled(),
                "GL105",
                &problem.surfaces(),
                e_cm,
                |scale| Some(problem.rescaled(scale)),
                |x| problem.center_is_interior(x, e_cm),
            )
            .unwrap();
            assert_eq!(center.is_some(), pair == [0, 1], "{pair:?}");
        }
    }

    #[test]
    fn refined_pair_fallback_rejects_malformed_inputs_even_on_omitted_rows() {
        let fixture = recorded_gl105();
        let mut triple = ThresholdSocp::recorded(&fixture);
        let energy = fixture["e_cm"].as_f64().unwrap();
        let (x, z) = recorded_iterates(&fixture).swap_remove(0);
        assert_eq!(triple.refined_separated_pair(&x, &z, energy), Some([0, 2]));
        let layout = triple.layout().unwrap();
        for positions in [[0, 0], [1, 3], [usize::MAX, 2]] {
            assert_eq!(
                triple.proposed_separation_of(&layout, positions, &x, &z),
                None
            );
        }
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(triple.refined_separated_pair(&x, &z, bad), None);
            for row in 0..z.len() {
                let mut damaged = z.clone();
                damaged[row] = bad;
                assert_eq!(triple.refined_separated_pair(&x, &damaged, energy), None);
            }
            for column in 0..x.len() {
                let mut damaged = x.clone();
                damaged[column] = bad;
                assert_eq!(triple.refined_separated_pair(&damaged, &z, energy), None);
            }
        }
        assert_eq!(triple.refined_separated_pair(&x, &z, -1.0), None);
        let longer = |values: &[f64]| [values, &[0.0][..]].concat();
        let (longer_x, longer_z) = (longer(&x), longer(&z));
        for (x, z) in [
            (&x[1..], &z[..]),
            (&x[..], &z[1..]),
            (&longer_x[..], &z[..]),
            (&x[..], &longer_z[..]),
        ] {
            assert_eq!(triple.refined_separated_pair(x, z, energy), None);
        }
        triple.a[0].pop();
        assert_eq!(triple.refined_separated_pair(&x, &z, energy), None);
    }

    #[test]
    fn supporting_planes_separate_spheroids_of_either_sign_and_shared_energies() {
        // Massive spheroids that share the energy `sqrt(|k|^2 + 16)` span `3 <= x <= 117/11`
        // and `-117/11 <= x <= -3` on the x axis.
        let shared = conic(
            &[(&[1.0, 1.0, 0.0], 12.0), (&[1.0, 0.0, 1.0], 12.0)],
            &[
                (&[0.0, 0.0, 0.0, 4.0], &[1.0]),
                (&[-10.0, 0.0, 0.0], &[1.0]),
                (&[10.0, 0.0, 0.0], &[1.0]),
            ],
            1,
        );
        for problem in [&ellipsoids(0.25), &spheroids([3.0, 3.5]), &shared] {
            assert_eq!(problem.supporting_plane_separated_pair(1e3), Some([0, 1]));
        }
        // The shared head collects both multipliers and its tail both unit shifts. The whole ray
        // proves the pair disjoint as proposed, and its reversal proves nothing.
        let layout = shared.layout().unwrap();
        let unit = power_of_two_unit(&shared.b).unwrap();
        let ray = shared.supporting_plane_ray(&layout, [0, 1], unit).unwrap();
        assert_eq!(ray[layout.cones[0].0], ray[1] + ray[2]);
        assert!(shared.certifies_separation(&ray, 1e3));
        let reversed = ray.iter().map(|value| -value).collect::<Vec<_>>();
        assert!(!shared.certifies_separation(&reversed, 0.0));
        // The proposal does not depend on the units of energy.
        for exponent in [-600, 600] {
            let scale = 2f64.powi(exponent);
            let problem = spheroids([3.0, 3.5]).rescaled(scale);
            assert_eq!(
                problem.supporting_plane_separated_pair(1e3 / scale),
                Some([0, 1])
            );
        }
        // Only the outer pair of the bridged ellipsoids is disjoint, and its plane alone, extended
        // by zeros, proves the triple separated.
        let triple = bridged_ellipsoids();
        assert_eq!(triple.supporting_plane_separated_pair(1e3), Some([0, 2]));
        for pair in [[0, 1], [1, 2]] {
            assert!(!supporting_plane_certifies(&triple, pair, 0.0));
        }
    }

    #[test]
    fn supporting_planes_never_certify_overlap_tangency_or_thin_margins() {
        let witness = [2.906170721968404, 0.4754605622617326, 0.011855273987333693];
        let overlapping = spheroids([4.5, 5.0]);
        assert!(
            depths(&overlapping, &witness)
                .iter()
                .all(|depth| *depth < -0.4)
        );
        // Touching and overlapping regions still propose a ray, which only the exact check
        // rejects. The touching plane reaches `bᵀz = 0` at best.
        for problem in [ellipsoids(0.0), ellipsoids(-1.0), overlapping] {
            let layout = problem.layout().unwrap();
            let unit = power_of_two_unit(&problem.b).unwrap();
            assert!(
                problem
                    .supporting_plane_ray(&layout, [0, 1], unit)
                    .is_some()
            );
            assert_eq!(problem.supporting_plane_separated_pair(0.0), None);
        }
        // A gap of 2^-40 is certified unless the strict interior tolerance exceeds it.
        let thin = ellipsoids(2f64.powi(-40));
        assert_eq!(thin.supporting_plane_separated_pair(1.0), Some([0, 1]));
        assert_eq!(thin.supporting_plane_separated_pair(1e3), None);
        // Parallel ellipsoids of semi-minor axis `sqrt(8.5^2 - 8^2) / 2 < 1.44` are separated by
        // the plane `y = 1.6`, but their supports along the line of their centers overlap. The
        // proposal leaves them undecided; Clarabel proves them disjoint.
        let parallel = focal(
            &[(&[1.0, 1.0, 0.0, 0.0], 8.5), (&[0.0, 0.0, 1.0, 1.0], 8.5)],
            &[
                [-4.0, 0.0, 0.0],
                [4.0, 0.0, 0.0],
                [2.0, 3.2, 0.0],
                [10.0, 3.2, 0.0],
            ],
        );
        assert_eq!(parallel.supporting_plane_separated_pair(0.0), None);
        let result = OverlapInput::solve_with_rescaling(
            &mut ThresholdSocpMemo::disabled(),
            "parallel",
            &parallel.surfaces(),
            0.0,
            |scale| Some(parallel.rescaled(scale)),
            |coordinates| parallel.center_is_interior(coordinates, 0.0),
        );
        assert!(matches!(result, Ok(None)), "{result:?}");
    }

    #[test]
    fn supporting_planes_need_two_single_energies_of_one_loop_momentum() {
        assert_eq!(
            spheroids([3.0, 3.5]).supporting_plane_separated_pair(1e3),
            Some([0, 1])
        );
        // Rows: `r`, the E-surfaces 1 and 2, then the cones at heads 3, 8, 12 and 17, whose
        // tails 7 and 16 hold masses. Columns: `r`, the energies 1 to 4, then `k` at 5 to 7.
        // Each change breaks one condition of the proposal, but not of the layout.
        let changes: [fn(&mut ThresholdSocp); 7] = [
            // An energy that occurs twice.
            |problem| problem.a[1][1] = 2.0,
            // A third energy.
            |problem| problem.a[1][3] = 1.0,
            // A spatial routing `-2k`.
            |problem| problem.a[4][5] = -2.0,
            // Spatial routings of mixed signs.
            |problem| problem.a[13][5] = -1.0,
            // A spatial routing that mixes components.
            |problem| problem.a[4][6] = 0.5,
            // A mass row that depends on `k`.
            |problem| problem.a[7][6] = 1.0,
            // `b_1 < sqrt(|d|^2 + 1/4)` leaves no region, but its quadric is not empty.
            |problem| problem.b[1] = 2.25,
        ];
        for change in changes {
            let mut problem = spheroids([3.0, 3.5]);
            change(&mut problem);
            assert!(problem.layout().is_some());
            assert_eq!(problem.supporting_plane_separated_pair(1e3), None);
        }
        // Two or five tail rows instead of a spatial vector and an optional mass.
        let conics = [&[-5.0, -1.5][..], &[-5.0, -1.5, 0.5, 1.0, 1.0][..]].map(|shift| {
            conic(
                &[(&[1.0, 1.0, 0.0, 0.0], 3.0), (&[0.0, 0.0, 1.0, 1.0], 3.5)],
                &[
                    (&[0.0, 0.0, 0.0, 0.5], &[1.0]),
                    (&[-2.0, -1.0, 0.0], &[1.0]),
                    (&[4.0, -1.0, 0.5, 1.0], &[-1.0]),
                    (shift, &[1.0]),
                ],
                1,
            )
        });
        // Single energies, an energy that occurs twice, three loop momenta, and nested
        // E-surfaces with a common center.
        let spheres = focal(
            &[(&[1.0, 0.0], 2.0), (&[0.0, 1.0], 2.0)],
            &[[0.0; 3], [5.0, 0.0, 0.0]],
        );
        let nested = focal(
            &[(&[1.0, 1.0], 4.0), (&[1.0, 1.0], 5.0)],
            &[[0.0; 3], [2.0, 0.0, 0.0]],
        );
        let [two, five] = conics;
        for problem in [two, five, spheres, off_axis(0.0), two_loops(0.0), nested] {
            let layout = problem.layout().unwrap();
            let unit = power_of_two_unit(&problem.b).unwrap();
            assert_eq!(problem.supporting_plane_ray(&layout, [0, 1], unit), None);
            assert_eq!(problem.supporting_plane_separated_pair(1e3), None);
        }
    }

    #[test]
    fn supporting_planes_reject_malformed_inputs() {
        let problem = ellipsoids(0.25);
        for e_cm in [f64::NAN, f64::INFINITY, -1.0] {
            assert_eq!(problem.supporting_plane_separated_pair(e_cm), None);
        }
        let layout = problem.layout().unwrap();
        for positions in [[0, 0], [0, 2], [usize::MAX, 1]] {
            assert_eq!(problem.supporting_plane_ray(&layout, positions, 4.0), None);
        }
        let changes: [fn(&mut ThresholdSocp); 4] = [
            |problem| problem.b[0] = 1.0,
            |problem| problem.b[4] = f64::NAN,
            |problem| problem.cones[0] = ZeroConeT(1),
            |problem| problem.b.iter_mut().for_each(|value| *value = 0.0),
        ];
        for change in changes {
            let mut malformed = ellipsoids(0.25);
            change(&mut malformed);
            assert_eq!(malformed.supporting_plane_separated_pair(1e3), None);
        }
    }

    #[test]
    fn failed_solves_of_overlapping_spheroids_keep_their_error_after_supporting_planes() {
        // Refusing every center emulates two failed solves. The supporting plane proposes a ray,
        // which the exact check rejects. Every proposed center is refused as well.
        let problem = spheroids([4.5, 5.0]);
        let layout = problem.layout().unwrap();
        let unit = power_of_two_unit(&problem.b).unwrap();
        assert!(
            problem
                .supporting_plane_ray(&layout, [0, 1], unit)
                .is_some()
        );
        let mut centers = Vec::new();
        let result = OverlapInput::solve_with_rescaling(
            &mut ThresholdSocpMemo::disabled(),
            "spheroids",
            &problem.surfaces(),
            1.0,
            |scale| Some(problem.rescaled(scale)),
            |coordinates| {
                centers.push(coordinates.to_vec());
                false
            },
        );
        // Two solver points, then four distinct foci for each iterate.
        assert_eq!(centers.len(), 2 + 2 * 4);
        assert!(
            centers[2..]
                .iter()
                .all(|center| problem.center_is_interior(center, 1.0))
        );
        let error = result.unwrap_err();
        let Some(SamplingEvaluationError::UncertifiedOverlap { detail }) =
            error.downcast_ref::<SamplingEvaluationError>()
        else {
            panic!("unexpected error {error}");
        };
        assert_eq!(detail.matches("; retry scale=2: ").count(), 1, "{detail}");
    }

    /// The E-surface pair of GL102 in `marked[0].thresholds[0]` of the UBELIX find-x record named
    /// in the fixture README, with the physical iterates `(x, z)` of its two solves. Both stop at
    /// `NumericalError` with diverging dual iterates, from which no prior check proves anything,
    /// so this used to end in `UncertifiedOverlap`. The regions are disjoint: the plane between
    /// their supports along the line of their centers leaves a gap of about 0.0373 GeV.
    #[test]
    fn recorded_gl102_pair_is_separated_by_a_supporting_plane_alone() {
        let [fixture, ..] = recorded_gl102();
        let recorded = ThresholdSocp::recorded(&fixture);
        let e_cm = fixture["e_cm"].as_f64().unwrap();
        let separated: [usize; 2] = Deserialize::deserialize(&fixture["separated"]).unwrap();
        let (mut scales, mut centers) = (Vec::new(), 0);
        let result = OverlapInput::solve_with_rescaling(
            &mut ThresholdSocpMemo::disabled(),
            "GL102",
            &recorded.surfaces(),
            e_cm,
            |scale| {
                scales.push(scale);
                Some(recorded.rescaled(scale))
            },
            |coordinates| {
                centers += 1;
                recorded.center_is_interior(coordinates, e_cm)
            },
        );
        assert!(matches!(result, Ok(None)), "{result:?}");
        // As recorded, both solves stop without a center before any separation is checked.
        assert_eq!(scales, [1.0, 2.0]);
        assert_eq!(centers, 2);

        let solves = fixture["rays"].as_array().unwrap();
        assert!(
            solves
                .iter()
                .all(|solve| solve["status"] == "NumericalError")
        );
        for (x, z) in recorded_iterates(&fixture) {
            assert!(!recorded.certifies_separation(&z, e_cm));
            assert!(
                recorded
                    .proposed_pair_separation(&x, &z)
                    .is_none_or(|ray| !recorded.certifies_separation(&ray, e_cm))
            );
            assert_eq!(recorded.separated_pair(&z, e_cm), None);
            assert_eq!(recorded.refined_separated_pair(&x, &z, e_cm), None);
        }
        assert_eq!(
            recorded.supporting_plane_separated_pair(e_cm),
            Some(separated)
        );
        // Its `bᵀz / weight ≈ -4.9e-5` lies within the strict interior tolerance from
        // `e_cm ≈ 2.7e10` on.
        assert_eq!(
            recorded.supporting_plane_separated_pair(1e10),
            Some(separated)
        );
        assert_eq!(recorded.supporting_plane_separated_pair(1e11), None);
        // The proposal does not depend on the units of energy.
        for scale in [2.0, 2f64.powi(-600), 2f64.powi(600)] {
            let rescaled = recorded.rescaled(scale);
            assert_eq!(
                rescaled.supporting_plane_separated_pair(e_cm / scale),
                Some(separated)
            );
        }
    }

    /// The second recording exchanges the narrow and broad regions and reverses
    /// the massless routing. The last one comes from an independent later window.
    #[test]
    fn supporting_planes_recover_the_other_recorded_gl102_routings() {
        let [_, reversed, later] = recorded_gl102();
        for fixture in [reversed, later] {
            let problem = ThresholdSocp::recorded(&fixture);
            let e_cm = fixture["e_cm"].as_f64().unwrap();
            let pair: [usize; 2] = Deserialize::deserialize(&fixture["separated"]).unwrap();
            let iterates = recorded_iterates(&fixture);
            assert_eq!(iterates.len(), 2);
            for (x, z) in iterates {
                assert!(!problem.certifies_separation(&z, e_cm));
                assert!(
                    problem
                        .proposed_pair_separation(&x, &z)
                        .is_none_or(|ray| !problem.certifies_separation(&ray, e_cm))
                );
            }
            assert_eq!(problem.supporting_plane_separated_pair(e_cm), Some(pair));
            let outcome = OverlapInput::solve_with_rescaling(
                &mut ThresholdSocpMemo::disabled(),
                "GL102",
                &problem.surfaces(),
                e_cm,
                |scale| Some(problem.rescaled(scale)),
                |coordinates| problem.center_is_interior(coordinates, e_cm),
            );
            assert!(matches!(outcome, Ok(None)), "{outcome:?}");
        }
    }

    fn recorded_gl103() -> Value {
        first_fixture(include_str!(
            "../../../../tests/resources/graphs/ir_safe_thresholds/GL103_socp_thin_overlap.json"
        ))
    }

    /// The physical primal coordinates of the recorded iterates, as proposal starts.
    fn starts(iterates: &[(Vec<f64>, Vec<f64>)]) -> impl Iterator<Item = &[f64]> {
        iterates.iter().map(|(x, _)| x.as_slice())
    }

    /// The six two-energy E-surfaces of one loop momentum of GL103 in the UBELIX angle-f-001
    /// record named in the fixture README, with the physical iterates `(x, z)` of its two solves.
    /// Both stop at `AlmostSolved` just outside the last two E-surfaces. Their common interior is
    /// about `4.9e-7` GeV deep, so no separation is proved, which used to end in
    /// `UncertifiedOverlap`. The deepest point towards the massless focus of the last two passes
    /// the strict physical-center test.
    #[test]
    fn recorded_gl103_thin_overlap_keeps_a_proposed_center() {
        assert_thin_overlap("GL103", &recorded_gl103());
    }

    /// A second independent failure has four surfaces and includes pairs of massive energies.
    /// The smallest margin of its recovered center is about 9.46e-8 GeV.
    #[test]
    fn recorded_gl102_thin_overlap_keeps_a_proposed_center() {
        let fixture = first_fixture(include_str!(
            "../../../../tests/resources/graphs/ir_safe_thresholds/GL102_socp_thin_overlap.json"
        ));
        assert_thin_overlap("GL102", &fixture);
    }

    fn assert_thin_overlap(graph: &str, fixture: &Value) {
        let recorded = ThresholdSocp::recorded(fixture);
        let e_cm = fixture["e_cm"].as_f64().unwrap();
        let iterates = recorded_iterates(fixture);
        assert_eq!(iterates.len(), 2);
        for (x, z) in &iterates {
            assert!(!recorded.center_is_interior(x, e_cm));
            assert!(!recorded.certifies_separation(z, e_cm));
            assert_eq!(recorded.separated_pair(z, e_cm), None);
            assert_eq!(recorded.refined_separated_pair(x, z, e_cm), None);
        }
        assert_eq!(recorded.supporting_plane_separated_pair(e_cm), None);

        let proposals = recorded.proposed_centers(starts(&iterates));
        let center = proposals
            .first()
            .expect("the thin overlap proposes a center");
        assert!(recorded.center_is_interior(center, e_cm));
        // It keeps a margin far above the strict interior tolerance.
        assert!(recorded.center_is_interior(center, 1e5 * e_cm));
        // Only the loop momentum of an iterate moves.
        let fixed = center.len() - 3;
        assert!(iterates.iter().any(|(x, _)| x[..fixed] == center[..fixed]));
        // The proposals do not depend on the units of energy.
        for scale in [2.0, 2f64.powi(-600), 2f64.powi(600)] {
            let rescale =
                |values: &[f64]| -> Vec<f64> { values.iter().map(|value| value / scale).collect() };
            let rescaled_iterates = iterates
                .iter()
                .map(|(x, z)| (rescale(x), z.clone()))
                .collect::<Vec<_>>();
            assert_eq!(
                recorded
                    .rescaled(scale)
                    .proposed_centers(starts(&rescaled_iterates)),
                proposals
                    .iter()
                    .map(|center| rescale(center))
                    .collect::<Vec<_>>()
            );
        }

        let (mut scales, mut centers) = (Vec::new(), 0);
        let result = OverlapInput::solve_with_rescaling(
            &mut ThresholdSocpMemo::disabled(),
            graph,
            &recorded.surfaces(),
            e_cm,
            |scale| {
                scales.push(scale);
                Some(recorded.rescaled(scale))
            },
            |coordinates| {
                centers += 1;
                recorded.center_is_interior(coordinates, e_cm)
            },
        );
        let center = result
            .unwrap()
            .expect("the thin overlap keeps a strictly interior center");
        assert!(recorded.center_is_interior(&center, e_cm));
        // As recorded, both solves stop without a center, and the deepest proposal passes.
        assert_eq!(scales, [1.0, 2.0]);
        assert_eq!(centers, 3);
    }

    /// Moved apart by lowering the first four constants by 1/64, the recorded GL103 E-surfaces
    /// leave the recorded iterates no point of positive depth on any segment, and no solve
    /// returns a center. Tangent regions never propose a center that passes the strict test.
    #[test]
    fn proposed_centers_never_pass_for_disjoint_or_tangent_regions() {
        let fixture = recorded_gl103();
        let e_cm = fixture["e_cm"].as_f64().unwrap();
        let iterates = recorded_iterates(&fixture);
        let mut disjoint = ThresholdSocp::recorded(&fixture);
        for constant in &mut disjoint.b[1..5] {
            *constant -= 1.0 / 64.0;
        }
        assert_eq!(
            disjoint.proposed_centers(starts(&iterates)),
            Vec::<Vec<f64>>::new()
        );
        let result = OverlapInput::solve_with_rescaling(
            &mut ThresholdSocpMemo::disabled(),
            "GL103",
            &disjoint.surfaces(),
            e_cm,
            |scale| Some(disjoint.rescaled(scale)),
            |coordinates| disjoint.center_is_interior(coordinates, e_cm),
        );
        assert!(matches!(result, Ok(None)), "{result:?}");

        // The `ellipsoids` touch at `x = 3` only.
        let tangent = ellipsoids(0.0);
        for momenta in [[3.0, 0.0, 0.0], [3.0, 0.5, 0.0], [2.0, 0.0, 0.0]] {
            let (x, _) = iterate(&tangent, &momenta, [0.5, 0.5]);
            assert!(tangent.proposed_centers([x.as_slice()]).is_empty());
        }
    }

    #[test]
    fn positive_proposed_depth_still_requires_the_physical_margin() {
        // At E_cm = 1024, 8 eps E_cm = 2^-39. The best depth of the two ellipsoids is the
        // negative of their gap. Both midpoint offsets from x = 3 are dyadic search steps.
        let e_cm = 1024.0;
        for (gap, accepted) in [(-2f64.powi(-40), false), (-2f64.powi(-37), true)] {
            let problem = ellipsoids(gap);
            let (x, _) = iterate(&problem, &[3.0, 0.0, 0.0], [0.5, 0.5]);
            assert!(!problem.center_is_interior(&x, e_cm));
            let proposals = problem.proposed_centers([x.as_slice()]);
            assert!(!proposals.is_empty());
            assert!(proposals.iter().all(|c| problem.center_is_interior(c, 0.0)));
            assert_eq!(
                proposals
                    .iter()
                    .any(|c| problem.center_is_interior(c, e_cm)),
                accepted
            );
        }
    }

    #[test]
    fn deepest_proposal_precedes_shallower_alternatives() {
        let problem = ellipsoids(-0.5);
        let layout = problem.layout().unwrap();
        let (x, _) = iterate(&problem, &[2.6, 0.25, 0.0], [0.5, 0.5]);
        let depths = problem
            .proposed_centers([x.as_slice()])
            .iter()
            .map(|c| {
                problem
                    .depth(&layout, &c[layout.loops.clone()], 1.0)
                    .unwrap()
            })
            .collect::<Vec<_>>();
        assert_eq!(depths.len(), 4);
        assert!(depths.windows(2).all(|pair| pair[0] >= pair[1]));
        assert!(depths[0] > depths[3]);
    }

    #[test]
    fn proposed_centers_need_finite_iterates_and_one_loop_momentum() {
        let fixture = recorded_gl103();
        let recorded = ThresholdSocp::recorded(&fixture);
        let iterates = recorded_iterates(&fixture);
        let x = &iterates[0].0;
        assert_eq!(recorded.proposed_centers([x.as_slice()]).len(), 1);
        let mut diverged = x.clone();
        *diverged.last_mut().unwrap() = f64::MAX;
        assert_eq!(
            recorded.proposed_centers([diverged.as_slice(), x.as_slice()]),
            recorded.proposed_centers([x.as_slice()])
        );
        // Iterates of the wrong length or with non-finite coordinates propose nothing.
        let mut extended = x.clone();
        extended.push(0.0);
        for malformed in [&x[1..], &extended[..]] {
            assert!(recorded.proposed_centers([malformed]).is_empty());
        }
        for (index, value) in [(0, f64::NAN), (x.len() - 1, f64::INFINITY)] {
            let mut broken = x.clone();
            broken[index] = value;
            assert!(recorded.proposed_centers([broken.as_slice()]).is_empty());
            // A malformed iterate leaves the others to propose.
            assert_eq!(
                recorded.proposed_centers([broken.as_slice(), x.as_slice()]),
                recorded.proposed_centers([x.as_slice()])
            );
        }
        // Non-finite or inconsistent data propose nothing.
        let mut broken = recorded.clone();
        broken.b[1] = f64::NAN;
        assert!(broken.proposed_centers([x.as_slice()]).is_empty());
        let mut broken = recorded.clone();
        broken.a[0].pop();
        assert!(broken.proposed_centers([x.as_slice()]).is_empty());
        // Two loop momenta have no single focus.
        let problem = two_loops(0.0);
        let x = vec![0.5; problem.q.len()];
        assert!(problem.proposed_centers([x.as_slice()]).is_empty());
    }
}
