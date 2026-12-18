use crate::cff::esurface::EsurfaceCollection;
use crate::cff::esurface::EsurfaceID;
use crate::cff::esurface::ExistingEsurfaceId;
use crate::cff::esurface::ExistingThresholds;
use crate::graph::FeynmanGraph;
use crate::graph::Graph;
use crate::graph::LmbIndex;
use crate::graph::LoopMomentumBasis;
use crate::integrands::process::sampling::maps::SamplingEvaluationError;
use crate::momentum::sample::ExternalFourMomenta;
use crate::momentum::sample::ExternalIndex;
use crate::momentum::sample::LoopIndex;
use crate::momentum::sample::LoopMomenta;
use crate::momentum::sample::SubspaceData;
use crate::momentum::signature::LoopExtSignature;
use crate::momentum::{Rotation, ThreeMomentum};
use crate::settings::RuntimeSettings;
use crate::utils::F;
use crate::utils::Length;
use crate::utils::compute_shift_part_subspace;
use crate::{GammaLoopContext, debug_tags};
use ahash::HashMap;
use ahash::HashSet;
use bincode_trait_derive::Decode;
use bincode_trait_derive::Encode;
use clarabel::INFINITY_DEFAULT;
use clarabel::algebra::CscMatrix;
use clarabel::solver::{
    DefaultSettingsBuilder, DefaultSolution, DefaultSolver, IPSolver, NonnegativeConeT,
    SecondOrderConeT, SolverStatus, SupportedConeT,
};
#[cfg(test)]
use clarabel::solver::{ExponentialConeT, ZeroConeT};
use eyre::{Result, eyre};
use itertools::Itertools;
use linnet::half_edge::involution::{EdgeIndex, EdgeVec};
use spenso::algebra::algebraic_traits::IsZero;
#[cfg(test)]
use std::collections::BTreeMap;
use std::collections::BTreeSet;
use std::fmt::Display;
use std::mem;
use typed_index_collections::TiVec;

#[path = "overlap_subspace_certificate.rs"]
mod certificate;
#[cfg(test)]
#[path = "overlap_subspace_tests.rs"]
mod regression_tests;

#[derive(Debug, Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct OverlapGroup {
    pub existing_esurfaces: Vec<ExistingEsurfaceId>,
    pub complement: Vec<ExistingEsurfaceId>,
    /// Centers use the preparation frame and cut-side LMB. Physical LU prepares
    /// once at canonical identity; consumption promotes the stored bits exactly
    /// before rotating active vectors in the native precision. Other direct
    /// solver callers retain their explicitly supplied preparation frame.
    pub center: LoopMomenta<F<f64>>,
}

#[derive(Debug, Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct OverlapStructure {
    pub overlap_groups: Vec<OverlapGroup>,
    pub existing_esurfaces: ExistingThresholds,
}

/// Kinematic data for one threshold instance. Different Cutkosky cuts may have different
/// solved `t*` values and external data even when they share a solve signature.
#[derive(Debug, Clone)]
pub(crate) struct OverlapKinematics {
    pub loop_moms: LoopMomenta<F<f64>>,
    pub external_momenta: ExternalFourMomenta<F<f64>>,
    /// Graph-group members can share routing while carrying different propagator masses.
    pub edge_masses: Option<EdgeVec<F<f64>>>,
}

impl Display for OverlapStructure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let existing_esurfaces: Vec<_> = self.existing_esurfaces.iter().map(|id| id.0).collect();
        writeln!(f, "existing esurfaces: {:?}", existing_esurfaces)?;

        for (i, group) in self.overlap_groups.iter().enumerate() {
            writeln!(f, "Group {}:", i)?;
            let existing_esurfaces_in_group: Vec<_> = group
                .existing_esurfaces
                .iter()
                .map(|id| self.existing_esurfaces[*id].0)
                .collect();

            writeln!(f, "center:\n{}", group.center)?;
            writeln!(
                f,
                "existing esurfaces in group: {:?}",
                existing_esurfaces_in_group
            )?;
        }

        Ok(())
    }
}

impl OverlapStructure {
    pub fn fill_in_complements(&mut self) {
        for group in self.overlap_groups.iter_mut() {
            group.complement = self
                .existing_esurfaces
                .iter_enumerated()
                .map(|(existing_esurface_id, _)| existing_esurface_id)
                .filter(|&existing_esurface_id| {
                    !group.existing_esurfaces.contains(&existing_esurface_id)
                })
                .collect();
        }
    }

    pub fn new_empty() -> Self {
        Self {
            overlap_groups: vec![],
            existing_esurfaces: ExistingThresholds::new(),
        }
    }
}
/// Helper struct to construct the socp problem
struct PropagatorConstraint<'a> {
    mass_pointer: Option<usize>, // pointer to value of unique mass
    mass: F<f64>,
    signature: &'a LoopExtSignature,
    subspace: &'a SubspaceData,
    loop_moms: LoopMomenta<F<f64>>,
    external_momenta: ExternalFourMomenta<F<f64>>,
}

impl PropagatorConstraint<'_> {
    fn get_dimension(&self) -> usize {
        let mass_value = if self.mass_pointer.is_some() { 1 } else { 0 };

        3 + mass_value + 1
    }
}

/// One threshold overlap SOCP in Clarabel's conic form: minimize `q·x` subject to `A x + s = b`
/// with `s` in the product cone of `cones`.
///
/// Variables are `[r, x_p..., k...]`. Row 0 imposes `r <= 0`. Each E-surface row imposes
/// `sum_p c_ip x_p - r <= b_i`, where `c_ip` is the coefficient of the auxiliary energy `x_p`.
/// Each propagator contributes a second-order cone `x_p >= |u_p(k)|`: its head row selects `x_p`
/// and its tail rows hold `u_p(k) = b_p - A_p k`, the spatial shift followed by the mass. The
/// problem is feasible exactly when the closed interiors of the E-surfaces intersect. The data is
/// retained after a failed solve so that an infeasibility certificate can be checked on it.
#[derive(Debug, Clone, PartialEq)]
struct ThresholdSocp {
    a: Vec<Vec<f64>>,
    b: Vec<f64>,
    q: Vec<f64>,
    cones: Vec<SupportedConeT<f64>>,
    verbose: bool,
}

impl ThresholdSocp {
    /// A fresh solver with Clarabel's default settings apart from `verbose`.
    /// [`ThresholdSocpMemo`] reuses answers keyed by this data alone, so any further setting
    /// must join its key.
    fn solver(&self) -> DefaultSolver {
        let variables = self.q.len();
        let settings = DefaultSettingsBuilder::default()
            .verbose(self.verbose)
            .build()
            .expect("default Clarabel settings are valid");
        // The objective has no quadratic part.
        DefaultSolver::new(
            &CscMatrix::spalloc((variables, variables), 0),
            &self.q,
            &self.constraint_matrix(),
            &self.b,
            &self.cones,
            settings,
        )
        .expect("threshold SOCP data has consistent dimensions")
    }

    /// `A` in compressed sparse column form, with the index and value arrays that
    /// `CscMatrix::from(&self.a)` builds: columns in order, rows ascending within each column,
    /// and every entry that compares unequal to zero, so signed zeros are dropped. Unlike that
    /// conversion, it reads the rows in place instead of copying them first.
    ///
    /// # Panics
    ///
    /// Panics if a row of `A` does not have one entry per variable.
    fn constraint_matrix(&self) -> CscMatrix<f64> {
        let (rows, columns) = (self.a.len(), self.q.len());
        assert!(
            self.a.iter().all(|row| row.len() == columns),
            "every threshold SOCP constraint row has one entry per variable"
        );
        let nonzeros = self
            .a
            .iter()
            .flatten()
            .filter(|value| **value != 0.0)
            .count();
        let mut column_starts = Vec::with_capacity(columns + 1);
        let mut row_indices = Vec::with_capacity(nonzeros);
        let mut values = Vec::with_capacity(nonzeros);
        column_starts.push(0);
        for column in 0..columns {
            for (row, entries) in self.a.iter().enumerate() {
                let value = entries[column];
                if value != 0.0 {
                    row_indices.push(row);
                    values.push(value);
                }
            }
            column_starts.push(values.len());
        }
        CscMatrix::new(rows, columns, column_starts, row_indices, values)
    }

    /// Whether Clarabel receives literally the same data: the same `verbose` flag, shapes, row
    /// order, cone kinds and dimensions, and the bits of every binary64 entry, so signed zeros
    /// differ. The derived `PartialEq` equates signed zeros and never matches NaN, so it cannot
    /// identify a problem.
    fn has_identical_data(&self, other: &Self) -> bool {
        let same_bits = |left: &[f64], right: &[f64]| {
            left.len() == right.len()
                && left
                    .iter()
                    .zip(right)
                    .all(|(left, right)| left.to_bits() == right.to_bits())
        };
        self.verbose == other.verbose
            && same_bits(&self.b, &other.b)
            && same_bits(&self.q, &other.q)
            && self.cones.len() == other.cones.len()
            && self
                .cones
                .iter()
                .zip(&other.cones)
                .all(|cones| match cones {
                    (NonnegativeConeT(left), NonnegativeConeT(right))
                    | (SecondOrderConeT(left), SecondOrderConeT(right)) => left == right,
                    _ => false,
                })
            && self.a.len() == other.a.len()
            && self
                .a
                .iter()
                .zip(&other.a)
                .all(|(left, right)| same_bits(left, right))
    }
}

/// Clarabel's raw answers to the threshold SOCPs of one overlap search, keyed by their exact data.
///
/// One search can pose literally the same problem several times: distinct threshold instances
/// can have bitwise identical constraint blocks. Clarabel is deterministic on this data.
/// [`ThresholdSocp::solver`] builds a fresh solver with the default settings apart from
/// `verbose`: no warm start, no callback, an infinite time limit, and the `auto` linear solver,
/// which is single-threaded QDLDL because the optional `faer-sparse` backend is not built.
/// Clarabel uses its process-wide infinity bound in presolve and to cap `b`. It must stay at the
/// default throughout the search.
///
/// Only the raw [`DefaultSolution`] is reused, never a decision. Every logical solve still
/// constructs its problem and runs its own rescaling, center test, certificates, refinement,
/// diagnostics and errors on an independent copy. A reused copy reports `solve_time = 0.0`, as no
/// solver time was spent on it; fresh solves report Clarabel's measured time.
///
/// The memo retains the first [`Self::CAPACITY`] distinct problems and never evicts; later
/// problems are still looked up, and solved afresh when absent. Verbose solves, nonfinite data,
/// cones or layouts outside the [`construct_problem`] form, and problems beyond the size bounds are
/// always solved afresh and never retained. A memo serves one search: independent searches,
/// partitions, samples and threads never share one.
struct ThresholdSocpMemo {
    /// Retained answers, in solve order.
    entries: Vec<ThresholdSocpAnswer>,
    /// Zero disables lookup and retention.
    capacity: usize,
    /// Clarabel solves actually run.
    fresh_solves: usize,
    /// Answers reused instead of a solve.
    hits: usize,
}

/// A retained raw answer with the exact problem and change of energy units it answers.
struct ThresholdSocpAnswer {
    problem: ThresholdSocp,
    variable_scale: f64,
    /// Clarabel's solution before the caller restores physical units, with `solve_time = 0.0`.
    solution: DefaultSolution<f64>,
}

impl ThresholdSocpMemo {
    /// Distinct problems retained per search. GL151 searches posed at most 7 distinct problems at
    /// selected boundary points, and at most 5 on ordinary draws.
    const CAPACITY: usize = 8;
    /// Binary64 entries of `a`, `b` and `q` that a retained problem may hold (64 KiB).
    /// The largest GL151 problem in the repeat census had 1053 entries including its vectors.
    const MAX_ENTRIES: usize = 8192;
    /// Rows of a retained problem, which bounds the separate row allocations of its dense matrix.
    const MAX_ROWS: usize = 512;

    /// An empty memo; it allocates on its first retained answer.
    fn new() -> Self {
        Self {
            entries: Vec::new(),
            capacity: Self::CAPACITY,
            fresh_solves: 0,
            hits: 0,
        }
    }

    /// A memo that never reuses or retains an answer, for a standalone center search.
    fn disabled() -> Self {
        Self {
            capacity: 0,
            ..Self::new()
        }
    }

    /// Whether Clarabel uses its default process-wide infinity bound.
    fn infinity_is_default() -> bool {
        clarabel::get_infinity().to_bits() == INFINITY_DEFAULT.to_bits()
    }

    /// Whether answers to `problem` posed at `variable_scale` may be reused and retained: the
    /// memo is enabled, the solve is silent, the infinity bound has its default, every row lies in
    /// one nonnegative or second-order cone of positive dimension, the shapes are consistent and
    /// within the size bounds, and all data is finite.
    fn admits(&self, problem: &ThresholdSocp, variable_scale: f64) -> bool {
        let (rows, columns) = (problem.a.len(), problem.q.len());
        let cone_rows = || {
            problem
                .cones
                .iter()
                .try_fold(0_usize, |sum, cone| match cone {
                    NonnegativeConeT(dimension) | SecondOrderConeT(dimension) if *dimension > 0 => {
                        sum.checked_add(*dimension)
                    }
                    _ => None,
                })
        };
        self.capacity > 0
            && !problem.verbose
            && variable_scale.is_finite()
            && Self::infinity_is_default()
            && (1..=Self::MAX_ROWS).contains(&rows)
            && columns > 0
            && rows.saturating_mul(columns).saturating_add(rows + columns) <= Self::MAX_ENTRIES
            && problem.b.len() == rows
            && problem.a.iter().all(|row| row.len() == columns)
            && cone_rows() == Some(rows)
            && problem
                .a
                .iter()
                .flatten()
                .chain(&problem.b)
                .chain(&problem.q)
                .all(|value| value.is_finite())
    }

    /// Clarabel's raw answer to `problem`, posed in energy units divided by `variable_scale`.
    fn solve(&mut self, problem: &ThresholdSocp, variable_scale: f64) -> DefaultSolution<f64> {
        let admitted = self.admits(problem, variable_scale);
        if admitted
            && let Some(answer) = self.entries.iter().find(|answer| {
                answer.variable_scale.to_bits() == variable_scale.to_bits()
                    && answer.problem.has_identical_data(problem)
            })
        {
            self.hits += 1;
            return Self::raw_copy(&answer.solution);
        }
        let mut solver = problem.solver();
        solver.solve();
        self.fresh_solves += 1;
        // Skip retention if the bound is no longer the default when the solver returns.
        if admitted && self.entries.len() < self.capacity && Self::infinity_is_default() {
            self.entries.push(ThresholdSocpAnswer {
                problem: problem.clone(),
                variable_scale,
                solution: Self::raw_copy(&solver.solution),
            });
        }
        solver.solution
    }

    /// Every field of Clarabel's `solution` except the elapsed `solve_time`, which a reused answer
    /// does not spend.
    fn raw_copy(solution: &DefaultSolution<f64>) -> DefaultSolution<f64> {
        DefaultSolution {
            x: solution.x.clone(),
            z: solution.z.clone(),
            s: solution.s.clone(),
            status: solution.status,
            obj_val: solution.obj_val,
            obj_val_dual: solution.obj_val_dual,
            solve_time: 0.0,
            iterations: solution.iterations,
            r_prim: solution.r_prim,
            r_dual: solution.r_dual,
        }
    }

    /// A strictly interior center of `members` by [`OverlapInput::solve_with_rescaling`], which
    /// reuses and retains this memo's raw answers. `physical_problem`, if given, must be the
    /// problem that [`ThresholdData::problem`] builds for `members` in physical units; it then
    /// replaces that construction.
    fn find_center(
        &mut self,
        data: &ThresholdData,
        members: &[ExistingEsurfaceId],
        verbose: bool,
        mut physical_problem: Option<ThresholdSocp>,
    ) -> Result<Option<LoopMomenta<F<f64>>>> {
        let overlap_input = data.overlap_input;
        let global_loop_number = overlap_input.graph.get_loop_number();
        let surfaces = data.surfaces(members);
        OverlapInput::solve_with_rescaling(
            self,
            &overlap_input.graph.name,
            &surfaces,
            overlap_input.settings.kinematics.e_cm,
            |variable_scale| match physical_problem.take() {
                Some(problem) if variable_scale == 1.0 => Some(problem),
                _ => data.problem(members, verbose, variable_scale),
            },
            |coordinates| {
                let center =
                    extract_center(global_loop_number, overlap_input.subspace, coordinates);
                check_global_center(
                    overlap_input,
                    &surfaces,
                    &center,
                    data.loop_moms,
                    data.external_momenta,
                )
            },
        )
        .map(|coordinates| {
            coordinates.map(|coordinates| {
                let center =
                    extract_center(global_loop_number, overlap_input.subspace, &coordinates);
                // The deepest point of a surface can be a massless focus, as for `2|k| < E`.
                if !center_is_on_massless_focus(
                    overlap_input,
                    &surfaces,
                    &center,
                    data.loop_moms,
                    data.external_momenta,
                ) {
                    return center;
                }
                center_off_massless_focus(
                    overlap_input,
                    &surfaces,
                    &center,
                    data.loop_moms,
                    data.external_momenta,
                )
                .unwrap_or_else(|| {
                    tracing::warn!(
                        graph = %overlap_input.graph.name,
                        surfaces = ?surfaces,
                        center = %center,
                        "threshold overlap center stays on a massless focus"
                    );
                    center
                })
            })
        })
    }
}

/// The fixed inputs of the threshold SOCPs of one overlap search: the thresholds and their
/// kinematics, and the numbering of the existing surfaces that members refer to.
#[derive(Clone, Copy)]
struct ThresholdData<'a> {
    overlap_input: &'a OverlapInput<'a>,
    existing_esurfaces: &'a ExistingThresholds,
    loop_moms: &'a LoopMomenta<F<f64>>,
    external_momenta: &'a ExternalFourMomenta<F<f64>>,
}

impl ThresholdData<'_> {
    /// The threshold surfaces of `members`, in their order.
    fn surfaces(&self, members: &[ExistingEsurfaceId]) -> ExistingThresholds {
        members
            .iter()
            .map(|member| self.existing_esurfaces[*member])
            .collect()
    }

    /// The SOCP of `members` in energy units divided by `variable_scale`; see
    /// [`construct_problem`].
    fn problem(
        &self,
        members: &[ExistingEsurfaceId],
        verbose: bool,
        variable_scale: f64,
    ) -> Option<ThresholdSocp> {
        construct_problem(
            self.overlap_input,
            members,
            self.existing_esurfaces,
            self.loop_moms,
            self.external_momenta,
            verbose,
            variable_scale,
        )
    }
}

/// Returns whether `value` is zero or has magnitude safely inside the range where binary64
/// squares neither underflow into subnormals/zero nor overflow.
fn in_normal_square_range(value: f64) -> bool {
    const MIN_NORMAL_SQUARE_INPUT: f64 = 1.0e-100;
    const MAX_NORMAL_SQUARE_INPUT: f64 = 1.0e100;
    value == 0.0
        || (value.is_finite()
            && value.abs() >= MIN_NORMAL_SQUARE_INPUT
            && value.abs() <= MAX_NORMAL_SQUARE_INPUT)
}

/// The decided centers of one overlap search over fixed [`ThresholdData`].
///
/// A search asks for the center of the same ordered members more than once: a failed
/// all-member search of two surfaces is the pair search of the pair table, and the size-two
/// round asks again for every pair it keeps. The same ordered members pose the same problem, so
/// the first decision, including the absence of a center, answers every later request. Errors are
/// not retained; they end the search. Requests for different orders of the same members are
/// separate problems.
struct OverlapSearch<'a> {
    data: ThresholdData<'a>,
    memo: ThresholdSocpMemo,
    centers: HashMap<Vec<ExistingEsurfaceId>, Option<LoopMomenta<F<f64>>>>,
    /// Center requests answered by an earlier decision.
    reused_centers: usize,
    /// Pairs decided by their supporting-plane certificate without a solve.
    certified_pairs: usize,
}

impl<'a> OverlapSearch<'a> {
    fn new(data: ThresholdData<'a>) -> Self {
        Self {
            data,
            memo: ThresholdSocpMemo::new(),
            centers: HashMap::default(),
            reused_centers: 0,
            certified_pairs: 0,
        }
    }

    /// The strictly interior center of `members`, decided at most once per search.
    fn center(&mut self, members: &[ExistingEsurfaceId]) -> Result<Option<LoopMomenta<F<f64>>>> {
        if let Some(center) = self.centers.get(members) {
            self.reused_centers += 1;
            return Ok(center.clone());
        }
        let center = self.memo.find_center(&self.data, members, false, None)?;
        self.centers.insert(members.to_vec(), center.clone());
        Ok(center)
    }

    /// The strictly interior center of an ordered pair, asking
    /// [`ThresholdSocp::supporting_plane_separated_pair`] before invoking Clarabel when the
    /// physical problem lies safely inside the binary64 normal-square domain (where the physical
    /// norm check cannot underflow or overflow). The prepared problem is consumed immediately and
    /// never retained across pairs.
    fn pair_center(
        &mut self,
        first: ExistingEsurfaceId,
        second: ExistingEsurfaceId,
    ) -> Result<Option<LoopMomenta<F<f64>>>> {
        let pair = [first, second];
        if let Some(center) = self.centers.get(pair.as_slice()) {
            self.reused_centers += 1;
            return Ok(center.clone());
        }
        let e_cm = self.data.overlap_input.settings.kinematics.e_cm;
        let prepared = self.data.problem(&pair, false, 1.0);
        if let Some(problem) = prepared.as_ref()
            && problem.in_normal_square_domain(e_cm)
            && problem.supporting_plane_separated_pair(e_cm).is_some()
        {
            self.certified_pairs += 1;
            self.centers.insert(pair.to_vec(), None);
            return Ok(None);
        }
        let center = self.memo.find_center(&self.data, &pair, false, prepared)?;
        self.centers.insert(pair.to_vec(), center.clone());
        Ok(center)
    }
}

impl ThresholdSocp {
    /// Whether `e_cm` and all entries of the literal conic problem lie in a range where squaring
    /// shifts and masses in the binary64 physical center check cannot underflow or overflow.
    fn in_normal_square_domain(&self, e_cm: f64) -> bool {
        e_cm > 0.0
            && in_normal_square_range(e_cm)
            && self.b.iter().copied().all(in_normal_square_range)
            && self
                .a
                .iter()
                .flat_map(|row| row.iter().copied())
                .all(in_normal_square_range)
    }
}

fn extract_center(
    global_loop_num: usize,
    subspace: &SubspaceData,
    solution: &[f64],
) -> LoopMomenta<F<f64>> {
    let len = solution.len();
    let num_loop_vars = 3 * subspace.loopcount();

    let mut loop_chunks = solution[len - num_loop_vars..].chunks(3);

    (0..global_loop_num)
        .map(LoopIndex::from)
        .map(|loop_index| {
            if subspace.contains_loop_index(loop_index) {
                let window = loop_chunks.next().expect("not enough loop momenta");
                ThreeMomentum::new(
                    F::from_f64(window[0]),
                    F::from_f64(window[1]),
                    F::from_f64(window[2]),
                )
            } else {
                ThreeMomentum::new(F(0.0), F(0.0), F(0.0))
            }
        })
        .collect()
}

/// The threshold SOCP of `esurfaces_to_consider` in energy units divided by `variable_scale`, in
/// the layout of [`ThresholdSocp`]. `None` refuses a change of units that would round the data.
fn construct_problem(
    overlap_input: &OverlapInput,
    esurfaces_to_consider: &[ExistingEsurfaceId],
    existing_esurfaces: &ExistingThresholds,
    loop_moms: &LoopMomenta<F<f64>>,
    external_momenta: &ExternalFourMomenta<F<f64>>,
    verbose: bool,
    variable_scale: f64,
) -> Option<ThresholdSocp> {
    let num_loops = overlap_input.subspace.loopcount();

    let num_loop_vars = 3 * num_loops;

    // first we study the structure of the problem
    let mut propagator_constraints: Vec<PropagatorConstraint> = Vec::with_capacity(20);

    let mut inequivalent_masses: Vec<F<f64>> = vec![];

    let mut esurface_constraints: Vec<Vec<usize>> = Vec::with_capacity(esurfaces_to_consider.len());

    for existing_esurface_id in esurfaces_to_consider.iter() {
        let surface_id = existing_esurfaces[*existing_esurface_id];

        let esurface = &overlap_input.thresholds[surface_id];
        let threshold_subspace = overlap_input.threshold_subspace(surface_id);
        let (surface_loop_moms, surface_external_momenta, edge_masses) = overlap_input
            .surface_kinematics
            .and_then(|kinematics| kinematics.get(surface_id.0))
            .map(|kinematics| {
                (
                    &kinematics.loop_moms,
                    &kinematics.external_momenta,
                    kinematics
                        .edge_masses
                        .as_ref()
                        .unwrap_or(&overlap_input.edge_masses),
                )
            })
            .unwrap_or((loop_moms, external_momenta, &overlap_input.edge_masses));
        let lmb = threshold_subspace.get_lmb(overlap_input.lmbs);

        let mut esurface_constraint_indices: Vec<usize> = Vec::with_capacity(6);

        // A repeated energy contributes one coefficient per occurrence to the esurface row.
        for edge_id in
            threshold_subspace.contains_with_multiplicity(&esurface.energies, overlap_input.graph)
        {
            if let Some(edge_position) = propagator_constraints.iter().position(|constraint| {
                overlap_input.surface_kinematics.is_none()
                    && constraint.mass == edge_masses[edge_id]
                    && *constraint.signature == lmb.edge_signatures[edge_id]
                    && constraint.subspace.solve_signature(overlap_input.lmbs)
                        == threshold_subspace.solve_signature(overlap_input.lmbs)
            }) {
                esurface_constraint_indices.push(edge_position);
            } else {
                let mass_pointer = if edge_masses[edge_id].is_zero() {
                    None
                } else {
                    Some(
                        if let Some(mass_position) = inequivalent_masses
                            .iter()
                            .position(|&x| x == edge_masses[edge_id])
                        {
                            mass_position
                        } else {
                            inequivalent_masses.push(edge_masses[edge_id]);
                            inequivalent_masses.len() - 1
                        },
                    )
                };

                let signature = &lmb.edge_signatures[edge_id];

                let propagator_constraint = PropagatorConstraint {
                    mass_pointer,
                    mass: edge_masses[edge_id],
                    signature,
                    subspace: threshold_subspace,
                    loop_moms: surface_loop_moms.clone(),
                    external_momenta: surface_external_momenta.clone(),
                };

                propagator_constraints.push(propagator_constraint);
                esurface_constraint_indices.push(propagator_constraints.len() - 1);
            };
        }

        esurface_constraints.push(esurface_constraint_indices);
    }

    // now we know the structure, so we can put it in matrix form.
    // variables are stored as [r , x_p_0, ... x_p_m, k1_x, k1_y, ... k_n_x, k_n_y, k_n_z]
    let propagator_index_offset = 1;
    let loop_momentum_offset = propagator_index_offset + propagator_constraints.len();

    let num_primal_variables = loop_momentum_offset + num_loop_vars;

    let cone_dimension_sum = propagator_constraints
        .iter()
        .map(|constraint| constraint.get_dimension())
        .sum::<usize>();

    let num_constaints = 1 + esurface_constraints.len() + cone_dimension_sum;

    // objective function
    let mut q_vector = vec![0.0; num_primal_variables];
    q_vector[0] = 1.0;

    // construct the cones
    let mut cones: Vec<SupportedConeT<f64>> = Vec::with_capacity(1 + propagator_constraints.len());
    cones.push(NonnegativeConeT(1));
    cones.push(NonnegativeConeT(esurface_constraints.len()));

    for prop_constraint in &propagator_constraints {
        cones.push(SecondOrderConeT(prop_constraint.get_dimension()));
    }

    // write the constaint equations

    // perhaps it is faster to build the sparse matrix directly, but it is also extremely unreadable
    let mut a_matrix = vec![vec![0.0; num_primal_variables]; num_constaints];
    let mut b_vector = vec![0.0; num_constaints];

    a_matrix[0][0] = 1.0;
    // esurface constraints
    for (constraint_index, (existing_esurface_id, esurface_constraint)) in esurfaces_to_consider
        .iter()
        .zip(esurface_constraints.iter())
        .enumerate()
    {
        for prop_index in esurface_constraint {
            a_matrix[constraint_index + 1][*prop_index + propagator_index_offset] += 1.0;
        }

        let esurface_id = existing_esurfaces[*existing_esurface_id];
        let esurface = &overlap_input.thresholds[esurface_id];
        let threshold_subspace = overlap_input.threshold_subspace(esurface_id);
        let (surface_loop_moms, surface_external_momenta, edge_masses) = overlap_input
            .surface_kinematics
            .and_then(|kinematics| kinematics.get(esurface_id.0))
            .map(|kinematics| {
                (
                    &kinematics.loop_moms,
                    &kinematics.external_momenta,
                    kinematics
                        .edge_masses
                        .as_ref()
                        .unwrap_or(&overlap_input.edge_masses),
                )
            })
            .unwrap_or((loop_moms, external_momenta, &overlap_input.edge_masses));

        let shift_part = esurface.compute_shift_part_from_momenta_in_subspace(
            surface_loop_moms,
            surface_external_momenta,
            threshold_subspace,
            overlap_input.lmbs,
            overlap_input.graph,
            edge_masses,
        );
        b_vector[constraint_index + 1] = -shift_part.0;
        a_matrix[constraint_index + 1][0] = -1.0;
    }

    // propagator constraints
    let mut vertical_offset = esurface_constraints.len() + 1;
    for (cone_index, propagator_constraint) in propagator_constraints.iter().enumerate() {
        a_matrix[vertical_offset][propagator_index_offset + cone_index] = -1.0;
        vertical_offset += 1;

        let spatial_shift = compute_shift_part_subspace(
            &propagator_constraint.signature.internal,
            &propagator_constraint.signature.external,
            &propagator_constraint.loop_moms,
            &propagator_constraint
                .external_momenta
                .iter()
                .map(|p| p.spatial)
                .collect(),
            propagator_constraint.subspace,
        );

        b_vector[vertical_offset] = spatial_shift.px.0;
        b_vector[vertical_offset + 1] = spatial_shift.py.0;
        b_vector[vertical_offset + 2] = spatial_shift.pz.0;

        for (subspace_loop_index, loop_index) in
            overlap_input.subspace.iter_lmb_indices().enumerate()
        {
            if !propagator_constraint
                .subspace
                .contains_loop_index(loop_index)
            {
                continue;
            }
            let individual_loop_signature = propagator_constraint.signature.internal[loop_index];
            if individual_loop_signature.is_sign() {
                a_matrix[vertical_offset][loop_momentum_offset + 3 * subspace_loop_index] =
                    -(individual_loop_signature as i8) as f64;
                a_matrix[vertical_offset + 1][loop_momentum_offset + 3 * subspace_loop_index + 1] =
                    -(individual_loop_signature as i8) as f64;
                a_matrix[vertical_offset + 2][loop_momentum_offset + 3 * subspace_loop_index + 2] =
                    -(individual_loop_signature as i8) as f64;
            }
        }

        vertical_offset += 3;

        if let Some(mass_index) = propagator_constraint.mass_pointer {
            b_vector[vertical_offset] = inequivalent_masses[mass_index].0;
            vertical_offset += 1;
        }
    }

    // Refuse a retry whose change of units rounds subnormal input data.
    if variable_scale != 1.0
        && b_vector
            .iter()
            .any(|value| (value / variable_scale) * variable_scale != *value)
    {
        return None;
    }
    // All primal variables and cone slacks have energy units. With P=0,
    // b -> b/scale and x -> x/scale preserve this homogeneous cone problem.
    // Restore the physical coordinates before checking any candidate center.
    for value in &mut b_vector {
        *value /= variable_scale;
    }

    debug_tags!(#subtraction, #threshold, #overlap, #socp;
        stage = "threshold_socp_input",
        variable_scale,
        graph = %overlap_input.graph.name,
        surfaces = ?esurfaces_to_consider,
        file.a = ?a_matrix,
        file.b = ?b_vector,
        file.q = ?q_vector,
        file.cones = ?cones,
        "constructed threshold overlap problem"
    );

    Some(ThresholdSocp {
        a: a_matrix,
        b: b_vector,
        q: q_vector,
        cones,
        verbose,
    })
}

/// A strictly interior center of `esurfaces_to_consider`, solving every threshold SOCP afresh.
pub(crate) fn find_center(
    overlap_input: &OverlapInput,
    esurfaces_to_consider: &[ExistingEsurfaceId],
    existing_esurfaces: &ExistingThresholds,
    loop_moms: &LoopMomenta<F<f64>>,
    external_momenta: &ExternalFourMomenta<F<f64>>,
    verbose: bool,
) -> Result<Option<LoopMomenta<F<f64>>>> {
    let data = ThresholdData {
        overlap_input,
        existing_esurfaces,
        loop_moms,
        external_momenta,
    };
    ThresholdSocpMemo::disabled().find_center(&data, esurfaces_to_consider, verbose, None)
}

pub(crate) struct OverlapInput<'a> {
    pub graph: &'a Graph,
    pub settings: &'a RuntimeSettings,
    /// Union of the active coordinates used to represent a common center.
    pub subspace: &'a SubspaceData,
    /// Optional per-threshold active coordinates. `None` retains the homogeneous legacy path.
    pub threshold_subspaces: Option<&'a [SubspaceData]>,
    pub lmbs: &'a TiVec<LmbIndex, LoopMomentumBasis>,
    pub thresholds: &'a EsurfaceCollection,
    pub edge_masses: EdgeVec<F<f64>>,
    /// Optional per-threshold kinematics for a multi-cut solve. If absent, the single sample
    /// passed to the overlap routine is used for every threshold.
    pub surface_kinematics: Option<&'a [OverlapKinematics]>,
}

/// The fixed loop momenta, external momenta and edge masses of one E-surface solve.
type SurfaceKinematics<'k> = (
    &'k LoopMomenta<F<f64>>,
    &'k ExternalFourMomenta<F<f64>>,
    &'k EdgeVec<F<f64>>,
);

impl OverlapInput<'_> {
    fn solve_with_rescaling(
        memo: &mut ThresholdSocpMemo,
        graph_name: &str,
        esurfaces: &ExistingThresholds,
        e_cm: f64,
        mut construct: impl FnMut(f64) -> Option<ThresholdSocp>,
        mut center_is_interior: impl FnMut(&[f64]) -> bool,
    ) -> Result<Option<Vec<f64>>> {
        let mut attempts = Vec::with_capacity(2);
        // The problem in physical energy units, and the physical coordinates and dual rays of the
        // failed solves.
        let mut physical_problem = None;
        let mut iterates = Vec::new();
        // Retry only uncertified solves. An exact power-of-two change of energy
        // units can recover a full infeasibility certificate from Clarabel without
        // changing the surfaces, their grouping, or the strict physical-center test.
        for variable_scale in [1.0, 2.0] {
            let Some(problem) = construct(variable_scale) else {
                attempts.push(format!(
                    "scale={variable_scale}: change of energy units is not exactly representable"
                ));
                continue;
            };
            // The raw answer, possibly reused, is this call's own copy.
            let mut solution = memo.solve(&problem, variable_scale);
            debug_tags!(#subtraction, #threshold, #overlap, #socp;
                stage = "threshold_socp_result",
                graph = graph_name,
                surfaces = ?esurfaces,
                variable_scale,
                status = ?solution.status,
                iterations = solution.iterations,
                primal_objective = solution.obj_val,
                dual_objective = solution.obj_val_dual,
                primal_residual = solution.r_prim,
                dual_residual = solution.r_dual,
                file.solution = ?solution,
                "finished threshold overlap solve"
            );

            // Even if optimization did not converge, a physically valid center certifies overlap.
            // Conversely, a failed solve must not silently remove an overlap from the catalogue.
            for coordinate in &mut solution.x {
                *coordinate *= variable_scale;
            }
            if center_is_interior(&solution.x) {
                return Ok(Some(solution.x));
            }
            if solution.status == SolverStatus::PrimalInfeasible {
                return Ok(None);
            }
            attempts.push(format!(
                "scale={variable_scale}: {:?} without a strictly interior center: primal objective={}, dual objective={}, primal residual={}, dual residual={}, iterations={}",
                solution.status,
                solution.obj_val,
                solution.obj_val_dual,
                solution.r_prim,
                solution.r_dual,
                solution.iterations,
            ));
            iterates.push((mem::take(&mut solution.x), mem::take(&mut solution.z)));
            if variable_scale == 1.0 {
                physical_problem = Some(problem);
            }
        }
        // Clarabel can stop short of its infeasibility tolerances with a dual ray that already
        // proves the E-surfaces disjoint. Accept it only as an exact certificate on the physical
        // problem whose margin exceeds the strict interior tolerance.
        if physical_problem.as_ref().is_some_and(|problem| {
            iterates
                .iter()
                .any(|(_, ray)| problem.certifies_separation(ray, e_cm))
        }) {
            return Ok(None);
        }
        // Near their separation, a pair of E-surfaces can leave approximate optima instead. Each
        // failed iterate in turn may propose a refined ray, subject to the same check.
        let certified = physical_problem.as_ref().and_then(|problem| {
            iterates
                .iter()
                .filter_map(|(coordinates, ray)| problem.proposed_pair_separation(coordinates, ray))
                .find(|ray| problem.certifies_separation(ray, e_cm))
        });
        debug_tags!(#subtraction, #threshold, #overlap, #socp;
            stage = "threshold_socp_proposal",
            graph = graph_name,
            surfaces = ?esurfaces,
            certified = certified.is_some(),
            file.ray = ?certified.as_deref().unwrap_or_default(),
            "checked proposed separations of an unresolved threshold overlap"
        );
        if certified.is_some() {
            return Ok(None);
        }
        // Three or more E-surfaces can leave rays that mix a disjoint pair with E-surfaces that
        // overlap both. Restricted to that pair, a ray may still prove the separation, and with it
        // that the whole group has no common interior, subject to the same check.
        let separated_pair = physical_problem.as_ref().and_then(|problem| {
            iterates
                .iter()
                .find_map(|(_, ray)| problem.separated_pair(ray, e_cm))
        });
        debug_tags!(#subtraction, #threshold, #overlap, #socp;
            stage = "threshold_socp_pair_separation",
            graph = graph_name,
            surfaces = ?esurfaces,
            separated_pair = ?separated_pair,
            "checked E-surface pairs of an unresolved threshold overlap"
        );
        if separated_pair.is_some() {
            return Ok(None);
        }
        // Each failed iterate in turn may also propose a refined ray for each pair, as for a pair
        // problem, subject to the same check on the whole problem.
        let refined_pair = physical_problem.as_ref().and_then(|problem| {
            iterates.iter().find_map(|(coordinates, ray)| {
                problem.refined_separated_pair(coordinates, ray, e_cm)
            })
        });
        debug_tags!(#subtraction, #threshold, #overlap, #socp;
            stage = "threshold_socp_pair_proposal",
            graph = graph_name,
            surfaces = ?esurfaces,
            separated_pair = ?refined_pair,
            "checked proposed separations of E-surface pairs of an unresolved threshold overlap"
        );
        if refined_pair.is_some() {
            return Ok(None);
        }
        // Numerical errors on every scale can leave iterates too wrong to refine. As a last
        // resort, the plane between the regions of a pair of two-energy E-surfaces of one loop
        // momentum may prove them disjoint without any iterate, subject to the same check on the
        // whole problem.
        let supporting_plane_pair = physical_problem
            .as_ref()
            .and_then(|problem| problem.supporting_plane_separated_pair(e_cm));
        debug_tags!(#subtraction, #threshold, #overlap, #socp;
            stage = "threshold_socp_supporting_plane",
            graph = graph_name,
            surfaces = ?esurfaces,
            separated_pair = ?supporting_plane_pair,
            "checked supporting planes of E-surface pairs of an unresolved threshold overlap"
        );
        if supporting_plane_pair.is_some() {
            return Ok(None);
        }
        // A thin common interior can leave every iterate just outside it. Try the deepest
        // candidates first. Only the original strict physical test can accept a center.
        let mut checked = 0;
        let proposed_center = physical_problem.as_ref().and_then(|problem| {
            problem
                .proposed_centers(
                    iterates
                        .iter()
                        .map(|(coordinates, _)| coordinates.as_slice()),
                )
                .into_iter()
                .find(|coordinates| {
                    checked += 1;
                    center_is_interior(coordinates)
                })
        });
        debug_tags!(#subtraction, #threshold, #overlap, #socp;
            stage = "threshold_socp_proposed_center",
            graph = graph_name,
            surfaces = ?esurfaces,
            checked = checked,
            accepted = proposed_center.is_some(),
            file.loop_momentum = ?proposed_center.as_ref().and_then(|c| c.last_chunk::<3>()),
            "checked proposed centers of an unresolved threshold overlap"
        );
        if proposed_center.is_some() {
            return Ok(proposed_center);
        }
        Err(SamplingEvaluationError::UncertifiedOverlap {
            detail: format!(
                "Threshold SOCP for graph '{graph_name}' and E-surfaces {esurfaces:?}: {}",
                attempts.join("; retry "),
            ),
        }
        .into())
    }

    fn threshold_subspace(&self, esurface_id: EsurfaceID) -> &SubspaceData {
        self.threshold_subspaces
            .map_or(self.subspace, |subspaces| &subspaces[esurface_id.0])
    }

    /// The fixed loop momenta, external momenta and masses of `esurface_id`: its own
    /// kinematics in a multi-cut solve, otherwise the shared sample.
    fn surface_kinematics_of<'k>(
        &'k self,
        esurface_id: EsurfaceID,
        loop_moms: &'k LoopMomenta<F<f64>>,
        external_momenta: &'k ExternalFourMomenta<F<f64>>,
    ) -> SurfaceKinematics<'k> {
        self.surface_kinematics
            .and_then(|kinematics| kinematics.get(esurface_id.0))
            .map(|kinematics| {
                (
                    &kinematics.loop_moms,
                    &kinematics.external_momenta,
                    kinematics.edge_masses.as_ref().unwrap_or(&self.edge_masses),
                )
            })
            .unwrap_or((loop_moms, external_momenta, &self.edge_masses))
    }

    /// The surface's fixed sample with the active coordinates of its own subspace replaced by
    /// those of `center`.
    fn center_with_fixed_complement(
        &self,
        esurface_id: EsurfaceID,
        center: &LoopMomenta<F<f64>>,
        surface_loop_moms: &LoopMomenta<F<f64>>,
    ) -> LoopMomenta<F<f64>> {
        let mut center_with_fixed_complement = surface_loop_moms.clone();
        for loop_index in self.threshold_subspace(esurface_id).iter_lmb_indices() {
            center_with_fixed_complement[loop_index] = center[loop_index];
        }
        center_with_fixed_complement
    }

    fn validate_subspaces(&self) -> Result<()> {
        let Some(threshold_subspaces) = self.threshold_subspaces else {
            return Ok(());
        };
        if threshold_subspaces.len() != self.thresholds.len() {
            return Err(eyre!(
                "Projected threshold overlap has {} subspaces for {} E-surfaces",
                threshold_subspaces.len(),
                self.thresholds.len(),
            ));
        }
        let common_parent = self.subspace.parent_lmb_index();
        for (esurface_index, subspace) in threshold_subspaces.iter().enumerate() {
            if subspace.parent_lmb_index() != common_parent {
                return Err(eyre!(
                    "Projected threshold E-surface instance {} uses parent LMB {}, while its common center uses parent LMB {}",
                    esurface_index,
                    usize::from(subspace.parent_lmb_index()),
                    usize::from(common_parent),
                ));
            }
            if subspace
                .iter_lmb_indices()
                .any(|loop_index| !self.subspace.contains_loop_index(loop_index))
            {
                return Err(eyre!(
                    "Projected threshold E-surface instance {} contains coordinates outside the common-center subspace",
                    esurface_index,
                ));
            }
        }
        Ok(())
    }
}

/// Whether `center` lies strictly inside every surface at its own fixed complement.
///
/// The overlap kinematics are `f64` roundings of canonical cut data, and an accepted center is
/// frozen for all precisions. Each surface must therefore contain it beyond the roundoff of its
/// complement ([`Esurface::is_inside_beyond_roundoff`]). Otherwise a center exactly on a surface,
/// where every precision must reject it, would be accepted whenever the rounding shifts it inwards.
///
/// [`Esurface::is_inside_beyond_roundoff`]: crate::cff::esurface::Esurface::is_inside_beyond_roundoff
pub(crate) fn check_global_center(
    overlap_input: &OverlapInput,
    existing_esurfaces: &ExistingThresholds,
    center: &LoopMomenta<F<f64>>,
    loop_moms: &LoopMomenta<F<f64>>,
    external_momenta: &ExternalFourMomenta<F<f64>>,
) -> bool {
    existing_esurfaces.iter().all(|&esurface_id| {
        let esurface = &overlap_input.thresholds[esurface_id];
        let (surface_loop_moms, surface_external_momenta, edge_masses) =
            overlap_input.surface_kinematics_of(esurface_id, loop_moms, external_momenta);
        let center_with_fixed_complement =
            overlap_input.center_with_fixed_complement(esurface_id, center, surface_loop_moms);
        let lmb = overlap_input
            .threshold_subspace(esurface_id)
            .get_lmb(overlap_input.lmbs);

        esurface.is_inside_beyond_roundoff(
            lmb,
            edge_masses,
            &center_with_fixed_complement,
            surface_external_momenta,
            &F(overlap_input.settings.kinematics.e_cm),
        )
    })
}

/// Whether an active massless energy of an existing surface of two or more energies carries no
/// momentum at `center`.
///
/// `center` is then a focus of that surface and a soft singularity of the integrand. A massless
/// two-body threshold `|k| + |q - k| < E` has `|q| - E < 0` at its focus `k = 0`, so the origin
/// passes [`check_global_center`] exactly there. The radial counterterm around a focus scans the
/// soft region of the propagator and, for a thin surface, meets it at radii far below its own
/// scale. A single-energy surface is a sphere about its focus, which is its natural center.
fn center_is_on_massless_focus(
    overlap_input: &OverlapInput,
    existing_esurfaces: &ExistingThresholds,
    center: &LoopMomenta<F<f64>>,
    loop_moms: &LoopMomenta<F<f64>>,
    external_momenta: &ExternalFourMomenta<F<f64>>,
) -> bool {
    existing_esurfaces.iter().any(|&esurface_id| {
        let esurface = &overlap_input.thresholds[esurface_id];
        if esurface.energies.len() < 2 {
            return false;
        }
        let (surface_loop_moms, surface_external_momenta, edge_masses) =
            overlap_input.surface_kinematics_of(esurface_id, loop_moms, external_momenta);
        let center_with_fixed_complement =
            overlap_input.center_with_fixed_complement(esurface_id, center, surface_loop_moms);
        let threshold_subspace = overlap_input.threshold_subspace(esurface_id);
        let lmb = threshold_subspace.get_lmb(overlap_input.lmbs);
        let spatial_externals = surface_external_momenta
            .iter()
            .map(|momentum| momentum.spatial)
            .collect::<TiVec<ExternalIndex, _>>();
        // A structurally vanishing momentum is exactly zero. A fixed complement that cancels it
        // is a focus up to the roundoff of the summed inputs.
        let roundoff = F(f64::EPSILON)
            * F(16.0)
            * (F(overlap_input.settings.kinematics.e_cm)
                + esurface.summed_magnitude(
                    lmb,
                    edge_masses,
                    &center_with_fixed_complement,
                    surface_external_momenta,
                ));
        threshold_subspace
            .contains(&esurface.energies, overlap_input.graph)
            .filter(|&edge| edge_masses[edge].is_zero())
            .any(|edge| {
                let momentum: ThreeMomentum<F<f64>> = lmb.edge_signatures[edge]
                    .compute_momentum(&center_with_fixed_complement, &spatial_externals);
                momentum.norm() <= roundoff
            })
    })
}

/// The midpoint of the foci of a single existing two-energy surface in a one-loop subspace.
///
/// A massless two-body surface `|k + a| + |k + b| < E` is deepest, at `|a - b| - E`, along the
/// whole segment between its foci `-a` and `-b`. Its midpoint is the center farthest from both
/// soft singularities. `None` for any other surface or subspace.
fn two_body_focal_midpoint(
    overlap_input: &OverlapInput,
    existing_esurfaces: &ExistingThresholds,
    loop_moms: &LoopMomenta<F<f64>>,
    external_momenta: &ExternalFourMomenta<F<f64>>,
) -> Option<LoopMomenta<F<f64>>> {
    let [esurface_id] = existing_esurfaces.raw.as_slice() else {
        return None;
    };
    let esurface = &overlap_input.thresholds[*esurface_id];
    let threshold_subspace = overlap_input.threshold_subspace(*esurface_id);
    if overlap_input.subspace.loopcount() != 1 {
        return None;
    }
    let Ok(loop_index) = threshold_subspace.iter_lmb_indices().exactly_one() else {
        return None;
    };
    let [first, second] = esurface.energies.as_slice() else {
        return None;
    };
    if first == second {
        return None;
    }

    let (surface_loop_moms, surface_external_momenta, _) =
        overlap_input.surface_kinematics_of(*esurface_id, loop_moms, external_momenta);
    let mut zero_active = surface_loop_moms.clone();
    zero_active[loop_index] = ThreeMomentum::new(F(0.0), F(0.0), F(0.0));
    let spatial_externals = surface_external_momenta
        .iter()
        .map(|momentum| momentum.spatial)
        .collect::<TiVec<ExternalIndex, _>>();
    let lmb = threshold_subspace.get_lmb(overlap_input.lmbs);
    // The momentum of an energy is `s k + shift` with `s = ±1`, so its focus is `-s shift`.
    let focus = |edge: EdgeIndex| -> Option<ThreeMomentum<F<f64>>> {
        let signature = &lmb.edge_signatures[edge];
        let sign = signature.internal[loop_index];
        if !sign.is_sign() {
            return None;
        }
        let shift: ThreeMomentum<F<f64>> =
            signature.compute_momentum(&zero_active, &spatial_externals);
        Some(if sign.is_positive() { -shift } else { shift })
    };
    let midpoint = (focus(*first)? + focus(*second)?) * F(0.5);

    let mut center: LoopMomenta<F<f64>> = (0..surface_loop_moms.len())
        .map(|_| ThreeMomentum::new(F(0.0), F(0.0), F(0.0)))
        .collect();
    center[loop_index] = midpoint;
    Some(center)
}

/// `center` moved off the massless foci it lies on. The steps go in the directions `±d` of the
/// momenta of the surfaces at `center`: first their energies' momenta, then their external
/// momenta. A step of length `δ` along one active loop momentum comes first. Foci of independent
/// loop momenta that coincide at `center`, as `k_1 = k_2 = 0` of `|k_1| + |k_2| + |k_1 + k_2| < E`,
/// need every active loop momentum to move at once: the `i`-th then moves by `2^-(i+1) δ d`, so
/// every signed sum of them, and so every energy momentum on a focus, moves by a nonzero multiple
/// of `δ d` shorter than `δ`. The first step that [`check_global_center`] accepts off every focus
/// is used. `None` if no step qualifies, or if the kinematics have no direction.
///
/// The directions are momenta of the kinematics and the steps take them in a fixed order, so the
/// moved center rotates with the stability rotations, as the SOCP center does. A step of length at
/// most `δ` changes each energy, and so each surface value, by at most `δ` times its number of
/// energies. `δ` is half the smallest interior margin `-η` of the surfaces at `center`, divided by
/// their largest number of energies, so every surface keeps more than half its margin.
fn center_off_massless_focus(
    overlap_input: &OverlapInput,
    existing_esurfaces: &ExistingThresholds,
    center: &LoopMomenta<F<f64>>,
    loop_moms: &LoopMomenta<F<f64>>,
    external_momenta: &ExternalFourMomenta<F<f64>>,
) -> Option<LoopMomenta<F<f64>>> {
    let e_cm = F(overlap_input.settings.kinematics.e_cm);
    let mut margin = F(f64::INFINITY);
    let mut energies = 1;
    let mut energy_momenta = Vec::new();
    let mut external_spatial_momenta = Vec::new();
    for &esurface_id in existing_esurfaces.iter() {
        let esurface = &overlap_input.thresholds[esurface_id];
        let (surface_loop_moms, surface_external_momenta, edge_masses) =
            overlap_input.surface_kinematics_of(esurface_id, loop_moms, external_momenta);
        let center_with_fixed_complement =
            overlap_input.center_with_fixed_complement(esurface_id, center, surface_loop_moms);
        let lmb = overlap_input
            .threshold_subspace(esurface_id)
            .get_lmb(overlap_input.lmbs);
        let surface_margin = -esurface.compute_from_momenta(
            lmb,
            edge_masses,
            &center_with_fixed_complement,
            surface_external_momenta,
        );
        if surface_margin < margin {
            margin = surface_margin;
        }
        energies = energies.max(esurface.energies.len());
        let spatial_externals = surface_external_momenta
            .iter()
            .map(|momentum| momentum.spatial)
            .collect::<TiVec<ExternalIndex, _>>();
        energy_momenta.extend(esurface.energies.iter().map(|&edge| {
            lmb.edge_signatures[edge]
                .compute_momentum(&center_with_fixed_complement, &spatial_externals)
        }));
        external_spatial_momenta.extend(spatial_externals);
    }
    let step = margin / F(2.0 * energies as f64);
    if !(step.0.is_finite() && step.0 > 0.0) {
        return None;
    }
    // Shorter momenta are rounding residues whose directions would not rotate with the frame.
    let resolution = F(f64::EPSILON.sqrt()) * e_cm;
    let directions = energy_momenta
        .into_iter()
        .chain(external_spatial_momenta)
        .filter_map(|momentum: ThreeMomentum<F<f64>>| {
            let norm = momentum.norm();
            (norm.0.is_finite() && norm > resolution).then(|| momentum * (step / norm))
        })
        .collect_vec();
    let loop_indices = overlap_input.subspace.iter_lmb_indices().collect_vec();
    let single_steps = directions
        .iter()
        .cartesian_product(loop_indices.clone())
        .cartesian_product([F(1.0), F(-1.0)])
        .map(|((direction, loop_index), sign)| {
            let mut moved = center.clone();
            moved[loop_index] += *direction * sign;
            moved
        });
    let simultaneous_steps =
        directions
            .iter()
            .cartesian_product([F(1.0), F(-1.0)])
            .map(|(direction, sign)| {
                let mut moved = center.clone();
                let mut weight = F(0.5);
                for &loop_index in &loop_indices {
                    moved[loop_index] += *direction * (sign * weight);
                    weight *= F(0.5);
                }
                moved
            });
    single_steps.chain(simultaneous_steps).find(|moved| {
        check_global_center(
            overlap_input,
            existing_esurfaces,
            moved,
            loop_moms,
            external_momenta,
        ) && !center_is_on_massless_focus(
            overlap_input,
            existing_esurfaces,
            moved,
            loop_moms,
            external_momenta,
        )
    })
}

/// Runtime overlap failures are returned to the stability machinery. An unresolved
/// canonical f64 solve stays invalid in every native precision and is recorded as NaN.
/// Structural generation invariants are still asserted where malformed generated data is unrecoverable.
/// Solver-derived centers are already found in the current probe frame. `probe_rotation` is
/// needed only for a configured forced center, whose coordinates are defined in the identity
/// frame and must therefore be rotated exactly once before the cut-side LMB transform.
pub(crate) fn find_maximal_overlap(
    overlap_input: &OverlapInput,
    existing_esurfaces: &ExistingThresholds,
    loop_moms: &LoopMomenta<F<f64>>,
    external_momenta: &ExternalFourMomenta<F<f64>>,
    probe_rotation: &Rotation,
) -> Result<OverlapStructure> {
    if let Some(surface_kinematics) = overlap_input.surface_kinematics
        && surface_kinematics.len() != overlap_input.thresholds.len()
    {
        return Err(eyre!(
            "per-surface overlap kinematics has {} entries for {} threshold surfaces",
            surface_kinematics.len(),
            overlap_input.thresholds.len()
        ));
    }
    overlap_input.validate_subspaces()?;
    // An empty catalogue has no automatic partitions, but an explicit center still needs
    // its identity-frame rotation and parent-LMB projection.
    if existing_esurfaces.is_empty()
        && overlap_input
            .settings
            .subtraction
            .overlap_settings
            .force_global_center
            .is_some()
    {
        return find_maximal_overlap_single(
            overlap_input,
            existing_esurfaces,
            loop_moms,
            external_momenta,
            probe_rotation,
        );
    }
    let mut partitions: Vec<(SubspaceData, ExistingThresholds)> = Vec::new();
    for existing_id in existing_esurfaces.iter_enumerated().map(|(id, _)| id) {
        let surface_id = existing_esurfaces[existing_id];
        let threshold_subspace = overlap_input.threshold_subspace(surface_id);
        if let Some((_, members)) = partitions.iter_mut().find(|(representative, _)| {
            representative.solve_signature(overlap_input.lmbs)
                == threshold_subspace.solve_signature(overlap_input.lmbs)
        }) {
            members.push(surface_id);
        } else {
            let mut members = ExistingThresholds::new();
            members.push(surface_id);
            partitions.push((threshold_subspace.clone(), members));
        }
    }

    let mut combined = OverlapStructure {
        overlap_groups: Vec::new(),
        existing_esurfaces: existing_esurfaces.clone(),
    };
    let mut original_ids_by_partition = Vec::new();
    for (_, members) in &partitions {
        original_ids_by_partition.push(
            members
                .iter()
                .map(|surface_id| {
                    existing_esurfaces
                        .iter_enumerated()
                        .find_map(|(id, candidate)| (candidate == surface_id).then_some(id))
                        .expect("partition surface must belong to original threshold set")
                })
                .collect::<Vec<_>>(),
        );
    }
    for (partition_index, (representative, members)) in partitions.into_iter().enumerate() {
        let partition_input = OverlapInput {
            graph: overlap_input.graph,
            settings: overlap_input.settings,
            subspace: &representative,
            threshold_subspaces: None,
            lmbs: overlap_input.lmbs,
            thresholds: overlap_input.thresholds,
            edge_masses: overlap_input.edge_masses.clone(),
            surface_kinematics: overlap_input.surface_kinematics,
        };
        let local = find_maximal_overlap_single(
            &partition_input,
            &members,
            loop_moms,
            external_momenta,
            probe_rotation,
        )?;
        for mut group in local.overlap_groups {
            for id in group
                .existing_esurfaces
                .iter_mut()
                .chain(&mut group.complement)
            {
                *id = original_ids_by_partition[partition_index][usize::from(*id)];
            }
            combined.overlap_groups.push(group);
        }
    }
    Ok(combined)
}

/// Variant of [`find_maximal_overlap`] that keeps explicitly tagged thresholds in separate
/// solve problems. Unlabelled thresholds still use the automatic exact-subspace partition.
#[cfg(test)]
pub(crate) fn find_maximal_overlap_with_group_ids(
    overlap_input: &OverlapInput,
    existing_esurfaces: &ExistingThresholds,
    group_ids: &[Option<usize>],
    loop_moms: &LoopMomenta<F<f64>>,
    external_momenta: &ExternalFourMomenta<F<f64>>,
    probe_rotation: &Rotation,
) -> Result<OverlapStructure> {
    if let Some(surface_kinematics) = overlap_input.surface_kinematics
        && surface_kinematics.len() != overlap_input.thresholds.len()
    {
        return Err(eyre!(
            "per-surface overlap kinematics has {} entries for {} threshold surfaces",
            surface_kinematics.len(),
            overlap_input.thresholds.len()
        ));
    }
    if group_ids.len() < overlap_input.thresholds.len() {
        return Err(eyre!(
            "threshold solve-group metadata has {} entries for {} threshold surfaces",
            group_ids.len(),
            overlap_input.thresholds.len()
        ));
    }
    overlap_input.validate_subspaces()?;
    let mut labelled = BTreeMap::<Option<usize>, ExistingThresholds>::new();
    for existing_id in existing_esurfaces.iter_enumerated().map(|(id, _)| id) {
        let surface_id = existing_esurfaces[existing_id];
        let label = group_ids[surface_id.0];
        labelled.entry(label).or_default().push(surface_id);
    }
    for (label, members) in &labelled {
        let Some(group_id) = label else {
            continue;
        };
        let Some(first_surface_id) = members.first() else {
            continue;
        };
        let first_subspace = overlap_input.threshold_subspace(*first_surface_id);
        let first_signature = first_subspace.solve_signature(overlap_input.lmbs);
        let incompatible = members.iter().skip(1).any(|surface_id| {
            overlap_input
                .threshold_subspace(*surface_id)
                .solve_signature(overlap_input.lmbs)
                != first_signature
        });
        if incompatible {
            let members = members
                .iter()
                .map(|surface_id| {
                    let subspace = overlap_input.threshold_subspace(*surface_id);
                    format!(
                        "E-surface instance {}: parent {:?}, selected cycles {:?}",
                        surface_id.0,
                        subspace.get_lmb(overlap_input.lmbs).loop_edges,
                        subspace.solve_signature(overlap_input.lmbs)
                    )
                })
                .join("; ");
            return Err(eyre!(
                "explicit threshold group_id={} contains incompatible solve subspaces: {}",
                group_id,
                members,
            ));
        }
    }
    let mut combined = OverlapStructure {
        overlap_groups: Vec::new(),
        existing_esurfaces: existing_esurfaces.clone(),
    };
    for members in labelled.into_values() {
        let local = find_maximal_overlap(
            overlap_input,
            &members,
            loop_moms,
            external_momenta,
            probe_rotation,
        )?;
        for mut group in local.overlap_groups {
            for id in group
                .existing_esurfaces
                .iter_mut()
                .chain(&mut group.complement)
            {
                let surface_id = local.existing_esurfaces[*id];
                *id = existing_esurfaces
                    .iter_enumerated()
                    .find_map(|(original_id, candidate)| {
                        (candidate == &surface_id).then_some(original_id)
                    })
                    .expect("labelled overlap surface must belong to original threshold set");
            }
            combined.overlap_groups.push(group);
        }
    }
    Ok(combined)
}

fn find_maximal_overlap_single(
    overlap_input: &OverlapInput,
    existing_esurfaces: &ExistingThresholds,
    loop_moms: &LoopMomenta<F<f64>>,
    external_momenta: &ExternalFourMomenta<F<f64>>,
    probe_rotation: &Rotation,
) -> Result<OverlapStructure> {
    overlap_input.validate_subspaces()?;
    let mut res = OverlapStructure {
        overlap_groups: vec![],
        existing_esurfaces: existing_esurfaces.clone(),
    };

    let settings = overlap_input.settings;

    let all_existing_esurfaces = existing_esurfaces
        .iter_enumerated()
        .map(|a| a.0)
        .collect_vec();

    if let Some(global_center) = &settings.subtraction.overlap_settings.force_global_center {
        let global_center_identity: LoopMomenta<F<f64>> = global_center
            .iter()
            .map(|coordinates| ThreeMomentum {
                px: F(coordinates[0]),
                py: F(coordinates[1]),
                pz: F(coordinates[2]),
            })
            .collect();
        let center_externals = existing_esurfaces
            .first()
            .and_then(|id| {
                overlap_input
                    .surface_kinematics
                    .map(|kinematics| &kinematics[id.0].external_momenta)
            })
            .unwrap_or(external_momenta);
        let rotated_external_spatial = center_externals
            .iter()
            .map(|momentum| momentum.spatial)
            .collect();
        // Forced centers are configured in the graph's identity-frame LMB. Apply the probe
        // rotation once, then express that rotated point in the cut-side LMB used by the solver.
        let mut global_center_probe = global_center_identity.rotate(probe_rotation).lmb_transform(
            &overlap_input.graph.loop_momentum_basis,
            overlap_input.subspace.get_lmb(overlap_input.lmbs),
            &rotated_external_spatial,
        );
        if let Some(surface_kinematics) = overlap_input.surface_kinematics {
            for surface_id in existing_esurfaces {
                let surface_externals = &surface_kinematics[surface_id.0].external_momenta;
                if surface_externals == center_externals {
                    continue;
                }
                let surface_center = global_center_identity.rotate(probe_rotation).lmb_transform(
                    &overlap_input.graph.loop_momentum_basis,
                    overlap_input.subspace.get_lmb(overlap_input.lmbs),
                    &surface_externals
                        .iter()
                        .map(|momentum| momentum.spatial)
                        .collect(),
                );
                if overlap_input
                    .subspace
                    .iter_lmb_indices()
                    .any(|index| surface_center[index] != global_center_probe[index])
                {
                    return Err(eyre!(
                        "forced global threshold center gives incompatible active coordinates for E-surface instance {}: selected edges {:?}, center {}, expected {}",
                        surface_id.0,
                        overlap_input
                            .subspace
                            .iter_basis_edges(overlap_input.lmbs)
                            .collect_vec(),
                        surface_center,
                        global_center_probe,
                    ));
                }
            }
        }
        // A subspace center specifies only its active coordinates. The complementary loop
        // coordinates remain fixed at the sampled point throughout center validation, radial
        // solving, and final CT reconstruction. Affine LMB transforms can populate inactive
        // components even when the identity-frame center is zero, so project them out explicitly.
        for loop_index in (0..global_center_probe.len()).map(LoopIndex::from) {
            if !overlap_input.subspace.contains_loop_index(loop_index) {
                global_center_probe[loop_index] = ThreeMomentum::new(F(0.0), F(0.0), F(0.0));
            }
        }

        tracing::debug!(
            graph = %overlap_input.graph.name,
            rotation_id = %probe_rotation.method,
            center_provenance = "forced_identity_frame_rotated_lmb_transformed_and_projected_once",
            identity_center = %global_center_identity,
            probe_cut_lmb_center = %global_center_probe,
            "prepared forced LU overlap center"
        );

        if !settings.subtraction.overlap_settings.check_global_center {
            tracing::warn!(
                graph = %overlap_input.graph.name,
                "overlap_settings.check_global_center=false is deprecated; forced centers are always validated"
            );
        }

        let is_valid = check_global_center(
            overlap_input,
            existing_esurfaces,
            &global_center_probe,
            loop_moms,
            external_momenta,
        );

        if !is_valid {
            return Err(eyre!(
                "Forced identity-frame center is not finite and strictly inside all existing esurfaces after applying probe rotation {} and the cut-side LMB transform",
                probe_rotation.method,
            ));
        }

        let single_group = OverlapGroup {
            existing_esurfaces: all_existing_esurfaces,
            center: global_center_probe,
            complement: vec![],
        };
        res.overlap_groups.push(single_group);

        res.fill_in_complements();
        return Ok(res);
    }

    if settings.subtraction.overlap_settings.try_origin {
        let global_loop_count = overlap_input.graph.get_loop_number();
        let origin = LoopMomenta::from_iter(
            (0..global_loop_count).map(|_| ThreeMomentum::new(F(0.0), F(0.0), F(0.0))),
        );

        let is_center = |center: &LoopMomenta<F<f64>>| {
            check_global_center(
                overlap_input,
                existing_esurfaces,
                center,
                loop_moms,
                external_momenta,
            ) && !center_is_on_massless_focus(
                overlap_input,
                existing_esurfaces,
                center,
                loop_moms,
                external_momenta,
            )
        };
        // An origin on a massless focus falls back to the midpoint of a two-body surface, and
        // otherwise to the general search.
        let center = if is_center(&origin) {
            Some(origin)
        } else {
            two_body_focal_midpoint(
                overlap_input,
                existing_esurfaces,
                loop_moms,
                external_momenta,
            )
            .filter(|midpoint| is_center(midpoint))
        };

        if let Some(center) = center {
            let single_group = OverlapGroup {
                existing_esurfaces: all_existing_esurfaces,
                center,
                complement: vec![],
            };
            res.overlap_groups.push(single_group);
            res.fill_in_complements();
            return Ok(res);
        }
    }

    if settings.subtraction.overlap_settings.try_origin_all_lmbs {
        todo!("Not all heuristics implemented")
    }

    let mut search = OverlapSearch::new(ThresholdData {
        overlap_input,
        existing_esurfaces,
        loop_moms,
        external_momenta,
    });
    let result = search.maximal_overlap();
    debug_tags!(#subtraction, #threshold, #overlap, #socp;
        stage = "threshold_overlap_search",
        graph = %overlap_input.graph.name,
        surfaces = ?existing_esurfaces,
        clarabel_solves = search.memo.fresh_solves,
        reused_answers = search.memo.hits,
        reused_centers = search.reused_centers,
        certified_pairs = search.certified_pairs,
        "finished threshold overlap search"
    );
    result
}

impl OverlapSearch<'_> {
    /// The maximal overlap groups of the existing surfaces, once neither a forced center nor the
    /// origin applies.
    ///
    /// A common center of all surfaces gives one group. Otherwise the search builds the pair
    /// table (certifying clearly separated pairs in the normal binary64 square domain before
    /// invoking Clarabel and reusing earlier decisions), keeps every surface that overlaps no
    /// other alone, and accepts candidate groups of pairwise overlapping surfaces from the largest
    /// size down.
    fn maximal_overlap(&mut self) -> Result<OverlapStructure> {
        let existing_esurfaces = self.data.existing_esurfaces;
        let mut res = OverlapStructure {
            overlap_groups: vec![],
            existing_esurfaces: existing_esurfaces.clone(),
        };
        let all_existing_esurfaces = existing_esurfaces
            .iter_enumerated()
            .map(|(id, _)| id)
            .collect_vec();

        // first try if all esurfaces have a single center, we explitely seach a center instead of
        // trying the origin. This is because the origin might not be optimal.
        if let Some(center) = self.center(&all_existing_esurfaces)? {
            res.overlap_groups.push(OverlapGroup {
                existing_esurfaces: all_existing_esurfaces,
                center,
                complement: vec![],
            });
            res.fill_in_complements();
            return Ok(res);
        }

        // if the center is not valid, create a table of all pairs
        let esurface_pairs = EsurfacePairs::new(self)?;

        let mut num_disconnected_surfaces = 0;

        for (existing_esurface_id, &esurface_id) in existing_esurfaces.iter_enumerated() {
            // if an esurface overlaps with no other esurface, it is part of the maximal overlap
            // structure
            if esurface_pairs.has_no_overlap(existing_esurface_id) {
                let center = self.center(&[existing_esurface_id])?.ok_or_else(|| {
                    let esurface = &self.data.overlap_input.thresholds[esurface_id];

                    let mut error_message = String::new();

                    error_message.push_str(&format!(
                        "Could not find center of esuface {:?}\n",
                        esurface_id
                    ));
                    error_message.push_str(&format!("edges: {:?}\n", esurface.energies));

                    error_message
                        .push_str(&format!("external shift: {:?}\n", esurface.external_shift));

                    error_message.push_str(&format!(
                        "External momenta: {:#?}\n",
                        self.data.external_momenta
                    ));

                    eyre!("{}", error_message)
                })?;

                res.overlap_groups.push(OverlapGroup {
                    existing_esurfaces: vec![existing_esurface_id],
                    center,
                    complement: vec![],
                });
                num_disconnected_surfaces += 1;
            }
        }

        if num_disconnected_surfaces == existing_esurfaces.len() {
            res.fill_in_complements();
            return Ok(res);
        }

        let mut subset_size =
            if let Some(size) = esurface_pairs.has_pair_with.iter().map(Vec::len).max() {
                size + 1
            } else {
                1
            };

        while subset_size > 1 {
            let possible_subsets = esurface_pairs.construct_possible_subsets_of_len(
                existing_esurfaces,
                subset_size,
                &res,
            );

            // A kept pair reuses the decision of the pair table.
            for subset in possible_subsets {
                if let Some(center) = self.center(&subset)? {
                    res.overlap_groups.push(OverlapGroup {
                        existing_esurfaces: subset,
                        center,
                        complement: vec![],
                    });
                }
            }

            subset_size -= 1;
        }

        res.fill_in_complements();
        Ok(res)
    }
}

fn is_subset_of_result(subset: &[ExistingEsurfaceId], result: &OverlapStructure) -> bool {
    result.overlap_groups.iter().any(|group| {
        subset
            .iter()
            .all(|&x| group.existing_esurfaces.contains(&x))
    })
}

/// The pairs of existing surfaces with a strictly interior common center.
#[derive(Debug)]
struct EsurfacePairs {
    /// Each overlapping pair, in increasing order.
    data: HashSet<(ExistingEsurfaceId, ExistingEsurfaceId)>,
    has_pair_with: Vec<Vec<ExistingEsurfaceId>>,
}

impl EsurfacePairs {
    fn insert(&mut self, pair: (ExistingEsurfaceId, ExistingEsurfaceId)) {
        self.data.insert((pair.0.min(pair.1), pair.0.max(pair.1)));
    }

    fn pair_exists(&self, pair: (ExistingEsurfaceId, ExistingEsurfaceId)) -> bool {
        self.data
            .contains(&(pair.0.min(pair.1), pair.0.max(pair.1)))
    }

    fn new_empty(num_existing_esurfaces: usize) -> Self {
        let capacity = match num_existing_esurfaces {
            0 => 0,
            1 => 0,
            _ => num_existing_esurfaces * (num_existing_esurfaces - 1) / 2,
        };

        Self {
            data: HashSet::with_capacity_and_hasher(capacity, Default::default()),
            has_pair_with: vec![Vec::with_capacity(num_existing_esurfaces); num_existing_esurfaces],
        }
    }

    /// The overlapping pairs of the search's existing surfaces, certifying disjoint pairs in the
    /// normal binary64 square domain before invoking Clarabel.
    fn new(search: &mut OverlapSearch) -> Result<Self> {
        let existing_count = search.data.existing_esurfaces.len();
        let mut res = Self::new_empty(existing_count);

        for (esurface_id_1, esurface_id_2) in (0..existing_count)
            .map(ExistingEsurfaceId::from)
            .tuple_combinations()
        {
            if search.pair_center(esurface_id_1, esurface_id_2)?.is_some() {
                res.insert((esurface_id_1, esurface_id_2));
                res.has_pair_with[usize::from(esurface_id_1)].push(esurface_id_2);
                res.has_pair_with[usize::from(esurface_id_2)].push(esurface_id_1);
            }
        }

        Ok(res)
    }

    fn has_no_overlap(&self, esurface_id: ExistingEsurfaceId) -> bool {
        self.has_pair_with[Into::<usize>::into(esurface_id)].is_empty()
    }

    /// Sorted candidate groups of `subset_len` pairwise-overlapping surfaces that no group in
    /// `result` contains, in lexicographic order.
    ///
    /// The caller appends the feasible candidates of each round in this order. A group's
    /// position becomes its overlap label and fixes the order in which groups are summed and
    /// visited, so it also decides which group supplies a first representative. The ordered
    /// set makes this order deterministic for a fixed threshold numbering. The order has no
    /// physical meaning and implies no symmetry under renumbering. Equal-size candidates never
    /// contain one another, so the order does not affect which candidates a round accepts.
    fn construct_possible_subsets_of_len(
        &self,
        existing_esurfaces: &ExistingThresholds,
        subset_len: usize,
        result: &OverlapStructure,
    ) -> BTreeSet<Vec<ExistingEsurfaceId>> {
        let mut res = BTreeSet::new();
        // A maximal overlap can have every pair covered by different larger overlaps.
        // Only containment of the complete candidate permits skipping its SOCP problem.
        for (first, _) in existing_esurfaces.iter_enumerated() {
            for remaining in self.has_pair_with[usize::from(first)]
                .iter()
                .copied()
                .filter(|&id| id > first)
                .combinations(subset_len - 1)
            {
                if !remaining
                    .iter()
                    .tuple_combinations()
                    .all(|(&left, &right)| self.pair_exists((left, right)))
                {
                    continue;
                }
                let mut candidate = vec![first];
                candidate.extend(remaining);
                candidate.sort_unstable();
                if !is_subset_of_result(&candidate, result) {
                    res.insert(candidate);
                }
            }
        }
        res
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cff::VertexSet;
    use crate::cff::esurface::{Esurface, EsurfaceExistence, EsurfaceID};
    use crate::dot;
    use crate::graph::LMBext;
    use crate::initialisation::test_initialise;
    use crate::momentum::{FourMomentum, Rotatable, Rotation, RotationMethod};
    use linnet::half_edge::subgraph::{SuBitGraph, SubSetOps};
    use serde_json::Value;
    use std::iter;
    use std::thread;
    use std::time::Instant;
    use typed_index_collections::ti_vec;

    /// Whether two Clarabel answers agree bitwise in every field except the elapsed `solve_time`.
    fn same_raw_answer(left: &DefaultSolution<f64>, right: &DefaultSolution<f64>) -> bool {
        let bits = |values: &[f64]| values.iter().map(|value| value.to_bits()).collect_vec();
        let scalars = |solution: &DefaultSolution<f64>| {
            bits(&[
                solution.obj_val,
                solution.obj_val_dual,
                solution.r_prim,
                solution.r_dual,
            ])
        };
        bits(&left.x) == bits(&right.x)
            && bits(&left.z) == bits(&right.z)
            && bits(&left.s) == bits(&right.s)
            && left.status == right.status
            && left.iterations == right.iterations
            && scalars(left) == scalars(right)
    }

    /// The recorded GL297 failures, GL151 separations and GL151 X1 separations.
    fn recorded_socp_fixtures() -> Vec<Value> {
        [
            include_str!(
                "../../../../tests/resources/graphs/ir_safe_thresholds/GL297_socp_failures.json"
            ),
            include_str!(
                "../../../../tests/resources/graphs/ir_safe_thresholds/GL151_socp_separations.json"
            ),
            include_str!(
                "../../../../tests/resources/graphs/ir_safe_thresholds/GL151_x1_socp_separations.json"
            ),
        ]
        .into_iter()
        .flat_map(|json| serde_json::from_str::<Vec<Value>>(json).unwrap())
        .collect()
    }

    /// Recorded threshold SOCPs in the `construct_problem` layout, with one active loop
    /// momentum in the last three columns.
    impl ThresholdSocp {
        pub(super) fn recorded(fixture: &Value) -> Self {
            let dimensions: Vec<(String, usize)> =
                serde_json::from_value(fixture["cones"].clone()).unwrap();
            Self {
                a: serde_json::from_value(fixture["a"].clone()).unwrap(),
                b: serde_json::from_value(fixture["b"].clone()).unwrap(),
                q: serde_json::from_value(fixture["q"].clone()).unwrap(),
                cones: dimensions
                    .iter()
                    .map(|(kind, size)| match kind.as_str() {
                        "NonnegativeConeT" => NonnegativeConeT(*size),
                        "SecondOrderConeT" => SecondOrderConeT(*size),
                        _ => panic!("unexpected fixture cone {kind}"),
                    })
                    .collect(),
                verbose: false,
            }
        }

        /// The same problem in energy units divided by `scale`.
        pub(super) fn rescaled(&self, scale: f64) -> Self {
            Self {
                a: self.a.clone(),
                b: self.b.iter().map(|value| value / scale).collect(),
                q: self.q.clone(),
                cones: self.cones.clone(),
                verbose: self.verbose,
            }
        }

        pub(super) fn surfaces(&self) -> ExistingThresholds {
            let NonnegativeConeT(surfaces) = self.cones[1] else {
                panic!("the second cone bounds the E-surfaces");
            };
            (0..surfaces).map(EsurfaceID).collect()
        }

        /// The strict physical-center test on the recorded data at `e_cm`, with the margin of
        /// `Esurface::is_inside_beyond_roundoff`. The recorded constants already sum the fixed
        /// complement, so its magnitude counts only after those cancellations.
        pub(super) fn center_is_interior(&self, coordinates: &[f64], e_cm: f64) -> bool {
            // Evaluate the physical energy sums in the ORIGINAL units, not
            // the auxiliary epigraph energies or the solver's objective.
            let active_offset = self.q.len() - 3;
            let surfaces = self.surfaces().len();
            let mut offset = 1 + surfaces;
            let energies = self.cones[2..]
                .iter()
                .map(|cone| {
                    let SecondOrderConeT(size) = *cone else {
                        panic!("propagator energies are second-order cones");
                    };
                    let (mut squared_energy, mut magnitude) = (0.0, 0.0);
                    for row in offset + 1..offset + size {
                        let (mut shift, mut summed) = (self.b[row], self.b[row].abs());
                        for (entry, coordinate) in
                            self.a[row].iter().zip(coordinates).skip(active_offset)
                        {
                            let term = entry * coordinate;
                            shift -= term;
                            summed += term.abs();
                        }
                        squared_energy += shift * shift;
                        magnitude += summed;
                    }
                    offset += size;
                    (squared_energy.sqrt(), magnitude)
                })
                .collect::<Vec<_>>();
            (1..=surfaces).all(|row| {
                let (mut value, mut magnitude) = (-self.b[row], e_cm + self.b[row].abs());
                for (index, (energy, summed)) in energies.iter().enumerate() {
                    value += self.a[row][index + 1] * energy;
                    magnitude += self.a[row][index + 1].abs() * summed;
                }
                value.is_finite() && value < -16.0 * f64::EPSILON * magnitude
            })
        }
    }

    #[test]
    fn gl297_recorded_uncertified_socp_problems_are_rescued_without_dropping_overlaps() {
        let fixtures: Vec<Value> = serde_json::from_str(include_str!(
            "../../../../tests/resources/graphs/ir_safe_thresholds/GL297_socp_failures.json"
        ))
        .unwrap();
        for fixture in fixtures {
            let recorded = ThresholdSocp::recorded(&fixture);
            let mut attempts = Vec::new();
            // The recorded failures carry no collision energy. With `e_cm = 0`, a center must
            // lie inside by `16 * epsilon` times the magnitude of the summed terms alone.
            let result = OverlapInput::solve_with_rescaling(
                &mut ThresholdSocpMemo::disabled(),
                "GL297",
                &recorded.surfaces(),
                0.0,
                |scale| {
                    attempts.push(scale);
                    Some(recorded.rescaled(scale))
                },
                |coordinates| recorded.center_is_interior(coordinates, 0.0),
            )
            .unwrap();
            // The native failure was AlmostPrimalInfeasible. Permit a future solver
            // to certify the original problem directly, but never accept a failed
            // solve as an empty overlap or bypass the physical-center predicate.
            assert!(result.is_none(), "{}", fixture["strategy"]);
            assert!(attempts == [1.0] || attempts == [1.0, 2.0]);
        }
    }

    /// The E-surface pair that zeroed the GL151 s92501 draw and its diagonal neighbours, with
    /// the rays Clarabel returned for them. Exact rational bounds enclose each signed distance
    /// `d_certified` (GeV): the disjoint pairs are at least `1.8e-4` apart, yet both solves of
    /// the failed draw stop at `AlmostPrimalInfeasible`. One step of `1e-6` further, the pair
    /// overlaps by less than `1e-6` and must keep its strictly interior center.
    #[test]
    fn gl151_thin_threshold_separations_are_decided_and_the_tangent_side_keeps_its_center() {
        let fixtures: Vec<Value> = serde_json::from_str(include_str!(
            "../../../../tests/resources/graphs/ir_safe_thresholds/GL151_socp_separations.json"
        ))
        .unwrap();
        for fixture in fixtures {
            let recorded = ThresholdSocp::recorded(&fixture);
            let e_cm = fixture["e_cm"].as_f64().unwrap();
            let result = OverlapInput::solve_with_rescaling(
                &mut ThresholdSocpMemo::disabled(),
                "GL151",
                &recorded.surfaces(),
                e_cm,
                |scale| Some(recorded.rescaled(scale)),
                |coordinates| recorded.center_is_interior(coordinates, e_cm),
            );
            match fixture["expected"].as_str().unwrap() {
                "disjoint" => {
                    assert!(
                        matches!(result, Ok(None)),
                        "{}: {result:?}",
                        fixture["strategy"]
                    );
                }
                "overlap" => {
                    let center = result
                        .unwrap()
                        .expect("the near-tangent overlap keeps a strictly interior center");
                    assert!(recorded.center_is_interior(&center, e_cm));
                }
                expected => panic!("unexpected fixture expectation {expected}"),
            }
        }
    }

    /// The E-surface pair that zeroed the GL151 flat-s506001 #12795 draw (X1) and its nearest
    /// controls, with the iterates `k` and rays `z` of the recorded solves. X1 and the draws moved
    /// by 1e-9 per coordinate are disjoint by `d_certified >= 7e-7` GeV, yet both solves stop at
    /// approximate optima whose rays prove nothing, which used to end in `UncertifiedOverlap`.
    /// Refining either iterate proves the separation. The controls keep their decisions: a
    /// primal-infeasible solve at 1e-8 below, and a strictly interior center at 1e-8 above.
    #[test]
    fn gl151_x1_thin_separations_are_proved_by_refined_iterates_without_new_centers() {
        let fixtures: Vec<Value> = serde_json::from_str(include_str!(
            "../../../../tests/resources/graphs/ir_safe_thresholds/GL151_x1_socp_separations.json"
        ))
        .unwrap();
        for fixture in fixtures {
            let recorded = ThresholdSocp::recorded(&fixture);
            let e_cm = fixture["e_cm"].as_f64().unwrap();
            let solves = fixture["rays"].as_array().unwrap();
            let (mut scales, mut centers) = (Vec::new(), 0);
            let result = OverlapInput::solve_with_rescaling(
                &mut ThresholdSocpMemo::disabled(),
                "GL151",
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
            // As recorded, one center check per solve and nothing else.
            let recorded_scales = solves
                .iter()
                .map(|solve| solve["variable_scale"].as_f64().unwrap())
                .collect::<Vec<_>>();
            assert_eq!(scales, recorded_scales, "{}", fixture["strategy"]);
            assert_eq!(centers, solves.len());
            let proposals = solves
                .iter()
                .map(|solve| {
                    let k: Vec<f64> = serde_json::from_value(solve["k"].clone()).unwrap();
                    let mut x = vec![0.0; recorded.q.len() - k.len()];
                    x.extend(k);
                    let z: Vec<f64> = serde_json::from_value(solve["z"].clone()).unwrap();
                    let proposal = recorded.proposed_pair_separation(&x, &z);
                    (z, proposal)
                })
                .collect::<Vec<_>>();
            match fixture["previous"].as_str().unwrap() {
                "UncertifiedOverlap" => {
                    assert!(
                        matches!(result, Ok(None)),
                        "{}: {result:?}",
                        fixture["strategy"]
                    );
                    for (ray, proposal) in proposals {
                        assert!(!recorded.certifies_separation(&ray, e_cm));
                        assert!(recorded.certifies_separation(&proposal.unwrap(), e_cm));
                    }
                }
                "PrimalInfeasible" => assert!(matches!(result, Ok(None)), "{result:?}"),
                "center" => {
                    let center = result
                        .unwrap()
                        .expect("the overlapping control keeps its strictly interior center");
                    assert!(recorded.center_is_interior(&center, e_cm));
                    // Its iterate proposes a ray as well, which cannot prove overlapping regions
                    // disjoint.
                    for (_, proposal) in proposals {
                        assert!(!recorded.certifies_separation(&proposal.unwrap(), e_cm));
                    }
                }
                previous => panic!("unexpected previous decision {previous}"),
            }
        }
    }

    /// Only literally identical data and units reuse an answer, and only for admitted problems; the
    /// memo keeps its first problems, and a caller's changes to its copy never reach later callers.
    #[test]
    fn threshold_socp_memo_reuses_only_identical_admitted_problems() {
        let fixtures = recorded_socp_fixtures();
        let fixture = fixtures
            .iter()
            .find(|fixture| fixture["previous"] == "UncertifiedOverlap")
            .unwrap();
        let problem = ThresholdSocp::recorded(fixture);
        let fresh = |problem: &ThresholdSocp| {
            let mut solver = problem.solver();
            solver.solve();
            solver.solution
        };
        let mut memo = ThresholdSocpMemo::new();
        let first = memo.solve(&problem, 1.0);
        assert!(first.solve_time > 0.0);
        let mut reused = memo.solve(&problem.clone(), 1.0);
        assert_eq!((memo.hits, memo.entries.len()), (1, 1));
        assert_eq!(reused.solve_time.to_bits(), 0.0_f64.to_bits());
        assert!(same_raw_answer(&reused, &first));
        // Rescaling and taking the copy, as a failed attempt does, leaves the retained answer raw.
        for coordinate in &mut reused.x {
            *coordinate *= 2.0;
        }
        mem::take(&mut reused.z);
        assert!(same_raw_answer(&memo.solve(&problem, 1.0), &first));

        // Every change of the literal data or the units is another problem. The memo keeps the
        // first eight problems and solves later ones afresh without retaining them.
        let changed = |change: fn(&mut ThresholdSocp)| {
            let mut changed = problem.clone();
            change(&mut changed);
            changed
        };
        assert_eq!((problem.b[0].to_bits(), problem.a[0][1].to_bits()), (0, 0));
        let variants = [
            (changed(|problem| problem.b[0] = -0.0), 1.0),
            (changed(|problem| problem.a[0][1] = -0.0), 1.0),
            (
                changed(|problem| problem.b[1] = f64::from_bits(problem.b[1].to_bits() + 1)),
                1.0,
            ),
            (
                changed(|problem| {
                    problem.a.swap(1, 2);
                    problem.b.swap(1, 2);
                }),
                1.0,
            ),
            (
                changed(|problem| {
                    problem.cones[0] = NonnegativeConeT(3);
                    problem.cones.remove(1);
                }),
                1.0,
            ),
            (
                changed(|problem| problem.cones[2] = NonnegativeConeT(5)),
                1.0,
            ),
            (
                changed(|problem| {
                    problem.a.insert(0, problem.a[0].clone());
                    problem.b.insert(0, problem.b[0]);
                    problem.cones[0] = NonnegativeConeT(2);
                }),
                1.0,
            ),
            (problem.clone(), 2.0),
        ];
        for (index, (variant, scale)) in variants.iter().enumerate() {
            let hits = memo.hits;
            let answer = memo.solve(variant, *scale);
            assert_eq!(memo.hits, hits, "variant {index} reused an answer");
            assert!(answer.solve_time > 0.0);
            assert!(same_raw_answer(&answer, &fresh(variant)));
            assert_eq!(
                memo.entries.len(),
                (index + 2).min(ThresholdSocpMemo::CAPACITY)
            );
        }
        let (unretained, scale) = &variants[7];
        let hits = memo.hits;
        assert!(memo.solve(unretained, *scale).solve_time > 0.0);
        assert_eq!(memo.hits, hits);
        assert!(same_raw_answer(
            &memo.solve(&variants[0].0, 1.0),
            &fresh(&variants[0].0)
        ));
        assert_eq!(memo.hits, hits + 1);
        // Equal entries in another matrix shape are different data.
        let reshaped = changed(|problem| {
            problem.a = problem.a.concat().chunks(4).map(<[f64]>::to_vec).collect();
        });
        assert!(problem.has_identical_data(&problem.clone()));
        assert!(!problem.has_identical_data(&reshaped));
        let changed_objective = changed(|problem| problem.q[1] = -0.0);
        let reordered_cones = changed(|problem| problem.cones.swap(2, 3));
        assert!(!problem.has_identical_data(&changed_objective));
        assert!(!problem.has_identical_data(&reordered_cones));

        // Verbose solves, nonfinite data, other cones, inconsistent or oversized layouts and a
        // disabled memo are never looked up or retained.
        let dense = |rows: usize, columns: usize| ThresholdSocp {
            a: vec![vec![0.0; columns]; rows],
            b: vec![0.0; rows],
            q: vec![0.0; columns],
            cones: vec![NonnegativeConeT(rows)],
            verbose: false,
        };
        for (largest, oversized) in [
            (dense(512, 1), dense(513, 1)),
            (dense(90, 89), dense(90, 90)),
        ] {
            assert!(memo.admits(&largest, 1.0));
            assert!(!memo.admits(&oversized, 1.0));
        }
        let largest_recorded = fixtures
            .iter()
            .find(|fixture| fixture["strategy"] == "advanced")
            .unwrap();
        assert!(memo.admits(&ThresholdSocp::recorded(largest_recorded), 1.0));
        assert!(memo.admits(&problem, 2.0));
        for scale in [f64::NAN, f64::INFINITY] {
            assert!(!memo.admits(&problem, scale));
        }
        let refused: [fn(&mut ThresholdSocp); 10] = [
            |problem| problem.verbose = true,
            |problem| problem.b[1] = f64::NAN,
            |problem| problem.a[1][0] = f64::NEG_INFINITY,
            |problem| problem.q[0] = f64::INFINITY,
            |problem| problem.cones[0] = ZeroConeT(1),
            |problem| problem.cones.insert(1, NonnegativeConeT(0)),
            |problem| problem.cones[2] = ExponentialConeT(),
            |problem| {
                problem.a[3].pop();
            },
            |problem| problem.b.push(0.0),
            |problem| {
                problem.cones.pop();
            },
        ];
        for (index, change) in refused.into_iter().enumerate() {
            assert!(!memo.admits(&changed(change), 1.0), "change {index}");
        }
        assert!(!ThresholdSocpMemo::disabled().admits(&problem, 1.0));
        let mut disabled = ThresholdSocpMemo::disabled();
        for _ in 0..2 {
            assert!(same_raw_answer(&disabled.solve(&problem, 1.0), &first));
        }
        assert_eq!((disabled.hits, disabled.entries.len()), (0, 0));
        // Nextest isolates this process-wide change from other tests. Restore the bound
        // even if the solver panics while bypassing a retained problem.
        let hits = memo.hits;
        let bypassed = {
            struct RestoreInfinity(f64);
            impl Drop for RestoreInfinity {
                fn drop(&mut self) {
                    clarabel::set_infinity(self.0);
                }
            }
            let _restore = RestoreInfinity(clarabel::get_infinity());
            clarabel::set_infinity(1e30);
            assert!(!memo.admits(&problem, 1.0));
            memo.solve(&problem, 1.0)
        };
        assert_eq!(memo.hits, hits);
        assert!(bypassed.solve_time > 0.0);
        assert_eq!(memo.solve(&problem, 1.0).solve_time.to_bits(), 0);
    }

    /// Reused answers to the recorded problems agree with fresh solves on another thread in every
    /// field but the elapsed time, including the recorded statuses and the separations proposed
    /// from their iterates, while two memos interleave.
    #[test]
    fn reused_answers_to_recorded_problems_match_fresh_solves() {
        for fixture in recorded_socp_fixtures() {
            let recorded = ThresholdSocp::recorded(&fixture);
            let scales = [1.0, 2.0];
            let problems = scales.map(|scale| recorded.rescaled(scale));
            let fresh = thread::scope(|scope| {
                scope
                    .spawn(|| {
                        problems.each_ref().map(|problem| {
                            let mut solver = problem.solver();
                            solver.solve();
                            solver.solution
                        })
                    })
                    .join()
                    .unwrap()
            });
            for solve in fixture["rays"].as_array().into_iter().flatten() {
                let scale = solve["variable_scale"].as_f64().unwrap();
                let index = scales.iter().position(|&known| known == scale).unwrap();
                assert_eq!(format!("{:?}", fresh[index].status), solve["status"]);
            }
            let proposal = |solution: &DefaultSolution<f64>, scale: f64| {
                let coordinates = solution.x.iter().map(|value| value * scale).collect_vec();
                recorded
                    .proposed_pair_separation(&coordinates, &solution.z)
                    .map(|ray| ray.iter().map(|value| value.to_bits()).collect_vec())
            };
            let mut memos = [ThresholdSocpMemo::new(), ThresholdSocpMemo::new()];
            let order = [(0, 0), (1, 1), (0, 1), (1, 0)];
            for (step, (memo, index)) in order.into_iter().cycle().take(8).enumerate() {
                let answer = memos[memo].solve(&problems[index], scales[index]);
                assert!(same_raw_answer(&answer, &fresh[index]));
                assert_eq!(answer.solve_time.to_bits() == 0, step >= order.len());
                assert_eq!(
                    proposal(&answer, scales[index]),
                    proposal(&fresh[index], scales[index])
                );
            }
            assert_eq!(memos.map(|memo| memo.hits), [2, 2]);
        }
    }

    /// A reused answer re-enters every caller's own processing. Each call runs its own center test
    /// on every scale and proposed center, its retry, certificates, proposals and error, whatever an earlier call with
    /// the same data decided, and returns what the same call solving afresh returns.
    #[test]
    fn reused_answers_rerun_each_callers_decisions_retries_and_errors() {
        // A center test given the problem, the collision energy, the check number and coordinates.
        type Acceptance = fn(&ThresholdSocp, f64, usize, &[f64]) -> bool;
        let call = |memo: &mut ThresholdSocpMemo, fixture: &Value, accept: Acceptance| {
            let recorded = ThresholdSocp::recorded(fixture);
            let e_cm = fixture["e_cm"].as_f64().unwrap_or(0.0);
            let (mut scales, mut checks) = (Vec::new(), 0);
            let result = OverlapInput::solve_with_rescaling(
                memo,
                "recorded",
                &recorded.surfaces(),
                e_cm,
                |scale| {
                    scales.push(scale);
                    Some(recorded.rescaled(scale))
                },
                |coordinates| {
                    checks += 1;
                    accept(&recorded, e_cm, checks, coordinates)
                },
            )
            .map(|center| {
                center.map(|center| center.iter().map(|value| value.to_bits()).collect_vec())
            })
            .map_err(|error| error.to_string());
            (result, scales, checks)
        };
        let geometric: Acceptance =
            |problem, e_cm, _, coordinates| problem.center_is_interior(coordinates, e_cm);
        let refuse: Acceptance = |_, _, _, _| false;
        let second: Acceptance = |_, _, check, _| check == 2;
        // Every recorded decision, including refined separations, survives reused answers.
        for fixture in recorded_socp_fixtures() {
            let fresh = call(&mut ThresholdSocpMemo::disabled(), &fixture, geometric);
            let mut memo = ThresholdSocpMemo::new();
            assert_eq!(call(&mut memo, &fixture, geometric), fresh);
            assert_eq!(memo.hits, 0);
            assert_eq!(call(&mut memo, &fixture, geometric), fresh);
            assert_eq!(memo.hits, fresh.1.len());
        }
        // The same matrices with different decisions: the overlapping X1 control.
        let control = recorded_socp_fixtures()
            .into_iter()
            .find(|fixture| fixture["previous"] == "center")
            .unwrap();
        let mut memo = ThresholdSocpMemo::new();
        let mut outcomes = Vec::new();
        for (accept, scales, hits) in [
            (geometric, &[1.0][..], 0),
            (refuse, &[1.0, 2.0][..], 1),
            (second, &[1.0, 2.0][..], 3),
            (geometric, &[1.0][..], 4),
            (refuse, &[1.0, 2.0][..], 6),
        ] {
            let outcome = call(&mut memo, &control, accept);
            assert_eq!(
                outcome,
                call(&mut ThresholdSocpMemo::disabled(), &control, accept)
            );
            // A refused center leads on to the proposed centers, each with its own check.
            assert_eq!((outcome.1.as_slice(), memo.hits), (scales, hits));
            assert!(outcome.2 >= scales.len());
            outcomes.push(outcome.0);
        }
        assert!(matches!(&outcomes[0], Ok(Some(_))));
        assert!(matches!(&outcomes[1], Err(detail) if detail.contains("; retry scale=2: ")));
        assert_eq!(outcomes[3], outcomes[0]);
        assert_eq!(outcomes[4], outcomes[1]);
        // The accepted retry's center is its own raw answer restored to physical units.
        let mut solver = ThresholdSocp::recorded(&control).rescaled(2.0).solver();
        solver.solve();
        let restored = solver
            .solution
            .x
            .iter()
            .map(|value| (value * 2.0).to_bits());
        assert_eq!(outcomes[2], Ok(Some(restored.collect_vec())));
        assert_ne!(outcomes[2], outcomes[0]);
    }

    #[test]
    fn maximal_overlap_candidates_include_cliques_whose_pairs_are_already_covered() {
        let existing: ExistingThresholds = (0..9).map(EsurfaceID::from).collect();
        let center = LoopMomenta::from_iter([ThreeMomentum::new(F(0.0), F(0.0), F(0.0))]);
        // X,Y,Z have a common region. Two small balls in each pair's exclusive region
        // produce the larger overlaps XYuv, XZwx, YZyz, while XYZ remains maximal too.
        let larger = [[0, 1, 3, 4], [0, 2, 5, 6], [1, 2, 7, 8]];
        let result = OverlapStructure {
            existing_esurfaces: existing.clone(),
            overlap_groups: larger
                .map(|members| OverlapGroup {
                    existing_esurfaces: members.into_iter().map(ExistingEsurfaceId::from).collect(),
                    complement: vec![],
                    center: center.clone(),
                })
                .to_vec(),
        };
        let mut pairs = EsurfacePairs::new_empty(existing.len());
        for members in larger {
            for (left, right) in members
                .into_iter()
                .map(ExistingEsurfaceId::from)
                .tuple_combinations()
            {
                if !pairs.pair_exists((left, right)) {
                    pairs.insert((left, right));
                    pairs.has_pair_with[usize::from(left)].push(right);
                    pairs.has_pair_with[usize::from(right)].push(left);
                }
            }
        }
        let central = (0..3).map(ExistingEsurfaceId::from).collect_vec();
        assert!(
            central
                .iter()
                .tuple_combinations()
                .all(|(&left, &right)| { is_subset_of_result(&[left, right], &result) })
        );
        assert_eq!(
            pairs.construct_possible_subsets_of_len(&existing, 3, &result),
            BTreeSet::from([central]),
        );
    }

    #[test]
    fn same_size_overlap_candidates_are_listed_in_lexicographic_order() {
        let existing: ExistingThresholds = (0..8).map(EsurfaceID::from).collect();
        let center = LoopMomenta::from_iter([ThreeMomentum::new(F(0.0), F(0.0), F(0.0))]);
        let mut pairs = EsurfacePairs::new_empty(existing.len());
        // Triangles {0,4,6}, {1,3,5} and {3,5,6}, and the pairs {0,2}, {2,7} and {4,7}, in an
        // unsorted order with repeated pairs: both orders of {3,5} and the pair {4,6} twice.
        for (left, right) in [
            (6, 5),
            (4, 7),
            (5, 1),
            (3, 6),
            (6, 4),
            (2, 7),
            (5, 3),
            (0, 6),
            (3, 1),
            (4, 0),
            (2, 0),
            (3, 5),
            (4, 6),
        ] {
            let (left, right) = (
                ExistingEsurfaceId::from(left),
                ExistingEsurfaceId::from(right),
            );
            pairs.insert((left, right));
            pairs.has_pair_with[usize::from(left)].push(right);
            pairs.has_pair_with[usize::from(right)].push(left);
        }
        let candidates = |size, groups: &[&[usize]]| {
            let result = OverlapStructure {
                existing_esurfaces: existing.clone(),
                overlap_groups: groups
                    .iter()
                    .map(|members| OverlapGroup {
                        existing_esurfaces: members
                            .iter()
                            .copied()
                            .map(ExistingEsurfaceId::from)
                            .collect(),
                        complement: vec![],
                        center: center.clone(),
                    })
                    .collect(),
            };
            pairs
                .construct_possible_subsets_of_len(&existing, size, &result)
                .into_iter()
                .map(|candidate| candidate.into_iter().map(usize::from).collect_vec())
                .collect_vec()
        };
        let triangles: [&[usize]; 3] = [&[0, 4, 6], &[1, 3, 5], &[3, 5, 6]];
        assert_eq!(candidates(3, &[]), triangles);
        // Pairs inside an accepted group are not candidates; the others keep their order.
        assert_eq!(candidates(2, &triangles), [[0, 2], [2, 7], [4, 7]]);
        assert_eq!(
            candidates(2, &triangles[..1]),
            [
                [0, 2],
                [1, 3],
                [1, 5],
                [2, 7],
                [3, 5],
                [3, 6],
                [4, 7],
                [5, 6]
            ]
        );
    }

    /// One-loop triangle `a -> b -> c -> a` with an external leg at each vertex. Cutting the
    /// edges at `c` gives the two-energy threshold `|k + p_b| + |k - p_a| < p_c^0`, a spheroid
    /// with foci `-p_b` and `p_a` in the loop momentum `k` of `a -> b`.
    fn triangle_graph() -> Graph {
        dot!(digraph spheroid_triangle {
            graph [projector=1]
            ext [style=invis]
            edge [num=1 mass=0]
            node [num=1]
            ext->a:0 [particle=H id=0]
            ext->b:1 [particle=H id=1]
            ext->c:2 [particle=H id=2]
            a->b [particle=H id=3 lmb_id=0]
            b->c [particle=H id=4]
            c->a [particle=H id=5]
        })
        .unwrap()
    }

    /// Nearly spherical threshold instances of [`triangle_graph`], one per center, each placed by
    /// its own external momenta: foci `center ∓ (FOCAL_HALF_DISTANCE, 0, 0)` and bound `2`.
    struct SpheroidThresholds {
        graph: Graph,
        lmbs: TiVec<LmbIndex, LoopMomentumBasis>,
        subspace: SubspaceData,
        thresholds: EsurfaceCollection,
        kinematics: Vec<OverlapKinematics>,
        settings: RuntimeSettings,
    }

    impl SpheroidThresholds {
        const FOCAL_HALF_DISTANCE: f64 = 0.05;

        fn new(centers: &[[f64; 3]]) -> Self {
            Self::with_focal_half_distance(centers, Self::FOCAL_HALF_DISTANCE)
        }

        /// Threshold instances with foci `center ∓ (half, 0, 0)` and bound `2`.
        fn with_focal_half_distance(centers: &[[f64; 3]], half: f64) -> Self {
            test_initialise().unwrap();
            let graph = triangle_graph();
            let lmbs = ti_vec![graph.loop_momentum_basis.clone()];
            let subspace = SubspaceData::new_from_parent_basis_edges(
                &[graph.loop_momentum_basis.loop_edges[LoopIndex(0)]],
                &graph.full_filter(),
                LmbIndex::from(0),
                &graph,
                &lmbs,
            )
            .unwrap();
            let kinematics = centers
                .iter()
                .map(|&[x, y, z]| {
                    let bound = 2.0;
                    // p_a and -p_b are the foci; p_c balances them.
                    let p_a = [x + half, y, z];
                    let p_b = [half - x, -y, -z];
                    let external_momenta = graph
                        .loop_momentum_basis
                        .ext_edges
                        .iter()
                        .map(|edge| {
                            let (energy, [px, py, pz]) = match edge.0 {
                                0 => (-bound, p_a),
                                1 => (0.0, p_b),
                                2 => (bound, [0, 1, 2].map(|axis| -p_a[axis] - p_b[axis])),
                                _ => unreachable!("the triangle has three external legs"),
                            };
                            FourMomentum::from_args(F(energy), F(px), F(py), F(pz))
                        })
                        .collect();
                    OverlapKinematics {
                        loop_moms: LoopMomenta::from_iter([ThreeMomentum::new(
                            F(0.0),
                            F(0.0),
                            F(0.0),
                        )]),
                        external_momenta,
                        edge_masses: None,
                    }
                })
                .collect_vec();
            let thresholds: EsurfaceCollection = centers
                .iter()
                .map(|_| Esurface {
                    energies: vec![EdgeIndex::from(4), EdgeIndex::from(5)],
                    external_shift: vec![(EdgeIndex::from(2), -1)],
                    vertex_set: VertexSet::dummy(),
                })
                .collect::<Vec<_>>()
                .into();
            Self {
                graph,
                lmbs,
                subspace,
                thresholds,
                kinematics,
                settings: RuntimeSettings::default(),
            }
        }

        fn input(&self) -> OverlapInput<'_> {
            OverlapInput {
                graph: &self.graph,
                settings: &self.settings,
                subspace: &self.subspace,
                threshold_subspaces: None,
                lmbs: &self.lmbs,
                thresholds: &self.thresholds,
                edge_masses: self.graph.underlying.new_edgevec(|_, _, _| F(0.0)),
                surface_kinematics: Some(&self.kinematics),
            }
        }

        fn existing(&self) -> ExistingThresholds {
            self.thresholds.keys().collect()
        }
    }

    fn threshold_data<'a>(
        input: &'a OverlapInput<'a>,
        existing: &'a ExistingThresholds,
        kinematics: &'a OverlapKinematics,
    ) -> ThresholdData<'a> {
        ThresholdData {
            overlap_input: input,
            existing_esurfaces: existing,
            loop_moms: &kinematics.loop_moms,
            external_momenta: &kinematics.external_momenta,
        }
    }

    /// The general search as it stood before decisions were shared, certified or skipped: after
    /// the global checks, `center` answers every request afresh, in the same deterministic order.
    fn reference_overlap(
        existing: &ExistingThresholds,
        mut center: impl FnMut(&[ExistingEsurfaceId]) -> Result<Option<LoopMomenta<F<f64>>>>,
    ) -> Result<OverlapStructure> {
        let mut res = OverlapStructure {
            overlap_groups: vec![],
            existing_esurfaces: existing.clone(),
        };
        let all = existing.iter_enumerated().map(|(id, _)| id).collect_vec();
        let group = |members: Vec<ExistingEsurfaceId>, center| OverlapGroup {
            existing_esurfaces: members,
            center,
            complement: vec![],
        };
        if let Some(found) = center(&all)? {
            res.overlap_groups.push(group(all, found));
            res.fill_in_complements();
            return Ok(res);
        }
        let mut pairs = EsurfacePairs::new_empty(existing.len());
        for (left, right) in all.iter().copied().tuple_combinations() {
            if center(&[left, right])?.is_some() {
                pairs.insert((left, right));
                pairs.has_pair_with[usize::from(left)].push(right);
                pairs.has_pair_with[usize::from(right)].push(left);
            }
        }
        for &member in &all {
            if pairs.has_no_overlap(member) {
                let found = center(&[member])?.ok_or_else(|| eyre!("no center of {member:?}"))?;
                res.overlap_groups.push(group(vec![member], found));
            }
        }
        let largest = pairs.has_pair_with.iter().map(Vec::len).max().unwrap_or(0);
        for size in (2..=largest + 1).rev() {
            for subset in pairs.construct_possible_subsets_of_len(existing, size, &res) {
                if let Some(found) = center(&subset)? {
                    res.overlap_groups.push(group(subset, found));
                }
            }
        }
        res.fill_in_complements();
        Ok(res)
    }

    /// Members, complements and center bits of every group, in order.
    type GroupBits = Vec<(Vec<usize>, Vec<usize>, Vec<u64>)>;

    fn group_bits(structure: &OverlapStructure) -> GroupBits {
        let members = |ids: &[ExistingEsurfaceId]| ids.iter().copied().map(usize::from).collect();
        structure
            .overlap_groups
            .iter()
            .map(|group| {
                let center = group.center.iter().flat_map(|momentum| {
                    [momentum.px.0, momentum.py.0, momentum.pz.0].map(f64::to_bits)
                });
                (
                    members(&group.existing_esurfaces),
                    members(&group.complement),
                    center.collect(),
                )
            })
            .collect()
    }

    /// A search and the reference on the same data: their groups and the Clarabel solves each ran.
    struct ShadowComparison {
        reference: GroupBits,
        reference_solves: usize,
        search: GroupBits,
        search_solves: usize,
        certified_pairs: usize,
        reused_centers: usize,
    }

    /// Runs the reference and the search after the global checks, with an optional subset whose
    /// decision both are told is absent, as a numerically inconsistent oracle would.
    fn shadow_compare(
        thresholds: &SpheroidThresholds,
        false_negative: Option<&[usize]>,
    ) -> ShadowComparison {
        let input = thresholds.input();
        let existing = thresholds.existing();
        let data = threshold_data(&input, &existing, &thresholds.kinematics[0]);
        let false_negative = false_negative.map(|members| {
            members
                .iter()
                .copied()
                .map(ExistingEsurfaceId::from)
                .collect_vec()
        });
        let mut fresh = ThresholdSocpMemo::disabled();
        let reference = reference_overlap(&existing, |members| {
            if false_negative.as_deref() == Some(members) {
                return Ok(None);
            }
            fresh.find_center(&data, members, false, None)
        })
        .unwrap();
        let mut search = OverlapSearch::new(data);
        if let Some(members) = false_negative {
            search.centers.insert(members, None);
        }
        let result = search.maximal_overlap().unwrap();
        ShadowComparison {
            reference: group_bits(&reference),
            reference_solves: fresh.fresh_solves,
            search: group_bits(&result),
            search_solves: search.memo.fresh_solves,
            certified_pairs: search.certified_pairs,
            reused_centers: search.reused_centers,
        }
    }

    /// The members of each group.
    fn members_of(groups: &GroupBits) -> Vec<Vec<usize>> {
        groups
            .iter()
            .map(|(members, _, _)| members.clone())
            .collect()
    }

    /// Ball-like spheroids: triples {1,3,5} and {0,8,11} with common interiors, overlapping pairs
    /// {2,4} and {6,10}, and isolated 7 and 9, all other pairs far apart.
    const INTERLEAVED_CLUSTERS: [[f64; 3]; 12] = [
        [10.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [20.0, 0.0, 0.0],
        [0.6, 0.0, 0.0],
        [21.5, 0.0, 0.0],
        [0.3, 0.5, 0.0],
        [30.0, 0.0, 0.0],
        [40.0, 0.0, 0.0],
        [10.6, 0.0, 0.0],
        [50.0, 0.0, 0.0],
        [31.5, 0.0, 0.0],
        [10.3, 0.5, 0.0],
    ];

    #[test]
    fn spheroid_fixture_places_each_threshold_at_its_center() {
        let thresholds = SpheroidThresholds::new(&INTERLEAVED_CLUSTERS);
        let input = thresholds.input();
        for (index, center) in INTERLEAVED_CLUSTERS.iter().enumerate() {
            let surface = ti_vec![EsurfaceID(index)];
            let point = |offset: f64| {
                LoopMomenta::from_iter([ThreeMomentum::new(
                    F(center[0] + offset),
                    F(center[1]),
                    F(center[2]),
                )])
            };
            let kinematics = &thresholds.kinematics[index];
            let inside = |offset| {
                check_global_center(
                    &input,
                    &surface,
                    &point(offset),
                    &kinematics.loop_moms,
                    &kinematics.external_momenta,
                )
            };
            assert!(
                inside(0.0) && inside(0.9) && inside(-0.9),
                "instance {index}"
            );
            assert!(!inside(1.1) && !inside(-1.1), "instance {index}");
        }
    }

    /// `ThresholdSocp::constraint_matrix` assembles the same CSC arrays as Clarabel's dense
    /// conversion, bit for bit, including dropped signed zeros and repeated values.
    #[test]
    fn constraint_matrix_matches_the_dense_conversion_bitwise() {
        let thresholds = SpheroidThresholds::new(&INTERLEAVED_CLUSTERS);
        let input = thresholds.input();
        let existing = thresholds.existing();
        let data = threshold_data(&input, &existing, &thresholds.kinematics[0]);
        let mut problems = recorded_socp_fixtures()
            .iter()
            .map(ThresholdSocp::recorded)
            .collect_vec();
        let all = existing.iter_enumerated().map(|(id, _)| id).collect_vec();
        for members in [&all[..], &all[..2], &all[3..4]] {
            for scale in [1.0, 2.0] {
                problems.push(data.problem(members, false, scale).unwrap());
            }
        }
        let mut signed = problems[0].clone();
        signed.a[1][0] = -0.0;
        signed.a[2][1] = f64::MIN_POSITIVE;
        problems.push(signed);
        for problem in &problems {
            let direct = problem.constraint_matrix();
            let dense = CscMatrix::from(&problem.a);
            assert_eq!((direct.m, direct.n), (dense.m, dense.n));
            assert_eq!(direct.colptr, dense.colptr);
            assert_eq!(direct.rowval, dense.rowval);
            assert_eq!(
                direct
                    .nzval
                    .iter()
                    .map(|value| value.to_bits())
                    .collect_vec(),
                dense
                    .nzval
                    .iter()
                    .map(|value| value.to_bits())
                    .collect_vec()
            );
        }
    }

    /// Shadow comparison of the certificate asked before a pair's solve with the complete
    /// solve: across separations from overlapping through tangency to far apart, in several
    /// directions, no certified pair has a center or an error in the complete solve.
    #[test]
    fn certified_pairs_have_no_center_in_the_complete_solve() {
        let distances = [
            0.0, 1.0, 1.9, 1.99, 1.999, 2.0, 2.001, 2.01, 2.1, 2.5, 3.0, 5.0, 20.0,
        ];
        let directions = [
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.6, 0.0, 0.8],
            [-0.48, 0.6, 0.64],
        ];
        let (mut certified, mut discrepancies, mut pairs) = (0, 0, 0);
        for direction in directions {
            let centers = iter::once([3.0, -2.0, 1.0])
                .chain(
                    distances
                        .iter()
                        .map(|distance| direction.map(|component| component * distance))
                        .map(|offset| [3.0 + offset[0], -2.0 + offset[1], 1.0 + offset[2]]),
                )
                .collect_vec();
            let thresholds = SpheroidThresholds::new(&centers);
            let input = thresholds.input();
            let existing = thresholds.existing();
            let data = threshold_data(&input, &existing, &thresholds.kinematics[0]);
            let e_cm = thresholds.settings.kinematics.e_cm;
            for other in 1..centers.len() {
                let pair = [ExistingEsurfaceId::from(0), ExistingEsurfaceId::from(other)];
                pairs += 1;
                let complete = find_center(
                    &input,
                    &pair,
                    &existing,
                    data.loop_moms,
                    data.external_momenta,
                    false,
                );
                let problem = data.problem(&pair, false, 1.0).unwrap();
                if problem.supporting_plane_separated_pair(e_cm).is_some() {
                    certified += 1;
                    if !matches!(complete, Ok(None)) {
                        discrepancies += 1;
                    }
                }
            }
        }
        assert_eq!(discrepancies, 0);
        // Every pair at least `2.1` apart is certified.
        assert!(
            certified >= 5 * directions.len(),
            "{certified} of {pairs} pairs certified"
        );
    }

    /// Early separation certification declines extreme scales where binary64 squared norms in the
    /// physical center check would underflow, keeping the complete solve authoritative.
    #[test]
    fn early_pair_certification_declines_extreme_underflow_scales() {
        let mut thresholds = SpheroidThresholds::new(&[[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]]);
        let tiny = 2.0_f64.powi(-600);
        thresholds.settings.kinematics.e_cm *= tiny;
        for kinematics in &mut thresholds.kinematics {
            for momentum in &mut kinematics.loop_moms.0 {
                momentum.px = F(momentum.px.0 * tiny);
                momentum.py = F(momentum.py.0 * tiny);
                momentum.pz = F(momentum.pz.0 * tiny);
            }
            for external in kinematics.external_momenta.iter_mut() {
                external.temporal.value = F(external.temporal.value.0 * tiny);
                external.spatial.px = F(external.spatial.px.0 * tiny);
                external.spatial.py = F(external.spatial.py.0 * tiny);
                external.spatial.pz = F(external.spatial.pz.0 * tiny);
            }
        }
        let input = thresholds.input();
        let existing = thresholds.existing();
        let data = threshold_data(&input, &existing, &thresholds.kinematics[0]);
        let pair = [ExistingEsurfaceId::from(0), ExistingEsurfaceId::from(1)];
        let problem = data.problem(&pair, false, 1.0).unwrap();
        assert!(!problem.in_normal_square_domain(thresholds.settings.kinematics.e_cm));

        let mut search = OverlapSearch::new(data);
        let pair_decision = search.pair_center(pair[0], pair[1]).unwrap();
        assert_eq!(search.certified_pairs, 0);
        let complete = find_center(
            &input,
            &pair,
            &existing,
            data.loop_moms,
            data.external_momenta,
            false,
        )
        .unwrap();
        assert_eq!(pair_decision, complete);
    }

    /// Pair memoization and pre-solve pair certification match the reference bitwise on the
    /// interleaved clusters while skipping all certified disjoint pairs and repeated pair solves.
    /// Prints the solve counts and the wall time of both.
    #[test]
    fn pair_memo_and_certificates_match_the_reference_with_fewer_solves() {
        let thresholds = SpheroidThresholds::new(&INTERLEAVED_CLUSTERS);
        let comparison = shadow_compare(&thresholds, None);
        assert_eq!(comparison.search, comparison.reference);
        assert_eq!(
            members_of(&comparison.search),
            [
                vec![7],
                vec![9],
                vec![0, 8, 11],
                vec![1, 3, 5],
                vec![2, 4],
                vec![6, 10]
            ]
        );
        // The eight pairs within the clusters overlap; the other 58 are certified disjoint.
        assert_eq!(comparison.certified_pairs, 58);
        // The reference solves the failed all-member problem, the 66 pairs, the two isolated
        // surfaces, both triples and again the two kept pairs (73 solves). The search skips all
        // 58 certified pairs and reuses the two kept pairs in the size-two round (13 solves).
        assert_eq!(comparison.search_solves, 13);
        assert_eq!(comparison.reused_centers, 2);
        assert!(
            comparison.reference_solves >= 73,
            "{} reference solves",
            comparison.reference_solves
        );

        let input = thresholds.input();
        let existing = thresholds.existing();
        let data = threshold_data(&input, &existing, &thresholds.kinematics[0]);
        let repeats = 20;
        let start = Instant::now();
        for _ in 0..repeats {
            let mut fresh = ThresholdSocpMemo::disabled();
            reference_overlap(&existing, |members| {
                fresh.find_center(&data, members, false, None)
            })
            .unwrap();
        }
        let reference_time = start.elapsed() / repeats;
        let start = Instant::now();
        for _ in 0..repeats {
            OverlapSearch::new(data).maximal_overlap().unwrap();
        }
        let search_time = start.elapsed() / repeats;
        println!(
            "interleaved clusters: reference {} Clarabel solves in {reference_time:?}, search {} solves in {search_time:?} per search",
            comparison.reference_solves, comparison.search_solves
        );
        // The cost of one pair decision either way: the certificate asked before any solve,
        // and the complete solve.
        let e_cm = thresholds.settings.kinematics.e_cm;
        let pairs = existing
            .iter_enumerated()
            .map(|(id, _)| id)
            .tuple_combinations()
            .map(|(left, right)| [left, right])
            .collect_vec();
        let start = Instant::now();
        for pair in &pairs {
            let problem = data.problem(pair, false, 1.0).unwrap();
            problem.supporting_plane_separated_pair(e_cm);
        }
        let certificate_time = start.elapsed() / pairs.len() as u32;
        let start = Instant::now();
        for pair in &pairs {
            ThresholdSocpMemo::disabled()
                .find_center(&data, pair, false, None)
                .unwrap();
        }
        let solve_time = start.elapsed() / pairs.len() as u32;
        println!(
            "interleaved clusters: {certificate_time:?} per pair certificate, {solve_time:?} per pair solve"
        );
    }

    /// Pairwise overlapping spheroids without a common point, and a far one. The component of
    /// the three has no center, so the general search decides, reusing every decision it repeats.
    #[test]
    fn components_without_a_center_fall_back_to_the_general_search() {
        let side = 1.9;
        let thresholds = SpheroidThresholds::new(&[
            [0.0, 0.0, 0.0],
            [side, 0.0, 0.0],
            [side / 2.0, side * 3.0_f64.sqrt() / 2.0, 0.0],
            [30.0, 0.0, 0.0],
        ]);
        let comparison = shadow_compare(&thresholds, None);
        assert_eq!(comparison.search, comparison.reference);
        assert_eq!(
            members_of(&comparison.search),
            [vec![3], vec![0, 1], vec![0, 2], vec![1, 2]]
        );
        assert_eq!(comparison.certified_pairs, 3);
        // All-member, the far surface, the failed triple and its three pairs, each once.
        assert_eq!(comparison.search_solves, 6);
        // The reference repeats the triple's pairs and adds the three certified ones.
        assert!(comparison.reference_solves >= 12);
        // The size-two round reuses the three overlapping pairs decided in the pair table.
        assert_eq!(comparison.reused_centers, 3);
    }

    /// A chain whose ends are certified disjoint is not a union of cliques: the general search
    /// decides it alone.
    #[test]
    fn components_with_separated_members_fall_back_to_the_general_search() {
        let thresholds =
            SpheroidThresholds::new(&[[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [3.0, 0.0, 0.0]]);
        let comparison = shadow_compare(&thresholds, None);
        assert_eq!(comparison.search, comparison.reference);
        assert_eq!(members_of(&comparison.search), [vec![0, 1], vec![1, 2]]);
        assert_eq!(comparison.certified_pairs, 1);
        assert_eq!(comparison.search_solves, 3);
    }

    /// Two disjoint surfaces: the failed all-member problem is the only pair problem, so the pair
    /// table reuses its decision.
    #[test]
    fn a_failed_all_member_pair_answers_the_pair_table() {
        let thresholds = SpheroidThresholds::new(&[[0.0, 0.0, 0.0], [5.0, 0.0, 0.0]]);
        let comparison = shadow_compare(&thresholds, None);
        assert_eq!(comparison.search, comparison.reference);
        assert_eq!(members_of(&comparison.search), [vec![0], vec![1]]);
        assert_eq!(comparison.certified_pairs, 0);
        assert_eq!(comparison.search_solves + 1, comparison.reference_solves);
        assert_eq!(comparison.reused_centers, 1);
    }

    /// Even when a numerically inconsistent oracle misses the overlap of a pair inside a cluster,
    /// Candidate A + pair certification preserves the exact reference groups and decisions.
    #[test]
    fn pair_memo_preserves_reference_under_inconsistent_pair_decision() {
        let thresholds = SpheroidThresholds::new(&[
            [0.0, 0.0, 0.0],
            [0.6, 0.0, 0.0],
            [0.3, 0.5, 0.0],
            [30.0, 0.0, 0.0],
        ]);
        let consistent = shadow_compare(&thresholds, None);
        assert_eq!(consistent.search, consistent.reference);
        assert_eq!(members_of(&consistent.search), [vec![3], vec![0, 1, 2]]);
        let inconsistent = shadow_compare(&thresholds, Some(&[0, 1]));
        assert_eq!(inconsistent.search, inconsistent.reference);
        assert_eq!(
            members_of(&inconsistent.search),
            [vec![3], vec![0, 2], vec![1, 2]]
        );
    }

    /// Four massless propagators between two vertices. Every loop momentum flows through the
    /// non-basis edge 4, so a threshold on it alone is a ball in one active loop momentum,
    /// placed by the fixed inactive ones.
    fn parallel_propagators_graph() -> Graph {
        dot!(digraph partitioned_centers {
            graph [projector=1]
            ext [style=invis]
            edge [num=1 mass=0]
            node [num=1]
            ext->a:0 [particle=H id=0]
            a->b [particle=H id=1 lmb_id=0]
            b->a [particle=H id=2 lmb_id=2]
            a->b [particle=H id=3 lmb_id=1]
            b->a [particle=H id=4]
            ext->b:1 [particle=H id=5]
        })
        .unwrap()
    }

    #[test]
    fn overlap_partitions_remap_complements_and_keep_instance_kinematics() {
        test_initialise().unwrap();
        let graph = parallel_propagators_graph();
        let lmbs = ti_vec![graph.loop_momentum_basis.clone()];
        let subspaces = [LoopIndex(0), LoopIndex(1)].map(|index| {
            SubspaceData::new_from_parent_basis_edges(
                &[graph.loop_momentum_basis.loop_edges[index]],
                &graph.full_filter(),
                LmbIndex::from(0),
                &graph,
                &lmbs,
            )
            .unwrap()
        });
        let common = SubspaceData::union_in_common_parent(subspaces.iter(), &graph, &lmbs).unwrap();
        let support = graph
            .iter_loop_edges()
            .map(|(_, edge, _)| edge)
            .find(|edge| !graph.loop_momentum_basis.loop_edges.contains(edge))
            .unwrap();
        let external = graph.loop_momentum_basis.ext_edges[ExternalIndex(0)];
        let thresholds: EsurfaceCollection = (0..4)
            .map(|_| Esurface {
                energies: vec![support],
                external_shift: vec![(external, -1)],
                vertex_set: VertexSet::dummy(),
            })
            .collect::<Vec<_>>()
            .into();
        let threshold_subspaces = [0, 1, 0, 1].map(|index| subspaces[index].clone());
        let masses = graph.underlying.new_edgevec(|_, _, _| F(0.0));
        let externals: ExternalFourMomenta<_> = [
            FourMomentum::from_args(F(1.0), F(0.0), F(0.0), F(0.0)),
            FourMomentum::from_args(F(-1.0), F(0.0), F(0.0), F(0.0)),
        ]
        .into_iter()
        .collect();
        let mut kinematics = (0..4)
            .map(|index| {
                let mut loop_moms = LoopMomenta::from_iter(
                    (0..3).map(|_| ThreeMomentum::new(F(0.0), F(0.0), F(0.0))),
                );
                loop_moms[LoopIndex(2)].px = F(10.0 * (index + 1) as f64);
                OverlapKinematics {
                    loop_moms,
                    external_momenta: externals.clone(),
                    edge_masses: None,
                }
            })
            .collect_vec();
        let mut member_masses = masses.clone();
        member_masses[support] = F(0.5);
        kinematics[0].edge_masses = Some(member_masses);
        let settings = RuntimeSettings::default();
        let input = OverlapInput {
            graph: &graph,
            settings: &settings,
            subspace: &common,
            threshold_subspaces: Some(&threshold_subspaces),
            lmbs: &lmbs,
            thresholds: &thresholds,
            edge_masses: masses.clone(),
            surface_kinematics: Some(&kinematics),
        };
        let existing: ExistingThresholds = thresholds.keys().collect();
        let rotation = Rotation::new(RotationMethod::Identity);
        let automatic = find_maximal_overlap(
            &input,
            &existing,
            &kinematics[0].loop_moms,
            &externals,
            &rotation,
        )
        .unwrap();
        let labelled = find_maximal_overlap_with_group_ids(
            &input,
            &existing,
            &[Some(0), Some(1), Some(0), Some(1)],
            &kinematics[0].loop_moms,
            &externals,
            &rotation,
        )
        .unwrap();
        let conflict = find_maximal_overlap_with_group_ids(
            &input,
            &existing,
            &[Some(0); 4],
            &kinematics[0].loop_moms,
            &externals,
            &rotation,
        )
        .unwrap_err()
        .to_string();
        assert!(conflict.contains("group_id=0"));
        for member in 0..4 {
            assert!(conflict.contains(&format!("E-surface instance {member}:")));
        }
        for overlap in [&automatic, &labelled] {
            assert_eq!(overlap.overlap_groups.len(), 4);
            // Partitions keep the order of their first surfaces, and each lists its isolated
            // surfaces in ascending order.
            assert_eq!(
                overlap
                    .overlap_groups
                    .iter()
                    .map(|group| usize::from(group.existing_esurfaces[0]))
                    .collect_vec(),
                [0, 2, 1, 3]
            );
            for group in &overlap.overlap_groups {
                assert_eq!(group.existing_esurfaces.len(), 1);
                let member = usize::from(group.existing_esurfaces[0]);
                assert_eq!(
                    group.complement,
                    vec![ExistingEsurfaceId::from((member + 2) % 4)]
                );
                assert!(check_global_center(
                    &input,
                    &ti_vec![EsurfaceID(member)],
                    &group.center,
                    &kinematics[member].loop_moms,
                    &externals
                ));
                assert!(group.center.hyper_radius_squared(None) > F(1.0));
            }
        }
        let first = automatic
            .overlap_groups
            .iter()
            .find(|group| group.existing_esurfaces == vec![ExistingEsurfaceId::from(0)])
            .unwrap();
        let mut outside_massive_surface = first.center.clone();
        outside_massive_surface[LoopIndex(0)].px += F(0.95);
        assert!(!check_global_center(
            &input,
            &ti_vec![EsurfaceID(0)],
            &outside_massive_surface,
            &kinematics[0].loop_moms,
            &externals
        ));

        let mut forced_settings = settings.clone();
        forced_settings
            .subtraction
            .overlap_settings
            .force_global_center = Some(
            first
                .center
                .iter()
                .map(|momentum| [momentum.px.0, momentum.py.0, momentum.pz.0])
                .collect(),
        );
        // Other independent groups may have different external data; they must not participate
        // in validating this group's configured center.
        kinematics[1].external_momenta[ExternalIndex(0)]
            .temporal
            .value = F(2.0);
        let forced_input = OverlapInput {
            graph: &graph,
            settings: &forced_settings,
            subspace: &common,
            threshold_subspaces: Some(&threshold_subspaces),
            lmbs: &lmbs,
            thresholds: &thresholds,
            edge_masses: masses,
            surface_kinematics: Some(&kinematics),
        };
        assert!(
            find_maximal_overlap(
                &forced_input,
                &ti_vec![EsurfaceID(0)],
                &kinematics[0].loop_moms,
                &externals,
                &rotation
            )
            .is_ok()
        );
    }

    /// Single-energy balls `|q_4| < 1` of [`parallel_propagators_graph`] in its first loop
    /// momentum, each placed in the `k_0` plane by its fixed `k_2`.
    struct BallThresholds {
        graph: Graph,
        lmbs: TiVec<LmbIndex, LoopMomentumBasis>,
        subspace: SubspaceData,
        thresholds: EsurfaceCollection,
        kinematics: Vec<OverlapKinematics>,
        externals: ExternalFourMomenta<F<f64>>,
        settings: RuntimeSettings,
    }

    impl BallThresholds {
        fn new(positions: &[[f64; 2]]) -> Self {
            test_initialise().unwrap();
            let graph = parallel_propagators_graph();
            let lmbs = ti_vec![graph.loop_momentum_basis.clone()];
            let subspace = SubspaceData::new_from_parent_basis_edges(
                &[graph.loop_momentum_basis.loop_edges[LoopIndex(0)]],
                &graph.full_filter(),
                LmbIndex::from(0),
                &graph,
                &lmbs,
            )
            .unwrap();
            let support = graph
                .iter_loop_edges()
                .map(|(_, edge, _)| edge)
                .find(|edge| !graph.loop_momentum_basis.loop_edges.contains(edge))
                .unwrap();
            let external = graph.loop_momentum_basis.ext_edges[ExternalIndex(0)];
            let externals: ExternalFourMomenta<_> = [
                FourMomentum::from_args(F(1.0), F(0.0), F(0.0), F(0.0)),
                FourMomentum::from_args(F(-1.0), F(0.0), F(0.0), F(0.0)),
            ]
            .into_iter()
            .collect();
            let kinematics = positions
                .iter()
                .map(|&[x, y]| {
                    let mut loop_moms = LoopMomenta::from_iter(
                        (0..3).map(|_| ThreeMomentum::new(F(0.0), F(0.0), F(0.0))),
                    );
                    loop_moms[LoopIndex(2)] = ThreeMomentum::new(F(x), F(y), F(0.0));
                    OverlapKinematics {
                        loop_moms,
                        external_momenta: externals.clone(),
                        edge_masses: None,
                    }
                })
                .collect_vec();
            let thresholds: EsurfaceCollection = positions
                .iter()
                .map(|_| Esurface {
                    energies: vec![support],
                    external_shift: vec![(external, -1)],
                    vertex_set: VertexSet::dummy(),
                })
                .collect::<Vec<_>>()
                .into();
            Self {
                graph,
                lmbs,
                subspace,
                thresholds,
                kinematics,
                externals,
                settings: RuntimeSettings::default(),
            }
        }

        fn input(&self) -> OverlapInput<'_> {
            OverlapInput {
                graph: &self.graph,
                settings: &self.settings,
                subspace: &self.subspace,
                threshold_subspaces: None,
                lmbs: &self.lmbs,
                thresholds: &self.thresholds,
                edge_masses: self.graph.underlying.new_edgevec(|_, _, _| F(0.0)),
                surface_kinematics: Some(&self.kinematics),
            }
        }
    }

    /// Unit balls in the active loop momentum: triples {1,3,5} and {0,8,11} with common
    /// interiors, overlapping pairs {2,4} and {6,10}, and isolated balls 7 and 9. Every call
    /// returns the same groups with bitwise equal centers in the same order: isolated surfaces,
    /// then each size in lexicographic order. No supporting plane applies to single energies,
    /// so the general search decides, and agrees with the reference.
    #[test]
    fn equal_size_overlap_groups_keep_lexicographic_order_and_centers_across_calls() {
        let balls = BallThresholds::new(&INTERLEAVED_CLUSTERS.map(|[x, y, _]| [x, y]));
        let input = balls.input();
        let existing: ExistingThresholds = balls.thresholds.keys().collect();
        let rotation = Rotation::new(RotationMethod::Identity);
        let sample = &balls.kinematics[0].loop_moms;
        let solve = || {
            group_bits(
                &find_maximal_overlap(&input, &existing, sample, &balls.externals, &rotation)
                    .unwrap(),
            )
        };
        let first = solve();
        assert_eq!(
            members_of(&first),
            [
                vec![7],
                vec![9],
                vec![0, 8, 11],
                vec![1, 3, 5],
                vec![2, 4],
                vec![6, 10]
            ]
        );
        let data = threshold_data(&input, &existing, &balls.kinematics[0]);
        let reference = reference_overlap(&existing, |members| {
            find_center(
                &input,
                members,
                &existing,
                data.loop_moms,
                data.external_momenta,
                false,
            )
        })
        .unwrap();
        assert_eq!(group_bits(&reference), first);
        for group in &reference.overlap_groups {
            let surfaces = data.surfaces(&group.existing_esurfaces);
            assert!(check_global_center(
                &input,
                &surfaces,
                &group.center,
                sample,
                &balls.externals
            ));
        }
        // Neither the groups nor their order may depend on state that varies between calls.
        for _ in 0..32 {
            assert_eq!(solve(), first);
        }
    }

    /// Unit balls 0 and 1 overlap, and 2 and 3 are the same ball under two labels. The pairs of 3
    /// pose the problems of the pairs of 2, and the size-two round asks for the pair table's
    /// decisions again. Reusing them leaves every group, complement, center and order of the
    /// reference, also in concurrent searches.
    #[test]
    fn overlap_search_reuses_identical_problems_across_labels_without_changing_groups() {
        let balls = BallThresholds::new(&[[0.0, 0.0], [0.6, 0.0], [10.0, 0.0], [10.0, 0.0]]);
        let input = balls.input();
        let existing: ExistingThresholds = balls.thresholds.keys().collect();
        let data = threshold_data(&input, &existing, &balls.kinematics[0]);
        let mut fresh = ThresholdSocpMemo::disabled();
        let reference = group_bits(
            &reference_overlap(&existing, |members| {
                fresh.find_center(&data, members, false, None)
            })
            .unwrap(),
        );
        assert_eq!(members_of(&reference), [vec![0, 1], vec![2, 3]]);
        let mut search = OverlapSearch::new(data);
        assert_eq!(group_bits(&search.maximal_overlap().unwrap()), reference);
        // Pairs (0, 2) and (0, 3), and (1, 2) and (1, 3), pose identical problems, and both kept
        // pairs are decided once.
        assert!(search.memo.hits >= 2, "{} reused answers", search.memo.hits);
        assert_eq!(search.reused_centers, 2);
        assert!(search.memo.entries.len() <= ThresholdSocpMemo::CAPACITY);
        assert!(search.memo.fresh_solves + search.memo.hits + 2 <= fresh.fresh_solves);
        // Production searches own their state and agree with each other on every thread.
        let rotation = Rotation::new(RotationMethod::Identity);
        let sample = &balls.kinematics[0].loop_moms;
        let concurrent = thread::scope(|scope| {
            let searches = (0..4)
                .map(|_| {
                    scope.spawn(|| {
                        group_bits(
                            &find_maximal_overlap(
                                &input,
                                &existing,
                                sample,
                                &balls.externals,
                                &rotation,
                            )
                            .unwrap(),
                        )
                    })
                })
                .collect_vec();
            searches
                .into_iter()
                .map(|search| search.join().unwrap())
                .collect_vec()
        });
        assert!(concurrent.iter().all(|groups| *groups == reference));
    }

    #[test]
    fn global_center_check_preserves_fixed_complement_for_multidimensional_subspace() {
        test_initialise().unwrap();
        let graph: Graph = dot!(digraph subspace_center {
            graph [projector=1]
            ext [style=invis]
            edge [num=1 mass=0]
            node [num=1]
            ext->v1:0 [particle=H id=0]
            v1->v2 [particle=H id=1 lmb_id=0]
            v2->v1 [particle=H id=2 lmb_id=1]
            v1->v2 [particle=H id=3 lmb_id=2]
            v2->v1 [particle=H id=4]
            ext->v2:1 [particle=H id=5]
        })
        .unwrap();

        assert_eq!(graph.loop_momentum_basis.loop_edges.len(), 3);
        let all_lmbs = ti_vec![graph.loop_momentum_basis.clone()];

        let mut parallel_edges_only: SuBitGraph = graph.empty_subgraph();
        for active_loop_index in [LoopIndex(0), LoopIndex(1)] {
            let active_loop_edge = graph.loop_momentum_basis.loop_edges[active_loop_index];
            parallel_edges_only.union_with(&graph.get_edge_subgraph(active_loop_edge));
        }
        let parallel_edge_subspace = SubspaceData::new_with_user_selected_lmb(
            parallel_edges_only,
            LmbIndex::from(0),
            &graph,
            &all_lmbs,
        )
        .unwrap();
        assert_eq!(
            parallel_edge_subspace.loopcount(),
            1,
            "two graph-parallel defining edges without their spanning support contain only one independent loop"
        );

        let raised_graph: Graph = dot!(digraph raised_signature_subspace {
            graph [projector=1]
            ext [style=invis]
            edge [num=1 mass=0]
            node [num=1]
            ext->a [particle=H id=0]
            a->b [particle=H id=1 lmb_id=0]
            b->c [particle=H id=2]
            c->a [particle=H id=3]
            ext->c [particle=H id=4]
        })
        .unwrap();
        let raised_group = raised_graph
            .get_raised_edge_groups()
            .into_iter()
            .find(|group| group.len() >= 2)
            .expect("test graph must contain a raised equal-signature edge group");
        assert!(raised_group.iter().tuple_windows().all(|(left, right)| {
            raised_graph.loop_momentum_basis.edge_signatures[*left]
                .equality_up_to_sign(&raised_graph.loop_momentum_basis.edge_signatures[*right])
        }));
        let mut raised_subgraph: SuBitGraph = raised_graph.empty_subgraph();
        for &edge in &raised_group {
            raised_subgraph.union_with(&raised_graph.get_edge_subgraph(edge));
        }
        let raised_lmbs = ti_vec![raised_graph.loop_momentum_basis.clone()];
        let raised_edges_only = SubspaceData::new_with_user_selected_lmb(
            raised_subgraph.clone(),
            LmbIndex::from(0),
            &raised_graph,
            &raised_lmbs,
        )
        .unwrap();
        assert_eq!(
            raised_edges_only.loopcount(),
            0,
            "a chain of raised equal-signature edges is not multiple independent loops"
        );

        let support_edge = raised_graph
            .iter_loop_edges()
            .map(|(_, edge, _)| edge)
            .find(|edge| !raised_group.contains(edge))
            .expect("test graph must contain the support edge closing the loop");
        raised_subgraph.union_with(&raised_graph.get_edge_subgraph(support_edge));
        let raised_cycle = SubspaceData::new_with_user_selected_lmb(
            raised_subgraph,
            LmbIndex::from(0),
            &raised_graph,
            &raised_lmbs,
        )
        .unwrap();
        assert_eq!(
            raised_cycle.loopcount(),
            1,
            "raised equal-signature edges must be counted by topology, not once per edge"
        );

        // Include the parent LMB spanning-tree support. Two graph-parallel
        // defining edges alone contain only one independent cycle.
        let mut subgraph = graph.loop_momentum_basis.tree.clone();
        for active_loop_index in [LoopIndex(0), LoopIndex(1)] {
            let active_loop_edge = graph.loop_momentum_basis.loop_edges[active_loop_index];
            subgraph.union_with(&graph.get_edge_subgraph(active_loop_edge));
        }
        let subspace = SubspaceData::new_with_user_selected_lmb(
            subgraph.clone(),
            LmbIndex::from(0),
            &graph,
            &all_lmbs,
        )
        .unwrap();
        assert_eq!(subspace.loopcount(), 2);

        let radial_surface = Esurface {
            energies: vec![graph.loop_momentum_basis.loop_edges[LoopIndex(0)]],
            external_shift: vec![(EdgeIndex::from(0), -1)],
            vertex_set: VertexSet::dummy(),
        };
        assert!(radial_surface.has_radial_dependence_in_subspace(&subspace, &all_lmbs, &graph,));
        let zero_loop_momenta = LoopMomenta::from_iter([
            ThreeMomentum::new(F(0.0), F(0.0), F(0.0)),
            ThreeMomentum::new(F(0.0), F(0.0), F(0.0)),
            ThreeMomentum::new(F(0.0), F(0.0), F(0.0)),
        ]);
        let classify_radial_surface = |energy| {
            let external_momenta = ExternalFourMomenta::from_iter([
                FourMomentum::from_args(F(energy), F(10.0), F(0.0), F(0.0)),
                FourMomentum::from_args(F(-energy), F(-10.0), F(0.0), F(0.0)),
            ]);
            radial_surface
                .classify_existence_subspace(
                    &zero_loop_momenta,
                    &external_momenta,
                    &subspace,
                    &all_lmbs,
                    &graph,
                    &graph.underlying.new_edgevec(|_, _, _| F(0.0)),
                    &F(10.0),
                    &F(crate::utils::DEFAULT_ESURFACE_EXISTENCE_THRESHOLD),
                )
                .unwrap()
        };
        assert!(matches!(
            classify_radial_surface(11.0),
            EsurfaceExistence::Existing { .. }
        ));
        assert!(matches!(
            classify_radial_surface(10.0),
            EsurfaceExistence::Pinched { .. }
        ));
        assert!(matches!(
            classify_radial_surface(9.0),
            EsurfaceExistence::NonExisting { .. }
        ));

        let complement_edge = graph.loop_momentum_basis.loop_edges[LoopIndex(2)];
        let thresholds: crate::cff::esurface::EsurfaceCollection = vec![Esurface {
            energies: vec![complement_edge],
            external_shift: vec![(EdgeIndex::from(0), -1)],
            vertex_set: VertexSet::dummy(),
        }]
        .into();
        assert!(
            !thresholds[EsurfaceID::from(0)]
                .has_radial_dependence_in_subspace(&subspace, &all_lmbs, &graph,)
        );
        let masses = graph.underlying.new_edgevec(|_, _, _| F(0.0));
        let settings = RuntimeSettings::default();
        let overlap_input = OverlapInput {
            graph: &graph,
            settings: &settings,
            subspace: &subspace,
            threshold_subspaces: None,
            lmbs: &all_lmbs,
            thresholds: &thresholds,
            edge_masses: masses,
            surface_kinematics: None,
        };

        let external_momenta = ExternalFourMomenta::from_iter([
            FourMomentum::from_args(F(1.0), F(0.0), F(0.0), F(0.0)),
            FourMomentum::from_args(F(-1.0), F(0.0), F(0.0), F(0.0)),
        ]);
        let center = LoopMomenta::from_iter([
            ThreeMomentum::new(F(0.0), F(0.0), F(0.0)),
            ThreeMomentum::new(F(0.0), F(0.0), F(0.0)),
            ThreeMomentum::new(F(0.0), F(0.0), F(0.0)),
        ]);
        let sampled_momenta = LoopMomenta::from_iter([
            ThreeMomentum::new(F(0.0), F(0.0), F(0.0)),
            ThreeMomentum::new(F(0.0), F(0.0), F(0.0)),
            ThreeMomentum::new(F(2.0), F(0.0), F(0.0)),
        ]);

        let origin_value = overlap_input.thresholds[EsurfaceID::from(0)].compute_from_momenta(
            subspace.get_lmb(&all_lmbs),
            &overlap_input.edge_masses,
            &center,
            &external_momenta,
        );
        assert!(origin_value < F(0.0));
        assert!(!check_global_center(
            &overlap_input,
            &ti_vec![EsurfaceID::from(0)],
            &center,
            &sampled_momenta,
            &external_momenta,
        ));
        assert!(check_global_center(
            &overlap_input,
            &ti_vec![EsurfaceID::from(0)],
            &center,
            &center,
            &external_momenta,
        ));

        let full_parent_subspace = SubspaceData::new_with_user_selected_lmb(
            graph.full_filter(),
            LmbIndex::from(0),
            &graph,
            &all_lmbs,
        )
        .unwrap();
        let common_subspace = SubspaceData::union_in_common_parent(
            [&subspace, &full_parent_subspace],
            &graph,
            &all_lmbs,
        )
        .unwrap();
        // The same supergraph geometry is deliberately presented twice as distinct projected
        // E-surface instances, each retaining its own fixed complement.
        let projected_thresholds: crate::cff::esurface::EsurfaceCollection = vec![
            thresholds[EsurfaceID::from(0)].clone(),
            thresholds[EsurfaceID::from(0)].clone(),
        ]
        .into();
        let projected_subspaces: TiVec<EsurfaceID, _> =
            ti_vec![subspace.clone(), full_parent_subspace];
        let projected_input = OverlapInput {
            graph: &graph,
            settings: &settings,
            subspace: &common_subspace,
            threshold_subspaces: Some(&projected_subspaces.raw),
            lmbs: &all_lmbs,
            thresholds: &projected_thresholds,
            edge_masses: overlap_input.edge_masses.clone(),
            surface_kinematics: overlap_input.surface_kinematics,
        };
        assert!(!check_global_center(
            &projected_input,
            &ti_vec![EsurfaceID::from(0)],
            &center,
            &sampled_momenta,
            &external_momenta,
        ));
        assert!(check_global_center(
            &projected_input,
            &ti_vec![EsurfaceID::from(1)],
            &center,
            &sampled_momenta,
            &external_momenta,
        ));

        let forced_center_coordinates = vec![[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]];
        let identity_frame_center =
            LoopMomenta::from_iter(forced_center_coordinates.iter().map(|coordinates| {
                ThreeMomentum::new(F(coordinates[0]), F(coordinates[1]), F(coordinates[2]))
            }));
        let probe_rotation = Rotation::new(RotationMethod::Pi2Z);
        let expected_probe_center = identity_frame_center.rotate(&probe_rotation);
        let mut expected_subspace_probe_center = expected_probe_center.clone();
        for loop_index in (0..expected_subspace_probe_center.len()).map(LoopIndex::from) {
            if !subspace.contains_loop_index(loop_index) {
                expected_subspace_probe_center[loop_index] =
                    ThreeMomentum::new(F(0.0), F(0.0), F(0.0));
            }
        }
        let mut forced_settings = RuntimeSettings::default();
        forced_settings
            .subtraction
            .overlap_settings
            .force_global_center = Some(forced_center_coordinates.clone());
        let forced_overlap_input = OverlapInput {
            graph: &graph,
            settings: &forced_settings,
            subspace: &subspace,
            threshold_subspaces: None,
            lmbs: &all_lmbs,
            thresholds: &thresholds,
            edge_masses: overlap_input.edge_masses.clone(),
            surface_kinematics: overlap_input.surface_kinematics,
        };

        let forced_overlap = find_maximal_overlap(
            &forced_overlap_input,
            &ti_vec![EsurfaceID::from(0)],
            &center,
            &external_momenta,
            &probe_rotation,
        )
        .unwrap();
        assert_eq!(forced_overlap.overlap_groups.len(), 1);
        assert_eq!(
            forced_overlap.overlap_groups[0].center, expected_subspace_probe_center,
            "an identity-frame forced center must be rotated exactly once and projected onto the active subspace"
        );

        let alternate_lmb = graph
            .generate_loop_momentum_bases()
            .into_iter()
            .find(|lmb| lmb.loop_edges != graph.loop_momentum_basis.loop_edges)
            .expect("test graph must admit a non-default parent LMB");
        let alternate_lmbs = ti_vec![graph.loop_momentum_basis.clone(), alternate_lmb];
        let full_subspace = SubspaceData::new_with_user_selected_lmb(
            graph.full_filter(),
            LmbIndex::from(1),
            &graph,
            &alternate_lmbs,
        )
        .unwrap();
        let empty_thresholds: EsurfaceCollection = Vec::new().into();
        let alternate_overlap_input = OverlapInput {
            graph: &graph,
            settings: &forced_settings,
            subspace: &full_subspace,
            threshold_subspaces: None,
            lmbs: &alternate_lmbs,
            thresholds: &empty_thresholds,
            edge_masses: overlap_input.edge_masses.clone(),
            surface_kinematics: overlap_input.surface_kinematics,
        };
        let rotated_external_spatial = external_momenta
            .iter()
            .map(|momentum| momentum.spatial)
            .collect();
        let expected_alternate_lmb_center = expected_probe_center.lmb_transform(
            &graph.loop_momentum_basis,
            full_subspace.get_lmb(&alternate_lmbs),
            &rotated_external_spatial,
        );
        let alternate_overlap = find_maximal_overlap(
            &alternate_overlap_input,
            &ti_vec![],
            &center,
            &external_momenta,
            &probe_rotation,
        )
        .unwrap();
        assert_eq!(
            alternate_overlap.overlap_groups[0].center, expected_alternate_lmb_center,
            "a forced center must be transformed from the graph LMB into the selected parent LMB after its single probe rotation"
        );

        let proper_alternate_subspace = SubspaceData::new_with_user_selected_lmb(
            subgraph,
            LmbIndex::from(1),
            &graph,
            &alternate_lmbs,
        )
        .expect("the non-default parent LMB must support the same proper two-loop subspace");
        assert_eq!(proper_alternate_subspace.loopcount(), 2);
        let affine_external_momenta = ExternalFourMomenta::from_iter([
            FourMomentum::from_args(F(5.0), F(1.0), F(2.0), F(3.0)),
            FourMomentum::from_args(F(-5.0), F(-1.0), F(-2.0), F(-3.0)),
        ]);
        let affine_external_spatial = affine_external_momenta
            .iter()
            .map(|momentum| momentum.spatial)
            .collect();
        let unprojected_affine_center = identity_frame_center.lmb_transform(
            &graph.loop_momentum_basis,
            proper_alternate_subspace.get_lmb(&alternate_lmbs),
            &affine_external_spatial,
        );
        assert!(
            unprojected_affine_center
                .iter_enumerated()
                .any(|(loop_index, momentum)| {
                    !proper_alternate_subspace.contains_loop_index(loop_index)
                        && momentum.norm_squared() > F(0.0)
                }),
            "the fixture must exercise an affine LMB transform with a nonzero inactive component"
        );
        let mut expected_projected_affine_center = unprojected_affine_center.clone();
        for loop_index in (0..expected_projected_affine_center.len()).map(LoopIndex::from) {
            if !proper_alternate_subspace.contains_loop_index(loop_index) {
                expected_projected_affine_center[loop_index] =
                    ThreeMomentum::new(F(0.0), F(0.0), F(0.0));
            }
        }
        let mut affine_forced_settings = RuntimeSettings::default();
        affine_forced_settings
            .subtraction
            .overlap_settings
            .force_global_center = Some(forced_center_coordinates);
        let affine_overlap_input = OverlapInput {
            graph: &graph,
            settings: &affine_forced_settings,
            subspace: &proper_alternate_subspace,
            threshold_subspaces: None,
            lmbs: &alternate_lmbs,
            thresholds: &empty_thresholds,
            edge_masses: overlap_input.edge_masses.clone(),
            surface_kinematics: overlap_input.surface_kinematics,
        };
        let affine_overlap = find_maximal_overlap(
            &affine_overlap_input,
            &ti_vec![],
            &sampled_momenta,
            &affine_external_momenta,
            &Rotation::new(RotationMethod::Identity),
        )
        .unwrap();
        assert_eq!(
            affine_overlap.overlap_groups[0].center, expected_projected_affine_center,
            "an affine parent-LMB transform must not displace the fixed complement of a forced subspace center"
        );

        let support_edge = [1, 2, 3, 4]
            .into_iter()
            .map(EdgeIndex::from)
            .find(|edge| !graph.loop_momentum_basis.loop_edges.contains(edge))
            .unwrap();
        let covariant_thresholds = vec![Esurface {
            energies: vec![
                graph.loop_momentum_basis.loop_edges[LoopIndex(0)],
                support_edge,
            ],
            external_shift: vec![(EdgeIndex::from(0), -1)],
            vertex_set: VertexSet::dummy(),
        }]
        .into();
        let covariant_overlap_input = OverlapInput {
            graph: &graph,
            settings: &settings,
            subspace: &subspace,
            threshold_subspaces: None,
            lmbs: &all_lmbs,
            thresholds: &covariant_thresholds,
            edge_masses: overlap_input.edge_masses.clone(),
            surface_kinematics: overlap_input.surface_kinematics,
        };
        let covariant_loop_momenta = LoopMomenta::from_iter([
            ThreeMomentum::new(F(0.3), F(-0.4), F(0.5)),
            ThreeMomentum::new(F(-0.2), F(0.7), F(0.1)),
            ThreeMomentum::new(F(0.6), F(-0.8), F(0.9)),
        ]);
        let covariant_externals = ExternalFourMomenta::from_iter([
            FourMomentum::from_args(F(20.0), F(6.0), F(8.0), F(0.0)),
            FourMomentum::from_args(F(-20.0), F(-6.0), F(-8.0), F(0.0)),
        ]);
        let existing = ti_vec![EsurfaceID::from(0)];
        let identity_center = find_center(
            &covariant_overlap_input,
            &[ExistingEsurfaceId::from(0)],
            &existing,
            &covariant_loop_momenta,
            &covariant_externals,
            false,
        )
        .unwrap()
        .unwrap();
        assert!(check_global_center(
            &covariant_overlap_input,
            &existing,
            &identity_center,
            &covariant_loop_momenta,
            &covariant_externals,
        ));

        for rotation_method in [
            RotationMethod::Identity,
            RotationMethod::Pi2X,
            RotationMethod::Pi2Y,
            RotationMethod::Pi2Z,
            RotationMethod::EulerAngles(0.1, 0.2, 0.3),
        ] {
            let stability_rotation = Rotation::new(rotation_method);
            let rotated_loop_momenta = covariant_loop_momenta.rotate(&stability_rotation);
            let rotated_externals = covariant_externals
                .iter()
                .map(|momentum| FourMomentum {
                    temporal: momentum.temporal,
                    spatial: momentum.spatial.rotate(&stability_rotation),
                })
                .collect();
            let rotated_center = find_center(
                &covariant_overlap_input,
                &[ExistingEsurfaceId::from(0)],
                &existing,
                &rotated_loop_momenta,
                &rotated_externals,
                false,
            )
            .unwrap()
            .unwrap();
            let expected_rotated_center = identity_center.rotate(&stability_rotation);

            for (actual, expected) in rotated_center.iter().zip(expected_rotated_center.iter()) {
                for (actual_component, expected_component) in actual.into_iter().zip(expected) {
                    assert!(
                        (actual_component.0 - expected_component.0).abs() < 1.0e-8,
                        "solver-derived center is not covariant under stability rotation {rotation_method}: actual={actual_component}, expected={expected_component}"
                    );
                }
            }
            assert!(
                check_global_center(
                    &covariant_overlap_input,
                    &existing,
                    &rotated_center,
                    &rotated_loop_momenta,
                    &rotated_externals,
                ),
                "solver-derived center is not strictly interior after stability rotation {rotation_method}",
            );
        }
    }

    /// The single overlap group of `fixture` with `edge_masses` on the two threshold energies.
    fn spheroid_center(fixture: &SpheroidThresholds, mass: f64) -> LoopMomenta<F<f64>> {
        let input = OverlapInput {
            edge_masses: fixture.graph.underlying.new_edgevec(|_, edge, _| {
                if [4, 5].contains(&edge.0) {
                    F(mass)
                } else {
                    F(0.0)
                }
            }),
            ..fixture.input()
        };
        assert!(input.settings.subtraction.overlap_settings.try_origin);
        let existing = fixture.existing();
        let kinematics = &fixture.kinematics[0];
        let overlap = find_maximal_overlap(
            &input,
            &existing,
            &kinematics.loop_moms,
            &kinematics.external_momenta,
            &Rotation::new(RotationMethod::Identity),
        )
        .unwrap();
        let [group] = overlap.overlap_groups.as_slice() else {
            panic!("a single surface has one group: {overlap:?}");
        };
        assert!(check_global_center(
            &input,
            &existing,
            &group.center,
            &kinematics.loop_moms,
            &kinematics.external_momenta,
        ));
        group.center.clone()
    }

    #[test]
    fn origin_on_a_massless_focus_falls_back_to_the_focal_midpoint() {
        let half = SpheroidThresholds::FOCAL_HALF_DISTANCE;
        // Foci at the origin and at (2 half, 0, 0): the origin is inside, on a soft singularity.
        let fixture = SpheroidThresholds::new(&[[half, 0.0, 0.0]]);
        let existing = fixture.existing();
        let kinematics = &fixture.kinematics[0];
        let origin: LoopMomenta<F<f64>> =
            LoopMomenta::from_iter([ThreeMomentum::new(F(0.0), F(0.0), F(0.0))]);
        assert!(check_global_center(
            &fixture.input(),
            &existing,
            &origin,
            &kinematics.loop_moms,
            &kinematics.external_momenta,
        ));
        assert!(center_is_on_massless_focus(
            &fixture.input(),
            &existing,
            &origin,
            &kinematics.loop_moms,
            &kinematics.external_momenta,
        ));

        let center = spheroid_center(&fixture, 0.0);
        assert_eq!(
            center[LoopIndex(0)],
            ThreeMomentum::new(F(half), F(0.0), F(0.0))
        );
        assert!(!center_is_on_massless_focus(
            &fixture.input(),
            &existing,
            &center,
            &kinematics.loop_moms,
            &kinematics.external_momenta,
        ));
    }

    #[test]
    fn origin_away_from_massless_foci_or_on_a_massive_focus_stays_the_center() {
        let half = SpheroidThresholds::FOCAL_HALF_DISTANCE;
        let origin = ThreeMomentum::new(F(0.0), F(0.0), F(0.0));
        // Massive energies have no soft singularity at their focus.
        let on_focus = SpheroidThresholds::new(&[[half, 0.0, 0.0]]);
        assert_eq!(spheroid_center(&on_focus, 0.5)[LoopIndex(0)], origin);
        // The origin strictly between two massless foci is accepted as before.
        let between_foci = SpheroidThresholds::new(&[[0.25 * half, 0.0, 0.0]]);
        assert_eq!(spheroid_center(&between_foci, 0.0)[LoopIndex(0)], origin);
    }

    /// The coincident massless foci of `2|k - c| < E` are the deepest point of the surface, where
    /// the SOCP lands. The search must move its center off the focus, keep it strictly inside, and
    /// still rotate it with the kinematics.
    #[test]
    fn socp_center_on_coincident_massless_foci_moves_inside() {
        let focus = [0.3, 0.0, 0.0];
        let fixture = SpheroidThresholds::with_focal_half_distance(&[focus], 0.0);
        let input = fixture.input();
        let existing = fixture.existing();
        let members = existing.iter_enumerated().map(|(id, _)| id).collect_vec();
        let kinematics = &fixture.kinematics[0];
        let focus = ThreeMomentum::new(F(focus[0]), F(focus[1]), F(focus[2]));
        let on_focus = |center: &LoopMomenta<F<f64>>, kinematics: &OverlapKinematics| {
            center_is_on_massless_focus(
                &input,
                &existing,
                center,
                &kinematics.loop_moms,
                &kinematics.external_momenta,
            )
        };
        assert!(on_focus(&LoopMomenta::from_iter([focus]), kinematics));
        let search = |kinematics: &OverlapKinematics| {
            let center = find_center(
                &input,
                &members,
                &existing,
                &kinematics.loop_moms,
                &kinematics.external_momenta,
                false,
            )
            .unwrap()
            .expect("2|k - c| < 2 has an interior");
            assert!(check_global_center(
                &input,
                &existing,
                &center,
                &kinematics.loop_moms,
                &kinematics.external_momenta,
            ));
            assert!(!on_focus(&center, kinematics), "{center}");
            center
        };
        let center = search(kinematics);
        // Half the margin 2 over the two energies, away from the focus.
        assert!(
            ((center[LoopIndex(0)] - focus).norm().0 - 0.5).abs() < 1.0e-12,
            "{center}"
        );

        for rotation_method in [
            RotationMethod::Pi2Y,
            RotationMethod::EulerAngles(0.1, 0.2, 0.3),
        ] {
            let rotation = Rotation::new(rotation_method);
            let rotated = OverlapKinematics {
                loop_moms: kinematics.loop_moms.rotate(&rotation),
                external_momenta: kinematics
                    .external_momenta
                    .iter()
                    .map(|momentum| FourMomentum {
                        temporal: momentum.temporal,
                        spatial: momentum.spatial.rotate(&rotation),
                    })
                    .collect(),
                edge_masses: None,
            };
            let rotated_fixture = SpheroidThresholds {
                kinematics: vec![rotated.clone()],
                ..SpheroidThresholds::with_focal_half_distance(&[[0.0; 3]], 0.0)
            };
            let rotated_input = rotated_fixture.input();
            let rotated_center = find_center(
                &rotated_input,
                &members,
                &existing,
                &rotated.loop_moms,
                &rotated.external_momenta,
                false,
            )
            .unwrap()
            .unwrap();
            let expected = center[LoopIndex(0)].rotate(&rotation);
            assert!(
                (rotated_center[LoopIndex(0)] - expected).norm().0 < 1.0e-8,
                "{rotation_method}: {rotated_center} != {expected}"
            );
        }
    }

    /// The two-loop sunrise `a -> b` with the beams `p_1 = (1, 0, 0, 0.6)` and
    /// `p_2 = (1, 0, 0, -0.6)` entering at `a`. Cutting its three massless edges gives
    /// `|k_1| + |k_2| + |k_1 + k_2| < 2`, whose foci `k_1 = 0`, `k_2 = 0` and `k_1 + k_2 = 0` of
    /// independent loop momenta all meet at its deepest point, the origin. No step of a single
    /// loop momentum leaves them all: the center must move both, still rotating with the
    /// kinematics.
    #[test]
    fn coincident_foci_of_independent_loop_momenta_move_together() {
        test_initialise().unwrap();
        let graph: Graph = dot!(digraph sunrise_beams {
            graph [projector=1]
            ext [style=invis]
            edge [num=1 mass=0]
            node [num=1]
            ext->a:0 [particle=H id=0]
            ext->a:1 [particle=H id=1]
            ext->b:2 [particle=H id=2]
            a->b [particle=H id=3 lmb_id=0]
            a->b [particle=H id=4 lmb_id=1]
            a->b [particle=H id=5]
        })
        .unwrap();
        let lmbs = ti_vec![graph.loop_momentum_basis.clone()];
        let subspace = SubspaceData::new_from_parent_basis_edges(
            &[LoopIndex(0), LoopIndex(1)].map(|index| graph.loop_momentum_basis.loop_edges[index]),
            &graph.full_filter(),
            LmbIndex::from(0),
            &graph,
            &lmbs,
        )
        .unwrap();
        assert_eq!(subspace.loopcount(), 2);
        let thresholds: EsurfaceCollection = vec![Esurface {
            energies: [3, 4, 5].map(EdgeIndex::from).to_vec(),
            external_shift: vec![(EdgeIndex::from(0), -1), (EdgeIndex::from(1), -1)],
            vertex_set: VertexSet::dummy(),
        }]
        .into();
        let settings = RuntimeSettings::default();
        let input = OverlapInput {
            graph: &graph,
            settings: &settings,
            subspace: &subspace,
            threshold_subspaces: None,
            lmbs: &lmbs,
            thresholds: &thresholds,
            edge_masses: graph.underlying.new_edgevec(|_, _, _| F(0.0)),
            surface_kinematics: None,
        };
        let existing = thresholds.keys().collect::<ExistingThresholds>();
        let zero = || ThreeMomentum::new(F(0.0), F(0.0), F(0.0));
        let origin = LoopMomenta::from_iter([zero(), zero()]);
        let beams = |rotation: &Rotation| -> ExternalFourMomenta<F<f64>> {
            graph
                .loop_momentum_basis
                .ext_edges
                .iter()
                .map(|edge| {
                    let (energy, beam) = match edge.0 {
                        0 => (1.0, 0.6),
                        1 => (1.0, -0.6),
                        2 => (-2.0, 0.0),
                        _ => unreachable!("the sunrise has three external legs"),
                    };
                    let beam = ThreeMomentum::new(F(0.0), F(0.0), F(beam)).rotate(rotation);
                    FourMomentum::from_args(F(energy), beam.px, beam.py, beam.pz)
                })
                .collect()
        };
        let externals = beams(&Rotation::new(RotationMethod::Identity));
        assert!(check_global_center(
            &input, &existing, &origin, &origin, &externals
        ));
        assert!(center_is_on_massless_focus(
            &input, &existing, &origin, &origin, &externals
        ));

        let moved = |externals: &ExternalFourMomenta<F<f64>>| {
            let moved = center_off_massless_focus(&input, &existing, &origin, &origin, externals)
                .expect("the beams give the steps a direction");
            assert!(check_global_center(
                &input, &existing, &moved, &origin, externals
            ));
            assert!(
                !center_is_on_massless_focus(&input, &existing, &moved, &origin, externals),
                "{moved}"
            );
            moved
        };
        let center = moved(&externals);
        // Half the margin 2 over the three energies, split as 1/2 and 1/4 along the first beam.
        let step = 1.0 / 3.0;
        for (momentum, length) in [
            (center[LoopIndex(0)], step / 2.0),
            (center[LoopIndex(1)], step / 4.0),
            (
                center[LoopIndex(0)] + center[LoopIndex(1)],
                3.0 * step / 4.0,
            ),
        ] {
            assert!(
                (momentum - ThreeMomentum::new(F(0.0), F(0.0), F(length)))
                    .norm()
                    .0
                    < 1.0e-15,
                "{center}"
            );
        }

        for rotation_method in [
            RotationMethod::Pi2X,
            RotationMethod::Pi2Y,
            RotationMethod::EulerAngles(0.1, 0.2, 0.3),
        ] {
            let rotation = Rotation::new(rotation_method);
            let rotated = moved(&beams(&rotation));
            let expected = center.rotate(&rotation);
            for (actual, expected) in rotated.iter().zip(expected.iter()) {
                assert!(
                    (*actual - *expected).norm().0 < 1.0e-12,
                    "{rotation_method}: {rotated} != {expected}"
                );
            }
        }
    }
}
