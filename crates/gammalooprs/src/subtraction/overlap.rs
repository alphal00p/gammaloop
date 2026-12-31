use crate::GammaLoopContext;
use crate::cff::esurface::EsurfaceCollection;
use crate::cff::esurface::ExistingEsurfaceId;
use crate::cff::esurface::ExistingEsurfaces;
use crate::cff::esurface::GroupEsurfaceId;
use crate::cff::esurface::{esurface_value_is_strictly_inside, get_representative};
use crate::cff::{EsurfaceID, RaisedEsurfaceData, RaisedEsurfaceId};
use crate::graph::GraphGroupPosition;
use crate::graph::LoopMomentumBasis;
use crate::momentum::ThreeMomentum;
use crate::momentum::sample::ExternalFourMomenta;
use crate::momentum::sample::LoopMomenta;
use crate::momentum::signature::LoopExtSignature;
use crate::settings::RuntimeSettings;
use crate::subtraction::overlap_subspace::OverlapGroup;
use crate::utils::F;
use crate::utils::compute_shift_part;
use ahash::HashMap;
use ahash::HashMapExt;
use ahash::HashSet;
use bincode_trait_derive::Decode;
use bincode_trait_derive::Encode;
use clarabel::algebra::*;
use clarabel::solver::*;
use eyre::{Result, eyre};
use itertools::Itertools;
use linnet::half_edge::involution::EdgeVec;
use spenso::algebra::algebraic_traits::IsZero;
use std::collections::BTreeSet;
use std::fmt::Display;
use typed_index_collections::TiVec;

#[derive(Debug, Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct OverlapStructure {
    pub overlap_groups: Vec<OverlapGroup>,
    pub existing_esurfaces: ExistingEsurfaces,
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

            writeln!(f, "center:\n {}", group.center)?;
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
            existing_esurfaces: ExistingEsurfaces::new(),
        }
    }

    /// The overlap structure of a graph which has only the surfaces of `local_esurface_exists`.
    ///
    /// Groups which differ in foreign surfaces only can become equal or nested. Only the maximal
    /// ones stay, the first of equal ones: their centers cover every surface of the others. A
    /// nested group would keep a finite share where the surfaces that it omits coincide with
    /// surfaces that it covers. The share of the larger group would then depend on the direction
    /// from which these poles are approached, and their residues would not cancel.
    pub(crate) fn localized_to_existing_surfaces(
        &self,
        local_esurface_exists: &TiVec<GroupEsurfaceId, bool>,
    ) -> Self {
        let mut remapped_existing_esurfaces = ExistingEsurfaces::new();
        let mut existing_esurface_map: TiVec<ExistingEsurfaceId, Option<ExistingEsurfaceId>> =
            TiVec::with_capacity(self.existing_esurfaces.len());

        for &group_esurface_id in self.existing_esurfaces.iter() {
            if local_esurface_exists[group_esurface_id] {
                let remapped_existing_esurface_id =
                    ExistingEsurfaceId::from(remapped_existing_esurfaces.len());
                remapped_existing_esurfaces.push(group_esurface_id);
                existing_esurface_map.push(Some(remapped_existing_esurface_id));
            } else {
                existing_esurface_map.push(None);
            }
        }

        let localized_members = self
            .overlap_groups
            .iter()
            .map(|overlap_group| {
                overlap_group
                    .existing_esurfaces
                    .iter()
                    .filter_map(|&existing_esurface_id| existing_esurface_map[existing_esurface_id])
                    .collect::<BTreeSet<_>>()
            })
            .collect_vec();
        let localized_overlap_groups = self
            .overlap_groups
            .iter()
            .zip(&localized_members)
            .enumerate()
            .filter(|&(index, (_, members))| {
                !members.is_empty()
                    && !localized_members.iter().enumerate().any(|(other, others)| {
                        members.is_subset(others) && (members != others || other < index)
                    })
            })
            .map(|(_, (overlap_group, members))| OverlapGroup {
                existing_esurfaces: members.iter().copied().collect(),
                complement: vec![],
                center: overlap_group.center.clone(),
            })
            .collect();

        let mut localized = Self {
            overlap_groups: localized_overlap_groups,
            existing_esurfaces: remapped_existing_esurfaces,
        };
        localized.fill_in_complements();
        localized
    }
}
/// Helper struct to construct the socp problem
struct PropagatorConstraint<'a> {
    /// Graph-group members can share routing while carrying different propagator masses.
    mass: F<f64>,
    signature: &'a LoopExtSignature,
}

impl PropagatorConstraint<'_> {
    fn get_dimension(&self) -> usize {
        let mass_value = if self.mass.is_zero() { 0 } else { 1 };

        3 + mass_value + 1
    }
}

fn extract_center(num_loops: usize, solution: &[f64]) -> LoopMomenta<F<f64>> {
    let len = solution.len();
    let num_loop_vars = 3 * num_loops;

    solution[len - num_loop_vars..]
        .chunks(3)
        .map(|window| {
            ThreeMomentum::new(
                F::from_f64(window[0]),
                F::from_f64(window[1]),
                F::from_f64(window[2]),
            )
        })
        .collect()
}

fn construct_solver(
    overlap_input: &OverlapInput,
    esurfaces_to_consider: &[ExistingEsurfaceId],
    existing_esurfaces: &ExistingEsurfaces,
    external_momenta: &ExternalFourMomenta<F<f64>>,
    verbose: bool,
) -> DefaultSolver {
    let num_loops = overlap_input
        .graph_data
        .first()
        .expect("no graphs passed to overlap")
        .lmb
        .loop_edges
        .len();

    let num_loop_vars = 3 * num_loops;

    // first we study the structure of the problem
    let mut propagator_constraints: Vec<PropagatorConstraint> = Vec::with_capacity(20);

    let mut esurface_constraints: Vec<Vec<usize>> = Vec::with_capacity(esurfaces_to_consider.len());
    let local_esurfaces_to_consider = esurfaces_to_consider
        .iter()
        .flat_map(|existing_esurface_id| {
            let group_esurface_id = existing_esurfaces[*existing_esurface_id];
            overlap_input.group_esurface_map[group_esurface_id]
                .iter_enumerated()
                .filter_map(move |(graph_group_pos, option_raised_esurface_id)| {
                    option_raised_esurface_id.and_then(|raised_esurface_id| {
                        overlap_input.local_esurface_exists[graph_group_pos][group_esurface_id]
                            .then_some((*existing_esurface_id, graph_group_pos, raised_esurface_id))
                    })
                })
        })
        .collect_vec();

    for (_, graph_group_pos, raised_esurface_id) in local_esurfaces_to_consider.iter().copied() {
        let esurface_id = representative_local_esurface_id(
            &overlap_input.graph_data[graph_group_pos],
            raised_esurface_id,
        );

        let esurface = &overlap_input.graph_data[graph_group_pos].esurfaces[esurface_id];
        let lmb = overlap_input.graph_data[graph_group_pos].lmb;
        let edge_masses = &overlap_input.graph_data[graph_group_pos].edge_masses;

        let mut esurface_constraint_indices: Vec<usize> = Vec::with_capacity(6);

        for &edge_id in &esurface.energies {
            let mass = edge_masses[edge_id];
            let signature = &lmb.edge_signatures[edge_id];
            let position = propagator_constraints
                .iter()
                .position(|constraint| constraint.mass == mass && constraint.signature == signature)
                .unwrap_or_else(|| {
                    propagator_constraints.push(PropagatorConstraint { mass, signature });
                    propagator_constraints.len() - 1
                });
            esurface_constraint_indices.push(position);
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

    // quadratic part of the objective function, we don't need this for now
    let p_matrix: CscMatrix<f64> =
        CscMatrix::spalloc((num_primal_variables, num_primal_variables), 0);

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
    for (constraint_index, ((_, graph_group_pos, raised_esurface_id), esurface_constraint)) in
        local_esurfaces_to_consider
            .iter()
            .zip(esurface_constraints.iter())
            .enumerate()
    {
        // Repeated energies share one cone, and each of them counts.
        for prop_index in esurface_constraint {
            a_matrix[constraint_index + 1][*prop_index + propagator_index_offset] += 1.0;
        }
        let esurface_id = representative_local_esurface_id(
            &overlap_input.graph_data[*graph_group_pos],
            *raised_esurface_id,
        );
        let lmb = overlap_input.graph_data[*graph_group_pos].lmb;
        let esurface = &overlap_input.graph_data[*graph_group_pos].esurfaces[esurface_id];

        let shift_part = esurface.compute_shift_part_from_momenta(external_momenta, lmb);
        b_vector[constraint_index + 1] = -shift_part.0;
        a_matrix[constraint_index + 1][0] = -1.0;
    }

    // propagator constraints
    let mut vertical_offset = esurface_constraints.len() + 1;
    for (cone_index, propagator_constraint) in propagator_constraints.iter().enumerate() {
        a_matrix[vertical_offset][propagator_index_offset + cone_index] = -1.0;
        vertical_offset += 1;

        let spatial_shift =
            compute_shift_part(&propagator_constraint.signature.external, external_momenta);

        b_vector[vertical_offset] = spatial_shift.spatial.px.0;
        b_vector[vertical_offset + 1] = spatial_shift.spatial.py.0;
        b_vector[vertical_offset + 2] = spatial_shift.spatial.pz.0;

        for (loop_index, individual_loop_signature) in
            propagator_constraint.signature.internal.iter().enumerate()
        {
            if individual_loop_signature.is_sign() {
                a_matrix[vertical_offset][loop_momentum_offset + 3 * loop_index] =
                    -(*individual_loop_signature as i8) as f64;
                a_matrix[vertical_offset + 1][loop_momentum_offset + 3 * loop_index + 1] =
                    -(*individual_loop_signature as i8) as f64;
                a_matrix[vertical_offset + 2][loop_momentum_offset + 3 * loop_index + 2] =
                    -(*individual_loop_signature as i8) as f64;
            }
        }

        vertical_offset += 3;

        if !propagator_constraint.mass.is_zero() {
            b_vector[vertical_offset] = propagator_constraint.mass.0;
            vertical_offset += 1;
        }
    }

    let a_matrix_sparse = CscMatrix::from(&a_matrix);

    let settings = DefaultSettingsBuilder::default()
        .verbose(verbose)
        .build()
        .unwrap();

    DefaultSolver::new(
        &p_matrix,
        &q_vector,
        &a_matrix_sparse,
        &b_vector,
        &cones,
        settings,
    )
    .unwrap()
}

pub(crate) fn find_center(
    overlap_input: &OverlapInput,
    esurfaces_to_consider: &[ExistingEsurfaceId],
    existing_esurfaces: &ExistingEsurfaces,
    external_momenta: &ExternalFourMomenta<F<f64>>,
    verbose: bool,
) -> Result<Option<LoopMomenta<F<f64>>>> {
    let mut solver = construct_solver(
        overlap_input,
        esurfaces_to_consider,
        existing_esurfaces,
        external_momenta,
        verbose,
    );

    solver.solve();

    crate::debug_tags!(#subtraction, #threshold, #overlap, #socp;
        stage = "threshold_socp_result",
        surfaces = ?esurfaces_to_consider,
        status = ?solver.solution.status,
        iterations = solver.solution.iterations,
        primal_objective = solver.solution.obj_val,
        dual_objective = solver.solution.obj_val_dual,
        primal_residual = solver.solution.r_prim,
        dual_residual = solver.solution.r_dual,
        file.solution = ?solver.solution,
        "finished threshold overlap solve"
    );

    let loop_number = overlap_input
        .graph_data
        .first()
        .expect("no graphs passed to overlap")
        .lmb
        .loop_edges
        .len();

    let group_esurfaces_to_check = esurfaces_to_consider
        .iter()
        .map(|&existing_esurface_id| existing_esurfaces[existing_esurface_id])
        .collect_vec();

    // Even if the solver did not converge, check whether its candidate is still valid.
    let center = extract_center(loop_number, &solver.solution.x);
    if check_center_for_group_esurfaces(
        overlap_input,
        &group_esurfaces_to_check,
        &center,
        external_momenta,
    ) {
        return Ok(Some(center));
    }

    if solver.solution.status == SolverStatus::PrimalInfeasible {
        return Ok(None);
    }

    if verbose {
        println!("{:?}", solver.solution.x);
    }

    Err(eyre!(
        "Threshold overlap solve has no valid interior center or primal-infeasibility certificate: status={:?}, existing_surface_ids={:?}, group_surface_ids={:?}, primal_objective={}, dual_objective={}, primal_residual={}, dual_residual={}, iterations={}",
        solver.solution.status,
        esurfaces_to_consider,
        group_esurfaces_to_check,
        solver.solution.obj_val,
        solver.solution.obj_val_dual,
        solver.solution.r_prim,
        solver.solution.r_dual,
        solver.solution.iterations,
    ))
}

pub struct SingleGraphOverlapData<'a> {
    pub lmb: &'a LoopMomentumBasis,
    pub esurfaces: &'a EsurfaceCollection,
    pub raised_data: &'a RaisedEsurfaceData,
    pub edge_masses: EdgeVec<F<f64>>,
}

pub struct OverlapInput<'a> {
    pub graph_data: TiVec<GraphGroupPosition, SingleGraphOverlapData<'a>>,
    pub settings: &'a RuntimeSettings,
    pub group_esurface_map:
        TiVec<GroupEsurfaceId, TiVec<GraphGroupPosition, Option<RaisedEsurfaceId>>>,
    pub local_esurface_exists: TiVec<GraphGroupPosition, TiVec<GroupEsurfaceId, bool>>,
}

fn representative_local_esurface_id(
    graph_data: &SingleGraphOverlapData,
    raised_esurface_id: RaisedEsurfaceId,
) -> EsurfaceID {
    graph_data.raised_data.raised_groups[raised_esurface_id].esurface_ids[0]
}

fn check_center_for_group_esurfaces(
    overlap_input: &OverlapInput,
    group_esurfaces: &[GroupEsurfaceId],
    center: &LoopMomenta<F<f64>>,
    external_momenta: &ExternalFourMomenta<F<f64>>,
) -> bool {
    group_esurfaces.iter().all(|&group_esurface_id| {
        let mut has_local_esurface = false;

        let all_local_valid = overlap_input.group_esurface_map[group_esurface_id]
            .iter_enumerated()
            .filter_map(|(graph_group_pos, option_raised_esurface_id)| {
                option_raised_esurface_id.and_then(|raised_esurface_id| {
                    overlap_input.local_esurface_exists[graph_group_pos][group_esurface_id]
                        .then_some((graph_group_pos, raised_esurface_id))
                })
            })
            .all(|(graph_group_position, raised_esurface_id)| {
                has_local_esurface = true;
                let esurface_id = representative_local_esurface_id(
                    &overlap_input.graph_data[graph_group_position],
                    raised_esurface_id,
                );
                let esurface =
                    &overlap_input.graph_data[graph_group_position].esurfaces[esurface_id];

                let lmb = overlap_input.graph_data[graph_group_position].lmb;
                let edge_masses = &overlap_input.graph_data[graph_group_position].edge_masses;

                let esurface_val =
                    esurface.compute_from_momenta(lmb, edge_masses, center, external_momenta);

                esurface_value_is_strictly_inside(
                    &esurface_val,
                    &F(overlap_input.settings.kinematics.e_cm),
                )
            });

        has_local_esurface && all_local_valid
    })
}

pub(crate) fn check_global_center(
    overlap_input: &OverlapInput,
    existing_esurfaces: &ExistingEsurfaces,
    center: &LoopMomenta<F<f64>>,
    external_momenta: &ExternalFourMomenta<F<f64>>,
) -> bool {
    let group_esurfaces = existing_esurfaces.iter().copied().collect_vec();
    check_center_for_group_esurfaces(overlap_input, &group_esurfaces, center, external_momenta)
}

/// Runtime overlap failures are returned so the stability machinery can retry at higher precision.
/// Structural generation invariants are still asserted where malformed generated data is unrecoverable.
pub(crate) fn find_maximal_overlap(
    overlap_input: &OverlapInput,
    existing_esurfaces: &ExistingEsurfaces,
    external_momenta: &ExternalFourMomenta<F<f64>>,
) -> Result<OverlapStructure> {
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
        let global_center_f = global_center
            .iter()
            .map(|coordinates| ThreeMomentum {
                px: F(coordinates[0]),
                py: F(coordinates[1]),
                pz: F(coordinates[2]),
            })
            .collect();

        if !settings.subtraction.overlap_settings.check_global_center {
            tracing::warn!(
                "overlap_settings.check_global_center=false is deprecated; forced centers are always validated"
            );
        }

        let is_valid = check_global_center(
            overlap_input,
            existing_esurfaces,
            &global_center_f,
            external_momenta,
        );

        if !is_valid {
            return Err(eyre!(
                "Center provided is not finite and strictly inside all existing esurfaces"
            ));
        }

        let single_group = OverlapGroup {
            existing_esurfaces: all_existing_esurfaces,
            center: global_center_f,
            complement: vec![],
        };
        res.overlap_groups.push(single_group);

        res.fill_in_complements();
        return Ok(res);
    }

    if settings.subtraction.overlap_settings.try_origin {
        let global_loop_count = overlap_input
            .graph_data
            .first()
            .unwrap()
            .lmb
            .loop_edges
            .len();
        let origin = LoopMomenta::from_iter(
            (0..global_loop_count).map(|_| ThreeMomentum::new(F(0.0), F(0.0), F(0.0))),
        );

        let is_valid =
            check_global_center(overlap_input, existing_esurfaces, &origin, external_momenta);

        if is_valid {
            let single_group = OverlapGroup {
                existing_esurfaces: all_existing_esurfaces,
                center: origin,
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

    // first try if all esurfaces have a single center, we explitely seach a center instead of trying the
    // origin. This is because the origin might not be optimal.
    let option_center = find_center(
        overlap_input,
        &all_existing_esurfaces,
        existing_esurfaces,
        external_momenta,
        false,
    )?;

    if let Some(center) = option_center {
        let single_group = OverlapGroup {
            existing_esurfaces: all_existing_esurfaces,
            center,
            complement: vec![],
        };
        res.overlap_groups.push(single_group);
        res.fill_in_complements();
        return Ok(res);
    }

    // If the full intersection is infeasible, create a table of all pairs.
    let esurface_pairs = EsurfacePairs::new(overlap_input, existing_esurfaces, external_momenta)?;

    // if settings.general.debug > 3 {
    //     DEBUG_LOGGER.write("overlap_pairs", &esurface_pairs);
    // }

    let mut num_disconnected_surfaces = 0;

    for (existing_esurface_id, &esurface_id) in existing_esurfaces.iter_enumerated() {
        // if an esurface overlaps with no other esurface, it is part of the maximal overlap structure
        if esurface_pairs.has_no_overlap(existing_esurface_id) {
            let center = find_center(
                overlap_input,
                &[existing_esurface_id],
                existing_esurfaces,
                external_momenta,
                false,
            )?
            .ok_or_else(|| {
                let (graph_group_pos, raised_esurface_id) =
                    get_representative(&overlap_input.group_esurface_map[esurface_id])
                        .expect("overlap corrupted");
                let esurface_id = representative_local_esurface_id(
                    &overlap_input.graph_data[graph_group_pos],
                    raised_esurface_id,
                );

                let esurface = &overlap_input.graph_data[graph_group_pos].esurfaces[esurface_id];

                let mut error_message = String::new();

                error_message.push_str(&format!(
                    "Could not find center of esuface {:?}\n",
                    esurface_id
                ));
                error_message.push_str(&format!("edges: {:?}\n", esurface.energies));

                error_message.push_str(&format!("external shift: {:?}\n", esurface.external_shift));

                error_message.push_str(&format!("External momenta: {:#?}\n", external_momenta));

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

    // if settings.general.debug > 3 {
    //     DEBUG_LOGGER.write("num_disconnected_surfaces", &num_disconnected_surfaces);
    // }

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
        let possible_subsets =
            esurface_pairs.construct_possible_subsets_of_len(existing_esurfaces, subset_size, &res);

        for subset in possible_subsets.iter() {
            let option_center = find_center(
                overlap_input,
                subset,
                existing_esurfaces,
                external_momenta,
                false,
            )?;

            if let Some(center) = option_center {
                res.overlap_groups.push(OverlapGroup {
                    existing_esurfaces: subset.clone(),
                    center,
                    complement: vec![],
                });
            }
        }

        // if settings.general.debug > 3 {
        //     DEBUG_LOGGER.write(
        //         "subset_size_and_num_possible_subsets_and_res",
        //         &(subset_size, possible_subsets.len(), &res),
        //     );
        // }

        subset_size -= 1;
    }

    res.fill_in_complements();
    Ok(res)
}

fn is_subset_of_result(subset: &[ExistingEsurfaceId], result: &OverlapStructure) -> bool {
    result.overlap_groups.iter().any(|group| {
        subset
            .iter()
            .all(|&x| group.existing_esurfaces.contains(&x))
    })
}

#[derive(Debug)]
struct EsurfacePairs {
    data: HashMap<(ExistingEsurfaceId, ExistingEsurfaceId), LoopMomenta<F<f64>>>,
    has_pair_with: Vec<Vec<ExistingEsurfaceId>>,
}

impl EsurfacePairs {
    fn insert(
        &mut self,
        pair: (ExistingEsurfaceId, ExistingEsurfaceId),
        center: LoopMomenta<F<f64>>,
    ) {
        if pair.0 > pair.1 {
            self.data.insert((pair.1, pair.0), center);
        } else {
            self.data.insert(pair, center);
        }
    }

    fn pair_exists(&self, pair: (ExistingEsurfaceId, ExistingEsurfaceId)) -> bool {
        if pair.0 > pair.1 {
            self.data.contains_key(&(pair.1, pair.0))
        } else {
            self.data.contains_key(&pair)
        }
    }

    fn new_empty(num_existing_esurfaces: usize) -> Self {
        let capacity = match num_existing_esurfaces {
            0 => 0,
            1 => 0,
            _ => num_existing_esurfaces * (num_existing_esurfaces - 1) / 2,
        };

        Self {
            data: HashMap::with_capacity(capacity),
            has_pair_with: vec![Vec::with_capacity(num_existing_esurfaces); num_existing_esurfaces],
        }
    }

    fn new(
        overlap_input: &OverlapInput,
        existing_esurfaces: &ExistingEsurfaces,
        external_momenta: &ExternalFourMomenta<F<f64>>,
    ) -> Result<Self> {
        let mut res = Self::new_empty(existing_esurfaces.len());

        let all_existing_esurfaces = existing_esurfaces
            .iter_enumerated()
            .map(|a| a.0)
            .collect_vec();

        for (i, &esurface_id_1) in all_existing_esurfaces.iter().enumerate() {
            for &esurface_id_2 in all_existing_esurfaces.iter().skip(i + 1) {
                let center = find_center(
                    overlap_input,
                    &[esurface_id_1, esurface_id_2],
                    existing_esurfaces,
                    external_momenta,
                    false,
                )?;

                if let Some(center) = center {
                    res.insert((esurface_id_1, esurface_id_2), center);
                    res.has_pair_with[Into::<usize>::into(esurface_id_1)].push(esurface_id_2);
                    res.has_pair_with[Into::<usize>::into(esurface_id_2)].push(esurface_id_1);
                }
            }
        }

        Ok(res)
    }

    fn has_no_overlap(&self, esurface_id: ExistingEsurfaceId) -> bool {
        self.has_pair_with[Into::<usize>::into(esurface_id)].is_empty()
    }

    fn construct_possible_subsets_of_len(
        &self,
        existing_esurfaces: &ExistingEsurfaces,
        subset_len: usize,
        result: &OverlapStructure,
    ) -> HashSet<Vec<ExistingEsurfaceId>> {
        let mut res = HashSet::default();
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
#[allow(dead_code, unused_variables)]
mod tests {
    use super::*;
    use itertools::Itertools;
    use linnet::half_edge::{
        involution::EdgeIndex,
        subgraph::{SuBitGraph, SubSetLike},
    };
    use typed_index_collections::ti_vec;

    use crate::{
        cff::{
            VertexSet,
            esurface::{
                Esurface, EsurfaceExistence, EsurfaceID, RaisedEsurfaceData, RaisedEsurfaceGroup,
                RaisedEsurfaceId,
            },
        },
        graph::LoopMomentumBasis,
        momentum::FourMomentum,
        momentum::sample::LoopIndex,
        momentum::signature::LoopExtSignature,
        settings::RuntimeSettings,
        utils::test_utils::dummy_hedge_graph,
    };

    #[test]
    fn overlap_structure_localizes_to_graph_existing_surfaces() {
        let center = LoopMomenta::from_iter([ThreeMomentum::new(F(0.0), F(0.0), F(0.0))]);
        let overlap = OverlapStructure {
            existing_esurfaces: ti_vec![
                GroupEsurfaceId::from(0),
                GroupEsurfaceId::from(1),
                GroupEsurfaceId::from(2),
            ],
            overlap_groups: vec![
                OverlapGroup {
                    existing_esurfaces: vec![
                        ExistingEsurfaceId::from(0),
                        ExistingEsurfaceId::from(1),
                    ],
                    complement: vec![],
                    center: center.clone(),
                },
                OverlapGroup {
                    existing_esurfaces: vec![
                        ExistingEsurfaceId::from(1),
                        ExistingEsurfaceId::from(2),
                    ],
                    complement: vec![],
                    center: center.clone(),
                },
            ],
        };

        let localized = overlap.localized_to_existing_surfaces(&ti_vec![true, false, true]);

        assert_eq!(
            localized
                .existing_esurfaces
                .iter()
                .map(|group_esurface_id| group_esurface_id.0)
                .collect_vec(),
            vec![0, 2]
        );
        assert_eq!(localized.overlap_groups.len(), 2);
        assert_eq!(
            localized.overlap_groups[0].existing_esurfaces,
            vec![ExistingEsurfaceId::from(0)]
        );
        assert_eq!(
            localized.overlap_groups[0].complement,
            vec![ExistingEsurfaceId::from(1)]
        );
        assert_eq!(
            localized.overlap_groups[1].existing_esurfaces,
            vec![ExistingEsurfaceId::from(1)]
        );
        assert_eq!(
            localized.overlap_groups[1].complement,
            vec![ExistingEsurfaceId::from(0)]
        );
    }

    /// The counterterms of `1/(A B)` for the unit spheres `A = |q| - 1` and `B = |q - e_x| - 1`
    /// around the common center `e_x/2`, at the radius `1/2` with unit dampers. Their poles meet in
    /// the plane between the two sphere centers.
    #[test]
    fn localized_overlaps_cancel_coalescing_poles() {
        let covering = |groups: &[&[usize]], count: usize| {
            let mut overlap = OverlapStructure {
                existing_esurfaces: (0..count).map(GroupEsurfaceId::from).collect(),
                overlap_groups: groups
                    .iter()
                    .map(|covered| OverlapGroup {
                        existing_esurfaces: covered
                            .iter()
                            .map(|&id| ExistingEsurfaceId::from(id))
                            .collect(),
                        complement: vec![],
                        center: LoopMomenta::from_iter([ThreeMomentum::new(
                            F(0.5),
                            F(0.0),
                            F(0.0),
                        )]),
                    })
                    .collect(),
            };
            overlap.fill_in_complements();
            overlap
        };
        // The largest counterterm of a center, where the poles lie `separation` apart on the ray.
        let largest_counterterm = |overlap: &OverlapStructure, separation: f64| {
            let radius = 0.5;
            // `|e_x/2 + r n| = 1` and `|r n - e_x/2| = 1` for `n_x = separation`.
            let common = (0.75 + separation * separation / 4.0).sqrt();
            let roots = [common - separation / 2.0, common + separation / 2.0];
            let value = |surface: usize, r: f64| {
                let sign = if surface == 0 { 1.0 } else { -1.0 };
                (r * r + sign * r * separation + 0.25).sqrt() - 1.0
            };
            overlap
                .overlap_groups
                .iter()
                .enumerate()
                .map(|(group_index, group)| {
                    [0, 1]
                        .into_iter()
                        .filter(|&id| {
                            group
                                .existing_esurfaces
                                .contains(&ExistingEsurfaceId::from(id))
                        })
                        .map(|surface| {
                            let root = roots[surface];
                            // `C` is not singular here.
                            let values = [value(0, root), value(1, root), 0.7]
                                .into_iter()
                                .take(overlap.existing_esurfaces.len())
                                .map(F)
                                .collect();
                            let weight = OverlapGroup::multichanneling_weight(
                                &overlap.overlap_groups,
                                group_index,
                                &values,
                                2,
                                &F(1.0),
                            );
                            // The energies are one on the spheres.
                            let derivative = common;
                            let residue = 1.0 / (derivative * value(1 - surface, root));
                            let poles = 1.0 / (radius - root) - 1.0 / (radius + root);
                            weight.0 * residue * (root / radius).powi(2) * poles
                        })
                        .sum::<f64>()
                        .abs()
                })
                .fold(0.0, f64::max)
        };

        let shared = covering(&[&[0, 1], &[0, 2]], 3);
        let localized = shared.localized_to_existing_surfaces(&ti_vec![true, true, false]);
        assert_eq!(localized.overlap_groups.len(), 1);
        assert_eq!(
            localized.overlap_groups[0].existing_esurfaces,
            [0, 1].map(ExistingEsurfaceId::from)
        );
        assert!(localized.overlap_groups[0].complement.is_empty());
        let nested = covering(&[&[0, 1], &[0]], 2);
        for separation in [1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6] {
            // Normalizing over the shared groups with the foreign surface `C`, as for cross
            // sections and explicit variants, cancels the poles as well.
            for overlap in [&localized, &shared] {
                let counterterm = largest_counterterm(overlap, separation);
                assert!(
                    counterterm < 10.0,
                    "separation {separation}: {counterterm} for {overlap}"
                );
            }
            // The nested group of a plain restriction leaves the inverse separation.
            assert!(largest_counterterm(&nested, separation) * separation > 1.0);
        }
    }

    /// Only the maximal groups survive a restriction, in their order and with the first center of
    /// equal ones.
    #[test]
    fn localized_overlaps_keep_only_maximal_groups() {
        let ids = |ids: &[usize]| {
            ids.iter()
                .map(|&id| ExistingEsurfaceId::from(id))
                .collect_vec()
        };
        let mut overlap = OverlapStructure {
            existing_esurfaces: (0..6).map(GroupEsurfaceId::from).collect(),
            overlap_groups: [
                &[0, 4][..],
                &[0, 1, 5],
                &[1, 2, 4],
                &[1, 2, 5],
                &[3, 4],
                &[4, 5],
            ]
            .into_iter()
            .enumerate()
            .map(|(index, covered)| OverlapGroup {
                existing_esurfaces: ids(covered),
                complement: vec![],
                center: LoopMomenta::from_iter([ThreeMomentum::new(
                    F(index as f64),
                    F(0.0),
                    F(0.0),
                )]),
            })
            .collect(),
        };
        overlap.fill_in_complements();
        let localized =
            overlap.localized_to_existing_surfaces(&ti_vec![true, true, true, true, false, false]);
        let groups = localized
            .overlap_groups
            .iter()
            .map(|group| {
                (
                    group.center[LoopIndex(0)].px.0,
                    group.existing_esurfaces.clone(),
                    group.complement.clone(),
                )
            })
            .collect_vec();
        assert_eq!(
            groups,
            [
                (1.0, ids(&[0, 1]), ids(&[2, 3])),
                (2.0, ids(&[1, 2]), ids(&[0, 3])),
                (4.0, ids(&[3]), ids(&[0, 1, 2])),
            ]
        );
    }

    struct HelperBoxStructure {
        external_momenta: ExternalFourMomenta<F<f64>>,
        lmb: LoopMomentumBasis,
        esurfaces: EsurfaceCollection,
        raised_data: RaisedEsurfaceData,
        existing_esurfaces: ExistingEsurfaces,
        edge_masses: EdgeVec<F<f64>>,
    }

    struct HelperBananaStructure {
        external_momenta: ExternalFourMomenta<F<f64>>,
        lmb: LoopMomentumBasis,
        esurfaces: EsurfaceCollection,
        raised_data: RaisedEsurfaceData,
        existing_esurfaces: ExistingEsurfaces,
        edge_masses: EdgeVec<F<f64>>,
    }

    fn trivial_raised_data(num_esurfaces: usize) -> RaisedEsurfaceData {
        RaisedEsurfaceData {
            raised_groups: (0..num_esurfaces)
                .map(|index| RaisedEsurfaceGroup {
                    esurface_ids: vec![EsurfaceID::from(index)],
                    max_occurence: 1,
                })
                .collect(),
            ..Default::default()
        }
    }

    impl HelperBoxStructure {
        fn new(masses: Option<[F<f64>; 4]>) -> Self {
            let external_momenta = ExternalFourMomenta::from_iter([
                FourMomentum::from_args(F(14.0), F(-6.6), F(-40.0), F(0.0)),
                FourMomentum::from_args(F(-43.0), F(15.2), F(33.0), F(0.0)),
                FourMomentum::from_args(F(-17.9), F(-50.0), F(11.8), F(0.0)),
            ]);

            let dummy_hedge_graph = dummy_hedge_graph(8);

            let box_basis = ti_vec![EdgeIndex::from(4)];
            let box_signatures = dummy_hedge_graph
                .new_edgevec_from_iter(vec![
                    (vec![0], vec![1, 0, 0]).into(),
                    (vec![0], vec![0, 1, 0]).into(),
                    (vec![0], vec![0, 0, 1]).into(),
                    (vec![0], vec![-1, -1, -1]).into(),
                    (vec![1], vec![0, 0, 0]).into(),
                    (vec![1], vec![1, 0, 0]).into(),
                    (vec![1], vec![1, 1, 0]).into(),
                    (vec![1], vec![1, 1, 1]).into(),
                ])
                .unwrap();

            let box_lmb = LoopMomentumBasis {
                tree: SuBitGraph::empty(0),
                ext_edges: vec![].into(),
                loop_edges: box_basis,
                edge_signatures: box_signatures,
            };

            let esurfaces_array = [
                Esurface {
                    energies: vec![EdgeIndex::from(5), EdgeIndex::from(6)],
                    external_shift: vec![(EdgeIndex::from(1), 1)],
                    vertex_set: VertexSet::dummy(),
                    // subspace_graph: dummy_hedge_graph.full_graph(),
                },
                Esurface {
                    energies: vec![EdgeIndex::from(5), EdgeIndex::from(7)],
                    external_shift: vec![(EdgeIndex::from(1), 1), (EdgeIndex::from(2), 1)],
                    vertex_set: VertexSet::dummy(),
                    //subspace_graph: dummy_hedge_graph.full_graph(),
                },
                Esurface {
                    energies: vec![EdgeIndex::from(4), EdgeIndex::from(6)],
                    external_shift: vec![(EdgeIndex::from(0), 1), (EdgeIndex::from(1), 1)],
                    vertex_set: VertexSet::dummy(),
                    //subspace_graph: dummy_hedge_graph.full_graph(),
                },
                Esurface {
                    energies: vec![EdgeIndex::from(4), EdgeIndex::from(7)],
                    external_shift: vec![
                        (EdgeIndex::from(0), 1),
                        (EdgeIndex::from(1), 1),
                        (EdgeIndex::from(2), 1),
                    ],
                    vertex_set: VertexSet::dummy(),
                    //subspace_graph: dummy_hedge_graph.full_graph(),
                },
            ];

            let esurfaces = esurfaces_array.to_vec().into();

            let edge_masses = match masses {
                Some(masses) => {
                    let mut edge_masses = vec![F(0.0); 4];
                    let mut real_masses = masses.iter().copied().collect_vec();

                    edge_masses.append(&mut real_masses);
                    edge_masses
                }
                None => vec![F(0.0); 8],
            };

            let existing_esurfaces = (0..4).map(Into::<GroupEsurfaceId>::into).collect();

            Self {
                external_momenta,
                lmb: box_lmb,
                existing_esurfaces,
                esurfaces,
                raised_data: trivial_raised_data(4),
                edge_masses: dummy_hedge_graph
                    .new_edgevec_from_iter(edge_masses)
                    .unwrap(),
            }
        }
    }

    impl HelperBananaStructure {
        fn new() -> Self {
            let external_momenta = ExternalFourMomenta::from_iter([FourMomentum::from_args(
                F(10.0),
                F(-10.00000000),
                F(0.0),
                F(0.0),
            )]);
            let banana_basis = ti_vec![EdgeIndex::from(2), EdgeIndex::from(3)];

            let dummy_hedge_graph = dummy_hedge_graph(5);

            let banana_edge_sigs = dummy_hedge_graph
                .new_edgevec_from_iter(vec![
                    LoopExtSignature {
                        internal: vec![0, 0].into(),
                        external: vec![1].into(),
                    },
                    LoopExtSignature {
                        internal: vec![0, 0].into(),
                        external: vec![-1].into(),
                    },
                    LoopExtSignature {
                        internal: vec![1, 0].into(),
                        external: vec![0].into(),
                    },
                    LoopExtSignature {
                        internal: vec![0, 1].into(),
                        external: vec![0].into(),
                    },
                    LoopExtSignature {
                        internal: vec![1, 1].into(),
                        external: vec![-1].into(),
                    },
                ])
                .unwrap();

            let banana_lmb = LoopMomentumBasis {
                tree: SuBitGraph::empty(0),
                loop_edges: banana_basis,
                ext_edges: vec![].into(),
                edge_signatures: banana_edge_sigs,
            };

            let only_esurface = Esurface {
                energies: vec![EdgeIndex::from(2), EdgeIndex::from(3), EdgeIndex::from(4)],
                external_shift: vec![(EdgeIndex::from(0), -1)],
                vertex_set: VertexSet::dummy(),
                //subspace_graph: dummy_hedge_graph.full_graph(),
            };

            let esurfaces = vec![only_esurface].into();

            let existing_esurfaces = vec![Into::<GroupEsurfaceId>::into(0)].into();
            let edge_masses = dummy_hedge_graph
                .new_edgevec_from_iter(vec![F(0.0); 5])
                .unwrap();

            Self {
                external_momenta,
                lmb: banana_lmb,
                esurfaces,
                raised_data: trivial_raised_data(1),
                existing_esurfaces,
                edge_masses,
            }
        }
    }

    /// Asserts that the overlap solver finds one center inside all of the `surfaces`
    /// `Σ_i sqrt(|q - s_i e_x|² + m_i²) - E` of one loop momentum `q`, each given by the pairs
    /// `(s_i, m_i)` of its energies and by `E`, whose interiors share the point `interior · e_x`.
    fn assert_common_center(surfaces: &[(&[(f64, f64)], f64)], interior: f64) {
        // One external momentum for each shift, then one for each total energy.
        let lines = surfaces
            .iter()
            .flat_map(|(energies, _)| energies.iter().copied())
            .collect_vec();
        let mut shifts: Vec<f64> = vec![];
        for &(shift, _) in &lines {
            if !shifts.contains(&shift) {
                shifts.push(shift);
            }
        }
        let external_momenta: ExternalFourMomenta<F<f64>> = shifts
            .iter()
            .map(|&shift| FourMomentum::from_args(F(0.0), F(shift), F(0.0), F(0.0)))
            .chain(
                surfaces
                    .iter()
                    .map(|&(_, total)| FourMomentum::from_args(F(total), F(0.0), F(0.0), F(0.0))),
            )
            .collect();
        let num_externals = shifts.len() + surfaces.len();
        let external = |index: usize, sign: isize| {
            let mut signature = vec![0; num_externals];
            signature[index] = sign;
            signature
        };
        let signatures = (0..num_externals)
            .map(|index| LoopExtSignature::from((vec![0], external(index, 1))))
            .chain(lines.iter().map(|(shift, _)| {
                let index = shifts.iter().position(|other| other == shift).unwrap();
                LoopExtSignature::from((vec![1], external(index, -1)))
            }))
            .collect_vec();
        let graph = dummy_hedge_graph(signatures.len());
        let lmb = LoopMomentumBasis {
            tree: SuBitGraph::empty(0),
            ext_edges: vec![].into(),
            loop_edges: ti_vec![EdgeIndex::from(num_externals)],
            edge_signatures: graph.new_edgevec_from_iter(signatures).unwrap(),
        };
        let masses = vec![0.0; num_externals]
            .into_iter()
            .chain(lines.iter().map(|&(_, mass)| mass))
            .map(F)
            .collect_vec();
        let edge_masses = graph.new_edgevec_from_iter(masses).unwrap();
        let mut next_edge = num_externals;
        let esurfaces: EsurfaceCollection = surfaces
            .iter()
            .enumerate()
            .map(|(index, (energies, _))| {
                let first = next_edge;
                next_edge += energies.len();
                Esurface {
                    energies: (first..next_edge).map(EdgeIndex::from).collect(),
                    external_shift: vec![(EdgeIndex::from(shifts.len() + index), -1)],
                    vertex_set: VertexSet::dummy(),
                }
            })
            .collect_vec()
            .into();
        let values = |center: &LoopMomenta<F<f64>>| {
            esurfaces
                .iter()
                .map(|esurface| {
                    esurface.compute_from_momenta(&lmb, &edge_masses, center, &external_momenta)
                })
                .collect_vec()
        };
        let interior = LoopMomenta::from_iter([ThreeMomentum::new(F(interior), F(0.0), F(0.0))]);
        assert!(values(&interior).iter().all(|value| value.0 < 0.0));

        let raised_data = trivial_raised_data(surfaces.len());
        let overlap_input = OverlapInput {
            graph_data: ti_vec![SingleGraphOverlapData {
                lmb: &lmb,
                esurfaces: &esurfaces,
                raised_data: &raised_data,
                edge_masses: edge_masses.clone(),
            }],
            settings: &RuntimeSettings::default(),
            group_esurface_map: (0..surfaces.len())
                .map(|index| ti_vec![Some(RaisedEsurfaceId::from(index))])
                .collect(),
            local_esurface_exists: ti_vec![ti_vec![true; surfaces.len()]],
        };
        let existing = (0..surfaces.len()).map(GroupEsurfaceId::from).collect();
        let overlap = find_maximal_overlap(&overlap_input, &existing, &external_momenta).unwrap();
        assert_eq!(overlap.overlap_groups.len(), 1);
        assert!(overlap.overlap_groups[0].complement.is_empty());
        for value in values(&overlap.overlap_groups[0].center) {
            assert!(value.0 < 0.0, "the center lies outside a surface: {value}");
        }
    }

    /// Lines of the same routing but different masses have different energies, in either order of
    /// the surfaces: `|q| + |q + e_x| - 4.5` and `sqrt(|q|² + 4) + |q - 3 e_x| - 4`.
    #[test]
    fn overlap_centers_respect_the_masses_of_equally_routed_lines() {
        let massless: (&[_], _) = (&[(0.0, 0.0), (-1.0, 0.0)], 4.5);
        let massive: (&[_], _) = (&[(0.0, 2.0), (3.0, 0.0)], 4.0);
        assert_common_center(&[massless, massive], 1.6);
        assert_common_center(&[massive, massless], 1.6);
    }

    /// Every occurrence of a repeated energy counts: `2|q| - 2` and
    /// `|q - 2 e_x| + |q - 3 e_x| - 3.5`, whose center would otherwise be `7/6 e_x`.
    #[test]
    fn overlap_centers_count_repeated_energies() {
        let repeated: (&[_], _) = (&[(0.0, 0.0), (0.0, 0.0)], 2.0);
        let distinct: (&[_], _) = (&[(2.0, 0.0), (3.0, 0.0)], 3.5);
        assert_common_center(&[repeated, distinct], 0.9);
    }

    #[test]
    fn test_is_subset_of_result() {
        let fake_res = vec![
            (
                vec![
                    Into::<ExistingEsurfaceId>::into(1),
                    Into::<ExistingEsurfaceId>::into(2),
                    Into::<ExistingEsurfaceId>::into(3),
                ],
                LoopMomenta::from(vec![]),
            ),
            (
                vec![
                    Into::<ExistingEsurfaceId>::into(1),
                    Into::<ExistingEsurfaceId>::into(2),
                    Into::<ExistingEsurfaceId>::into(4),
                ],
                LoopMomenta::from(vec![]),
            ),
            (
                vec![
                    Into::<ExistingEsurfaceId>::into(2),
                    Into::<ExistingEsurfaceId>::into(3),
                    Into::<ExistingEsurfaceId>::into(4),
                ],
                LoopMomenta::from(vec![]),
            ),
        ];

        let fake_res = OverlapStructure {
            overlap_groups: fake_res
                .into_iter()
                .map(|(group, center)| OverlapGroup {
                    existing_esurfaces: group,
                    center,
                    complement: vec![],
                })
                .collect_vec(),
            existing_esurfaces: ti_vec![],
        };

        let fake_subset = vec![
            Into::<ExistingEsurfaceId>::into(1),
            Into::<ExistingEsurfaceId>::into(2),
        ];

        assert!(is_subset_of_result(&fake_subset, &fake_res));

        let fake_subset_2 = vec![
            Into::<ExistingEsurfaceId>::into(0),
            Into::<ExistingEsurfaceId>::into(4),
        ];

        assert!(!is_subset_of_result(&fake_subset_2, &fake_res));
    }

    #[test]
    fn test_pair_creator() {
        let box4e = HelperBoxStructure::new(None);

        let massless_overlap_input = OverlapInput {
            graph_data: ti_vec![SingleGraphOverlapData {
                lmb: &box4e.lmb,
                esurfaces: &box4e.esurfaces,
                raised_data: &box4e.raised_data,
                edge_masses: box4e.edge_masses.clone(),
            }],
            settings: &RuntimeSettings::default(),
            group_esurface_map: (0..4)
                .map(|i| ti_vec![Some(Into::<RaisedEsurfaceId>::into(i))])
                .collect(),
            local_esurface_exists: ti_vec![ti_vec![true; 4]],
        };

        let esurface_pairs = EsurfacePairs::new(
            &massless_overlap_input,
            &box4e.existing_esurfaces,
            &box4e.external_momenta,
        )
        .unwrap();

        assert_eq!(esurface_pairs.data.len(), 4);

        let box4e_massive = HelperBoxStructure::new(Some([F(10.5); 4]));

        let massive_overlap_input = OverlapInput {
            graph_data: ti_vec![SingleGraphOverlapData {
                lmb: &box4e_massive.lmb,
                esurfaces: &box4e_massive.esurfaces,
                raised_data: &box4e_massive.raised_data,
                edge_masses: box4e_massive.edge_masses.clone(),
            }],
            settings: &RuntimeSettings::default(),
            group_esurface_map: (0..4)
                .map(|i| ti_vec![Some(Into::<RaisedEsurfaceId>::into(i))])
                .collect(),
            local_esurface_exists: ti_vec![ti_vec![true; 4]],
        };

        let esurface_pairs_massive = EsurfacePairs::new(
            &massive_overlap_input,
            &box4e_massive.existing_esurfaces,
            &box4e_massive.external_momenta,
        )
        .unwrap();

        assert_eq!(esurface_pairs_massive.data.len(), 0);
    }

    #[test]
    fn maximal_overlap_candidates_include_cliques_whose_pairs_are_already_covered() {
        let existing: ExistingEsurfaces = (0..9).map(GroupEsurfaceId::from).collect();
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
                    pairs.insert((left, right), center.clone());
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
            HashSet::from_iter([central]),
        );
    }

    #[test]
    fn test_subset_generator() {
        let box4e = HelperBoxStructure::new(None);

        let overlap_input = OverlapInput {
            graph_data: ti_vec![SingleGraphOverlapData {
                lmb: &box4e.lmb,
                esurfaces: &box4e.esurfaces,
                raised_data: &box4e.raised_data,
                edge_masses: box4e.edge_masses.clone(),
            }],
            settings: &RuntimeSettings::default(),
            group_esurface_map: (0..4)
                .map(|i| ti_vec![Some(Into::<RaisedEsurfaceId>::into(i))])
                .collect(),
            local_esurface_exists: ti_vec![ti_vec![true; 4]],
        };

        let esurface_pairs = EsurfacePairs::new(
            &overlap_input,
            &box4e.existing_esurfaces,
            &box4e.external_momenta,
        )
        .unwrap();

        let res = OverlapStructure {
            overlap_groups: vec![],
            existing_esurfaces: box4e.existing_esurfaces.clone(),
        };
        let subsets_3 =
            esurface_pairs.construct_possible_subsets_of_len(&box4e.existing_esurfaces, 3, &res);

        assert_eq!(subsets_3.len(), 0);

        let subsets_2 =
            esurface_pairs.construct_possible_subsets_of_len(&box4e.existing_esurfaces, 2, &res);
        assert_eq!(subsets_2.len(), 4);
    }

    #[test]
    fn test_box_4e() {
        // massless variant
        let box4e = HelperBoxStructure::new(None);

        let massless_overlap_input = OverlapInput {
            graph_data: ti_vec![SingleGraphOverlapData {
                lmb: &box4e.lmb,
                esurfaces: &box4e.esurfaces,
                raised_data: &box4e.raised_data,
                edge_masses: box4e.edge_masses.clone(),
            }],
            settings: &RuntimeSettings::default(),
            group_esurface_map: (0..4)
                .map(|i| ti_vec![Some(Into::<RaisedEsurfaceId>::into(i))])
                .collect(),
            local_esurface_exists: ti_vec![ti_vec![true; 4]],
        };

        let maximal_overlap = find_maximal_overlap(
            &massless_overlap_input,
            &box4e.existing_esurfaces,
            &box4e.external_momenta,
        )
        .unwrap();

        assert_eq!(maximal_overlap.overlap_groups.len(), 4);

        for overlap_group in maximal_overlap.overlap_groups.iter() {
            let esurfaces = &overlap_group.existing_esurfaces;
            let center = &overlap_group.center;

            assert_eq!(esurfaces.len(), 2);
            assert_eq!(overlap_group.complement.len(), 2);

            for esurface in esurfaces.iter() {
                let raised_esurface_id = massless_overlap_input.group_esurface_map
                    [box4e.existing_esurfaces[*esurface]][GraphGroupPosition::from(0)]
                .unwrap();
                let esurface_id =
                    box4e.raised_data.raised_groups[raised_esurface_id].esurface_ids[0];
                let esurfaec_val = box4e.esurfaces[esurface_id].compute_from_momenta(
                    &box4e.lmb,
                    &box4e.edge_masses,
                    center,
                    &box4e.external_momenta,
                );

                assert!(esurfaec_val.0 < 0.0);
            }
        }
    }

    /// This test deforms the threshold structure into 4 pieces with no overlap
    #[test]
    fn test_disconnected_box_4e() {
        let box4e = HelperBoxStructure::new(Some([F(10.5); 4]));

        let overlap_input = OverlapInput {
            graph_data: ti_vec![SingleGraphOverlapData {
                lmb: &box4e.lmb,
                esurfaces: &box4e.esurfaces,
                raised_data: &box4e.raised_data,
                edge_masses: box4e.edge_masses.clone(),
            }],
            settings: &RuntimeSettings::default(),
            group_esurface_map: (0..4)
                .map(|i| ti_vec![Some(Into::<RaisedEsurfaceId>::into(i))])
                .collect(),
            local_esurface_exists: ti_vec![ti_vec![true; 4]],
        };

        let maximal_overlap = find_maximal_overlap(
            &overlap_input,
            &box4e.existing_esurfaces,
            &box4e.external_momenta,
        )
        .unwrap();

        assert_eq!(maximal_overlap.overlap_groups.len(), 4);

        for overlap_group in maximal_overlap.overlap_groups.iter() {
            let esurfaces = &overlap_group.existing_esurfaces;
            let center = &overlap_group.center;

            assert_eq!(esurfaces.len(), 1);

            for esurface in esurfaces.iter() {
                let raised_esurface_id = overlap_input.group_esurface_map
                    [box4e.existing_esurfaces[*esurface]][GraphGroupPosition::from(0)]
                .unwrap();
                let esurface_id =
                    box4e.raised_data.raised_groups[raised_esurface_id].esurface_ids[0];
                let esurfaec_val = box4e.esurfaces[esurface_id].compute_from_momenta(
                    &box4e.lmb,
                    &box4e.edge_masses,
                    center,
                    &box4e.external_momenta,
                );

                assert!(esurfaec_val < F(0.0));
            }

            assert_eq!(overlap_group.complement.len(), 3);
        }
    }

    #[test]
    fn test_banana() {
        let banana = HelperBananaStructure::new();

        let classification = banana.esurfaces[EsurfaceID::from(0)].classify_existence(
            &banana.external_momenta,
            &banana.lmb,
            &banana.edge_masses,
            &F(10.0),
            &F(crate::utils::DEFAULT_ESURFACE_EXISTENCE_THRESHOLD),
        );
        assert!(matches!(classification, EsurfaceExistence::Pinched { .. }));

        let overlap_input = OverlapInput {
            graph_data: ti_vec![SingleGraphOverlapData {
                lmb: &banana.lmb,
                esurfaces: &banana.esurfaces,
                raised_data: &banana.raised_data,
                edge_masses: banana.edge_masses.clone(),
            }],
            settings: &RuntimeSettings::default(),
            group_esurface_map: ti_vec![ti_vec![Some(Into::<RaisedEsurfaceId>::into(0)),]],
            local_esurface_exists: ti_vec![ti_vec![true]],
        };

        let result = find_maximal_overlap(
            &overlap_input,
            &banana.existing_esurfaces,
            &banana.external_momenta,
        );

        assert!(
            result.is_err(),
            "a caller that manually marks a pinched surface as existing must be rejected"
        );

        let mut forced_settings = RuntimeSettings::default();
        forced_settings
            .subtraction
            .overlap_settings
            .force_global_center = Some(vec![[0.0, 0.0, 0.0]; 2]);
        forced_settings
            .subtraction
            .overlap_settings
            .check_global_center = false;
        let forced_overlap_input = OverlapInput {
            graph_data: ti_vec![SingleGraphOverlapData {
                lmb: &banana.lmb,
                esurfaces: &banana.esurfaces,
                raised_data: &banana.raised_data,
                edge_masses: banana.edge_masses.clone(),
            }],
            settings: &forced_settings,
            group_esurface_map: ti_vec![ti_vec![Some(Into::<RaisedEsurfaceId>::into(0)),]],
            local_esurface_exists: ti_vec![ti_vec![true]],
        };
        assert!(
            find_maximal_overlap(
                &forced_overlap_input,
                &banana.existing_esurfaces,
                &banana.external_momenta,
            )
            .is_err(),
            "check_global_center=false must not allow a forced center to bypass the invariant"
        );
    }
}
