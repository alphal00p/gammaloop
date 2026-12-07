//! Connections between a cut family and GammaLoop's cross-section graphs, threshold subspaces
//! and DOT `threshold_counterterms` metadata.

use std::collections::{BTreeMap, BTreeSet};
use std::iter;

use color_eyre::Result;
use eyre::{Context, eyre};
use itertools::Itertools;
use linnet::half_edge::involution::EdgeIndex;
use three_dimensional_reps::GraphOrientation;
use typed_index_collections::TiVec;

use crate::graph::threshold_counterterms::ThresholdCountertermVariant;
use crate::graph::{Graph, LmbIndex, LoopMomentumBasis};
use crate::momentum::sample::SubspaceData;
use crate::processes::threshold_counterterms::ThresholdCountertermSide;
use crate::processes::{CrossSectionGraph, CutGroupId, CutId};
use crate::settings::global::GenerationSettings;

use super::cut_family::{CutFamily, CutSides, ReducedGraph};
use super::cut_mask::CutMask;
use super::runtime::{CutGroupFamily, flows_forward, subspace_contained_in_subgraph};
use super::sector_plan::SectorPlanner;

impl CutFamily {
    /// The family formed by the selected physical cuts `cuts` of a cross-section graph.
    ///
    /// # Errors
    ///
    /// Returns an error for an unknown cut identifier or when the cuts do not form a
    /// cross-free family (see [`CutFamily::try_new`]).
    pub fn from_cross_section_cuts(
        cross_section: &CrossSectionGraph,
        cuts: impl IntoIterator<Item = CutId>,
    ) -> Result<Self> {
        let sides = cuts
            .into_iter()
            .map(|cut_id| {
                cross_section
                    .cuts
                    .get(cut_id)
                    .map(CutSides::from)
                    .ok_or_else(|| {
                        eyre!(
                            "graph '{}' has no selected cut {cut_id}",
                            cross_section.graph.name
                        )
                    })
            })
            .collect::<Result<Vec<_>>>()?;
        Self::try_new(&cross_section.graph.underlying, sides).with_context(|| {
            format!(
                "selected cuts of graph '{}' do not form a cross-free family",
                cross_section.graph.name
            )
        })
    }
}

impl ReducedGraph {
    /// The threshold subspace spanned by the loops of `G^o_J`, embedded in the parent basis
    /// `parent_lmb`.
    ///
    /// # Errors
    ///
    /// Returns an error when the parent basis is not topologically compatible with `G^o_J`,
    /// in which case no compatible loop basis of `G^o_J` embeds in its defining edges.
    pub fn subspace_data(
        &self,
        graph: &Graph,
        parent_lmb: LmbIndex,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
    ) -> Result<SubspaceData> {
        SubspaceData::new_with_user_selected_lmb(
            self.one_particle_irreducible().clone(),
            parent_lmb,
            graph,
            all_lmbs,
        )
    }

    /// An explicit DOT threshold-counterterm variant subtracting a threshold in `G^o_J`.
    ///
    /// The variant names the basis edges of [`Self::subspace_data`] as its `subspace` and the
    /// parent basis as its `parent_lmb`. Every cut of `J` shares the subtraction space, so the
    /// variants emitted for the remaining thresholds of all those cuts should carry one common
    /// `group_id`. Observable-dependent factors, such as the sector selection and Eq. (5), are
    /// not static metadata and are left to the runtime.
    ///
    /// # Errors
    ///
    /// Returns an error when `G^o_J` has no loop or the parent basis is incompatible with it.
    pub fn threshold_counterterm_variant(
        &self,
        graph: &Graph,
        parent_lmb: LmbIndex,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        group_id: Option<usize>,
    ) -> Result<ThresholdCountertermVariant> {
        if self.loop_count() == 0 {
            return Err(eyre!(
                "G^o for cuts {} has no loop to host a threshold subtraction",
                self.cuts()
            ));
        }
        let subspace = self.subspace_data(graph, parent_lmb, all_lmbs)?;
        let mut basis_edges = subspace.iter_basis_edges(all_lmbs).collect::<Vec<_>>();
        basis_edges.sort();
        Ok(ThresholdCountertermVariant {
            name: Some(format!(
                "observable_sector_{}",
                self.cuts().iter().map(|cut| cut.0).join("_")
            )),
            group_id,
            subspace: Some(basis_edges),
            parent_lmb: Some(all_lmbs[parent_lmb].loop_edges.iter().copied().collect()),
            disable: false,
            multiplier: None,
        })
    }
}

/// Reduced-graph (`G^o_{K_b} ∩ side`) threshold counterterm variants keyed by
/// `(sorted_cut_edges, sorted_threshold_edges)`.
pub(crate) type ObservableSectorReducedVariants =
    BTreeMap<(Vec<EdgeIndex>, Vec<EdgeIndex>), Vec<ThresholdCountertermVariant>>;

/// Pure topological invariant of a subspace: the set of edges lying in at least one of its
/// fundamental cycles (its 1PI cycle core, independent of loop-momentum basis choice).
fn cycle_edge_set(
    subspace: &SubspaceData,
    all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
) -> BTreeSet<EdgeIndex> {
    subspace
        .solve_signature(all_lmbs)
        .into_iter()
        .flat_map(|(_, cycle)| cycle.into_iter().map(|(edge, _)| edge))
        .collect()
}

/// Automatically plan all cut families of `cross_section` and emit the reduced-graph
/// (`G^o_{K_b} ∩ side`) threshold counterterm variants needed whenever a sector component `K_b`
/// needs a canonical shared subspace differing from the cut's own default residue subspace.
///
/// Keyed by `(sorted_cut_edges, sorted_threshold_edges)` and deduplicated by `solve_signature`.
pub(crate) fn observable_sector_reduced_variants(
    cross_section: &CrossSectionGraph,
    all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
    settings: &GenerationSettings,
) -> Result<ObservableSectorReducedVariants> {
    let mut emitted: ObservableSectorReducedVariants = BTreeMap::new();

    let Some(global_cff) = cross_section.derived_data.expressions.values().next() else {
        return Ok(emitted);
    };

    let cut_groups = &cross_section.derived_data.cut_group_data.cut_groups;
    let selected_groups: Vec<CutGroupId> = cut_groups
        .iter_enumerated()
        .filter_map(|(group_id, group)| (!group.cuts.is_empty()).then_some(group_id))
        .collect();
    if selected_groups.is_empty() {
        return Ok(emitted);
    }

    // Seed one canonical `(parent_lmb, subspace)` per distinct `(loop_count, cycle_edge_set)` from
    // the cut groups' existing legacy subspaces. Reusing the exact same canonical subspace across
    // all cuts that share a reduced-graph side ensures they produce identical `solve_signature`s
    // and share one SOCP center and radial projection in `prepare_shared_overlaps` (Eq. (9)).
    let mut canonical_subspace_by_cycles: BTreeMap<
        (usize, BTreeSet<EdgeIndex>),
        (LmbIndex, SubspaceData),
    > = BTreeMap::new();
    for &group_id in &selected_groups {
        let (legacy_left, legacy_right) = &cross_section.derived_data.subspace_data[group_id];
        for legacy in [legacy_left, legacy_right] {
            let loops = legacy.loopcount();
            if loops == 0 {
                continue;
            }
            let key = (loops, cycle_edge_set(legacy, all_lmbs));
            canonical_subspace_by_cycles
                .entry(key)
                .or_insert_with(|| (legacy.parent_lmb_index(), legacy.clone()));
        }
    }

    let mut families_groups: BTreeSet<Vec<(CutGroupId, Vec<CutId>)>> = BTreeSet::new();
    for orientation in global_cff.expression.orientations.iter() {
        if !settings.requires_complete_orientation_sum()
            && !settings.orientation_pattern.filter(orientation)
        {
            continue;
        }
        let dirs = orientation.orientation();
        let compatible = selected_groups
            .iter()
            .filter_map(|&group_id| {
                let forward = cut_groups[group_id]
                    .cuts
                    .iter()
                    .copied()
                    .filter(|&cut| {
                        flows_forward(&cross_section.graph, &cross_section.cuts[cut], dirs)
                    })
                    .collect_vec();
                (!forward.is_empty()).then_some((group_id, forward))
            })
            .collect_vec();
        if !compatible.is_empty() {
            families_groups.insert(compatible);
        }
    }

    let cut_edges_by_cut: Vec<Vec<EdgeIndex>> = cross_section
        .cuts
        .iter()
        .map(|cut| {
            let mut edges = cross_section
                .graph
                .iter_edges_of(&cut.cut)
                .map(|(_, edge_id, _)| edge_id)
                .collect_vec();
            edges.sort_unstable();
            edges
        })
        .collect();

    // Collect variants per (cut_group_id, threshold_group_id) keyed by canonical solve_signature
    // so every physical cut in a merged CutGroup receives identical, compatible variants.
    let mut by_group_pair: BTreeMap<
        (CutGroupId, CutGroupId),
        BTreeMap<_, ThresholdCountertermVariant>,
    > = BTreeMap::new();

    let families_groups: Vec<Vec<(CutGroupId, Vec<CutId>)>> = families_groups.into_iter().collect();
    let mut planned_families = Vec::new();
    if settings.explicit_orientation_sum_only {
        if !families_groups.is_empty()
            && let Ok(unified) = CutGroupFamily::try_new_unified(
                &cross_section.graph,
                &cross_section.cuts,
                cut_groups,
                &families_groups,
            )
        {
            planned_families.push(unified);
        }
    } else {
        for compatible in &families_groups {
            if let Ok(family) = CutGroupFamily::try_new(
                &cross_section.graph,
                &cross_section.cuts,
                cut_groups,
                compatible,
            ) {
                planned_families.push(family);
            }
        }
        if families_groups.len() > 1
            && let Ok(unified) = CutGroupFamily::try_new_unified(
                &cross_section.graph,
                &cross_section.cuts,
                cut_groups,
                &families_groups,
            )
        {
            planned_families.push(unified);
        }
    }

    let underlying = &cross_section.graph.underlying;
    for family in planned_families {
        if family.len() > 16 {
            continue;
        }
        let groups = family.groups();
        let rep_cuts = family.representative_cuts();
        let mut planner = SectorPlanner::new(family.ir_connectivity(&cross_section.graph));
        for sector in family.all_groups().supersets_within(CutMask::EMPTY) {
            let plan = planner.plan(sector);
            for component in plan
                .blocks()
                .iter()
                .flat_map(|block| &block.kept_masks)
                .flat_map(|kept| &kept.components)
                .filter(|component| !component.remaining_thresholds.is_empty())
            {
                for position in component.cuts.iter() {
                    let cut_group_id = groups[position];
                    for threshold in component.remaining_thresholds.iter() {
                        let (side, legacy_subspace) = if family.precedes(threshold, position) {
                            (
                                ThresholdCountertermSide::Left,
                                &cross_section.derived_data.subspace_data[cut_group_id].0,
                            )
                        } else if family.precedes(position, threshold) {
                            (
                                ThresholdCountertermSide::Right,
                                &cross_section.derived_data.subspace_data[cut_group_id].1,
                            )
                        } else {
                            continue;
                        };
                        let compatible_cuts = family.comparable_subset(
                            family.comparable_subset(component.cuts, position),
                            threshold,
                        );
                        let fragment = family.reduced_graph(&cross_section.graph, compatible_cuts);
                        if !family.crosses(threshold, &fragment) {
                            continue;
                        }
                        let fragment_side = family.threshold_side_subgraph(
                            &cross_section.graph,
                            &fragment,
                            position,
                            side,
                            threshold,
                        );
                        let fragment_loops = underlying.cyclotomatic_number(&fragment_side);
                        if fragment_loops == 0 {
                            continue;
                        }
                        let preferred_lmb = legacy_subspace.parent_lmb_index();
                        let lmb_order = iter::once(preferred_lmb).chain(
                            all_lmbs
                                .keys()
                                .filter(|&lmb_index| lmb_index != preferred_lmb),
                        );
                        let Some((probe_lmb, probe_subspace)) =
                            lmb_order.into_iter().find_map(|lmb| {
                                let subspace = SubspaceData::new_with_user_selected_lmb(
                                    fragment_side.clone(),
                                    lmb,
                                    &cross_section.graph,
                                    all_lmbs,
                                )
                                .ok()?;
                                subspace_contained_in_subgraph(
                                    &subspace,
                                    &fragment_side,
                                    &cross_section.graph,
                                    all_lmbs,
                                )
                                .then_some((lmb, subspace))
                            })
                        else {
                            return Err(eyre!(
                                "graph '{}' has no LMB compatible with reduced observable-sector \
                                 subspace G^o_{} for cut group {} threshold group {}",
                                cross_section.graph.name,
                                component.cuts,
                                cut_group_id.0,
                                groups[threshold].0,
                            ));
                        };
                        let key = (fragment_loops, cycle_edge_set(&probe_subspace, all_lmbs));
                        let (parent_lmb, subspace) = canonical_subspace_by_cycles
                            .entry(key)
                            .or_insert((probe_lmb, probe_subspace))
                            .clone();
                        let signature = subspace.solve_signature(all_lmbs);
                        if signature == legacy_subspace.solve_signature(all_lmbs) {
                            continue;
                        }
                        let mut basis_edges = subspace.iter_basis_edges(all_lmbs).collect_vec();
                        basis_edges.sort();
                        by_group_pair
                            .entry((cut_group_id, groups[threshold]))
                            .or_default()
                            .entry(signature)
                            .or_insert_with(|| ThresholdCountertermVariant {
                                name: Some(format!(
                                    "observable_sector_{}",
                                    component.cuts.iter().map(|c| rep_cuts[c].0).join("_")
                                )),
                                group_id: None,
                                subspace: Some(basis_edges),
                                parent_lmb: Some(
                                    all_lmbs[parent_lmb].loop_edges.iter().copied().collect(),
                                ),
                                disable: false,
                                multiplier: None,
                            });
                    }
                }
            }
        }
    }

    for ((cut_group_id, threshold_group_id), variants_by_sig) in by_group_pair {
        let variants: Vec<ThresholdCountertermVariant> = variants_by_sig.into_values().collect();
        for &cut_id in &cut_groups[cut_group_id].cuts {
            for &threshold_cut_id in &cut_groups[threshold_group_id].cuts {
                emitted.insert(
                    (
                        cut_edges_by_cut[cut_id.0].clone(),
                        cut_edges_by_cut[threshold_cut_id.0].clone(),
                    ),
                    variants.clone(),
                );
            }
        }
    }

    Ok(emitted)
}
