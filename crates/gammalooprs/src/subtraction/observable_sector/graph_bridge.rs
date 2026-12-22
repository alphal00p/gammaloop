//! Generation of the reduced-graph threshold-counterterm variants that observable sectors need.
//!
//! A sector component `K_b` subtracts the thresholds of a residue in the reduced graph
//! `G^o_{K_b}`, whose loops may be fewer than those of the residue's default subtraction space.
//! [`ObservableSectorSubtractionSpaces`] plans the cut families of a cross-section graph at
//! generation, records the reduced-graph side of every threshold that a sector component
//! subtracts, and turns these into explicit variants, with origin
//! [`crate::processes::threshold_counterterms::ThresholdCountertermOrigin::ObservableSector`],
//! next to the default variant of each threshold. The runtime selects among them per sector.

use std::collections::{BTreeMap, BTreeSet};
use std::iter;

use color_eyre::Result;
use eyre::eyre;
use itertools::Itertools;
use linnet::half_edge::involution::EdgeIndex;
use linnet::half_edge::subgraph::{Inclusion, SuBitGraph, SubSetOps};
use typed_index_collections::{TiSlice, TiVec};

use crate::cff::Esurface;
use crate::cff::orientations::GraphOrientation;
use crate::graph::threshold_counterterms::ThresholdCountertermVariant;
use crate::graph::{Graph, LmbIndex, LoopMomentumBasis};
use crate::momentum::sample::SubspaceData;
use crate::processes::threshold_counterterms::ThresholdCountertermSide;
use crate::processes::{CrossSectionGraph, CutGroup, CutGroupId, CutId};
use crate::settings::global::GenerationSettings;

use super::cut_mask::{CutMask, FamilyCutId};
use super::runtime::{
    CutGroupFamily, FULL_SECTOR_COVERAGE_SIZE, compatible_groups, edge_hedges, touched_components,
};
use super::sector_plan::IrConnectivity;
use super::threshold_selection::{RESIDUE_SIDES, subspace_cycles};

/// The reduced-graph sides `G^o_{K_b} ∩ side` in which the sector components of a cross-section
/// graph subtract the thresholds of its residues.
#[derive(Debug, Default)]
pub(crate) struct ObservableSectorSubtractionSpaces {
    /// The subgraphs, carrying the loops through the threshold, in which the residue of the
    /// first cut group subtracts the cut threshold of the second on one side.
    cut_thresholds: BTreeMap<(CutGroupId, ThresholdCountertermSide, CutGroupId), Vec<SuBitGraph>>,
    /// The reduced-graph sides of a residue in which its non-cut thresholds are subtracted.
    other_thresholds: BTreeMap<(CutGroupId, ThresholdCountertermSide), Vec<SuBitGraph>>,
    /// The selected cut groups of every physical cut.
    cut_groups_by_edges: BTreeMap<Vec<EdgeIndex>, CutGroupId>,
    /// One subspace per `(loop count, cycle edges)`, shared by every cut whose reduced graph has
    /// those loops, so that their counterterms share overlap centres.
    canonical_subspaces: BTreeMap<(usize, BTreeSet<EdgeIndex>), (LmbIndex, SubspaceData)>,
}

/// The edges lying on at least one fundamental cycle of `subspace`, which do not depend on its
/// loop-momentum basis.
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

fn insert_unique(subgraphs: &mut Vec<SuBitGraph>, subgraph: SuBitGraph) {
    if !subgraphs.contains(&subgraph) {
        subgraphs.push(subgraph);
    }
}

impl ObservableSectorSubtractionSpaces {
    /// Plan every cut family of `cross_section` and record the subtraction spaces that the
    /// components of its sectors need.
    ///
    /// The families are those of the orientations selected by `settings`, together with their
    /// union, which the runtime uses when its evaluators cannot select orientations. Families
    /// that are not cut posets are skipped, as the runtime rejects them.
    pub(crate) fn plan(cross_section: &CrossSectionGraph, settings: &GenerationSettings) -> Self {
        let graph = &cross_section.graph;
        let cut_groups = &cross_section.derived_data.cut_group_data.cut_groups;
        let all_lmbs = cross_section
            .derived_data
            .lmbs
            .as_ref()
            .expect("observable-sector planning requires loop-momentum bases");
        let mut spaces = Self::for_cut_groups(cut_groups, &cross_section.cut_esurface);
        // Seed the canonical subspaces with the default residue subspaces, so a reduced graph
        // keeping every loop of a side reuses its default subspace.
        for (left, right) in &cross_section.derived_data.subspace_data {
            for default in [left, right] {
                if default.loopcount() > 0 {
                    spaces
                        .canonical_subspaces
                        .entry((default.loopcount(), cycle_edge_set(default, all_lmbs)))
                        .or_insert_with(|| (default.parent_lmb_index(), default.clone()));
                }
            }
        }

        let selected_groups = cut_groups
            .iter_enumerated()
            .filter_map(|(group_id, group)| (!group.cuts.is_empty()).then_some(group_id))
            .collect_vec();
        let Some(expression) = cross_section.derived_data.expressions.values().next() else {
            return spaces;
        };
        let mut compatibles = BTreeSet::new();
        for orientation in &expression.expression.orientations {
            if !settings.requires_complete_orientation_sum()
                && !settings.orientation_pattern.filter(orientation)
            {
                continue;
            }
            let compatible = compatible_groups(
                graph,
                &cross_section.cuts,
                cut_groups,
                &selected_groups,
                orientation.orientation(),
            );
            if !compatible.is_empty() {
                compatibles.insert(compatible);
            }
        }
        let compatibles = compatibles.into_iter().collect_vec();
        let mut families = Vec::new();
        if !settings.requires_complete_orientation_sum() {
            families.extend(compatibles.iter().filter_map(|compatible| {
                CutGroupFamily::try_new(graph, &cross_section.cuts, cut_groups, compatible).ok()
            }));
        }
        if compatibles.len() > 1 || settings.requires_complete_orientation_sum() {
            families.extend(
                CutGroupFamily::try_new_unified(
                    graph,
                    &cross_section.cuts,
                    cut_groups,
                    &compatibles,
                )
                .ok(),
            );
        }

        for family in &families {
            spaces.plan_family(graph, family);
        }
        spaces
    }

    /// No subtraction space yet, for residues whose cut thresholds are the E-surfaces
    /// `cut_esurfaces` of `cut_groups`.
    pub(super) fn for_cut_groups(
        cut_groups: &TiSlice<CutGroupId, CutGroup>,
        cut_esurfaces: &TiSlice<CutId, Esurface>,
    ) -> Self {
        Self {
            cut_groups_by_edges: cut_groups
                .iter_enumerated()
                .flat_map(|(group_id, group)| {
                    group.cuts.iter().map(move |&cut| {
                        let energies = cut_esurfaces[cut].energies.iter().copied();
                        (energies.sorted().collect(), group_id)
                    })
                })
                .collect(),
            ..Self::default()
        }
    }

    /// Record the subtraction spaces that the residues of `family` need in any fragment `K_b`,
    /// mirroring the runtime's variant selection.
    pub(super) fn plan_family(&mut self, graph: &Graph, family: &CutGroupFamily) {
        let connectivity = family.ir_connectivity(graph);
        if family.len() <= FULL_SECTOR_COVERAGE_SIZE {
            // The fragments are the non-empty IR-connected sets of cuts.
            for fragment in family.all_groups().supersets_within(CutMask::EMPTY) {
                if connectivity.blocks(fragment).len() == 1 {
                    self.plan_fragment(graph, family, &connectivity, fragment);
                }
            }
        } else {
            for position in family.all_groups().iter() {
                self.plan_every_deletion(graph, family, &connectivity, position);
            }
        }
    }

    /// Record the spaces in which the residues of `fragment` are subtracted.
    fn plan_fragment(
        &mut self,
        graph: &Graph,
        family: &CutGroupFamily,
        connectivity: &IrConnectivity,
        fragment: CutMask,
    ) {
        for position in fragment.iter() {
            self.record_other_spaces(
                graph,
                family,
                position,
                family.comparable_subset(fragment, position),
            );
            for threshold in family.all_groups().difference(fragment).iter() {
                if !connectivity
                    .neighbours(threshold)
                    .intersection(fragment)
                    .is_empty()
                {
                    continue;
                }
                for side in RESIDUE_SIDES {
                    if !family.has_threshold(graph, position, side, threshold) {
                        continue;
                    }
                    // The single subtraction space of the threshold, or else one per maximal
                    // loop-carrying subset of the deleted cuts.
                    let deleted = family.deleted_cuts(fragment, position, side, threshold);
                    if !self.record_cut_space(graph, family, position, side, threshold, deleted) {
                        for subset in family.maximal_loop_carrying_subsets(
                            graph, deleted, position, side, threshold,
                        ) {
                            self.record_cut_space(graph, family, position, side, threshold, subset);
                        }
                    }
                }
            }
        }
    }

    /// Record the spaces of the residue of `position` over every set of cuts that some fragment
    /// can delete, without enumerating the fragments of a large family.
    ///
    /// The sets with distinct loops, [`CutGroupFamily::distinct_deletions`], include the maximal
    /// loop-carrying subsets of every fragment. Ignoring that a fragment is IR-connected can add
    /// variants that no sector selects.
    fn plan_every_deletion(
        &mut self,
        graph: &Graph,
        family: &CutGroupFamily,
        connectivity: &IrConnectivity,
        position: FamilyCutId,
    ) {
        let family_cuts = family.all_groups();
        let comparable = family.comparable_subset(family_cuts, position);
        for deleted in family.distinct_deletions(comparable, position) {
            self.record_other_spaces(graph, family, position, deleted);
        }
        for threshold in family_cuts
            .difference(connectivity.neighbours(position))
            .iter()
            .filter(|&threshold| threshold != position)
        {
            let fragment = family_cuts.difference(connectivity.neighbours(threshold));
            for side in RESIDUE_SIDES {
                if !family.has_threshold(graph, position, side, threshold) {
                    continue;
                }
                let deletable = family.deleted_cuts(fragment, position, side, threshold);
                for deleted in family.distinct_deletions(deletable, position) {
                    self.record_cut_space(graph, family, position, side, threshold, deleted);
                }
            }
        }
    }

    /// Record both sides of the residue of `position` in `G^o_{deleted}` for its non-cut
    /// thresholds.
    fn record_other_spaces(
        &mut self,
        graph: &Graph,
        family: &CutGroupFamily,
        position: FamilyCutId,
        deleted: CutMask,
    ) {
        let reduced = family.reduced_graph(graph, deleted);
        for side in RESIDUE_SIDES {
            insert_unique(
                self.other_thresholds
                    .entry((family.groups()[position], side))
                    .or_default(),
                reduced
                    .one_particle_irreducible()
                    .intersection(family.side_subgraph(position, side)),
            );
        }
    }

    /// Record the loops of `G^o_{deleted}` through `threshold` on `side` of the residue of
    /// `position`, and whether there are any.
    fn record_cut_space(
        &mut self,
        graph: &Graph,
        family: &CutGroupFamily,
        position: FamilyCutId,
        side: ThresholdCountertermSide,
        threshold: FamilyCutId,
        deleted: CutMask,
    ) -> bool {
        let Some(reduced) = family.threshold_has_loop(graph, deleted, position, side, threshold)
        else {
            return false;
        };
        let groups = family.groups();
        insert_unique(
            self.cut_thresholds
                .entry((groups[position], side, groups[threshold]))
                .or_default(),
            family.threshold_side_subgraph(graph, &reduced, position, side, threshold),
        );
        true
    }

    /// The observable-sector variants of the threshold with E-surface edges `threshold_edges` on
    /// `side` of the residue of `cut_group`: one per distinct subtraction space whose solve
    /// signature differs from the residue's default subspace `default_subspace`.
    ///
    /// # Errors
    ///
    /// Returns an error when no loop-momentum basis of the graph embeds a required space.
    pub(crate) fn variants(
        &mut self,
        cross_section: &CrossSectionGraph,
        cut_group: CutGroupId,
        side: ThresholdCountertermSide,
        threshold_edges: &[EdgeIndex],
        default_subspace: &SubspaceData,
    ) -> Result<Vec<ThresholdCountertermVariant>> {
        let all_lmbs = cross_section
            .derived_data
            .lmbs
            .as_ref()
            .expect("observable-sector variants require loop-momentum bases");
        let default_signature = default_subspace.solve_signature(all_lmbs);
        let mut variants = BTreeMap::new();
        for (parent_lmb, subspace) in self.required_subspaces(
            &cross_section.graph,
            all_lmbs,
            cut_group,
            side,
            threshold_edges,
            default_subspace.parent_lmb_index(),
        )? {
            let signature = subspace.solve_signature(all_lmbs);
            if signature == default_signature {
                continue;
            }
            variants.entry(signature).or_insert_with(|| {
                let basis_edges = subspace.iter_basis_edges(all_lmbs).sorted().collect_vec();
                ThresholdCountertermVariant {
                    name: Some(format!(
                        "observable_sector_{}",
                        basis_edges.iter().map(|edge| edge.0).join("_")
                    )),
                    group_id: None,
                    subspace: Some(basis_edges),
                    parent_lmb: Some(all_lmbs[parent_lmb].loop_edges.iter().copied().collect()),
                    disable: false,
                    multiplier: None,
                }
            });
        }
        Ok(variants.into_values().collect())
    }

    /// The distinct canonical subspaces, with their parent bases, of the recorded spaces in which the
    /// threshold with E-surface edges `threshold_edges` is subtracted on `side` of the residue of
    /// `cut_group`. Embeddings in the basis `preferred` are tried first.
    ///
    /// # Errors
    ///
    /// Returns an error when no loop-momentum basis of the graph embeds a required space.
    pub(super) fn required_subspaces(
        &mut self,
        graph: &Graph,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        cut_group: CutGroupId,
        side: ThresholdCountertermSide,
        threshold_edges: &[EdgeIndex],
        preferred: LmbIndex,
    ) -> Result<Vec<(LmbIndex, SubspaceData)>> {
        let subgraphs = match self.cut_groups_by_edges.get(threshold_edges) {
            Some(&threshold_group) => self
                .cut_thresholds
                .get(&(cut_group, side, threshold_group))
                .cloned()
                .unwrap_or_default(),
            None => {
                let threshold = edge_hedges(graph, threshold_edges.iter().copied());
                self.other_thresholds
                    .get(&(cut_group, side))
                    .into_iter()
                    .flatten()
                    .map(|fragment_side| touched_components(graph, fragment_side, &threshold))
                    .collect()
            }
        };
        let mut subspaces = BTreeMap::new();
        for subgraph in subgraphs {
            let loops = graph.underlying.cyclotomatic_number(&subgraph);
            if loops == 0 {
                continue;
            }
            let (parent_lmb, subspace) =
                self.canonical_subspace(graph, all_lmbs, &subgraph, preferred)?;
            if subspace.loopcount() != loops {
                return Err(eyre!(
                    "graph '{}' embeds a {}-loop subspace for a {loops}-loop reduced \
                     observable-sector subtraction space of cut group {} on its {side:?} side",
                    graph.name,
                    subspace.loopcount(),
                    cut_group.0,
                ));
            }
            subspaces
                .entry(cycle_edge_set(&subspace, all_lmbs))
                .or_insert((parent_lmb, subspace));
        }
        Ok(subspaces.into_values().collect())
    }

    /// The canonical subspace of the loops of `subgraph`: the one recorded for its loop count
    /// and cycle edges, or else its embedding in the first loop-momentum basis, starting with
    /// `preferred`, whose solve stays inside `subgraph`.
    fn canonical_subspace(
        &mut self,
        graph: &Graph,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        subgraph: &SuBitGraph,
        preferred: LmbIndex,
    ) -> Result<(LmbIndex, SubspaceData)> {
        let (lmb, subspace) = iter::once(preferred)
            .chain(all_lmbs.keys().filter(|&lmb| lmb != preferred))
            .find_map(|lmb| {
                let subspace = SubspaceData::new_with_user_selected_lmb(
                    subgraph.clone(),
                    lmb,
                    graph,
                    all_lmbs,
                )
                .ok()?;
                subgraph
                    .includes(&subspace_cycles(graph, all_lmbs, &subspace))
                    .then_some((lmb, subspace))
            })
            .ok_or_else(|| {
                eyre!(
                    "graph '{}' has no loop-momentum basis embedding the reduced \
                     observable-sector subtraction space with edges {:?}",
                    graph.name,
                    graph
                        .iter_edges_of(subgraph)
                        .map(|(_, edge, _)| edge.0)
                        .collect_vec(),
                )
            })?;
        let key = (subspace.loopcount(), cycle_edge_set(&subspace, all_lmbs));
        Ok(self
            .canonical_subspaces
            .entry(key)
            .or_insert((lmb, subspace))
            .clone())
    }
}
