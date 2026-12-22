//! Per-sample evaluation of observable-sectored threshold subtraction for the LU residues of one
//! cross-section graph.
//!
//! Every CFF orientation term carries its own cross-free family: the selected cuts whose edges
//! all flow from the initial-state side to the final-state side in that orientation. Orientations
//! are grouped by family, and each residue or threshold counterterm is evaluated once per family
//! with the family's orientations, so that Eq. (5) and the sector plan of each family weight only
//! the terms they describe.
//!
//! The multi-channel factors of the kept masks containing a cut sum to `MC_{i,1} = 1` on its own
//! residue, so residues keep their weight; the sectors act through the counterterms. The
//! threshold `l` of the residue of `k` in sector `I` is subtracted with the weight
//! `w^{(I)}_{k,l} = sum_{sigma : k kept, l in T_{a,sigma,b(k)}} prod_{m in I_a} MC_{m,sigma_m}`,
//! evaluated with every E-surface of the family at the counterterm's projected point `k*`
//! (Eq. (9)), and the counterterm carries the expectation
//! `w^eff_{k,l}(k*) = sum_{I ∋ k} P^{(k)}_I(k*) w^{(I)}_{k,l}(k*)` over the boundary-guard
//! distribution of [`super::boundary_guard`]. An iterated counterterm carries the joint
//! expectation at its merged point `k**`, never a product of single expectations.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::sync::Arc;

use color_eyre::Result;
use itertools::Itertools;
use linnet::half_edge::involution::{EdgeIndex, EdgeVec, Orientation};
use linnet::half_edge::subgraph::subset::SubSet;
use linnet::half_edge::subgraph::{Inclusion, ModifySubSet, SuBitGraph, SubSetLike, SubSetOps};
use symbolica::domains::dual::HyperDual;
use thiserror::Error;
use typed_index_collections::{TiSlice, TiVec};

use crate::cff::{Esurface, OrientationID};
use crate::graph::{FinalizedCut, Graph, LmbIndex, LoopMomentumBasis};
use crate::integrands::process::evaluators::SingleOrAllOrientations;
use crate::momentum::sample::{LoopIndex, MomentumSample, SubspaceData};
use crate::processes::threshold_counterterms::{
    ThresholdCountertermMetadataRegistry, ThresholdCountertermSide,
};
use crate::processes::{CutGroup, CutGroupId, CutId, LeftThresholdId, RightThresholdId};
use crate::subtraction::lu_counterterm::{
    LUVariantSubspaces, SectorCountertermWeight, ThresholdCountertermWeights,
    dualize_external_momenta,
};
use crate::utils::hyperdual_utils::DualOrNot;
use crate::utils::{F, FloatLike};

use super::boundary_guard::{BoundaryGuard, BoundaryGuardError, residue_sector_distribution};
use super::classification::{FamilyBoundaries, FamilyClassifier, SectorClassificationError};
use super::cut_family::{CutFamily, CutFamilyError, CutSides, ReducedGraph};
use super::cut_mask::{CutMask, FamilyCutId};
use super::jet_scalar::JetScalar;
use super::memo_cache::MemoCache;
use super::multichannel::{ChannelWeightError, MultiChannelError, SectorChannelWeights};
use super::sector_plan::{
    CutFamilySectorPlan, IrBlockPlan, IrConnectivity, SectorPlanner, SectorPlannerError,
    SubtractionComponent,
};
use super::threshold_selection::{
    CutThresholdVariantSelection, RESIDUE_SIDES, ResidueSelection, ResidueThresholds,
    ThresholdShare, ThresholdTarget,
};

/// The largest family whose `2^N` sectors are all validated at warm-up.
pub(crate) const FULL_SECTOR_COVERAGE_SIZE: usize = 10;

/// Why a generated graph cannot be evaluated with observable-sectored threshold subtraction.
#[derive(Debug, Error)]
pub enum ObservableSectorSetupError {
    #[error("the multi-channel scale Q must be positive and finite, not {scale}")]
    InvalidScale { scale: f64 },
    #[error(
        "observable_sectors.boundary_guard must be finite with 0 <= delta_0 < delta_1, or \
         [0, 0] for a sharp boundary, not [{lower}, {upper}]"
    )]
    InvalidBoundaryGuard { lower: f64, upper: f64 },
    #[error(
        "observable_sectors.partition_observables names '{name}', which is not configured under \
         `[observables]`"
    )]
    UnknownPartitionObservable { name: String },
    #[error("cut group {cut_group} has no physical cuts")]
    EmptyCutGroup { cut_group: usize },
    #[error(
        "the merged cuts {first} and {second} of cut group {cut_group} produce different \
         final-state particles, so one sector decision cannot describe their events"
    )]
    MixedFinalStates {
        cut_group: usize,
        first: CutId,
        second: CutId,
    },
    #[error(
        "{side:?} threshold {threshold} of cut group {cut_group} matches the E-surfaces of several \
         selected cut groups or has several variants of equal rank whose subspaces fit the \
         subtraction space"
    )]
    AmbiguousThreshold {
        cut_group: usize,
        side: ThresholdCountertermSide,
        threshold: usize,
    },
    #[error(
        "the selected cuts compatible with orientation {orientation} do not form a valid cut poset"
    )]
    Family {
        orientation: usize,
        #[source]
        source: CutFamilyError,
    },
    #[error(
        "the residue of cut {cut} needs a counterterm for threshold cut {threshold}, which was \
         not generated; generate with `skip_thresholds_that_are_cuts = false`"
    )]
    MissingCutThreshold { cut: CutId, threshold: CutId },
    #[error(
        "threshold cut {threshold} lies on both sides of the merged cut {cut}, so no single \
         counterterm side subtracts it"
    )]
    ThresholdOnBothSides { cut: CutId, threshold: CutId },
    #[error(
        "threshold cut {threshold} of cut {cut} is subtracted in G^o_{fragment}, whose loops \
         contain no generated counterterm space of that threshold; generate with \
         `generate_observable_sector_variants = true`"
    )]
    UnsupportedSubtractionSpace {
        fragment: CutMask,
        cut: CutId,
        threshold: CutId,
    },
    #[error(
        "the non-cut {side:?} threshold {threshold} of cut {cut} is subtracted in \
         G^o_{fragment}, but no generated variant of it has its subspace in the loops through it \
         on that side of G^o_{fragment}"
    )]
    UnsupportedNonCutThreshold {
        fragment: CutMask,
        cut: CutId,
        side: ThresholdCountertermSide,
        threshold: usize,
    },
    #[error(transparent)]
    Planner(#[from] SectorPlannerError),
}

/// Why a counterterm weight cannot be evaluated at one point.
#[derive(Debug, Error)]
pub(crate) enum SectorWeightError {
    #[error(transparent)]
    Planner(#[from] SectorPlannerError),
    #[error(transparent)]
    Guard(#[from] BoundaryGuardError),
    #[error(transparent)]
    MultiChannel(#[from] MultiChannelError),
    #[error("the point cannot be assigned to observable sectors")]
    Classification(#[from] SectorClassificationError),
    #[error("a sector of the point has an invalid subtraction space")]
    Setup(#[from] ObservableSectorSetupError),
    #[error("the observable-sector weight {weight} is not finite")]
    NonFiniteWeight { weight: String },
}

impl SectorWeightError {
    /// Whether the error concerns the evaluated point, whose weight is then not a number, rather
    /// than the consistency of the runtime.
    fn invalidates_point(&self) -> bool {
        match self {
            Self::Guard(_) | Self::Classification(_) | Self::NonFiniteWeight { .. } => true,
            Self::Planner(_) | Self::MultiChannel(_) | Self::Setup(_) => false,
        }
    }
}

/// Group-level cut poset for one CFF orientation (or set of orientations sharing the same
/// forward-flowing member cuts).
///
/// Each [`FamilyCutId`] represents one distinct active [`CutGroupId`] (so merged cuts sharing a
/// normalized E-surface form one node with a single E-surface, sector decision, and residue).
#[derive(Clone, Debug)]
pub(super) struct CutGroupFamily {
    cut_family: CutFamily,
    groups: TiVec<FamilyCutId, CutGroupId>,
    representative_cuts: TiVec<FamilyCutId, CutId>,
    member_positions: TiVec<FamilyCutId, CutMask>,
    all_member_cut_hedges: TiVec<FamilyCutId, SuBitGraph>,
    union_lefts: TiVec<FamilyCutId, SuBitGraph>,
    union_rights: TiVec<FamilyCutId, SuBitGraph>,
    /// The `(left, right)` sides of every member cut, indexed by its position in `cut_family`.
    member_sides: TiVec<FamilyCutId, (SuBitGraph, SuBitGraph)>,
    /// The elements of the cycle space of the graph.
    cycles: Vec<SuBitGraph>,
    /// When set (unified orientation-summed family), restricts IR connectivity and precedence to
    /// member cut pairs that flow forward together in at least one active CFF orientation.
    co_occurring_member_pairs: Option<BTreeSet<(FamilyCutId, FamilyCutId)>>,
}

impl CutGroupFamily {
    pub(super) fn try_new(
        graph: &Graph,
        cuts: &TiSlice<CutId, FinalizedCut>,
        cut_groups: &TiSlice<CutGroupId, CutGroup>,
        compatible: &[(CutGroupId, Vec<CutId>)],
    ) -> Result<Self, CutFamilyError> {
        let mut flat_cuts = Vec::new();
        let mut group_ranges = Vec::with_capacity(compatible.len());
        for (group_id, forward_members) in compatible {
            let start = flat_cuts.len();
            flat_cuts.extend_from_slice(forward_members);
            group_ranges.push((*group_id, start..flat_cuts.len()));
        }
        let cut_family = CutFamily::try_new_poset(
            &graph.underlying,
            flat_cuts.iter().map(|&cut| CutSides::from(&cuts[cut])),
        )?;
        let mut pos_of_input = vec![FamilyCutId(0); flat_cuts.len()];
        for pos in cut_family.all_cuts().iter() {
            pos_of_input[cut_family.input_position(pos)] = pos;
        }

        let member_sides = cut_family
            .all_cuts()
            .iter()
            .map(|pos| {
                let cut = &cuts[flat_cuts[cut_family.input_position(pos)]];
                (cut.left.clone(), cut.right.clone())
            })
            .collect();

        let mut entries = group_ranges
            .into_iter()
            .map(|(group_id, range)| {
                let members: CutMask = range.clone().map(|idx| pos_of_input[idx]).collect();
                let first_member = members
                    .first()
                    .expect("compatible cut group has at least one forward member cut");
                (first_member, group_id, members, range)
            })
            .collect_vec();
        entries.sort_by_key(|&(first_member, group_id, _, _)| (first_member, group_id));

        let mut groups = TiVec::with_capacity(entries.len());
        let mut representative_cuts = TiVec::with_capacity(entries.len());
        let mut member_positions = TiVec::with_capacity(entries.len());
        let mut all_member_cut_hedges = TiVec::with_capacity(entries.len());
        let mut union_lefts = TiVec::with_capacity(entries.len());
        let mut union_rights = TiVec::with_capacity(entries.len());
        for (_, group_id, members, range) in entries {
            let group = &cut_groups[group_id];
            let mut deleted: SuBitGraph = graph.empty_subgraph();
            for &cut_id in &group.cuts {
                deleted.union_with(&cuts[cut_id].cut.as_subgraph());
            }
            let mut union_left: SuBitGraph = graph.empty_subgraph();
            let mut union_right: SuBitGraph = graph.empty_subgraph();
            for &cut_id in &flat_cuts[range] {
                union_left.union_with(&cuts[cut_id].left);
                union_right.union_with(&cuts[cut_id].right);
            }
            groups.push(group_id);
            representative_cuts.push(group.cuts[0]);
            member_positions.push(members);
            all_member_cut_hedges.push(deleted);
            union_lefts.push(union_left);
            union_rights.push(union_right);
        }

        Ok(Self {
            cut_family,
            groups,
            representative_cuts,
            member_positions,
            all_member_cut_hedges,
            union_lefts,
            union_rights,
            member_sides,
            cycles: cycle_space(graph),
            co_occurring_member_pairs: None,
        })
    }

    /// Build one unified group-level poset covering all active orientations (for orientation-summed
    /// evaluators such as `explicit_orientation_sum_only = true` or `SummedFunctionMap`).
    pub(super) fn try_new_unified(
        graph: &Graph,
        cuts: &TiSlice<CutId, FinalizedCut>,
        cut_groups: &TiSlice<CutGroupId, CutGroup>,
        orientation_compatibles: &[Vec<(CutGroupId, Vec<CutId>)>],
    ) -> Result<Self, CutFamilyError> {
        let mut group_members: BTreeMap<CutGroupId, BTreeSet<CutId>> = BTreeMap::new();
        for compatible in orientation_compatibles {
            for (group_id, forward_members) in compatible {
                group_members
                    .entry(*group_id)
                    .or_default()
                    .extend(forward_members.iter().copied());
            }
        }
        let unified: Vec<(CutGroupId, Vec<CutId>)> = group_members
            .into_iter()
            .map(|(group_id, members)| (group_id, members.into_iter().collect()))
            .collect();
        let mut family = Self::try_new(graph, cuts, cut_groups, &unified)?;
        let mut pos_by_cut: BTreeMap<CutId, FamilyCutId> = BTreeMap::new();
        let mut flat_index = 0usize;
        for (_, members) in &unified {
            for &cut_id in members {
                let pos = family
                    .cut_family
                    .all_cuts()
                    .iter()
                    .find(|&p| family.cut_family.input_position(p) == flat_index)
                    .expect("unified cut is present in cut_family");
                pos_by_cut.insert(cut_id, pos);
                flat_index += 1;
            }
        }
        let mut co_occurring = BTreeSet::new();
        for compatible in orientation_compatibles {
            let present = compatible
                .iter()
                .flat_map(|(_, members)| members)
                .filter_map(|cut_id| pos_by_cut.get(cut_id).copied())
                .collect_vec();
            for &first in &present {
                for &second in &present {
                    if first != second {
                        co_occurring.insert((first, second));
                    }
                }
            }
        }
        family.co_occurring_member_pairs = Some(co_occurring);
        Ok(family)
    }

    fn members_co_occur(&self, first: FamilyCutId, second: FamilyCutId) -> bool {
        self.co_occurring_member_pairs
            .as_ref()
            .is_none_or(|pairs| pairs.contains(&(first, second)))
    }

    pub(super) fn len(&self) -> usize {
        self.groups.len()
    }

    pub(super) fn all_groups(&self) -> CutMask {
        CutMask::all(self.len())
    }

    pub(super) fn groups(&self) -> &TiSlice<FamilyCutId, CutGroupId> {
        &self.groups
    }

    pub(super) fn representative_cuts(&self) -> &TiSlice<FamilyCutId, CutId> {
        &self.representative_cuts
    }

    pub(super) fn ir_connectivity(&self, graph: &Graph) -> IrConnectivity {
        let mut pairs = Vec::new();
        for first in self.all_groups().iter() {
            for second in self.all_groups().iter().filter(|&other| other > first) {
                let connected = self.member_positions[first].iter().any(|m1| {
                    self.member_positions[second].iter().any(|m2| {
                        self.members_co_occur(m1, m2)
                            && self.cut_family.are_ir_connected(&graph.underlying, m1, m2)
                    })
                });
                if connected {
                    pairs.push((first, second));
                }
            }
        }
        IrConnectivity::try_from_pairs(self.len(), pairs)
            .expect("group-level IR connectivity pairs are within range and distinct")
    }

    /// Whether at least one forward member cut of `earlier` lies strictly on the initial-state
    /// side of at least one forward member cut of `later` (so their E-surfaces can co-occur in
    /// the same CFF denominator product of this orientation).
    pub(super) fn precedes(&self, earlier: FamilyCutId, later: FamilyCutId) -> bool {
        earlier != later
            && self.member_positions[earlier].iter().any(|m1| {
                self.member_positions[later]
                    .iter()
                    .any(|m2| self.members_co_occur(m1, m2) && self.cut_family.precedes(m1, m2))
            })
    }

    /// Whether the residue of `position` carries the E-surface of `threshold` on `side`: two
    /// co-occurring member cuts are ordered accordingly and the vertices between them form one
    /// connected subgraph. A disconnected sandwich is no CFF threshold, so no counterterm is
    /// generated for it.
    pub(super) fn has_threshold(
        &self,
        graph: &Graph,
        position: FamilyCutId,
        side: ThresholdCountertermSide,
        threshold: FamilyCutId,
    ) -> bool {
        self.member_positions[position].iter().any(|member| {
            self.member_positions[threshold].iter().any(|other| {
                if !self.members_co_occur(member, other) {
                    return false;
                }
                let (left, right) = &self.member_sides[member];
                let (other_left, other_right) = &self.member_sides[other];
                let sandwich = match side {
                    ThresholdCountertermSide::Left if self.cut_family.precedes(other, member) => {
                        left.intersection(other_right)
                    }
                    ThresholdCountertermSide::Right if self.cut_family.precedes(member, other) => {
                        right.intersection(other_left)
                    }
                    _ => return false,
                };
                graph.underlying.is_connected(&sandwich)
            })
        })
    }

    /// The side of the residue of `position` on which it carries the E-surface of `threshold`,
    /// if any.
    ///
    /// # Errors
    ///
    /// Returns [`ObservableSectorSetupError::ThresholdOnBothSides`] when merged member cuts of
    /// `position` enclose `threshold`, so that the residue meets it on either side.
    pub(super) fn threshold_side(
        &self,
        graph: &Graph,
        position: FamilyCutId,
        threshold: FamilyCutId,
    ) -> Result<Option<ThresholdCountertermSide>, ObservableSectorSetupError> {
        let [left, right] =
            RESIDUE_SIDES.map(|side| self.has_threshold(graph, position, side, threshold));
        match (left, right) {
            (true, true) => Err(ObservableSectorSetupError::ThresholdOnBothSides {
                cut: self.representative_cuts[position],
                threshold: self.representative_cuts[threshold],
            }),
            (true, false) => Ok(Some(ThresholdCountertermSide::Left)),
            (false, true) => Ok(Some(ThresholdCountertermSide::Right)),
            (false, false) => Ok(None),
        }
    }

    /// The cuts of `fragment` that `G^o` deletes when the residue of `position` subtracts
    /// `threshold` on `side`.
    ///
    /// Cuts that are incomparable with `position` or `threshold` belong to other CFF
    /// orientations, and cuts beyond `threshold` carry the opposite `±i pi`
    /// integrated-counterterm sign for it, so only the cuts comparable with both and on the same
    /// side of `threshold` as `position` are deleted.
    pub(super) fn deleted_cuts(
        &self,
        fragment: CutMask,
        position: FamilyCutId,
        side: ThresholdCountertermSide,
        threshold: FamilyCutId,
    ) -> CutMask {
        self.comparable_subset(self.comparable_subset(fragment, position), threshold)
            .iter()
            .filter(|&other| match side {
                ThresholdCountertermSide::Right => self.precedes(other, threshold),
                ThresholdCountertermSide::Left => self.precedes(threshold, other),
                ThresholdCountertermSide::Amplitude => false,
            })
            .collect()
    }

    pub(super) fn are_comparable(&self, first: FamilyCutId, second: FamilyCutId) -> bool {
        first == second || self.precedes(first, second) || self.precedes(second, first)
    }

    pub(super) fn comparable_subset(&self, groups: CutMask, group: FamilyCutId) -> CutMask {
        groups
            .iter()
            .filter(|&other| self.are_comparable(other, group))
            .collect()
    }

    pub(super) fn reduced_graph(&self, graph: &Graph, groups: CutMask) -> ReducedGraph {
        let mut deleted: SuBitGraph = graph.empty_subgraph();
        for group in groups.iter() {
            deleted.union_with(&self.all_member_cut_hedges[group]);
        }
        self.cut_family
            .reduced_graph_excluding(&graph.underlying, groups, &deleted)
    }

    pub(super) fn crosses(&self, group: FamilyCutId, reduced: &ReducedGraph) -> bool {
        self.member_positions[group]
            .iter()
            .any(|member| self.cut_family.crosses(member, reduced))
    }

    pub(super) fn side_subgraph(
        &self,
        group: FamilyCutId,
        side: ThresholdCountertermSide,
    ) -> &SuBitGraph {
        match side {
            ThresholdCountertermSide::Left => &self.union_lefts[group],
            ThresholdCountertermSide::Right => &self.union_rights[group],
            ThresholdCountertermSide::Amplitude => {
                unreachable!("cross-section observable sectors never inspect amplitude sides")
            }
        }
    }

    /// Connected components of `fragment.one_particle_irreducible() ∩ side_subgraph(group, side)`
    /// that share at least one edge with `threshold`.
    pub(super) fn threshold_side_subgraph(
        &self,
        graph: &Graph,
        fragment: &ReducedGraph,
        group: FamilyCutId,
        side: ThresholdCountertermSide,
        threshold: FamilyCutId,
    ) -> SuBitGraph {
        let fragment_side = fragment
            .one_particle_irreducible()
            .intersection(self.side_subgraph(group, side));
        touched_components(
            graph,
            &fragment_side,
            &self.all_member_cut_hedges[threshold],
        )
    }

    /// The cuts of `candidates` whose deletion destroys `cycle`.
    fn interference(&self, cycle: &SuBitGraph, candidates: CutMask) -> CutMask {
        candidates
            .iter()
            .filter(|&cut| {
                !cycle
                    .intersection(&self.all_member_cut_hedges[cut])
                    .is_empty()
            })
            .collect()
    }

    /// Subsets of `deletable` containing `position`, one for every distinct loop content that
    /// `G^o_S` takes over all such subsets `S`.
    ///
    /// The loops of `G^o_S` are the cycles `z` with `S ∩ F_z = ∅`, where `F_z` are the cuts that
    /// destroy `z`. The largest set with the same loops as `S` is the intersection of the
    /// `deletable \ F_z` over the surviving cycles, so the distinct contents are the
    /// intersections of these sets. They correspond to flats of the cographic matroid of the
    /// graph, whose number is polynomial in the edge count at fixed loop count, unlike the
    /// `2^N` subsets.
    pub(super) fn distinct_deletions(
        &self,
        deletable: CutMask,
        position: FamilyCutId,
    ) -> BTreeSet<CutMask> {
        let mut closed = BTreeSet::from([deletable]);
        for cycle in &self.cycles {
            let survivors = deletable.difference(self.interference(cycle, deletable));
            if survivors.contains(position) {
                let smaller = closed
                    .iter()
                    .map(|set| set.intersection(survivors))
                    .collect_vec();
                closed.extend(smaller);
            }
        }
        closed
    }

    /// Whether `threshold` keeps a loop on `side` of `position` in `G^o_{deleted}`.
    pub(super) fn threshold_has_loop(
        &self,
        graph: &Graph,
        deleted: CutMask,
        position: FamilyCutId,
        side: ThresholdCountertermSide,
        threshold: FamilyCutId,
    ) -> Option<ReducedGraph> {
        let fragment = self.reduced_graph(graph, deleted);
        if !self.crosses(threshold, &fragment) {
            return None;
        }
        let touched = self.threshold_side_subgraph(graph, &fragment, position, side, threshold);
        (graph.underlying.cyclotomatic_number(&touched) > 0).then_some(fragment)
    }

    /// The maximal subsets `C_j` of `compatible`, all containing `position`, after whose deletion
    /// `threshold` still has a loop on `side` of `position`.
    ///
    /// The threshold keeps such a loop exactly when some cycle `z` of the graph through a
    /// threshold edge lies on that side and avoids every deleted cut. Every cycle is an element
    /// of the cycle space, the `2^L` sums of fundamental cycles of the loop-momentum basis, and
    /// `z` survives the deletion of `S` iff `S ∩ F_z = ∅` for its interference mask
    /// `F_z = { c in compatible | z meets the edges of c }`. The candidates are therefore the
    /// sets `compatible \ F_z` containing `position`, which are deduplicated, reduced to the
    /// maximal ones and checked against the reduced graph.
    pub(super) fn maximal_loop_carrying_subsets(
        &self,
        graph: &Graph,
        compatible: CutMask,
        position: FamilyCutId,
        side: ThresholdCountertermSide,
        threshold: FamilyCutId,
    ) -> Vec<CutMask> {
        let side_subgraph = self.side_subgraph(position, side);
        let threshold_hedges = &self.all_member_cut_hedges[threshold];
        let candidates = self
            .cycles
            .iter()
            .filter(|cycle| {
                !cycle.intersection(threshold_hedges).is_empty() && side_subgraph.includes(*cycle)
            })
            .map(|cycle| compatible.difference(self.interference(cycle, compatible)))
            .filter(|candidate| candidate.contains(position) && *candidate != compatible)
            .collect::<BTreeSet<_>>();
        let maximal = candidates
            .iter()
            .copied()
            .filter(|candidate| {
                !candidates
                    .iter()
                    .any(|other| other != candidate && candidate.is_subset(*other))
            })
            .sorted_by_key(|candidate| (Reverse(candidate.len()), *candidate))
            .collect_vec();
        maximal
            .into_iter()
            .filter(|&candidate| {
                self.threshold_has_loop(graph, candidate, position, side, threshold)
                    .is_some()
            })
            .collect()
    }
}

/// The hedges of `edges`.
pub(super) fn edge_hedges(graph: &Graph, edges: impl IntoIterator<Item = EdgeIndex>) -> SuBitGraph {
    let mut hedges: SuBitGraph = graph.empty_subgraph();
    for edge in edges {
        hedges.union_with(&graph.get_edge_subgraph(edge));
    }
    hedges
}

/// The connected components of `subgraph` that contain a hedge of `hedges`.
pub(super) fn touched_components(
    graph: &Graph,
    subgraph: &SuBitGraph,
    hedges: &SuBitGraph,
) -> SuBitGraph {
    let mut touched: SuBitGraph = graph.empty_subgraph();
    for component in graph.underlying.connected_components(subgraph) {
        if !component.intersection(hedges).is_empty() {
            touched.union_with(&component);
        }
    }
    touched
}

/// The elements of the cycle space of `graph` with at least one edge, as edge subgraphs: the
/// `2^L - 1` non-trivial sums over GF(2) of the fundamental cycles of its loop-momentum basis.
fn cycle_space(graph: &Graph) -> Vec<SuBitGraph> {
    let lmb = &graph.loop_momentum_basis;
    let loop_count = lmb.loop_edges.len();
    let cycle_bits = lmb
        .edge_signatures
        .iter()
        .map(|(edge, signature)| {
            let bits = signature
                .internal
                .to_momtrop_format()
                .iter()
                .enumerate()
                .filter(|(_, coefficient)| **coefficient != 0)
                .fold(0u64, |bits, (loop_index, _)| bits | (1 << loop_index));
            (edge, bits)
        })
        .collect_vec();
    (1u64..(1 << loop_count))
        .map(|combination| {
            let mut cycle: SuBitGraph = graph.empty_subgraph();
            for (edge, bits) in &cycle_bits {
                if (bits & combination).count_ones() % 2 == 1 {
                    cycle.union_with(&graph.get_edge_subgraph(*edge));
                }
            }
            cycle
        })
        .collect()
}

/// The sectors of a family validated at warm-up, and whether they are all of them.
///
/// Families of at most [`FULL_SECTOR_COVERAGE_SIZE`] cuts validate all `2^N` sectors. Larger
/// families validate the sectors of at most `L` cuts, where `L` is the loop count, their
/// complements, which hold every cut but at most `L`, and the maximal sets of pairwise
/// IR-disconnected cuts grown greedily from every cut. The subtraction spaces of a sector
/// outside this coverage are validated when a sample first reaches it.
pub(super) fn warm_up_sectors(
    connectivity: &IrConnectivity,
    loop_count: usize,
) -> (Vec<CutMask>, bool) {
    let family = CutMask::all(connectivity.len());
    if connectivity.len() <= FULL_SECTOR_COVERAGE_SIZE {
        return (family.supersets_within(CutMask::EMPTY).collect(), true);
    }
    let mut sectors = BTreeSet::new();
    let mut small = vec![CutMask::EMPTY];
    for _ in 0..loop_count.max(1) {
        small = small
            .iter()
            .flat_map(|&sector| {
                family
                    .difference(sector)
                    .iter()
                    .filter(move |&cut| sector.iter().all(|other| other < cut))
                    .map(move |cut| {
                        let mut larger = sector;
                        larger.insert(cut);
                        larger
                    })
            })
            .collect();
        sectors.extend(small.iter().copied());
    }
    sectors.insert(CutMask::EMPTY);
    let complements = sectors
        .iter()
        .map(|&sector| family.difference(sector))
        .collect_vec();
    sectors.extend(complements);
    for seed in family.iter() {
        let mut independent: CutMask = [seed].into_iter().collect();
        for cut in family.iter() {
            if !independent.contains(cut)
                && connectivity.neighbours(cut).intersection(independent) == CutMask::EMPTY
            {
                independent.insert(cut);
            }
        }
        sectors.insert(independent);
    }
    (sectors.into_iter().collect(), false)
}

/// The CFF orientations sharing one cut-group family, with the plans of its sectors.
#[derive(Clone, Debug)]
struct OrientationFamily {
    family: CutGroupFamily,
    /// Minimal even-power exponent `p_m = ceil(max_occurrence / 2) >= 1` for each cut in the
    /// family, so `(eta_m^2 / Q^2)^{p_m}` kills poles of order up to `2 * p_m` completely.
    cut_powers: TiVec<FamilyCutId, usize>,
    positions: BTreeMap<CutGroupId, FamilyCutId>,
    orientations: SubSet<OrientationID>,
    /// `orientations` restricted to the runtime orientation filter.
    filtered: SubSet<OrientationID>,
    planner: SectorPlanner,
    /// The counterterms of every `(fragment K_b, position)` resolved so far.
    selections: MemoCache<(CutMask, FamilyCutId), ResidueSelection>,
    active_single_thresholds: BTreeSet<(FamilyCutId, ThresholdCountertermSide, usize)>,
    active_iterated_thresholds: BTreeSet<(FamilyCutId, usize, usize)>,
    /// Whether every sector was validated at warm-up.
    complete_coverage: bool,
    validated_sector_count: usize,
}

impl OrientationFamily {
    /// Plan `family` and validate the subtraction spaces of its warm-up sectors.
    fn try_new(
        source: &ObservableSectorGraph<'_>,
        residue_thresholds: &TiSlice<CutGroupId, ResidueThresholds>,
        family: CutGroupFamily,
        orientations: SubSet<OrientationID>,
    ) -> Result<Self, ObservableSectorSetupError> {
        let planner = SectorPlanner::new(family.ir_connectivity(source.graph));
        let loop_count = source.graph.loop_momentum_basis.loop_edges.len();
        let (sectors, complete_coverage) = warm_up_sectors(planner.connectivity(), loop_count);
        let groups = family.groups();
        let mut resolved = Self {
            cut_powers: groups
                .iter()
                .map(|&group| {
                    source.cut_groups[group]
                        .related_esurface_group
                        .max_occurence
                        .div_ceil(2)
                        .max(1)
                })
                .collect(),
            positions: groups
                .iter_enumerated()
                .map(|(position, &group)| (group, position))
                .collect(),
            filtered: source
                .orientations
                .keys()
                .map(|orientation| {
                    orientations.includes(&orientation)
                        && source.orientation_filter.includes(&orientation)
                })
                .collect(),
            orientations,
            planner,
            selections: MemoCache::default(),
            active_single_thresholds: BTreeSet::new(),
            active_iterated_thresholds: BTreeSet::new(),
            complete_coverage,
            validated_sector_count: sectors.len(),
            family,
        };
        let mut validated = BTreeSet::new();
        for sector in sectors {
            let plan = resolved.planner.plan(sector)?;
            for component in plan
                .blocks()
                .iter()
                .flat_map(|block| &block.kept_masks)
                .flat_map(|kept| &kept.components)
            {
                for position in component.cuts.iter() {
                    if !validated.insert((component.cuts, position)) {
                        continue;
                    }
                    let residue = &residue_thresholds[resolved.family.groups()[position]];
                    let selection =
                        resolved.selection(source.graph, residue, component.cuts, position)?;
                    resolved.activate(position, RESIDUE_SIDES.map(|side| selection.selected(side)));
                }
            }
        }
        if !complete_coverage {
            // A sector resolved on first use may subtract any threshold of a residue.
            for position in resolved.family.all_groups().iter() {
                let residue = &residue_thresholds[resolved.family.groups()[position]];
                resolved.activate(
                    position,
                    RESIDUE_SIDES.map(|side| (0..residue.side(side).len()).collect()),
                );
            }
        }
        Ok(resolved)
    }

    /// Mark the left and right `thresholds` of the residue of `position`, and their pairs, as
    /// contributing in some sector.
    fn activate(&mut self, position: FamilyCutId, thresholds: [BTreeSet<usize>; 2]) {
        for (side, thresholds) in RESIDUE_SIDES.into_iter().zip(&thresholds) {
            self.active_single_thresholds
                .extend(thresholds.iter().map(|&id| (position, side, id)));
        }
        let [left, right] = &thresholds;
        self.active_iterated_thresholds.extend(
            left.iter()
                .cartesian_product(right)
                .map(|(&left, &right)| (position, left, right)),
        );
    }

    /// The counterterms that `residue`, the residue of `position`, subtracts in `fragment`,
    /// resolved and validated on first use.
    fn selection(
        &self,
        graph: &Graph,
        residue: &ResidueThresholds,
        fragment: CutMask,
        position: FamilyCutId,
    ) -> Result<Arc<ResidueSelection>, ObservableSectorSetupError> {
        self.selections
            .get_or_try_insert_with((fragment, position), || {
                ResidueSelection::resolve(
                    graph,
                    &self.family,
                    self.planner.connectivity(),
                    residue,
                    fragment,
                    position,
                )
            })
    }

    /// The share of the counterterm `threshold_id` of `target` on `side` in `component`, or
    /// `None` when the component does not subtract it.
    fn component_share<'s>(
        &self,
        selection: &'s ResidueSelection,
        component: &SubtractionComponent,
        side: ThresholdCountertermSide,
        threshold_id: usize,
        target: ThresholdTarget,
    ) -> Option<ThresholdShare<'s>> {
        match target {
            ThresholdTarget::Other => selection
                .others
                .contains(&(side, threshold_id))
                .then_some(ThresholdShare::Full),
            ThresholdTarget::CutGroup(group) => {
                let threshold = *self.positions.get(&group)?;
                component
                    .remaining_thresholds
                    .contains(threshold)
                    .then(|| selection.cut_share(side, threshold, threshold_id))?
            }
        }
    }
}

/// The thresholds that one LU cut group carries, as runtime E-surfaces and subspaces.
pub(crate) struct CutGroupThresholds<'a> {
    pub left: &'a [Esurface],
    pub right: &'a [Esurface],
    pub default_subspaces: &'a (SubspaceData, SubspaceData),
    pub variant_subspaces: Option<&'a LUVariantSubspaces>,
}

impl<'a> CutGroupThresholds<'a> {
    pub(super) fn esurfaces(&self, side: ThresholdCountertermSide) -> &'a [Esurface] {
        match side {
            ThresholdCountertermSide::Left => self.left,
            ThresholdCountertermSide::Right => self.right,
            ThresholdCountertermSide::Amplitude => &[],
        }
    }

    pub(super) fn subspace(
        &self,
        side: ThresholdCountertermSide,
        threshold: usize,
    ) -> &'a SubspaceData {
        match (side, self.variant_subspaces) {
            (ThresholdCountertermSide::Left, Some(variants)) => {
                &variants.left[LeftThresholdId::from(threshold)]
            }
            (ThresholdCountertermSide::Right, Some(variants)) => {
                &variants.right[RightThresholdId::from(threshold)]
            }
            (ThresholdCountertermSide::Left, None) => &self.default_subspaces.0,
            (ThresholdCountertermSide::Right, None) => &self.default_subspaces.1,
            (ThresholdCountertermSide::Amplitude, _) => {
                unreachable!("cross-section observable sectors never inspect amplitude thresholds")
            }
        }
    }

    /// Whether `threshold` on `side` was generated only for observable sectors.
    pub(super) fn is_observable_sector_variant(
        &self,
        side: ThresholdCountertermSide,
        threshold: usize,
        metadata_registry: Option<&ThresholdCountertermMetadataRegistry>,
    ) -> bool {
        let (Some(registry), Some(variants)) = (metadata_registry, self.variant_subspaces) else {
            return false;
        };
        let variant_id = match side {
            ThresholdCountertermSide::Left => {
                variants.left_variant_ids[LeftThresholdId::from(threshold)]
            }
            ThresholdCountertermSide::Right => {
                variants.right_variant_ids[RightThresholdId::from(threshold)]
            }
            ThresholdCountertermSide::Amplitude => return false,
        };
        registry.is_observable_sector_only_variant(variant_id)
    }
}

/// Graph data from which the observable-sector runtime of a cross-section graph is built.
pub(crate) struct ObservableSectorGraph<'a> {
    pub graph: &'a Graph,
    pub all_lmbs: &'a TiVec<LmbIndex, LoopMomentumBasis>,
    pub cuts: &'a TiSlice<CutId, FinalizedCut>,
    /// The sorted final-state PDG codes of the event of every cut.
    pub final_state_pdgs: &'a TiSlice<CutId, Vec<isize>>,
    pub cut_esurfaces: &'a TiSlice<CutId, Esurface>,
    pub cut_groups: &'a TiSlice<CutGroupId, CutGroup>,
    pub active_cut_groups: &'a TiSlice<CutGroupId, bool>,
    pub thresholds: TiVec<CutGroupId, CutGroupThresholds<'a>>,
    pub metadata_registry: Option<&'a ThresholdCountertermMetadataRegistry>,
    pub orientations: &'a TiSlice<OrientationID, EdgeVec<Orientation>>,
    pub orientation_filter: &'a SubSet<OrientationID>,
    /// Whether the evaluators can be restricted to a subset of the orientations.
    pub selects_orientations: bool,
}

/// The validated user settings of the runtime.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct ObservableSectorParameters {
    /// The multichannel scale `Q`.
    pub scale: f64,
    /// The boundary-guard band `[delta_0, delta_1]`.
    pub boundary_guard: [f64; 2],
    /// The observables whose common refinement with the global selectors defines the sectors.
    pub partition_observables: Vec<String>,
}

impl ObservableSectorParameters {
    /// Validate the scale and boundary-guard band, which is either `[0, 0]`, the sharp
    /// boundary, or of positive width.
    ///
    /// # Errors
    ///
    /// Returns [`ObservableSectorSetupError::InvalidScale`] or
    /// [`ObservableSectorSetupError::InvalidBoundaryGuard`].
    pub(crate) fn try_new(
        scale: f64,
        boundary_guard: [f64; 2],
        partition_observables: Vec<String>,
    ) -> Result<Self, ObservableSectorSetupError> {
        if !(scale.is_finite() && scale > 0.0) {
            return Err(ObservableSectorSetupError::InvalidScale { scale });
        }
        let [lower, upper] = boundary_guard;
        // A band of vanishing width at a positive distance would be a sharp boundary displaced
        // from the physical one, with no smooth ramp to differentiate.
        let sharp = lower == 0.0 && upper == 0.0;
        if !(sharp || upper.is_finite() && 0.0 <= lower && lower < upper) {
            return Err(ObservableSectorSetupError::InvalidBoundaryGuard { lower, upper });
        }
        Ok(Self {
            scale,
            boundary_guard,
            partition_observables,
        })
    }
}

/// The observable-sector data of one cross-section graph, built at warm-up.
#[derive(Clone, Debug)]
pub(crate) struct ObservableSectorRuntime {
    families: Vec<OrientationFamily>,
    residue_thresholds: TiVec<CutGroupId, ResidueThresholds>,
    /// The order of the LU pole of every cut group.
    lu_pole_orders: TiVec<CutGroupId, usize>,
    parameters: ObservableSectorParameters,
    graph_name: String,
    /// Whether one family describes the sum over all orientations because the evaluators cannot
    /// select them.
    unified: bool,
}

impl ObservableSectorRuntime {
    /// Group the orientations by cut family, plan and validate the sectors and check that each
    /// counterterm a sector requires was generated in a compatible space.
    pub(crate) fn try_new(
        source: ObservableSectorGraph<'_>,
        parameters: ObservableSectorParameters,
    ) -> Result<Self, ObservableSectorSetupError> {
        let active_groups: TiVec<CutGroupId, bool> = source
            .cut_groups
            .iter_enumerated()
            .map(|(group_id, group)| {
                if !source.active_cut_groups[group_id] {
                    return Ok(false);
                }
                let Some((&first, rest)) = group.cuts.split_first() else {
                    return Err(ObservableSectorSetupError::EmptyCutGroup {
                        cut_group: group_id.0,
                    });
                };
                if let Some(&second) = rest
                    .iter()
                    .find(|&&cut| source.final_state_pdgs[cut] != source.final_state_pdgs[first])
                {
                    return Err(ObservableSectorSetupError::MixedFinalStates {
                        cut_group: group_id.0,
                        first,
                        second,
                    });
                }
                Ok(true)
            })
            .collect::<Result<TiVec<CutGroupId, _>, _>>()?;
        let selected_groups: Vec<CutGroupId> = active_groups
            .iter_enumerated()
            .filter_map(|(group_id, &active)| active.then_some(group_id))
            .collect();

        let residue_thresholds = source
            .thresholds
            .iter_enumerated()
            .map(|(group_id, thresholds)| {
                ResidueThresholds::try_new(
                    source.graph,
                    source.all_lmbs,
                    source.metadata_registry,
                    group_id,
                    thresholds,
                    |esurface| threshold_target(&source, &selected_groups, esurface),
                )
            })
            .collect::<Result<TiVec<CutGroupId, _>, ObservableSectorSetupError>>()?;

        let mut grouped: BTreeMap<Vec<(CutGroupId, Vec<CutId>)>, SubSet<OrientationID>> =
            BTreeMap::new();
        for (orientation_id, orientation) in source.orientations.iter_enumerated() {
            let compatible = compatible_groups(
                source.graph,
                source.cuts,
                source.cut_groups,
                &selected_groups,
                orientation,
            );
            if compatible.is_empty() {
                continue;
            }
            grouped
                .entry(compatible)
                .or_insert_with(|| SubSet::empty(source.orientations.len()))
                .add(orientation_id);
        }
        let first_orientation = |orientations: &SubSet<OrientationID>| {
            orientations
                .included_iter()
                .next()
                .map_or(0, |orientation| orientation.0)
        };
        let family_specs: Vec<(CutGroupFamily, SubSet<OrientationID>)> = if grouped.len() > 1
            && !source.selects_orientations
        {
            let compatibles = grouped.keys().cloned().collect_vec();
            let mut all_orientations = SubSet::empty(source.orientations.len());
            for orientations in grouped.values() {
                all_orientations.union_with(orientations);
            }
            let unified = CutGroupFamily::try_new_unified(
                source.graph,
                source.cuts,
                source.cut_groups,
                &compatibles,
            )
            .map_err(|error| ObservableSectorSetupError::Family {
                orientation: first_orientation(&all_orientations),
                source: error,
            })?;
            vec![(unified, all_orientations)]
        } else {
            grouped
                .into_iter()
                .map(|(compatible, orientations)| {
                    let family = CutGroupFamily::try_new(
                        source.graph,
                        source.cuts,
                        source.cut_groups,
                        &compatible,
                    )
                    .map_err(|error| ObservableSectorSetupError::Family {
                        orientation: first_orientation(&orientations),
                        source: error,
                    })?;
                    Ok((family, orientations))
                })
                .collect::<Result<Vec<_>, ObservableSectorSetupError>>()?
        };

        let families = family_specs
            .into_iter()
            .map(|(family, orientations)| {
                OrientationFamily::try_new(&source, &residue_thresholds, family, orientations)
            })
            .collect::<Result<Vec<_>, _>>()?;

        let lu_pole_orders = source
            .cut_groups
            .iter()
            .map(|group| group.related_esurface_group.max_occurence)
            .collect();

        Ok(Self {
            families,
            residue_thresholds,
            lu_pole_orders,
            parameters,
            graph_name: source.graph.name.clone(),
            unified: !source.selects_orientations,
        })
    }

    /// The validated user settings.
    pub(crate) fn parameters(&self) -> &ObservableSectorParameters {
        &self.parameters
    }

    /// The families of the runtime, as `(index, orientation selection)` pairs restricted to the
    /// families containing `cut_group`.
    pub(crate) fn family_orientations<'s>(
        &'s self,
        cut_group: CutGroupId,
        orientations: SingleOrAllOrientations<'s, OrientationID>,
    ) -> Vec<(usize, SingleOrAllOrientations<'s, OrientationID>)> {
        self.families
            .iter()
            .enumerate()
            .filter(|(_, family)| family.positions.contains_key(&cut_group))
            .filter_map(|(index, family)| {
                let selection = match orientations {
                    // The evaluators of a unified family sum every orientation whatever is
                    // selected.
                    _ if self.unified => orientations,
                    SingleOrAllOrientations::Single { id, .. } => {
                        if !family.orientations.includes(&id) {
                            return None;
                        }
                        orientations
                    }
                    // A single family covers every orientation with a cut group, so the runtime
                    // filter is passed on unchanged.
                    SingleOrAllOrientations::All { .. } if self.families.len() == 1 => orientations,
                    SingleOrAllOrientations::All { all, .. } => {
                        if family.filtered.is_empty() {
                            return None;
                        }
                        SingleOrAllOrientations::All {
                            all,
                            filter: &family.filtered,
                        }
                    }
                };
                Some((index, selection))
            })
            .collect()
    }

    /// Whether a runtime single threshold of `cut_group` can contribute in some sector of
    /// `family`.
    fn threshold_can_contribute(
        &self,
        family: usize,
        cut_group: CutGroupId,
        side: ThresholdCountertermSide,
        threshold: usize,
    ) -> bool {
        let Some(&position) = self.families[family].positions.get(&cut_group) else {
            return false;
        };
        self.families[family]
            .active_single_thresholds
            .contains(&(position, side, threshold))
    }

    /// Whether a runtime iterated threshold pair `(left, right)` of `cut_group` can contribute in
    /// some sector of `family`.
    fn iterated_threshold_can_contribute(
        &self,
        family: usize,
        cut_group: CutGroupId,
        left_threshold: usize,
        right_threshold: usize,
    ) -> bool {
        let Some(&position) = self.families[family].positions.get(&cut_group) else {
            return false;
        };
        self.families[family].active_iterated_thresholds.contains(&(
            position,
            left_threshold,
            right_threshold,
        ))
    }

    fn q_squared<T: FloatLike>(&self) -> F<T> {
        // The user scale enters the working precision here, at its boundary.
        let scale = F::<T>::from_f64(self.parameters.scale);
        &scale * &scale
    }

    /// A human-readable account of the resolved plan: how orientations are grouped into families
    /// and how many of them the orientation filter keeps, cut groups and LU pole orders,
    /// IR adjacency, non-IR comparable pairs, the multichannel scale, the boundary guard, the
    /// partition observables, the non-cut thresholds and every resolved variant selection.
    pub(crate) fn plan_report(&self) -> String {
        let mut report = String::new();
        let parameters = &self.parameters;
        let [lower, upper] = parameters.boundary_guard;
        let _ = writeln!(
            report,
            "observable-sector plan of graph '{}': Q = {}, boundary_guard = [{lower}, {upper}]{}, \
             partition observables = {}, {}",
            self.graph_name,
            parameters.scale,
            if upper == 0.0 { " (sharp)" } else { "" },
            if parameters.partition_observables.is_empty() {
                "none (global selectors only)".to_string()
            } else {
                parameters.partition_observables.join(", ")
            },
            if self.unified {
                "one unified family of all orientations"
            } else {
                "one family per set of compatible cuts"
            },
        );
        for (index, family) in self.families.iter().enumerate() {
            let connectivity = family.planner.connectivity();
            let _ = writeln!(
                report,
                "family {index}: {} cut groups, {} orientations ({} after the orientation filter), \
                 {} of {} sectors validated{}",
                family.family.len(),
                family.orientations.included_iter().count(),
                family.filtered.included_iter().count(),
                family.validated_sector_count,
                1u128 << family.family.len(),
                if family.complete_coverage {
                    ""
                } else {
                    " (the others are validated on first use)"
                },
            );
            for (position, &group) in family.family.groups().iter_enumerated() {
                let order = self.lu_pole_orders[group];
                let _ = writeln!(
                    report,
                    "  cut {}: cut group {} (cut {}), LU pole order {order}, \
                     multichannel power {}, IR neighbours {}",
                    position.0,
                    group.0,
                    family.family.representative_cuts()[position].0,
                    family.cut_powers[position],
                    connectivity.neighbours(position),
                );
            }
            let cuts = family.family.all_groups();
            let non_ir = cuts
                .iter()
                .cartesian_product(cuts.iter().collect_vec())
                .filter(|&(earlier, later)| {
                    family.family.precedes(earlier, later)
                        && !connectivity.neighbours(earlier).contains(later)
                })
                .map(|(earlier, later)| format!("{}<{}", earlier.0, later.0))
                .join(", ");
            let _ = writeln!(
                report,
                "  non-IR comparable pairs: {}",
                if non_ir.is_empty() { "none" } else { &non_ir }
            );
            for (position, &group) in family.family.groups().iter_enumerated() {
                let residue = &self.residue_thresholds[group];
                for side in RESIDUE_SIDES {
                    let others = residue
                        .side(side)
                        .iter()
                        .enumerate()
                        .filter(|(_, candidate)| candidate.target == ThresholdTarget::Other)
                        .map(|(threshold, _)| threshold)
                        .collect_vec();
                    if !others.is_empty() {
                        let _ = writeln!(
                            report,
                            "  cut {}: non-cut {side:?} thresholds {others:?}",
                            position.0
                        );
                    }
                }
            }
            let mut selections = match family.selections.entries() {
                Ok(selections) => selections,
                Err(error) => {
                    let _ = writeln!(report, "  subtraction spaces unavailable: {error}");
                    continue;
                }
            };
            selections.sort_by_key(|&(key, _)| key);
            for ((fragment, position), selection) in selections {
                for (&(side, threshold), selected) in &selection.cuts {
                    let description = match selected {
                        CutThresholdVariantSelection::Single(id) => format!("Single({id})"),
                        CutThresholdVariantSelection::Split(branches) => format!(
                            "Split({})",
                            branches
                                .iter()
                                .map(|branch| format!(
                                    "{} omitting {}",
                                    branch.threshold_id, branch.omitted_cuts
                                ))
                                .join("; ")
                        ),
                    };
                    let _ = writeln!(
                        report,
                        "  G^o_{fragment}: cut {} {side:?} threshold cut {} -> {description}",
                        position.0, threshold.0
                    );
                }
                for side in RESIDUE_SIDES {
                    let thresholds = selection
                        .others
                        .iter()
                        .filter(|(other_side, _)| *other_side == side)
                        .map(|(_, threshold)| threshold)
                        .collect_vec();
                    if !thresholds.is_empty() {
                        let _ = writeln!(
                            report,
                            "  G^o_{fragment}: cut {} {side:?} non-cut thresholds -> {thresholds:?}",
                            position.0
                        );
                    }
                }
            }
        }
        report
    }
}

/// The selected cut groups with a member cut flowing forward in `orientation`, with those
/// members.
pub(super) fn compatible_groups(
    graph: &Graph,
    cuts: &TiSlice<CutId, FinalizedCut>,
    cut_groups: &TiSlice<CutGroupId, CutGroup>,
    selected_groups: &[CutGroupId],
    orientation: &EdgeVec<Orientation>,
) -> Vec<(CutGroupId, Vec<CutId>)> {
    selected_groups
        .iter()
        .filter_map(|&group_id| {
            let forward = cut_groups[group_id]
                .cuts
                .iter()
                .copied()
                .filter(|&cut| flows_forward(graph, &cuts[cut], orientation))
                .collect_vec();
            (!forward.is_empty()).then_some((group_id, forward))
        })
        .collect()
}

/// One residue of a family, weighted in the sectors of its counterterms' projected points.
#[derive(Clone, Copy)]
struct FamilyResidue<'a> {
    graph: &'a Graph,
    family: &'a OrientationFamily,
    thresholds: &'a ResidueThresholds,
    position: FamilyCutId,
}

impl FamilyResidue<'_> {
    /// The block of the residue in its sector plan.
    fn block<'p>(&self, plan: &'p CutFamilySectorPlan) -> Option<&'p IrBlockPlan> {
        plan.blocks()
            .iter()
            .find(|block| block.cuts.contains(self.position))
    }

    /// The product of the shares that the counterterms `thresholds`, one or both sides of an
    /// iterated pair, carry in `component`; `None` when the component does not subtract them all.
    /// A vanishing split denominator gives a share that is not a number.
    fn component_weight<S: JetScalar>(
        &self,
        component: &SubtractionComponent,
        thresholds: &[(ThresholdCountertermSide, usize)],
        etas: &TiSlice<FamilyCutId, S>,
        q_squared: &F<S::Base>,
    ) -> Result<Option<S>, SectorWeightError> {
        let reference = &etas[self.position];
        let selection =
            self.family
                .selection(self.graph, self.thresholds, component.cuts, self.position)?;
        let mut weight = reference.one();
        for &(side, threshold_id) in thresholds {
            let Some(candidate) = self.thresholds.side(side).get(threshold_id) else {
                return Ok(None);
            };
            let Some(share) = self.family.component_share(
                &selection,
                component,
                side,
                threshold_id,
                candidate.target,
            ) else {
                return Ok(None);
            };
            let share = share
                .weight(
                    threshold_id,
                    etas,
                    &self.family.cut_powers,
                    q_squared,
                    reference,
                )
                .unwrap_or_else(|| reference.not_a_number());
            weight = weight * share;
        }
        Ok(Some(weight))
    }

    /// The sector weight `w^{(I)} = sum_sigma prod_{m in I_a} MC_{m,sigma_m}` over the kept masks
    /// whose component for this cut subtracts `thresholds`, with the family's E-surfaces `etas`
    /// at one point: values, or hyper-dual jets for raised poles. A vanishing Eq. (5)
    /// denominator, which places the point outside the sector, yields NaN.
    fn sector_weight<S: JetScalar>(
        &self,
        sector: CutMask,
        thresholds: &[(ThresholdCountertermSide, usize)],
        etas: &TiSlice<FamilyCutId, S>,
        q_squared: &F<S::Base>,
    ) -> Result<S, SectorWeightError> {
        let reference = &etas[self.position];
        let mut total = reference.zero();
        let plan = self.family.planner.plan(sector)?;
        let Some(block) = self.block(&plan) else {
            return Ok(total);
        };
        // Evaluated for the first contributing mask only.
        let mut channels: Option<SectorChannelWeights<S>> = None;
        for mask in block
            .kept_masks
            .iter()
            .filter(|mask| mask.kept.contains(self.position))
        {
            let Some(component) = mask
                .components
                .iter()
                .find(|component| component.cuts.contains(self.position))
            else {
                continue;
            };
            let Some(weight) = self.component_weight(component, thresholds, etas, q_squared)?
            else {
                continue;
            };
            let channels = match &channels {
                Some(channels) => channels,
                None => match self.channel_weights(&plan, block, etas, q_squared)? {
                    Some(evaluated) => channels.insert(evaluated),
                    None => return Ok(reference.not_a_number()),
                },
            };
            total = total + channels.product(block, mask.kept) * weight;
        }
        Ok(total)
    }

    /// The Eq. (5) factors of `block`, or `None` on a vanishing denominator.
    ///
    /// On the residue of this cut and on every threshold counterterm acting in `G^o_{K_b}`,
    /// its `eta === 0` identically (through derivative order `M - 1` for raised LU poles since
    /// `2 * cut_powers >= M`), so its factors are `(0, 1)` analytically. Only the cuts of
    /// `block` are evaluated, so unrelated IR blocks never trigger spurious `0 / 0` denominators.
    fn channel_weights<S: JetScalar>(
        &self,
        plan: &CutFamilySectorPlan,
        block: &IrBlockPlan,
        etas: &TiSlice<FamilyCutId, S>,
        q_squared: &F<S::Base>,
    ) -> Result<Option<SectorChannelWeights<S>>, MultiChannelError> {
        match plan.channel_weights_for_cuts_with_powers(
            block.cuts,
            [self.position].into_iter().collect(),
            etas,
            &self.family.cut_powers,
            q_squared,
        ) {
            Ok(weights) => Ok(Some(weights)),
            Err(MultiChannelError::Cut {
                source: ChannelWeightError::NonPositiveDenominator,
                ..
            }) => Ok(None),
            Err(error) => Err(error),
        }
    }

    /// The expectation `sum_{I ∋ k} P_I w^{(I)}` of the weight of `thresholds` over the sector
    /// distribution of `memberships`.
    fn expected_weight<S: JetScalar>(
        &self,
        thresholds: &[(ThresholdCountertermSide, usize)],
        etas: &TiSlice<FamilyCutId, S>,
        memberships: &TiSlice<FamilyCutId, S>,
        q_squared: &F<S::Base>,
    ) -> Result<S, SectorWeightError> {
        let mut total = memberships[self.position].zero();
        for (sector, probability) in residue_sector_distribution(self.position, memberships)? {
            total =
                total + probability * self.sector_weight(sector, thresholds, etas, q_squared)?;
        }
        Ok(total)
    }
}

/// The E-surface values of a family's cuts at one point: scalars, or hyper-dual jets when the
/// point carries dual loop momenta.
#[derive(Clone, Debug)]
pub(crate) enum FamilyEtas<T: FloatLike> {
    Scalar(TiVec<FamilyCutId, F<T>>),
    Dual(TiVec<FamilyCutId, HyperDual<F<T>>>),
}

/// The E-surface functions of the selected cuts.
pub(crate) struct EsurfaceValues<'a, T: FloatLike> {
    pub cut_esurfaces: &'a TiSlice<CutId, Esurface>,
    pub lmb: &'a LoopMomentumBasis,
    pub masses: &'a EdgeVec<F<T>>,
}

impl<T: FloatLike> EsurfaceValues<'_, T> {
    /// The E-surface value of every cut of `cuts` at `point`, with its jet when the point carries
    /// dual loop momenta.
    pub(crate) fn family_etas(
        &self,
        cuts: &TiSlice<FamilyCutId, CutId>,
        point: &MomentumSample<T>,
    ) -> FamilyEtas<T> {
        match point.sample.dual_loop_moms.as_ref() {
            Some(dual_loop_moms) => {
                let reference = &dual_loop_moms[LoopIndex::from(0)].px;
                let dual_externals = dualize_external_momenta(reference, point.external_moms());
                FamilyEtas::Dual(
                    cuts.iter()
                        .map(|&cut| {
                            self.cut_esurfaces[cut].compute_from_dual_momenta(
                                self.lmb,
                                self.masses,
                                dual_loop_moms,
                                &dual_externals,
                            )
                        })
                        .collect(),
                )
            }
            None => FamilyEtas::Scalar(
                cuts.iter()
                    .map(|&cut| {
                        self.cut_esurfaces[cut].compute_from_momenta(
                            self.lmb,
                            self.masses,
                            point.loop_moms(),
                            point.external_moms(),
                        )
                    })
                    .collect(),
            ),
        }
    }
}

/// Counterterm weights of one residue: the boundary-guard expectation over the sectors of each
/// counterterm's projected point.
pub(crate) struct GuardedSectorWeights<'a, T: FloatLike, C> {
    pub runtime: &'a ObservableSectorRuntime,
    pub graph: &'a Graph,
    pub family: usize,
    pub cut_group: CutGroupId,
    pub surfaces: &'a EsurfaceValues<'a, T>,
    pub classifier: C,
}

impl<T: FloatLike, C: FamilyClassifier<T>> GuardedSectorWeights<'_, T, C> {
    /// The hyper-dual membership of every family cut at `point`. Only the cuts inside the guard
    /// band have jets: the membership of every other cut is locally constant.
    fn dual_memberships(
        &mut self,
        guard: &BoundaryGuard<T>,
        boundaries: &FamilyBoundaries<T, C::Geometry>,
        etas: &TiSlice<FamilyCutId, HyperDual<F<T>>>,
        point: &MomentumSample<T>,
    ) -> Result<TiVec<FamilyCutId, HyperDual<F<T>>>, SectorClassificationError> {
        let family = &self.runtime.families[self.family];
        let connectivity = family.planner.connectivity();
        boundaries
            .iter_enumerated()
            .map(|(cut, boundary)| {
                let rho = guard.shrink_at(connectivity, etas, cut);
                if !guard.is_transitional(boundary.in_key, &boundary.distances, rho.primal()) {
                    return Ok(rho.constant(&guard.membership(
                        boundary.in_key,
                        &boundary.distances,
                        rho.primal(),
                    )));
                }
                let active_indices =
                    guard.transitional_distance_indices(&boundary.distances, rho.primal());
                let distances = self.classifier.dual_distances(
                    family.family.representative_cuts()[cut],
                    point,
                    &boundary.geometry,
                    &active_indices,
                )?;
                Ok(guard.membership(boundary.in_key, &distances, &rho))
            })
            .collect()
    }

    /// The expectation of the weight of `thresholds` at `point`, with its jet when the point
    /// carries dual loop momenta.
    fn evaluate(
        &mut self,
        thresholds: &[(ThresholdCountertermSide, usize)],
        point: &MomentumSample<T>,
    ) -> Result<DualOrNot<F<T>>, SectorWeightError> {
        let runtime = self.runtime;
        let family = &runtime.families[self.family];
        let cuts = family.family.representative_cuts();
        let residue = FamilyResidue {
            graph: self.graph,
            family,
            thresholds: &runtime.residue_thresholds[self.cut_group],
            position: family.positions[&self.cut_group],
        };
        let guard =
            BoundaryGuard::<T>::new(runtime.parameters.boundary_guard, runtime.parameters.scale);
        let q_squared = runtime.q_squared();
        let etas = self.surfaces.family_etas(cuts, point);
        let boundaries = self.classifier.classify(cuts, point)?;
        match &etas {
            FamilyEtas::Scalar(etas) => {
                let connectivity = family.planner.connectivity();
                let memberships: TiVec<FamilyCutId, F<T>> = boundaries
                    .iter_enumerated()
                    .map(|(cut, boundary)| {
                        let rho = guard.shrink_at(connectivity, etas, cut);
                        guard.membership(boundary.in_key, &boundary.distances, &rho)
                    })
                    .collect();
                residue
                    .expected_weight(thresholds, etas, &memberships, &q_squared)
                    .map(DualOrNot::NonDual)
            }
            FamilyEtas::Dual(etas) => {
                let memberships = self.dual_memberships(&guard, &boundaries, etas, point)?;
                residue
                    .expected_weight(thresholds, etas, &memberships, &q_squared)
                    .map(DualOrNot::Dual)
            }
        }
    }

    /// The weight of `thresholds` at `point`: skipped when it and its jet vanish exactly, and not
    /// a number when the point cannot be evaluated.
    fn counterterm_weight(
        &mut self,
        thresholds: &[(ThresholdCountertermSide, usize)],
        point: &MomentumSample<T>,
    ) -> Result<SectorCountertermWeight<T>> {
        let weight = match self.evaluate(thresholds, point) {
            Ok(weight) => weight,
            Err(error) if error.invalidates_point() => {
                return Ok(SectorCountertermWeight::NotANumber(error));
            }
            Err(error) => return Err(error.into()),
        };
        let (finite, vanishes) = match &weight {
            DualOrNot::NonDual(value) => (
                value.has_finite_coefficients(),
                value.is_exactly(&value.zero()),
            ),
            DualOrNot::Dual(jet) => (
                jet.has_finite_coefficients(),
                jet.is_exactly(&jet.primal().zero()),
            ),
        };
        Ok(if !finite {
            SectorCountertermWeight::NotANumber(SectorWeightError::NonFiniteWeight {
                weight: weight.to_string(),
            })
        } else if vanishes {
            SectorCountertermWeight::Skipped
        } else {
            SectorCountertermWeight::Weighted(weight)
        })
    }
}

impl<T: FloatLike, C: FamilyClassifier<T>> ThresholdCountertermWeights<T>
    for GuardedSectorWeights<'_, T, C>
{
    fn is_subtracted(&self, side: ThresholdCountertermSide, threshold: usize) -> bool {
        self.runtime
            .threshold_can_contribute(self.family, self.cut_group, side, threshold)
    }

    fn weight(
        &mut self,
        side: ThresholdCountertermSide,
        threshold: usize,
        star: &MomentumSample<T>,
    ) -> Result<SectorCountertermWeight<T>> {
        self.counterterm_weight(&[(side, threshold)], star)
    }

    fn is_iterated_subtracted(&self, left_threshold: usize, right_threshold: usize) -> bool {
        self.runtime.iterated_threshold_can_contribute(
            self.family,
            self.cut_group,
            left_threshold,
            right_threshold,
        )
    }

    fn iterated_weight(
        &mut self,
        left_threshold: usize,
        right_threshold: usize,
        star: &MomentumSample<T>,
    ) -> Result<SectorCountertermWeight<T>> {
        self.counterterm_weight(
            &[
                (ThresholdCountertermSide::Left, left_threshold),
                (ThresholdCountertermSide::Right, right_threshold),
            ],
            star,
        )
    }
}

/// Whether every edge of `cut` carries energy from its initial-state side to its final-state
/// side in `orientation`, so that its E-surface occurs in that CFF orientation term.
pub(super) fn flows_forward(
    graph: &Graph,
    cut: &FinalizedCut,
    orientation: &EdgeVec<Orientation>,
) -> bool {
    graph
        .iter_edges_of(&cut.cut)
        .map(|(_, edge_id, _)| edge_id)
        .zip(cut.cut.iter_edges(graph).map(|(direction, _)| direction))
        .all(|(edge_id, direction)| orientation[edge_id] == direction)
}

/// The selected cut group whose E-surface crosses the same edges as `esurface` (matching any
/// member cut of the group), `Other` if none does, and `None` if several distinct groups do.
fn threshold_target(
    source: &ObservableSectorGraph<'_>,
    selected_groups: &[CutGroupId],
    esurface: &Esurface,
) -> Option<ThresholdTarget> {
    let edges = esurface.energies.iter().copied().sorted().collect_vec();
    let mut matches = selected_groups.iter().copied().filter(|&group| {
        source.cut_groups[group].cuts.iter().any(|&cut| {
            source.cut_esurfaces[cut]
                .energies
                .iter()
                .copied()
                .sorted()
                .eq(edges.iter().copied())
        })
    });
    match (matches.next(), matches.next()) {
        (None, _) => Some(ThresholdTarget::Other),
        (Some(group), None) => Some(ThresholdTarget::CutGroup(group)),
        (Some(_), Some(_)) => None,
    }
}
