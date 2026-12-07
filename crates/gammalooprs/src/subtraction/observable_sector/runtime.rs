//! Per-sample evaluation of observable-sectored threshold subtraction for the LU residues of one
//! cross-section graph.
//!
//! Every CFF orientation term carries its own cross-free family: the selected cuts whose edges
//! all flow from the initial-state side to the final-state side in that orientation. Orientations
//! are grouped by family, and each residue or threshold counterterm is evaluated once per family
//! with the family's orientations, so that Eq. (5) and the sector plan of each family weight only
//! the terms they describe. The binary observable `O_i` of Eq. (1) is the selector decision of the
//! event of cut `i`.
//!
//! The multi-channel factors of the kept masks containing a cut sum to `MC_{i,1} = 1` on its own
//! residue, so residues keep their weight; the sector acts through the counterterms. A threshold
//! `l` of the residue of `k` is subtracted with the weight
//! `sum_{sigma : k kept, l in T_{a,sigma,b(k)}} prod_{m in I_a} MC_{m,sigma_m}`, evaluated with
//! every E-surface of the family at the counterterm's projected point (Eq. (9)).

use std::collections::{BTreeMap, BTreeSet};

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
    LUVariantSubspaces, ThresholdCountertermWeights, dualize_external_momenta,
};
use crate::utils::hyperdual_utils::{DualOrNot, new_constant};
use crate::utils::{F, FloatLike};

use super::cut_family::{CutFamily, CutFamilyError, CutSides, ReducedGraph};
use super::cut_mask::{CutMask, FamilyCutId};
use super::multichannel::{ChannelWeightError, MultiChannelError, scaled_power, scaled_power_dual};
use super::sector_plan::{
    CutFamilySectorPlan, IrBlockPlan, IrConnectivity, SectorPlanner, SubtractionComponent,
};

/// The largest family whose sectors are planned and validated eagerly.
const MAX_PLANNED_FAMILY_SIZE: usize = 16;

/// Why a generated graph cannot be evaluated with observable-sectored threshold subtraction.
#[derive(Debug, Error)]
pub enum ObservableSectorSetupError {
    #[error("the multi-channel scale Q must be positive and finite, not {scale}")]
    InvalidScale { scale: f64 },
    #[error("cut group {cut_group} has no physical cuts")]
    EmptyCutGroup { cut_group: usize },
    #[error(
        "{side:?} threshold {threshold} of cut group {cut_group} matches the E-surfaces of several \
         selected cut groups or has ambiguous variant subspaces"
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
        "a family of {size} cut groups exceeds the {MAX_PLANNED_FAMILY_SIZE} cut groups whose \
         sectors are planned eagerly"
    )]
    FamilyTooLarge { size: usize },
    #[error(
        "the residues split into {families} cut families that need separate orientation \
         subsets, which requires `evaluator_method = \"SingleParametric\"` and evaluators \
         without an explicit orientation sum"
    )]
    OrientationSelection { families: usize },
    #[error(
        "sector {sector} needs a counterterm for threshold cut {threshold} in the residue of cut \
         {cut}, which was not generated; generate with `skip_thresholds_that_are_cuts = false`"
    )]
    MissingCutThreshold {
        sector: CutMask,
        cut: CutId,
        threshold: CutId,
    },
    #[error(
        "sector {sector} subtracts threshold cut {threshold} of cut {cut} in G^o_{fragment}, \
         whose loops differ from the generated counterterm space of that threshold"
    )]
    UnsupportedSubtractionSpace {
        sector: CutMask,
        fragment: CutMask,
        cut: CutId,
        threshold: CutId,
    },
    #[error(
        "observable_sectors.partition_observable names '{name}', which is not configured under \
         `[observables]`"
    )]
    UnknownPartitionObservable { name: String },
}

/// Group-level cut poset for one CFF orientation (or set of orientations sharing the same
/// forward-flowing member cuts).
///
/// Each [`FamilyCutId`] represents one distinct active [`CutGroupId`] (so merged cuts sharing a
/// normalized E-surface form one node with a single E-surface, selector decision, and residue).
#[derive(Clone, Debug)]
pub(super) struct CutGroupFamily {
    cut_family: CutFamily,
    groups: TiVec<FamilyCutId, CutGroupId>,
    representative_cuts: TiVec<FamilyCutId, CutId>,
    member_positions: TiVec<FamilyCutId, CutMask>,
    all_member_cut_hedges: TiVec<FamilyCutId, SuBitGraph>,
    union_lefts: TiVec<FamilyCutId, SuBitGraph>,
    union_rights: TiVec<FamilyCutId, SuBitGraph>,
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
            let mut present = Vec::new();
            for (_, members) in compatible {
                for &cut_id in members {
                    if let Some(&pos) = pos_by_cut.get(&cut_id) {
                        present.push(pos);
                    }
                }
            }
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
        let threshold_hedges = &self.all_member_cut_hedges[threshold];
        let mut touched: SuBitGraph = graph.empty_subgraph();
        for component in graph.underlying.connected_components(&fragment_side) {
            if !component.intersection(threshold_hedges).is_empty() {
                touched.union_with(&component);
            }
        }
        touched
    }
}

/// What a runtime threshold of one residue is in terms of the selected cut groups.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum ThresholdTarget {
    /// The E-surface of a selected cut group.
    CutGroup(CutGroupId),
    /// A threshold that is no selected cut group. Observable sectors never cancel it, so it is
    /// subtracted in every kept residue.
    Other,
}

/// The selected cuts of a residue's threshold counterterms, by side.
#[derive(Clone, Debug, Default)]
struct ResidueThresholds {
    left: Vec<ThresholdTarget>,
    right: Vec<ThresholdTarget>,
}

impl ResidueThresholds {
    fn target(&self, side: ThresholdCountertermSide, threshold: usize) -> Option<ThresholdTarget> {
        match side {
            ThresholdCountertermSide::Left => self.left.get(threshold).copied(),
            ThresholdCountertermSide::Right => self.right.get(threshold).copied(),
            ThresholdCountertermSide::Amplitude => None,
        }
    }

    fn side_targets(&self, side: ThresholdCountertermSide) -> &[ThresholdTarget] {
        match side {
            ThresholdCountertermSide::Left => &self.left,
            ThresholdCountertermSide::Right => &self.right,
            ThresholdCountertermSide::Amplitude => &[],
        }
    }
}

/// One branch of a multi-channel split across maximal loop-carrying subsets `C_j` when the full
/// `compatible_cuts` fragment collapses to zero loops on a threshold.
#[derive(Clone, Debug, PartialEq, Eq)]
struct SplitVariantBranch {
    /// Runtime threshold index selected for maximal subset `C_j`.
    threshold_id: usize,
    /// Complement `D_j = compatible_cuts \ C_j` whose squared E-surfaces weight `C_j`.
    omitted_cuts: CutMask,
}

/// How `(fragment K_b, cut position, side, threshold)` maps to runtime threshold variant(s).
#[derive(Clone, Debug, PartialEq, Eq)]
enum CutThresholdVariantSelection {
    /// Ordinary case: one runtime threshold variant carries full weight `1`.
    Single(usize),
    /// Crossing-cut collapse: multi-channel across maximal loop-carrying proper subsets `C_j` of
    /// `compatible_cuts` containing `position`, weighting branch `j` by `N_j / sum_k N_k` with
    /// `N_j = prod_{d in D_j} (eta_d^2 / Q^2)^{p_d}` so `sum_j w_j = 1` identically and each
    /// pinch `eta_c -> 0 (c in C_j)` sends `w_j -> 1`.
    Split(Vec<SplitVariantBranch>),
}

impl CutThresholdVariantSelection {
    fn visit_threshold_ids(&self, mut f: impl FnMut(usize)) {
        match self {
            Self::Single(id) => f(*id),
            Self::Split(branches) => {
                for branch in branches {
                    f(branch.threshold_id);
                }
            }
        }
    }
}

struct WeightedKeptMask<'a> {
    kept: CutMask,
    left_split: Option<(&'a [SplitVariantBranch], usize)>,
    right_split: Option<(&'a [SplitVariantBranch], usize)>,
}

fn split_weight<T: FloatLike>(
    branches: &[SplitVariantBranch],
    selected_threshold_id: usize,
    etas: &TiSlice<FamilyCutId, F<T>>,
    cut_powers: &TiSlice<FamilyCutId, usize>,
    q_squared: &F<T>,
) -> Option<F<T>> {
    let zero = q_squared.zero();
    let one = q_squared.one();
    let mut num = zero.clone();
    let mut denom = zero.clone();
    for branch in branches {
        let mut prod = one.clone();
        for omitted in branch.omitted_cuts.iter() {
            prod *= scaled_power(&etas[omitted], cut_powers[omitted], q_squared);
        }
        if branch.threshold_id == selected_threshold_id {
            num += &prod;
        }
        denom += prod;
    }
    if denom.partial_cmp(&zero) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    Some(num / denom)
}

fn split_weight_dual<T: FloatLike>(
    branches: &[SplitVariantBranch],
    selected_threshold_id: usize,
    etas: &TiSlice<FamilyCutId, HyperDual<F<T>>>,
    cut_powers: &TiSlice<FamilyCutId, usize>,
    q_sq_dual: &HyperDual<F<T>>,
) -> Option<HyperDual<F<T>>> {
    let scalar_zero = q_sq_dual.values[0].zero();
    let zero = new_constant(q_sq_dual, &scalar_zero);
    let one = new_constant(q_sq_dual, &q_sq_dual.values[0].one());
    let mut num = zero.clone();
    let mut denom = zero;
    for branch in branches {
        let mut prod = one.clone();
        for omitted in branch.omitted_cuts.iter() {
            prod *= scaled_power_dual(&etas[omitted], cut_powers[omitted], q_sq_dual);
        }
        if branch.threshold_id == selected_threshold_id {
            num += prod.clone();
        }
        denom += prod;
    }
    if denom.values[0].partial_cmp(&scalar_zero) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    Some(num / denom)
}

/// The CFF orientations sharing one cut-group family, with the plans of all its sectors.
#[derive(Clone, Debug)]
struct OrientationFamily {
    cut_groups: TiVec<FamilyCutId, CutGroupId>,
    representative_cuts: TiVec<FamilyCutId, CutId>,
    /// Minimal even-power exponent `p_m = ceil(max_occurrence / 2) >= 1` for each cut in the
    /// family, so `(eta_m^2 / Q^2)^{p_m}` kills poles of order up to `2 * p_m` completely.
    cut_powers: TiVec<FamilyCutId, usize>,
    positions: BTreeMap<CutGroupId, FamilyCutId>,
    orientations: SubSet<OrientationID>,
    /// `orientations` restricted to the runtime orientation filter.
    filtered: SubSet<OrientationID>,
    planner: SectorPlanner,
    /// Runtime threshold selection for subtracting `threshold` from `position` in fragment `K_b`.
    cut_threshold_variants: BTreeMap<
        (CutMask, FamilyCutId, ThresholdCountertermSide, FamilyCutId),
        CutThresholdVariantSelection,
    >,
    /// Runtime threshold indices for non-cut (`Other`) thresholds active on `position` in `K_b`.
    other_threshold_variants:
        BTreeMap<(CutMask, FamilyCutId, ThresholdCountertermSide), BTreeSet<usize>>,
    /// Single runtime thresholds that can contribute in at least one sector of this family.
    active_single_thresholds: BTreeSet<(FamilyCutId, ThresholdCountertermSide, usize)>,
    /// Iterated `(left, right)` pairs that can contribute in at least one sector of this family.
    active_iterated_thresholds: BTreeSet<(FamilyCutId, usize, usize)>,
}

impl OrientationFamily {
    fn plan(&self, sector: CutMask) -> &CutFamilySectorPlan {
        self.planner
            .cached_plan(sector)
            .expect("every sector of a family is planned when the runtime is built")
    }

    /// Returns `None` if `component` does not select `(side, threshold_id)`; returns
    /// `Some(None)` for full weight `1`, or `Some(Some((branches, threshold_id)))` when weighted
    /// by a crossing-cut subset split.
    fn component_threshold_split(
        &self,
        component: &SubtractionComponent,
        position: FamilyCutId,
        side: ThresholdCountertermSide,
        threshold_id: usize,
        target: ThresholdTarget,
    ) -> Option<Option<(&[SplitVariantBranch], usize)>> {
        match target {
            ThresholdTarget::Other => self
                .other_threshold_variants
                .get(&(component.cuts, position, side))
                .is_some_and(|selected| selected.contains(&threshold_id))
                .then_some(None),
            ThresholdTarget::CutGroup(group) => {
                let &threshold_position = self.positions.get(&group)?;
                if !component.remaining_thresholds.contains(threshold_position) {
                    return None;
                }
                match self.cut_threshold_variants.get(&(
                    component.cuts,
                    position,
                    side,
                    threshold_position,
                ))? {
                    CutThresholdVariantSelection::Single(selected) => {
                        (*selected == threshold_id).then_some(None)
                    }
                    CutThresholdVariantSelection::Split(branches) => branches
                        .iter()
                        .any(|b| b.threshold_id == threshold_id)
                        .then_some(Some((branches.as_slice(), threshold_id))),
                }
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
    fn esurfaces(&self, side: ThresholdCountertermSide) -> &'a [Esurface] {
        match side {
            ThresholdCountertermSide::Left => self.left,
            ThresholdCountertermSide::Right => self.right,
            ThresholdCountertermSide::Amplitude => &[],
        }
    }

    fn subspace(&self, side: ThresholdCountertermSide, threshold: usize) -> &'a SubspaceData {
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
}

/// Graph data from which the observable-sector runtime of a cross-section graph is built.
pub(crate) struct ObservableSectorGraph<'a> {
    pub graph: &'a Graph,
    pub all_lmbs: &'a TiVec<LmbIndex, LoopMomentumBasis>,
    pub cuts: &'a TiSlice<CutId, FinalizedCut>,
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

/// The observable-sector data of one cross-section graph, built at warm-up.
#[derive(Clone, Debug)]
pub(crate) struct ObservableSectorRuntime {
    families: Vec<OrientationFamily>,
    group_cuts: TiVec<CutGroupId, Option<CutId>>,
    residue_thresholds: TiVec<CutGroupId, ResidueThresholds>,
    scale: f64,
}

impl ObservableSectorRuntime {
    /// Group the orientations by cut family, plan every sector and check that each counterterm a
    /// sector requires was generated in a compatible space.
    pub(crate) fn try_new(
        source: ObservableSectorGraph<'_>,
        scale: f64,
    ) -> Result<Self, ObservableSectorSetupError> {
        if !(scale.is_finite() && scale > 0.0) {
            return Err(ObservableSectorSetupError::InvalidScale { scale });
        }
        let active_groups: TiVec<CutGroupId, bool> = source
            .cut_groups
            .iter_enumerated()
            .map(|(group_id, group)| {
                if !source.active_cut_groups[group_id] {
                    return Ok(false);
                }
                if group.cuts.is_empty() {
                    return Err(ObservableSectorSetupError::EmptyCutGroup {
                        cut_group: group_id.0,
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
                let targets = |side: ThresholdCountertermSide, esurfaces: &[Esurface]| {
                    esurfaces
                        .iter()
                        .enumerate()
                        .map(|(threshold, esurface)| {
                            threshold_target(&source, &selected_groups, esurface).ok_or(
                                ObservableSectorSetupError::AmbiguousThreshold {
                                    cut_group: group_id.0,
                                    side,
                                    threshold,
                                },
                            )
                        })
                        .collect::<Result<Vec<_>, _>>()
                };
                Ok(ResidueThresholds {
                    left: targets(ThresholdCountertermSide::Left, thresholds.left)?,
                    right: targets(ThresholdCountertermSide::Right, thresholds.right)?,
                })
            })
            .collect::<Result<TiVec<CutGroupId, _>, _>>()?;

        let mut grouped: BTreeMap<Vec<(CutGroupId, Vec<CutId>)>, SubSet<OrientationID>> =
            BTreeMap::new();
        for (orientation_id, orientation) in source.orientations.iter_enumerated() {
            let compatible = selected_groups
                .iter()
                .filter_map(|&group_id| {
                    let forward = source.cut_groups[group_id]
                        .cuts
                        .iter()
                        .copied()
                        .filter(|&cut| flows_forward(source.graph, &source.cuts[cut], orientation))
                        .collect_vec();
                    (!forward.is_empty()).then_some((group_id, forward))
                })
                .collect_vec();
            if compatible.is_empty() {
                continue;
            }
            grouped
                .entry(compatible)
                .or_insert_with(|| SubSet::empty(source.orientations.len()))
                .add(orientation_id);
        }
        let family_specs: Vec<(CutGroupFamily, SubSet<OrientationID>)> = if grouped.len() > 1
            && !source.selects_orientations
        {
            let compatibles: Vec<Vec<(CutGroupId, Vec<CutId>)>> = grouped.keys().cloned().collect();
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
                orientation: all_orientations
                    .included_iter()
                    .next()
                    .map_or(0, |orientation| orientation.0),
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
                        orientation: orientations
                            .included_iter()
                            .next()
                            .map_or(0, |orientation| orientation.0),
                        source: error,
                    })?;
                    Ok((family, orientations))
                })
                .collect::<Result<Vec<_>, ObservableSectorSetupError>>()?
        };

        let families = family_specs
            .into_iter()
            .map(|(family, orientations)| {
                if family.len() > MAX_PLANNED_FAMILY_SIZE {
                    return Err(ObservableSectorSetupError::FamilyTooLarge { size: family.len() });
                }
                let mut planner = SectorPlanner::new(family.ir_connectivity(source.graph));
                let mut validation = FamilyThresholdSelection::default();
                for sector in family.all_groups().supersets_within(CutMask::EMPTY) {
                    let plan = planner.plan(sector);
                    validate_plan(&source, &family, plan, &residue_thresholds, &mut validation)?;
                }
                let filtered = source
                    .orientations
                    .keys()
                    .map(|orientation| {
                        orientations.includes(&orientation)
                            && source.orientation_filter.includes(&orientation)
                    })
                    .collect();
                let cut_groups: TiVec<FamilyCutId, CutGroupId> =
                    family.groups().iter().copied().collect();
                let representative_cuts: TiVec<FamilyCutId, CutId> =
                    family.representative_cuts().iter().copied().collect();
                let cut_powers: TiVec<FamilyCutId, usize> = cut_groups
                    .iter()
                    .map(|&group_id| {
                        source.cut_groups[group_id]
                            .related_esurface_group
                            .max_occurence
                            .div_ceil(2)
                            .max(1)
                    })
                    .collect();
                Ok(OrientationFamily {
                    positions: cut_groups
                        .iter_enumerated()
                        .map(|(position, &group)| (group, position))
                        .collect(),
                    cut_groups,
                    representative_cuts,
                    cut_powers,
                    orientations,
                    filtered,
                    planner,
                    cut_threshold_variants: validation.cut_threshold_variants,
                    other_threshold_variants: validation.other_threshold_variants,
                    active_single_thresholds: validation.active_single_thresholds,
                    active_iterated_thresholds: validation.active_iterated_thresholds,
                })
            })
            .collect::<Result<Vec<_>, _>>()?;

        let group_cuts = source
            .cut_groups
            .iter_enumerated()
            .map(|(group_id, group)| active_groups[group_id].then_some(group.cuts[0]))
            .collect();

        Ok(Self {
            families,
            group_cuts,
            residue_thresholds,
            scale,
        })
    }

    /// The representative cut evaluated by an active cut group.
    pub(crate) fn group_cut(&self, cut_group: CutGroupId) -> Option<CutId> {
        self.group_cuts[cut_group]
    }

    /// The families containing `cut_group` with the orientations to evaluate its residue with,
    /// given the runtime selection `orientations`. Families without a selected orientation are
    /// skipped.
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
                    // A single family covers every orientation with a cut group, so the runtime
                    // selection is passed on unchanged.
                    _ if self.families.len() == 1 => orientations,
                    SingleOrAllOrientations::Single { id, .. } => {
                        if !family.orientations.includes(&id) {
                            return None;
                        }
                        orientations
                    }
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

    /// The sector of every family for cut groups belonging to a specific partition key `key`.
    pub(crate) fn sectors_for_key<K: PartialEq>(
        &self,
        keys: &BTreeMap<CutGroupId, Option<K>>,
        target: &K,
    ) -> Vec<CutMask> {
        self.families
            .iter()
            .map(|family| {
                CutMask::from_flags(family.cut_groups.iter().map(|group| {
                    keys.get(group)
                        .and_then(Option::as_ref)
                        .is_some_and(|key| key == target)
                }))
            })
            .collect()
    }

    /// The representative cuts of the cut groups of family `family`, in family order.
    pub(crate) fn family_cuts(&self, family: usize) -> &TiSlice<FamilyCutId, CutId> {
        &self.families[family].representative_cuts
    }

    /// Whether any threshold of `cut_group` can contribute in any sector of any family.
    pub(crate) fn cut_group_has_active_threshold(&self, cut_group: CutGroupId) -> bool {
        self.families.iter().any(|family| {
            let Some(&position) = family.positions.get(&cut_group) else {
                return false;
            };
            family
                .active_single_thresholds
                .iter()
                .any(|&(pos, _, _)| pos == position)
                || family
                    .active_iterated_thresholds
                    .iter()
                    .any(|&(pos, _, _)| pos == position)
        })
    }

    /// Whether any threshold of any cut group can contribute in any sector.
    pub(crate) fn has_any_active_threshold(&self) -> bool {
        self.families.iter().any(|family| {
            !family.active_single_thresholds.is_empty()
                || !family.active_iterated_thresholds.is_empty()
        })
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

    /// The selected cut of a runtime threshold of `cut_group`, if it is one.
    fn threshold_target(
        &self,
        cut_group: CutGroupId,
        side: ThresholdCountertermSide,
        threshold: usize,
    ) -> Option<ThresholdTarget> {
        self.residue_thresholds[cut_group].target(side, threshold)
    }

    fn q_squared<T: FloatLike>(&self) -> F<T> {
        let scale = F::<T>::from_f64(self.scale);
        &scale * &scale
    }
}

/// How one residue of a family is weighted in a sector.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ResidueSector<'a> {
    runtime: &'a ObservableSectorRuntime,
    family: usize,
    cut_group: CutGroupId,
    sector: CutMask,
}

impl<'a> ResidueSector<'a> {
    /// The residue of `cut_group` in family `family` when that family is in `sector`.
    ///
    /// # Panics
    ///
    /// Panics if the cut group is not active or the family does not contain it.
    pub(crate) fn new(
        runtime: &'a ObservableSectorRuntime,
        family: usize,
        cut_group: CutGroupId,
        sector: CutMask,
    ) -> Self {
        debug_assert!(
            runtime.group_cut(cut_group).is_some(),
            "observable sectors evaluate active cut groups only"
        );
        Self {
            runtime,
            family,
            cut_group,
            sector,
        }
    }

    fn family(&self) -> &'a OrientationFamily {
        &self.runtime.families[self.family]
    }

    fn position(&self) -> FamilyCutId {
        self.family().positions[&self.cut_group]
    }

    /// The family's representative cuts, in family order.
    fn family_cuts(&self) -> &'a TiSlice<FamilyCutId, CutId> {
        &self.family().representative_cuts
    }

    fn block(&self) -> Option<&'a IrBlockPlan> {
        let position = self.position();
        self.family()
            .plan(self.sector)
            .blocks()
            .iter()
            .find(|block| block.cuts.contains(position))
    }

    /// Every kept mask of the residue's block containing this cut.
    fn kept_masks_all(&self) -> Vec<WeightedKeptMask<'a>> {
        let Some(block) = self.block() else {
            return Vec::new();
        };
        let position = self.position();
        block
            .kept_masks
            .iter()
            .filter(|mask| mask.kept.contains(position))
            .map(|mask| WeightedKeptMask {
                kept: mask.kept,
                left_split: None,
                right_split: None,
            })
            .collect()
    }

    /// The kept masks of the residue's block whose component for this cut selects the single
    /// runtime threshold `(side, threshold)`.
    fn kept_masks_single(
        &self,
        side: ThresholdCountertermSide,
        threshold: usize,
    ) -> Vec<WeightedKeptMask<'a>> {
        let Some(block) = self.block() else {
            return Vec::new();
        };
        let Some(target) = self
            .runtime
            .threshold_target(self.cut_group, side, threshold)
        else {
            return Vec::new();
        };
        let position = self.position();
        let family = self.family();
        block
            .kept_masks
            .iter()
            .filter(|mask| mask.kept.contains(position))
            .filter_map(|mask| {
                let component = mask
                    .components
                    .iter()
                    .find(|component| component.cuts.contains(position))?;
                let split = family
                    .component_threshold_split(component, position, side, threshold, target)?;
                Some(WeightedKeptMask {
                    kept: mask.kept,
                    left_split: split,
                    right_split: None,
                })
            })
            .collect()
    }

    /// The kept masks of the residue's block whose component for this cut selects both
    /// `left_threshold` on the left and `right_threshold` on the right.
    fn kept_masks_iterated(
        &self,
        left_threshold: usize,
        right_threshold: usize,
    ) -> Vec<WeightedKeptMask<'a>> {
        let Some(block) = self.block() else {
            return Vec::new();
        };
        let Some(left_target) = self.runtime.threshold_target(
            self.cut_group,
            ThresholdCountertermSide::Left,
            left_threshold,
        ) else {
            return Vec::new();
        };
        let Some(right_target) = self.runtime.threshold_target(
            self.cut_group,
            ThresholdCountertermSide::Right,
            right_threshold,
        ) else {
            return Vec::new();
        };
        let position = self.position();
        let family = self.family();
        block
            .kept_masks
            .iter()
            .filter(|mask| mask.kept.contains(position))
            .filter_map(|mask| {
                let component = mask
                    .components
                    .iter()
                    .find(|component| component.cuts.contains(position))?;
                let left_split = family.component_threshold_split(
                    component,
                    position,
                    ThresholdCountertermSide::Left,
                    left_threshold,
                    left_target,
                )?;
                let right_split = family.component_threshold_split(
                    component,
                    position,
                    ThresholdCountertermSide::Right,
                    right_threshold,
                    right_target,
                )?;
                Some(WeightedKeptMask {
                    kept: mask.kept,
                    left_split,
                    right_split,
                })
            })
            .collect()
    }

    /// `sum_sigma prod_{m in I_a} MC_{m,sigma_m}` over `kept_masks`, with the family's
    /// E-surfaces evaluated at `point` (returning a 1D `HyperDual` jet in the LU cut variable `t`
    /// when `point.sample.dual_loop_moms` is present, or a scalar otherwise). A vanishing Eq. (5)
    /// denominator, which places the point outside the sector, yields NaN.
    fn weight<T: FloatLike>(
        &self,
        kept_masks: &[WeightedKeptMask<'_>],
        point: &MomentumSample<T>,
        surfaces: &EsurfaceValues<'_, T>,
    ) -> Result<DualOrNot<F<T>>, MultiChannelError> {
        let zero = point.zero();
        let Some(block) = self.block() else {
            return Ok(DualOrNot::NonDual(zero));
        };
        if kept_masks.is_empty() {
            return Ok(DualOrNot::NonDual(zero));
        }
        let plan = self.family().plan(self.sector);
        let cut_powers = &self.family().cut_powers;
        let q_squared = self.runtime.q_squared();
        // On the residue of `self.position()` and on every threshold counterterm acting in
        // `G^o_{K_b}`, `eta_{position} === 0` identically (through derivative order `M - 1` for
        // raised LU poles since `2 * cut_powers[position] >= M`), so `MC_{position} = (0, 1)`
        // analytically. Evaluate only cuts inside `block.cuts` so unrelated IR blocks never
        // trigger spurious `0 / 0` denominators.
        let trivial_cuts: CutMask = [self.position()].into_iter().collect();
        if let Some(dual_etas) = surfaces.etas_dual(self.family_cuts(), point) {
            let dual_zero = new_constant(&dual_etas[FamilyCutId(0)], &zero);
            let q_sq_dual = new_constant(&dual_etas[FamilyCutId(0)], &q_squared);
            match plan.channel_weights_dual_for_cuts_with_powers(
                block.cuts,
                trivial_cuts,
                &dual_etas,
                cut_powers,
                &q_squared,
            ) {
                Ok(weights) => {
                    let mut total = dual_zero;
                    for mask in kept_masks {
                        let mut term = weights.product(block, mask.kept);
                        for split in [mask.left_split, mask.right_split].into_iter().flatten() {
                            let Some(factor) = split_weight_dual(
                                split.0, split.1, &dual_etas, cut_powers, &q_sq_dual,
                            ) else {
                                return Ok(DualOrNot::NonDual(F::from_f64(f64::NAN)));
                            };
                            term *= factor;
                        }
                        total += term;
                    }
                    Ok(DualOrNot::Dual(total))
                }
                Err(MultiChannelError::Cut {
                    source: ChannelWeightError::NonPositiveDenominator,
                    ..
                }) => Ok(DualOrNot::NonDual(F::from_f64(f64::NAN))),
                Err(error) => Err(error),
            }
        } else {
            let etas: TiVec<FamilyCutId, F<T>> = self
                .family_cuts()
                .iter()
                .map(|&cut| surfaces.eta(cut, point))
                .collect();
            match plan.channel_weights_for_cuts_with_powers(
                block.cuts,
                trivial_cuts,
                &etas,
                cut_powers,
                &q_squared,
            ) {
                Ok(weights) => {
                    let mut total = zero;
                    for mask in kept_masks {
                        let mut term = weights.product(block, mask.kept);
                        for split in [mask.left_split, mask.right_split].into_iter().flatten() {
                            let Some(factor) =
                                split_weight(split.0, split.1, &etas, cut_powers, &q_squared)
                            else {
                                return Ok(DualOrNot::NonDual(F::from_f64(f64::NAN)));
                            };
                            term *= factor;
                        }
                        total += term;
                    }
                    Ok(DualOrNot::NonDual(total))
                }
                Err(MultiChannelError::Cut {
                    source: ChannelWeightError::NonPositiveDenominator,
                    ..
                }) => Ok(DualOrNot::NonDual(F::from_f64(f64::NAN))),
                Err(error) => Err(error),
            }
        }
    }

    /// The weight `sum_{sigma : k kept} prod MC` of the bare residue at its own point (scalar for
    /// simple LU poles, 1D `HyperDual` in `t` for raised LU poles).
    pub(crate) fn residue_weight<T: FloatLike>(
        &self,
        point: &MomentumSample<T>,
        surfaces: &EsurfaceValues<'_, T>,
    ) -> Result<DualOrNot<F<T>>, MultiChannelError> {
        self.weight(&self.kept_masks_all(), point, surfaces)
    }

    /// The weight of the counterterm of runtime threshold `threshold` on `side` at its
    /// projected point `star`.
    pub(crate) fn threshold_weight<T: FloatLike>(
        &self,
        side: ThresholdCountertermSide,
        threshold: usize,
        star: &MomentumSample<T>,
        surfaces: &EsurfaceValues<'_, T>,
    ) -> Result<DualOrNot<F<T>>, MultiChannelError> {
        self.weight(&self.kept_masks_single(side, threshold), star, surfaces)
    }

    /// Whether at least one single (or iterated) threshold counterterm contributes to this residue
    /// in this sector.
    pub(crate) fn has_any_subtracted_threshold(&self) -> bool {
        let residue = &self.runtime.residue_thresholds[self.cut_group];
        (0..residue.left.len())
            .any(|id| self.threshold_is_subtracted(ThresholdCountertermSide::Left, id))
            || (0..residue.right.len())
                .any(|id| self.threshold_is_subtracted(ThresholdCountertermSide::Right, id))
    }

    /// Whether the counterterm of a runtime threshold contributes in this sector.
    pub(crate) fn threshold_is_subtracted(
        &self,
        side: ThresholdCountertermSide,
        threshold: usize,
    ) -> bool {
        !self.kept_masks_single(side, threshold).is_empty()
    }

    /// The weight of the iterated `(left_threshold, right_threshold)` counterterm at its merged
    /// projected point `star`.
    pub(crate) fn iterated_threshold_weight<T: FloatLike>(
        &self,
        left_threshold: usize,
        right_threshold: usize,
        star: &MomentumSample<T>,
        surfaces: &EsurfaceValues<'_, T>,
    ) -> Result<DualOrNot<F<T>>, MultiChannelError> {
        self.weight(
            &self.kept_masks_iterated(left_threshold, right_threshold),
            star,
            surfaces,
        )
    }

    /// Whether the iterated `(left_threshold, right_threshold)` counterterm contributes in this
    /// sector.
    pub(crate) fn iterated_threshold_is_subtracted(
        &self,
        left_threshold: usize,
        right_threshold: usize,
    ) -> bool {
        !self
            .kept_masks_iterated(left_threshold, right_threshold)
            .is_empty()
    }
}

/// Counterterm weights of one residue in the sector of the integration sample.
pub(crate) struct SampleSectorWeights<'a, T: FloatLike> {
    pub residue: ResidueSector<'a>,
    pub surfaces: &'a EsurfaceValues<'a, T>,
}

impl<T: FloatLike> ThresholdCountertermWeights<T> for SampleSectorWeights<'_, T> {
    fn is_subtracted(&self, side: ThresholdCountertermSide, threshold: usize) -> bool {
        self.residue.threshold_is_subtracted(side, threshold)
    }

    fn weight(
        &mut self,
        side: ThresholdCountertermSide,
        threshold: usize,
        star: &MomentumSample<T>,
    ) -> Result<DualOrNot<F<T>>> {
        Ok(self
            .residue
            .threshold_weight(side, threshold, star, self.surfaces)?)
    }

    fn is_iterated_subtracted(&self, left_threshold: usize, right_threshold: usize) -> bool {
        self.residue
            .iterated_threshold_is_subtracted(left_threshold, right_threshold)
    }

    fn iterated_weight(
        &mut self,
        left_threshold: usize,
        right_threshold: usize,
        star: &MomentumSample<T>,
    ) -> Result<DualOrNot<F<T>>> {
        Ok(self.residue.iterated_threshold_weight(
            left_threshold,
            right_threshold,
            star,
            self.surfaces,
        )?)
    }
}

/// Counterterm weights of one residue in the sector of each counterterm's projected point.
///
/// The projected point is fixed along the counterterm's radial map, so the weight is constant
/// on it and the local counterterm cancels its integrated counterpart exactly. `classify`
/// returns the family's sector at a point given in the graph's loop-momentum basis, or `None`
/// when the point cannot be classified numerically.
pub(crate) struct ProjectedSectorWeights<'a, T: FloatLike, C> {
    pub runtime: &'a ObservableSectorRuntime,
    pub family: usize,
    pub cut_group: CutGroupId,
    pub surfaces: &'a EsurfaceValues<'a, T>,
    pub classify: C,
}

impl<T, C> ThresholdCountertermWeights<T> for ProjectedSectorWeights<'_, T, C>
where
    T: FloatLike,
    C: FnMut(&MomentumSample<T>) -> Result<Option<CutMask>>,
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
    ) -> Result<DualOrNot<F<T>>> {
        let Some(sector) = (self.classify)(star)? else {
            return Ok(DualOrNot::NonDual(F::from_f64(f64::NAN)));
        };
        Ok(
            ResidueSector::new(self.runtime, self.family, self.cut_group, sector)
                .threshold_weight(side, threshold, star, self.surfaces)?,
        )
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
    ) -> Result<DualOrNot<F<T>>> {
        let Some(sector) = (self.classify)(star)? else {
            return Ok(DualOrNot::NonDual(F::from_f64(f64::NAN)));
        };
        Ok(
            ResidueSector::new(self.runtime, self.family, self.cut_group, sector)
                .iterated_threshold_weight(left_threshold, right_threshold, star, self.surfaces)?,
        )
    }
}

/// The E-surfaces of the selected cuts, evaluated at arbitrary points of the graph's basis.
pub(crate) struct EsurfaceValues<'a, T: FloatLike> {
    pub cut_esurfaces: &'a TiSlice<CutId, Esurface>,
    pub lmb: &'a LoopMomentumBasis,
    pub masses: &'a EdgeVec<F<T>>,
}

impl<T: FloatLike> EsurfaceValues<'_, T> {
    fn eta(&self, cut: CutId, point: &MomentumSample<T>) -> F<T> {
        self.cut_esurfaces[cut].compute_from_momenta(
            self.lmb,
            self.masses,
            point.loop_moms(),
            point.external_moms(),
        )
    }

    fn etas_dual(
        &self,
        cuts: &TiSlice<FamilyCutId, CutId>,
        point: &MomentumSample<T>,
    ) -> Option<TiVec<FamilyCutId, HyperDual<F<T>>>> {
        let dual_loop_moms = point.sample.dual_loop_moms.as_ref()?;
        let reference = &dual_loop_moms[LoopIndex::from(0)].px;
        let dual_externals = dualize_external_momenta(reference, point.external_moms());
        Some(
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

/// Whether every fundamental cycle of `subspace` lies inside `subgraph`, so that its radial
/// projection leaves every edge outside `subgraph` fixed.
pub(super) fn subspace_contained_in_subgraph(
    subspace: &SubspaceData,
    subgraph: &SuBitGraph,
    graph: &Graph,
    all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
) -> bool {
    subspace.solve_signature(all_lmbs).iter().all(|(_, cycle)| {
        cycle
            .iter()
            .all(|&(edge, _)| subgraph.includes(&graph.get_edge_subgraph(edge)))
    })
}

fn is_observable_sector_variant(
    group_thresholds: &CutGroupThresholds<'_>,
    side: ThresholdCountertermSide,
    threshold: usize,
    metadata_registry: Option<&ThresholdCountertermMetadataRegistry>,
) -> bool {
    let Some(registry) = metadata_registry else {
        return false;
    };
    let Some(variants) = group_thresholds.variant_subspaces else {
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

/// Pick the unique candidate runtime threshold index whose subspace is contained in `subgraph`
/// with maximum loop count, breaking equal-loop-count ties in favor of a canonical
/// `ObservableSector` variant over a non-canonical default.
fn select_variant_for_subgraph(
    candidates: &[usize],
    group_thresholds: &CutGroupThresholds<'_>,
    side: ThresholdCountertermSide,
    subgraph: &SuBitGraph,
    graph: &Graph,
    all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
    metadata_registry: Option<&ThresholdCountertermMetadataRegistry>,
) -> Result<Option<usize>, usize> {
    let mut best: Option<(usize, bool, usize)> = None;
    let mut ambiguous: Option<usize> = None;
    for &index in candidates {
        let subspace = group_thresholds.subspace(side, index);
        if !subspace_contained_in_subgraph(subspace, subgraph, graph, all_lmbs) {
            continue;
        }
        let loops = subspace.loopcount();
        let is_canonical =
            is_observable_sector_variant(group_thresholds, side, index, metadata_registry);
        match best {
            None => {
                best = Some((loops, is_canonical, index));
                ambiguous = None;
            }
            Some((best_loops, best_canonical, _))
                if (loops, is_canonical) > (best_loops, best_canonical) =>
            {
                best = Some((loops, is_canonical, index));
                ambiguous = None;
            }
            Some((best_loops, best_canonical, _))
                if (loops, is_canonical) == (best_loops, best_canonical) =>
            {
                ambiguous = Some(index);
            }
            Some(_) => {}
        }
    }
    if let Some(index) = ambiguous {
        return Err(index);
    }
    Ok(best.map(|(_, _, index)| index))
}

#[derive(Default)]
struct FamilyThresholdSelection {
    cut_threshold_variants: BTreeMap<
        (CutMask, FamilyCutId, ThresholdCountertermSide, FamilyCutId),
        CutThresholdVariantSelection,
    >,
    other_threshold_variants:
        BTreeMap<(CutMask, FamilyCutId, ThresholdCountertermSide), BTreeSet<usize>>,
    active_single_thresholds: BTreeSet<(FamilyCutId, ThresholdCountertermSide, usize)>,
    active_iterated_thresholds: BTreeSet<(FamilyCutId, usize, usize)>,
}

/// Check that every counterterm `plan` requires exists with a generated subspace contained in
/// `G^o_{K_b}` on that side (Eq. (9)), and record which unique runtime threshold variant each
/// `(K_b, cut_group, side, threshold)` selects.
fn validate_plan(
    source: &ObservableSectorGraph<'_>,
    family: &CutGroupFamily,
    plan: &CutFamilySectorPlan,
    residue_thresholds: &TiSlice<CutGroupId, ResidueThresholds>,
    selection: &mut FamilyThresholdSelection,
) -> Result<(), ObservableSectorSetupError> {
    let groups = family.groups();
    let rep_cuts = family.representative_cuts();
    for component in plan
        .blocks()
        .iter()
        .flat_map(|block| &block.kept_masks)
        .flat_map(|kept| &kept.components)
    {
        for position in component.cuts.iter() {
            let fragment = family.reduced_graph(
                source.graph,
                family.comparable_subset(component.cuts, position),
            );
            let group = groups[position];
            let cut = rep_cuts[position];
            let group_thresholds = &source.thresholds[group];

            let mut component_left = BTreeSet::new();
            let mut component_right = BTreeSet::new();

            // Non-cut (`Other`) thresholds on each side of this residue.
            for (side, active_side) in [
                (ThresholdCountertermSide::Left, &mut component_left),
                (ThresholdCountertermSide::Right, &mut component_right),
            ] {
                let side_subgraph = family.side_subgraph(position, side);
                let other_set = selection
                    .other_threshold_variants
                    .entry((component.cuts, position, side))
                    .or_insert_with(|| {
                        let fragment_side = fragment
                            .one_particle_irreducible()
                            .intersection(side_subgraph);
                        let mut by_edges: BTreeMap<Vec<EdgeIndex>, Vec<usize>> = BTreeMap::new();
                        for (index, target) in residue_thresholds[group]
                            .side_targets(side)
                            .iter()
                            .enumerate()
                        {
                            if *target == ThresholdTarget::Other {
                                let edges = group_thresholds.esurfaces(side)[index]
                                    .energies
                                    .iter()
                                    .copied()
                                    .sorted()
                                    .collect_vec();
                                by_edges.entry(edges).or_default().push(index);
                            }
                        }
                        let mut chosen = BTreeSet::new();
                        for indices in by_edges.values() {
                            if indices.len() == 1 {
                                chosen.insert(indices[0]);
                            } else if let Ok(Some(selected)) = select_variant_for_subgraph(
                                indices,
                                group_thresholds,
                                side,
                                &fragment_side,
                                source.graph,
                                source.all_lmbs,
                                source.metadata_registry,
                            ) {
                                chosen.insert(selected);
                            } else if let Some(&fallback) = indices.iter().max_by_key(|&&idx| {
                                group_thresholds.subspace(side, idx).loopcount()
                            }) {
                                chosen.insert(fallback);
                            }
                        }
                        chosen
                    });
                for &id in other_set.iter() {
                    active_side.insert(id);
                }
            }

            for threshold in component.remaining_thresholds.iter() {
                let side = if family.precedes(threshold, position) {
                    ThresholdCountertermSide::Left
                } else if family.precedes(position, threshold) {
                    ThresholdCountertermSide::Right
                } else {
                    // Crossing cuts never share a CFF denominator product, so neither is a
                    // threshold of the other's residue.
                    continue;
                };
                // In a unified poset family, cuts in `component.cuts` that cross `threshold`
                // belong to other CFF orientations where `threshold` does not co-occur; deleting
                // them would destroy the loop carrying `threshold` and falsely suppress its
                // subtraction. Restrict `G^o_{K_b}` to cuts comparable with both `position` and
                // `threshold`.
                let compatible_cuts = family.comparable_subset(
                    family.comparable_subset(component.cuts, position),
                    threshold,
                );
                let side_subgraph = family.side_subgraph(position, side);
                let key = (component.cuts, position, side, threshold);
                let chosen_selection = if let Some(existing) =
                    selection.cut_threshold_variants.get(&key)
                {
                    existing.clone()
                } else {
                    let target_group = groups[threshold];
                    let target_cut = rep_cuts[threshold];
                    let candidates = residue_thresholds[group]
                        .side_targets(side)
                        .iter()
                        .enumerate()
                        .filter_map(|(index, &target)| {
                            (target == ThresholdTarget::CutGroup(target_group)).then_some(index)
                        })
                        .collect_vec();
                    let threshold_fragment = family.reduced_graph(source.graph, compatible_cuts);
                    let touched_side = family.threshold_side_subgraph(
                        source.graph,
                        &threshold_fragment,
                        position,
                        side,
                        threshold,
                    );
                    let full_has_loop = family.crosses(threshold, &threshold_fragment)
                        && source.graph.underlying.cyclotomatic_number(&touched_side) > 0;
                    if full_has_loop {
                        if candidates.is_empty() {
                            return Err(ObservableSectorSetupError::MissingCutThreshold {
                                sector: plan.active(),
                                cut,
                                threshold: target_cut,
                            });
                        }
                        let fragment_side = threshold_fragment
                            .one_particle_irreducible()
                            .intersection(side_subgraph);
                        let chosen = match select_variant_for_subgraph(
                            &candidates,
                            group_thresholds,
                            side,
                            &fragment_side,
                            source.graph,
                            source.all_lmbs,
                            source.metadata_registry,
                        ) {
                            Ok(Some(index)) => index,
                            Ok(None) => {
                                return Err(
                                    ObservableSectorSetupError::UnsupportedSubtractionSpace {
                                        sector: plan.active(),
                                        fragment: component.cuts,
                                        cut,
                                        threshold: target_cut,
                                    },
                                );
                            }
                            Err(ambiguous_index) => {
                                return Err(ObservableSectorSetupError::AmbiguousThreshold {
                                    cut_group: group.0,
                                    side,
                                    threshold: ambiguous_index,
                                });
                            }
                        };
                        let sel = CutThresholdVariantSelection::Single(chosen);
                        selection.cut_threshold_variants.insert(key, sel.clone());
                        sel
                    } else {
                        // Even if deleting all of `compatible_cuts` together destroys the last
                        // loop carrying `threshold` (e.g. incomparable cuts `4` and `6` on the
                        // same side of `8` in crossed-box graphs like GL102/GL103), `position`
                        // itself still carries an unsubtracted `1/E_threshold` pole whenever
                        // `{position}` has >= 1 loop containing `threshold`. Multi-channel across
                        // the maximal loop-carrying proper subsets `C_j` of `compatible_cuts`
                        // containing `position`.
                        let position_only: CutMask = [position].into_iter().collect();
                        if compatible_cuts == position_only {
                            continue;
                        }
                        let self_fragment = family.reduced_graph(source.graph, position_only);
                        let self_touched = family.threshold_side_subgraph(
                            source.graph,
                            &self_fragment,
                            position,
                            side,
                            threshold,
                        );
                        if !family.crosses(threshold, &self_fragment)
                            || source.graph.underlying.cyclotomatic_number(&self_touched) == 0
                        {
                            continue;
                        }
                        if candidates.is_empty() {
                            return Err(ObservableSectorSetupError::MissingCutThreshold {
                                sector: plan.active(),
                                cut,
                                threshold: target_cut,
                            });
                        }
                        let mut proper_subsets = compatible_cuts
                            .supersets_within(position_only)
                            .filter(|&sub| sub != compatible_cuts)
                            .collect_vec();
                        proper_subsets.sort_by_key(|sub| std::cmp::Reverse(sub.len()));
                        let mut maximal_subsets: Vec<(CutMask, usize)> = Vec::new();
                        for sub in proper_subsets {
                            if maximal_subsets
                                .iter()
                                .any(|&(existing, _)| sub.is_subset(existing))
                            {
                                continue;
                            }
                            let sub_fragment = family.reduced_graph(source.graph, sub);
                            if !family.crosses(threshold, &sub_fragment) {
                                continue;
                            }
                            let sub_touched = family.threshold_side_subgraph(
                                source.graph,
                                &sub_fragment,
                                position,
                                side,
                                threshold,
                            );
                            if source.graph.underlying.cyclotomatic_number(&sub_touched) == 0 {
                                continue;
                            }
                            let sub_side = sub_fragment
                                .one_particle_irreducible()
                                .intersection(side_subgraph);
                            let chosen = match select_variant_for_subgraph(
                                &candidates,
                                group_thresholds,
                                side,
                                &sub_side,
                                source.graph,
                                source.all_lmbs,
                                source.metadata_registry,
                            ) {
                                Ok(Some(index)) => index,
                                Ok(None) => continue,
                                Err(ambiguous_index) => {
                                    return Err(ObservableSectorSetupError::AmbiguousThreshold {
                                        cut_group: group.0,
                                        side,
                                        threshold: ambiguous_index,
                                    });
                                }
                            };
                            maximal_subsets.push((sub, chosen));
                        }
                        if maximal_subsets.is_empty() {
                            return Err(ObservableSectorSetupError::UnsupportedSubtractionSpace {
                                sector: plan.active(),
                                fragment: component.cuts,
                                cut,
                                threshold: target_cut,
                            });
                        }
                        let first_id = maximal_subsets[0].1;
                        let sel = if maximal_subsets.iter().all(|&(_, id)| id == first_id) {
                            CutThresholdVariantSelection::Single(first_id)
                        } else {
                            CutThresholdVariantSelection::Split(
                                maximal_subsets
                                    .into_iter()
                                    .map(|(sub, threshold_id)| SplitVariantBranch {
                                        threshold_id,
                                        omitted_cuts: compatible_cuts.difference(sub),
                                    })
                                    .collect(),
                            )
                        };
                        selection.cut_threshold_variants.insert(key, sel.clone());
                        sel
                    }
                };
                match side {
                    ThresholdCountertermSide::Left => {
                        chosen_selection.visit_threshold_ids(|id| {
                            component_left.insert(id);
                        });
                    }
                    ThresholdCountertermSide::Right => {
                        chosen_selection.visit_threshold_ids(|id| {
                            component_right.insert(id);
                        });
                    }
                    ThresholdCountertermSide::Amplitude => unreachable!(),
                }
            }

            for &left_id in &component_left {
                selection.active_single_thresholds.insert((
                    position,
                    ThresholdCountertermSide::Left,
                    left_id,
                ));
            }
            for &right_id in &component_right {
                selection.active_single_thresholds.insert((
                    position,
                    ThresholdCountertermSide::Right,
                    right_id,
                ));
            }
            for &left_id in &component_left {
                for &right_id in &component_right {
                    selection
                        .active_iterated_thresholds
                        .insert((position, left_id, right_id));
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod split_weight_tests {
    use super::*;
    use crate::utils::F;
    use symbolica::prelude::HyperDual;
    use typed_index_collections::TiVec;

    #[test]
    fn split_weight_forms_partition_of_unity_and_selects_pinch_branch() {
        let cut_a = FamilyCutId::from(0usize);
        let cut_b = FamilyCutId::from(1usize);
        // Branch 0 keeps cut_a (omits cut_b); branch 1 keeps cut_b (omits cut_a).
        let branches = vec![
            SplitVariantBranch {
                threshold_id: 10,
                omitted_cuts: [cut_b].into_iter().collect(),
            },
            SplitVariantBranch {
                threshold_id: 11,
                omitted_cuts: [cut_a].into_iter().collect(),
            },
        ];
        let cut_powers: TiVec<FamilyCutId, usize> = vec![1, 1].into();
        let q_sq = F(4.0_f64);

        // Generic point: weights sum strictly to 1.
        let etas: TiVec<FamilyCutId, F<f64>> = vec![F(0.7_f64), F(1.3_f64)].into();
        let w0 = split_weight(&branches, 10, &etas, &cut_powers, &q_sq).unwrap();
        let w1 = split_weight(&branches, 11, &etas, &cut_powers, &q_sq).unwrap();
        assert!(((w0 + w1).0 - 1.0).abs() < 1e-14);
        assert!(w0.0 > 0.0 && w1.0 > 0.0);

        // Pinch limit eta_a -> 0, eta_b != 0: branch 0 (keeping cut_a) -> 1, branch 1 -> 0.
        let etas_pinch_a: TiVec<FamilyCutId, F<f64>> = vec![F(0.0_f64), F(1.3_f64)].into();
        let w0_a = split_weight(&branches, 10, &etas_pinch_a, &cut_powers, &q_sq).unwrap();
        let w1_a = split_weight(&branches, 11, &etas_pinch_a, &cut_powers, &q_sq).unwrap();
        assert!((w0_a.0 - 1.0).abs() < 1e-15);
        assert!(w1_a.0.abs() < 1e-15);

        // Pinch limit eta_b -> 0, eta_a != 0: branch 1 (keeping cut_b) -> 1, branch 0 -> 0.
        let etas_pinch_b: TiVec<FamilyCutId, F<f64>> = vec![F(0.7_f64), F(0.0_f64)].into();
        let w0_b = split_weight(&branches, 10, &etas_pinch_b, &cut_powers, &q_sq).unwrap();
        let w1_b = split_weight(&branches, 11, &etas_pinch_b, &cut_powers, &q_sq).unwrap();
        assert!(w0_b.0.abs() < 1e-15);
        assert!((w1_b.0 - 1.0).abs() < 1e-15);

        // HyperDual counterpart preserves partition of unity through derivative order 1.
        let shape = vec![vec![0], vec![1]];
        let q_sq_dual = HyperDual::from_values(shape.clone(), vec![q_sq, F(0.0_f64)]);
        let etas_dual: TiVec<FamilyCutId, HyperDual<F<f64>>> = vec![
            HyperDual::from_values(shape.clone(), vec![F(0.7_f64), F(0.25_f64)]),
            HyperDual::from_values(shape, vec![F(1.3_f64), F(-0.4_f64)]),
        ]
        .into();
        let wd0 = split_weight_dual(&branches, 10, &etas_dual, &cut_powers, &q_sq_dual).unwrap();
        let wd1 = split_weight_dual(&branches, 11, &etas_dual, &cut_powers, &q_sq_dual).unwrap();
        let sum_dual = wd0 + wd1;
        assert!((sum_dual.values[0].0 - 1.0).abs() < 1e-14);
        assert!(sum_dual.values[1].0.abs() < 1e-14);
    }
}
