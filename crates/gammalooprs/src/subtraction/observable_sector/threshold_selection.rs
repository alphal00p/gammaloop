//! Which generated threshold counterterm a residue subtracts in a sector component.
//!
//! The thresholds of the residue of `k` in the component `K_b` are subtracted in the reduced graph
//! `G^o_{K_b}`. [`ResidueSelection::resolve`] picks, for every threshold, the generated variant
//! whose subspace fits that graph. It depends on the fragment and the residue only, not on the
//! sector, so every fragment is resolved once: at warm-up for the sectors validated there, and on
//! first use for the others.

use std::collections::{BTreeMap, BTreeSet};

use itertools::Itertools;
use linnet::half_edge::involution::EdgeIndex;
use linnet::half_edge::subgraph::{Inclusion, SuBitGraph, SubSetOps};
use typed_index_collections::{TiSlice, TiVec};

use crate::cff::Esurface;
use crate::cff::esurface::ExternalShift;
use crate::graph::{Graph, LmbIndex, LoopMomentumBasis};
use crate::momentum::sample::SubspaceData;
use crate::processes::CutGroupId;
use crate::processes::threshold_counterterms::{
    ThresholdCountertermMetadataRegistry, ThresholdCountertermSide,
};
use crate::utils::F;

use super::cut_mask::{CutMask, FamilyCutId};
use super::jet_scalar::JetScalar;
use super::multichannel::scaled_power;
use super::runtime::{
    CutGroupFamily, CutGroupThresholds, ObservableSectorSetupError, edge_hedges, touched_components,
};
use super::sector_plan::IrConnectivity;

/// The two sides of a residue, in the order its thresholds are reported.
pub(super) const RESIDUE_SIDES: [ThresholdCountertermSide; 2] = [
    ThresholdCountertermSide::Left,
    ThresholdCountertermSide::Right,
];

/// What a runtime threshold of one residue is in terms of the selected cut groups.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) enum ThresholdTarget {
    /// The E-surface of a selected cut group.
    CutGroup(CutGroupId),
    /// A threshold that is no selected cut group. Observable sectors never cancel it, so it is
    /// subtracted in every kept residue.
    Other,
}

/// One generated threshold counterterm of a residue, with the loops its radial solve moves.
#[derive(Clone, Debug)]
pub(super) struct ThresholdCandidate {
    pub(super) target: ThresholdTarget,
    /// The sorted energies and external shift that identify the E-surface.
    surface: (Vec<EdgeIndex>, ExternalShift),
    /// The hedges of every edge on a fundamental cycle of the counterterm's subspace. The radial
    /// projection leaves every other edge fixed.
    cycles: SuBitGraph,
    loops: usize,
    /// Whether the counterterm was generated for observable sectors.
    canonical: bool,
}

impl ThresholdCandidate {
    pub(super) fn new(
        graph: &Graph,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        target: ThresholdTarget,
        esurface: &Esurface,
        subspace: &SubspaceData,
        canonical: bool,
    ) -> Self {
        Self {
            target,
            surface: (
                esurface.energies.iter().copied().sorted().collect(),
                esurface.external_shift.iter().copied().sorted().collect(),
            ),
            cycles: subspace_cycles(graph, all_lmbs, subspace),
            loops: subspace.loopcount(),
            canonical,
        }
    }
}

/// The hedges of every edge on a fundamental cycle of `subspace`, which do not depend on its
/// loop-momentum basis.
pub(super) fn subspace_cycles(
    graph: &Graph,
    all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
    subspace: &SubspaceData,
) -> SuBitGraph {
    let signature = subspace.solve_signature(all_lmbs);
    let edges = signature
        .iter()
        .flat_map(|(_, cycle)| cycle.iter().map(|&(edge, _)| edge));
    edge_hedges(graph, edges)
}

/// The generated threshold counterterms of one residue, by side and runtime threshold index.
#[derive(Clone, Debug, Default)]
pub(super) struct ResidueThresholds {
    left: Vec<ThresholdCandidate>,
    right: Vec<ThresholdCandidate>,
}

impl ResidueThresholds {
    /// The counterterms of the residue of `cut_group`, with the selected cut group of each
    /// E-surface given by `target`, or `None` where several match.
    ///
    /// # Errors
    ///
    /// Returns [`ObservableSectorSetupError::AmbiguousThreshold`] for an ambiguous target.
    pub(super) fn try_new(
        graph: &Graph,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        metadata_registry: Option<&ThresholdCountertermMetadataRegistry>,
        cut_group: CutGroupId,
        thresholds: &CutGroupThresholds<'_>,
        target: impl Fn(&Esurface) -> Option<ThresholdTarget>,
    ) -> Result<Self, ObservableSectorSetupError> {
        let side_candidates = |side: ThresholdCountertermSide| {
            thresholds
                .esurfaces(side)
                .iter()
                .enumerate()
                .map(|(threshold, esurface)| {
                    let target =
                        target(esurface).ok_or(ObservableSectorSetupError::AmbiguousThreshold {
                            cut_group: cut_group.0,
                            side,
                            threshold,
                        })?;
                    Ok(ThresholdCandidate::new(
                        graph,
                        all_lmbs,
                        target,
                        esurface,
                        thresholds.subspace(side, threshold),
                        thresholds.is_observable_sector_variant(side, threshold, metadata_registry),
                    ))
                })
                .collect::<Result<Vec<_>, ObservableSectorSetupError>>()
        };
        Ok(Self {
            left: side_candidates(ThresholdCountertermSide::Left)?,
            right: side_candidates(ThresholdCountertermSide::Right)?,
        })
    }

    pub(super) fn side(&self, side: ThresholdCountertermSide) -> &[ThresholdCandidate] {
        match side {
            ThresholdCountertermSide::Left => &self.left,
            ThresholdCountertermSide::Right => &self.right,
            ThresholdCountertermSide::Amplitude => &[],
        }
    }

    /// The unique counterterm among `candidates` whose subspace lies inside `subgraph` with
    /// the most loops, preferring one generated for observable sectors at equal loop count.
    ///
    /// # Errors
    ///
    /// Returns the index of a counterterm of equal rank when the choice is ambiguous.
    fn select(
        &self,
        side: ThresholdCountertermSide,
        candidates: &[usize],
        subgraph: &SuBitGraph,
    ) -> Result<Option<usize>, usize> {
        let mut best: Option<((usize, bool), usize)> = None;
        let mut ambiguous = None;
        for &index in candidates {
            let candidate = &self.side(side)[index];
            if candidate.loops == 0 || !subgraph.includes(&candidate.cycles) {
                continue;
            }
            let rank = (candidate.loops, candidate.canonical);
            match best {
                Some((best_rank, _)) if rank < best_rank => {}
                Some((best_rank, _)) if rank == best_rank => ambiguous = Some(index),
                _ => {
                    best = Some((rank, index));
                    ambiguous = None;
                }
            }
        }
        match ambiguous {
            Some(index) => Err(index),
            None => Ok(best.map(|(_, index)| index)),
        }
    }
}

/// One branch of a multi-channel split across maximal loop-carrying subsets `C_j` when the full
/// set of deleted cuts collapses to zero loops on a threshold.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct SplitVariantBranch {
    /// Runtime threshold index selected for maximal subset `C_j`.
    pub(super) threshold_id: usize,
    /// Complement `D_j = deleted \ C_j` whose squared E-surfaces weight `C_j`.
    pub(super) omitted_cuts: CutMask,
}

/// How a threshold of a residue maps to its generated counterterms in one fragment `K_b`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum CutThresholdVariantSelection {
    /// Ordinary case: one counterterm carries full weight `1`.
    Single(usize),
    /// Crossing-cut collapse: multi-channel across maximal loop-carrying proper subsets `C_j` of
    /// the deleted cuts containing the residue, weighting branch `j` by `N_j / sum_k N_k` with
    /// `N_j = prod_{d in D_j} (eta_d^2 / Q^2)^{p_d}` so `sum_j w_j = 1` identically and each
    /// pinch `eta_c -> 0 (c in C_j)` sends `w_j -> 1`.
    Split(Vec<SplitVariantBranch>),
}

/// The share of one selected threshold that one of its generated counterterms carries.
#[derive(Clone, Copy, Debug)]
pub(super) enum ThresholdShare<'a> {
    /// The counterterm subtracts the whole threshold.
    Full,
    /// The counterterm is one of these branches.
    Split(&'a [SplitVariantBranch]),
}

impl ThresholdShare<'_> {
    /// The weight of the counterterm `threshold_id`: one, or `N_j / sum_k N_k` summed over its
    /// branches; `None` on a vanishing denominator.
    pub(super) fn weight<S: JetScalar>(
        self,
        threshold_id: usize,
        etas: &TiSlice<FamilyCutId, S>,
        cut_powers: &TiSlice<FamilyCutId, usize>,
        q_squared: &F<S::Base>,
        reference: &S,
    ) -> Option<S> {
        let Self::Split(branches) = self else {
            return Some(reference.one());
        };
        let mut numerator = reference.zero();
        let mut denominator = reference.zero();
        for branch in branches {
            let product = branch
                .omitted_cuts
                .iter()
                .fold(reference.one(), |product, omitted| {
                    product * scaled_power(&etas[omitted], cut_powers[omitted], q_squared)
                });
            if branch.threshold_id == threshold_id {
                numerator = numerator + product.clone();
            }
            denominator = denominator + product;
        }
        (denominator.primal() > &q_squared.zero()).then(|| numerator / denominator)
    }
}

/// The generated counterterms that the residue of one cut subtracts in one fragment `K_b`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct ResidueSelection {
    /// The counterterms of the non-cut thresholds.
    pub(super) others: BTreeSet<(ThresholdCountertermSide, usize)>,
    /// The counterterms of the cut thresholds.
    pub(super) cuts:
        BTreeMap<(ThresholdCountertermSide, FamilyCutId), CutThresholdVariantSelection>,
}

impl ResidueSelection {
    /// Select the counterterms of `residue`, the residue of cut `position`, in the fragment
    /// `fragment = K_b`.
    ///
    /// Every family cut outside `K_b` that is IR-connected to no cut of it is resolved: these are
    /// the thresholds that remain in the sector `I = K_b`, and those of every other sector with
    /// this fragment are among them.
    ///
    /// # Errors
    ///
    /// Returns [`ObservableSectorSetupError`] when a threshold has no, or no unique, generated
    /// counterterm in the space the fragment leaves it, or lies on both sides of the residue.
    pub(super) fn resolve(
        graph: &Graph,
        family: &CutGroupFamily,
        connectivity: &IrConnectivity,
        residue: &ResidueThresholds,
        fragment: CutMask,
        position: FamilyCutId,
    ) -> Result<Self, ObservableSectorSetupError> {
        let mut selection = Self {
            others: Self::resolve_others(graph, family, residue, fragment, position)?,
            cuts: BTreeMap::new(),
        };
        let neighbours = fragment.iter().fold(CutMask::EMPTY, |neighbours, cut| {
            neighbours.union(connectivity.neighbours(cut))
        });
        for threshold in family
            .all_groups()
            .difference(fragment)
            .difference(neighbours)
            .iter()
        {
            let Some(side) = family.threshold_side(graph, position, threshold)? else {
                // Crossing cuts never share a CFF denominator product, so neither is a
                // threshold of the other's residue.
                continue;
            };
            if let Some(selected) =
                Self::resolve_cut(graph, family, residue, fragment, position, side, threshold)?
            {
                selection.cuts.insert((side, threshold), selected);
            }
        }
        Ok(selection)
    }

    /// The non-cut thresholds on each side: every E-surface must have exactly one counterterm of
    /// maximal rank whose subspace lies in the components of that side of `G^o_{K_b}` that the
    /// E-surface crosses.
    fn resolve_others(
        graph: &Graph,
        family: &CutGroupFamily,
        residue: &ResidueThresholds,
        fragment: CutMask,
        position: FamilyCutId,
    ) -> Result<BTreeSet<(ThresholdCountertermSide, usize)>, ObservableSectorSetupError> {
        let cut_group = family.groups()[position];
        let reduced = family.reduced_graph(graph, family.comparable_subset(fragment, position));
        let mut others = BTreeSet::new();
        for side in RESIDUE_SIDES {
            let fragment_side = reduced
                .one_particle_irreducible()
                .intersection(family.side_subgraph(position, side));
            let mut by_surface: BTreeMap<&(Vec<EdgeIndex>, ExternalShift), Vec<usize>> =
                BTreeMap::new();
            for (index, candidate) in residue.side(side).iter().enumerate() {
                if candidate.target == ThresholdTarget::Other {
                    by_surface
                        .entry(&candidate.surface)
                        .or_default()
                        .push(index);
                }
            }
            for ((edges, _), indices) in by_surface {
                let space = touched_components(
                    graph,
                    &fragment_side,
                    &edge_hedges(graph, edges.iter().copied()),
                );
                let selected = residue
                    .select(side, &indices, &space)
                    .map_err(|threshold| ObservableSectorSetupError::AmbiguousThreshold {
                        cut_group: cut_group.0,
                        side,
                        threshold,
                    })?
                    .ok_or(ObservableSectorSetupError::UnsupportedNonCutThreshold {
                        fragment,
                        cut: family.representative_cuts()[position],
                        side,
                        threshold: indices[0],
                    })?;
                others.insert((side, selected));
            }
        }
        Ok(others)
    }

    /// The counterterms of the threshold cut `threshold` on `side`, or `None` when the residue
    /// has no loop through it even before the other cuts of the fragment are deleted.
    fn resolve_cut(
        graph: &Graph,
        family: &CutGroupFamily,
        residue: &ResidueThresholds,
        fragment: CutMask,
        position: FamilyCutId,
        side: ThresholdCountertermSide,
        threshold: FamilyCutId,
    ) -> Result<Option<CutThresholdVariantSelection>, ObservableSectorSetupError> {
        let cut_group = family.groups()[position];
        let cut = family.representative_cuts()[position];
        let threshold_cut = family.representative_cuts()[threshold];
        let target = ThresholdTarget::CutGroup(family.groups()[threshold]);
        let candidates = residue
            .side(side)
            .iter()
            .enumerate()
            .filter(|(_, candidate)| candidate.target == target)
            .map(|(index, _)| index)
            .collect_vec();
        let require_candidates = || {
            if candidates.is_empty() {
                return Err(ObservableSectorSetupError::MissingCutThreshold {
                    cut,
                    threshold: threshold_cut,
                });
            }
            Ok(())
        };
        // A space without a fitting counterterm is an error: dropping it would leave its share
        // of the threshold unsubtracted.
        let select = |space: &SuBitGraph| {
            residue
                .select(side, &candidates, space)
                .map_err(|threshold| ObservableSectorSetupError::AmbiguousThreshold {
                    cut_group: cut_group.0,
                    side,
                    threshold,
                })?
                .ok_or(ObservableSectorSetupError::UnsupportedSubtractionSpace {
                    fragment,
                    cut,
                    threshold: threshold_cut,
                })
        };
        let side_subgraph = family.side_subgraph(position, side);
        let deleted = family.deleted_cuts(fragment, position, side, threshold);
        if let Some(reduced) = family.threshold_has_loop(graph, deleted, position, side, threshold)
        {
            require_candidates()?;
            let space = reduced
                .one_particle_irreducible()
                .intersection(side_subgraph);
            return Ok(Some(CutThresholdVariantSelection::Single(select(&space)?)));
        }
        // Deleting every cut of `deleted` destroys the last loop carrying `threshold`, yet the
        // residue alone still carries its unsubtracted pole whenever `{position}` keeps a loop
        // through it. Multi-channel across the maximal loop-carrying proper subsets `C_j` of
        // `deleted` containing `position`.
        let position_only: CutMask = [position].into_iter().collect();
        if deleted == position_only
            || family
                .threshold_has_loop(graph, position_only, position, side, threshold)
                .is_none()
        {
            return Ok(None);
        }
        require_candidates()?;
        let mut branches = Vec::new();
        for subset in
            family.maximal_loop_carrying_subsets(graph, deleted, position, side, threshold)
        {
            let space = family
                .reduced_graph(graph, subset)
                .one_particle_irreducible()
                .intersection(side_subgraph);
            branches.push(SplitVariantBranch {
                threshold_id: select(&space)?,
                omitted_cuts: deleted.difference(subset),
            });
        }
        match branches.as_slice() {
            [] => Err(ObservableSectorSetupError::UnsupportedSubtractionSpace {
                fragment,
                cut,
                threshold: threshold_cut,
            }),
            [first, rest @ ..]
                if rest
                    .iter()
                    .all(|branch| branch.threshold_id == first.threshold_id) =>
            {
                Ok(Some(CutThresholdVariantSelection::Single(
                    first.threshold_id,
                )))
            }
            _ => Ok(Some(CutThresholdVariantSelection::Split(branches))),
        }
    }

    /// The share of the cut threshold `threshold` that the counterterm `threshold_id` on `side`
    /// carries, or `None` when it is not selected.
    pub(super) fn cut_share(
        &self,
        side: ThresholdCountertermSide,
        threshold: FamilyCutId,
        threshold_id: usize,
    ) -> Option<ThresholdShare<'_>> {
        match self.cuts.get(&(side, threshold))? {
            CutThresholdVariantSelection::Single(selected) => {
                (*selected == threshold_id).then_some(ThresholdShare::Full)
            }
            CutThresholdVariantSelection::Split(branches) => branches
                .iter()
                .any(|branch| branch.threshold_id == threshold_id)
                .then_some(ThresholdShare::Split(branches)),
        }
    }

    /// Every selected counterterm on `side`.
    pub(super) fn selected(&self, side: ThresholdCountertermSide) -> BTreeSet<usize> {
        let others = self
            .others
            .iter()
            .filter(|(other_side, _)| *other_side == side)
            .map(|&(_, threshold)| threshold);
        let cuts = self
            .cuts
            .iter()
            .filter(|((other_side, _), _)| *other_side == side)
            .flat_map(|(_, selected)| match selected {
                CutThresholdVariantSelection::Single(threshold) => vec![*threshold],
                CutThresholdVariantSelection::Split(branches) => {
                    branches.iter().map(|branch| branch.threshold_id).collect()
                }
            });
        others.chain(cuts).collect()
    }
}
