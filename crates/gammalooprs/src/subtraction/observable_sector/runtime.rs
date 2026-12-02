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

use std::collections::BTreeMap;

use color_eyre::Result;
use itertools::Itertools;
use linnet::half_edge::involution::{EdgeVec, Orientation};
use linnet::half_edge::subgraph::subset::SubSet;
use linnet::half_edge::subgraph::{Inclusion, ModifySubSet, SubSetLike, SubSetOps};
use thiserror::Error;
use typed_index_collections::{TiSlice, TiVec};

use crate::cff::{Esurface, OrientationID};
use crate::graph::{FinalizedCut, Graph, LoopMomentumBasis};
use crate::integrands::process::evaluators::SingleOrAllOrientations;
use crate::momentum::sample::MomentumSample;
use crate::processes::threshold_counterterms::ThresholdCountertermSide;
use crate::processes::{CutGroup, CutGroupId, CutId};
use crate::subtraction::lu_counterterm::ThresholdCountertermWeights;
use crate::utils::{F, FloatLike};

use super::cut_family::{CutFamily, CutFamilyError, CutSides, ReducedGraph};
use super::cut_mask::{CutMask, FamilyCutId};
use super::multichannel::{ChannelWeightError, MultiChannelError};
use super::sector_plan::{CutFamilySectorPlan, IrBlockPlan, SectorPlanner};

/// The largest family whose sectors are planned and validated eagerly.
const MAX_PLANNED_FAMILY_SIZE: usize = 16;

/// Why a generated graph cannot be evaluated with observable-sectored threshold subtraction.
#[derive(Debug, Error)]
pub enum ObservableSectorSetupError {
    #[error("the multi-channel scale Q must be positive and finite, not {scale}")]
    InvalidScale { scale: f64 },
    #[error(
        "cut group {cut_group} merges {cut_count} cuts sharing one E-surface; observable sectors \
         need one cut per residue"
    )]
    MergedCutGroup { cut_group: usize, cut_count: usize },
    #[error(
        "cut group {cut_group} is a raised LU pole of order {order}; observable sectors support \
         simple poles only, whose Eq. (5) factors need no derivatives"
    )]
    RaisedCutPole { cut_group: usize, order: usize },
    #[error(
        "cut group {cut_group} has iterated left-right threshold counterterms, which observable \
         sectors do not weight"
    )]
    IteratedThresholds { cut_group: usize },
    #[error(
        "{side:?} threshold {threshold} of cut group {cut_group} matches the E-surfaces of several \
         selected cuts"
    )]
    AmbiguousThreshold {
        cut_group: usize,
        side: ThresholdCountertermSide,
        threshold: usize,
    },
    #[error("the selected cuts compatible with orientation {orientation} are not cross-free")]
    Family {
        orientation: usize,
        #[source]
        source: CutFamilyError,
    },
    #[error(
        "a family of {size} cuts exceeds the {MAX_PLANNED_FAMILY_SIZE} cuts whose sectors are \
         planned eagerly"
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
}

/// What a runtime threshold of one residue is in terms of the selected cuts.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum ThresholdTarget {
    /// The E-surface of a selected cut.
    Cut(CutId),
    /// A threshold that is no selected cut. Observable sectors never cancel it, so it is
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

    fn contains_cut(&self, cut: CutId) -> bool {
        self.left
            .iter()
            .chain(&self.right)
            .any(|target| *target == ThresholdTarget::Cut(cut))
    }
}

/// The CFF orientations sharing one cut family, with the plans of all its sectors.
#[derive(Clone, Debug)]
struct OrientationFamily {
    cuts: TiVec<FamilyCutId, CutId>,
    positions: BTreeMap<CutId, FamilyCutId>,
    orientations: SubSet<OrientationID>,
    /// `orientations` restricted to the runtime orientation filter.
    filtered: SubSet<OrientationID>,
    planner: SectorPlanner,
}

impl OrientationFamily {
    fn plan(&self, sector: CutMask) -> &CutFamilySectorPlan {
        self.planner
            .cached_plan(sector)
            .expect("every sector of a family is planned when the runtime is built")
    }
}

/// The thresholds that one LU cut group carries, as runtime E-surfaces.
pub(crate) struct CutGroupThresholds<'a> {
    pub left: &'a [Esurface],
    pub right: &'a [Esurface],
    pub has_iterated: bool,
}

/// Graph data from which the observable-sector runtime of a cross-section graph is built.
pub(crate) struct ObservableSectorGraph<'a> {
    pub graph: &'a Graph,
    pub cuts: &'a TiSlice<CutId, FinalizedCut>,
    pub cut_esurfaces: &'a TiSlice<CutId, Esurface>,
    pub cut_groups: &'a TiSlice<CutGroupId, CutGroup>,
    pub active_cut_groups: &'a TiSlice<CutGroupId, bool>,
    pub thresholds: TiVec<CutGroupId, CutGroupThresholds<'a>>,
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
        let group_cuts = source
            .cut_groups
            .iter_enumerated()
            .map(|(group_id, group)| {
                if !source.active_cut_groups[group_id] {
                    return Ok(None);
                }
                if group.cuts.len() != 1 {
                    return Err(ObservableSectorSetupError::MergedCutGroup {
                        cut_group: group_id.0,
                        cut_count: group.cuts.len(),
                    });
                }
                let order = group.related_esurface_group.max_occurence;
                if order != 1 {
                    return Err(ObservableSectorSetupError::RaisedCutPole {
                        cut_group: group_id.0,
                        order,
                    });
                }
                if source.thresholds[group_id].has_iterated {
                    return Err(ObservableSectorSetupError::IteratedThresholds {
                        cut_group: group_id.0,
                    });
                }
                Ok(Some(group.cuts[0]))
            })
            .collect::<Result<TiVec<CutGroupId, _>, _>>()?;
        let selected = group_cuts.iter().flatten().copied().collect_vec();

        let residue_thresholds = source
            .thresholds
            .iter_enumerated()
            .map(|(group_id, thresholds)| {
                let targets = |side: ThresholdCountertermSide, esurfaces: &[Esurface]| {
                    esurfaces
                        .iter()
                        .enumerate()
                        .map(|(threshold, esurface)| {
                            threshold_target(&source, &selected, esurface).ok_or(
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

        let mut grouped: BTreeMap<Vec<CutId>, SubSet<OrientationID>> = BTreeMap::new();
        for (orientation_id, orientation) in source.orientations.iter_enumerated() {
            let compatible = selected
                .iter()
                .copied()
                .filter(|&cut| flows_forward(source.graph, &source.cuts[cut], orientation))
                .collect_vec();
            if compatible.is_empty() {
                continue;
            }
            grouped
                .entry(compatible)
                .or_insert_with(|| SubSet::empty(source.orientations.len()))
                .add(orientation_id);
        }
        if grouped.len() > 1 && !source.selects_orientations {
            return Err(ObservableSectorSetupError::OrientationSelection {
                families: grouped.len(),
            });
        }

        let families = grouped
            .into_iter()
            .map(|(cuts, orientations)| {
                let family = CutFamily::try_new(
                    &source.graph.underlying,
                    cuts.iter().map(|&cut| CutSides::from(&source.cuts[cut])),
                )
                .map_err(|error| ObservableSectorSetupError::Family {
                    orientation: orientations
                        .included_iter()
                        .next()
                        .map_or(0, |orientation| orientation.0),
                    source: error,
                })?;
                let ordered: TiVec<FamilyCutId, CutId> = family
                    .all_cuts()
                    .iter()
                    .map(|position| cuts[family.input_position(position)])
                    .collect();
                if ordered.len() > MAX_PLANNED_FAMILY_SIZE {
                    return Err(ObservableSectorSetupError::FamilyTooLarge {
                        size: ordered.len(),
                    });
                }
                let mut planner =
                    SectorPlanner::new(family.ir_connectivity(&source.graph.underlying));
                for sector in family.all_cuts().supersets_within(CutMask::EMPTY) {
                    let plan = planner.plan(sector);
                    validate_plan(
                        &source,
                        &family,
                        &ordered,
                        plan,
                        &group_cuts,
                        &residue_thresholds,
                    )?;
                }
                let filtered = source
                    .orientations
                    .keys()
                    .map(|orientation| {
                        orientations.includes(&orientation)
                            && source.orientation_filter.includes(&orientation)
                    })
                    .collect();
                Ok(OrientationFamily {
                    positions: ordered
                        .iter_enumerated()
                        .map(|(position, &cut)| (cut, position))
                        .collect(),
                    cuts: ordered,
                    orientations,
                    filtered,
                    planner,
                })
            })
            .collect::<Result<Vec<_>, _>>()?;

        Ok(Self {
            families,
            group_cuts,
            residue_thresholds,
            scale,
        })
    }

    /// The selected cut evaluated by an active cut group.
    pub(crate) fn group_cut(&self, cut_group: CutGroupId) -> Option<CutId> {
        self.group_cuts[cut_group]
    }

    /// The families containing `cut` with the orientations to evaluate its residue with, given
    /// the runtime selection `orientations`. Families without a selected orientation are skipped.
    pub(crate) fn family_orientations<'s>(
        &'s self,
        cut: CutId,
        orientations: SingleOrAllOrientations<'s, OrientationID>,
    ) -> Vec<(usize, SingleOrAllOrientations<'s, OrientationID>)> {
        self.families
            .iter()
            .enumerate()
            .filter(|(_, family)| family.positions.contains_key(&cut))
            .filter_map(|(index, family)| {
                let selection = match orientations {
                    // A single family covers every orientation with a cut, so the runtime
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

    /// The sector of every family for the selector decisions `passes` of the cuts.
    pub(crate) fn sectors(&self, passes: &BTreeMap<CutId, bool>) -> Vec<CutMask> {
        self.families
            .iter()
            .map(|family| {
                CutMask::from_flags(
                    family
                        .cuts
                        .iter()
                        .map(|cut| passes.get(cut).copied().unwrap_or(false)),
                )
            })
            .collect()
    }

    /// The selected cuts of family `family`, in family order.
    pub(crate) fn family_cuts(&self, family: usize) -> &TiSlice<FamilyCutId, CutId> {
        &self.families[family].cuts
    }

    /// Whether a runtime threshold of `cut_group` can have a pole in the orientations of
    /// `family`: a selected cut outside the family cannot.
    fn threshold_has_pole(
        &self,
        family: usize,
        cut_group: CutGroupId,
        side: ThresholdCountertermSide,
        threshold: usize,
    ) -> bool {
        match self.threshold_target(cut_group, side, threshold) {
            Some(ThresholdTarget::Cut(cut)) => self.families[family].positions.contains_key(&cut),
            Some(ThresholdTarget::Other) | None => true,
        }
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
    cut: CutId,
    cut_group: CutGroupId,
    sector: CutMask,
}

impl<'a> ResidueSector<'a> {
    /// The residue of `cut_group` in family `family` when that family is in `sector`.
    ///
    /// # Panics
    ///
    /// Panics if the cut group has no selected cut or the family does not contain it.
    pub(crate) fn new(
        runtime: &'a ObservableSectorRuntime,
        family: usize,
        cut_group: CutGroupId,
        sector: CutMask,
    ) -> Self {
        let cut = runtime
            .group_cut(cut_group)
            .expect("observable sectors evaluate active cut groups only");
        Self {
            runtime,
            family,
            cut,
            cut_group,
            sector,
        }
    }

    fn family(&self) -> &'a OrientationFamily {
        &self.runtime.families[self.family]
    }

    fn position(&self) -> FamilyCutId {
        self.family().positions[&self.cut]
    }

    /// The family's selected cuts, in family order.
    fn family_cuts(&self) -> &'a TiSlice<FamilyCutId, CutId> {
        &self.family().cuts
    }

    fn block(&self) -> Option<&'a IrBlockPlan> {
        let position = self.position();
        self.family()
            .plan(self.sector)
            .blocks()
            .iter()
            .find(|block| block.cuts.contains(position))
    }

    /// The kept masks of the residue's block whose components subtract `target`, or every
    /// kept mask containing the cut for `None`.
    fn kept_masks(&self, target: Option<ThresholdTarget>) -> Vec<CutMask> {
        let Some(block) = self.block() else {
            return Vec::new();
        };
        let position = self.position();
        let family = self.family();
        block
            .kept_masks
            .iter()
            .filter(|mask| mask.kept.contains(position))
            .filter(|mask| match target {
                None | Some(ThresholdTarget::Other) => true,
                Some(ThresholdTarget::Cut(threshold)) => {
                    family.positions.get(&threshold).is_some_and(|&threshold| {
                        mask.components.iter().any(|component| {
                            component.cuts.contains(position)
                                && component.remaining_thresholds.contains(threshold)
                        })
                    })
                }
            })
            .map(|mask| mask.kept)
            .collect()
    }

    /// `sum_sigma prod_{m in I_a} MC_{m,sigma_m}` over `kept_masks`, with the family's
    /// E-surfaces evaluated at `point`. A vanishing Eq. (5) denominator, which places the point
    /// outside the sector, yields NaN.
    fn weight<T: FloatLike>(
        &self,
        kept_masks: &[CutMask],
        point: &MomentumSample<T>,
        surfaces: &EsurfaceValues<'_, T>,
    ) -> Result<F<T>, MultiChannelError> {
        let zero = point.zero();
        let Some(block) = self.block() else {
            return Ok(zero);
        };
        if kept_masks.is_empty() {
            return Ok(zero);
        }
        let etas: TiVec<FamilyCutId, F<T>> = self
            .family_cuts()
            .iter()
            .map(|&cut| surfaces.eta(cut, point))
            .collect();
        let plan = self.family().plan(self.sector);
        match plan.channel_weights(&etas, &self.runtime.q_squared()) {
            Ok(weights) => Ok(kept_masks
                .iter()
                .fold(zero, |total, &kept| total + weights.product(block, kept))),
            Err(MultiChannelError::Cut {
                source: ChannelWeightError::NonPositiveDenominator,
                ..
            }) => Ok(F::from_f64(f64::NAN)),
            Err(error) => Err(error),
        }
    }

    /// The weight `sum_{sigma : k kept} prod MC` of the bare residue at its own point.
    ///
    /// It equals `MC_{k,1}`, which is one on the residue up to the precision of its root.
    pub(crate) fn residue_weight<T: FloatLike>(
        &self,
        point: &MomentumSample<T>,
        surfaces: &EsurfaceValues<'_, T>,
    ) -> Result<F<T>, MultiChannelError> {
        self.weight(&self.kept_masks(None), point, surfaces)
    }

    /// The weight of the counterterm of runtime threshold `threshold` on `side` at its
    /// projected point `star`.
    ///
    /// A selected cut outside the family has no pole in the family's orientations and a
    /// selected cut outside every `T_{a,sigma,b}` is not subtracted; both weigh zero.
    pub(crate) fn threshold_weight<T: FloatLike>(
        &self,
        side: ThresholdCountertermSide,
        threshold: usize,
        star: &MomentumSample<T>,
        surfaces: &EsurfaceValues<'_, T>,
    ) -> Result<F<T>, MultiChannelError> {
        let target = self
            .runtime
            .threshold_target(self.cut_group, side, threshold)
            .unwrap_or(ThresholdTarget::Other);
        self.weight(&self.kept_masks(Some(target)), star, surfaces)
    }

    /// Whether the counterterm of a runtime threshold can contribute in some sector of the
    /// family: false for a selected cut outside the family or outside every `T_{a,sigma,b}`.
    pub(crate) fn threshold_is_subtracted(
        &self,
        side: ThresholdCountertermSide,
        threshold: usize,
    ) -> bool {
        let target = self
            .runtime
            .threshold_target(self.cut_group, side, threshold)
            .unwrap_or(ThresholdTarget::Other);
        !self.kept_masks(Some(target)).is_empty()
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
    ) -> Result<F<T>> {
        Ok(self
            .residue
            .threshold_weight(side, threshold, star, self.surfaces)?)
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
            .threshold_has_pole(self.family, self.cut_group, side, threshold)
    }

    fn weight(
        &mut self,
        side: ThresholdCountertermSide,
        threshold: usize,
        star: &MomentumSample<T>,
    ) -> Result<F<T>> {
        let Some(sector) = (self.classify)(star)? else {
            return Ok(F::from_f64(f64::NAN));
        };
        Ok(
            ResidueSector::new(self.runtime, self.family, self.cut_group, sector)
                .threshold_weight(side, threshold, star, self.surfaces)?,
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
}

/// Whether every edge of `cut` carries energy from its initial-state side to its final-state
/// side in `orientation`, so that its E-surface occurs in that CFF orientation term.
fn flows_forward(graph: &Graph, cut: &FinalizedCut, orientation: &EdgeVec<Orientation>) -> bool {
    graph
        .iter_edges_of(&cut.cut)
        .map(|(_, edge_id, _)| edge_id)
        .zip(cut.cut.iter_edges(graph).map(|(direction, _)| direction))
        .all(|(edge_id, direction)| orientation[edge_id] == direction)
}

/// The selected cut whose E-surface crosses the same edges as `esurface`, `Other` if none does,
/// and `None` if several do.
fn threshold_target(
    source: &ObservableSectorGraph<'_>,
    selected: &[CutId],
    esurface: &Esurface,
) -> Option<ThresholdTarget> {
    let edges = esurface.energies.iter().copied().sorted().collect_vec();
    let mut matches = selected.iter().copied().filter(|&cut| {
        source.cut_esurfaces[cut]
            .energies
            .iter()
            .copied()
            .sorted()
            .eq(edges.iter().copied())
    });
    match (matches.next(), matches.next()) {
        (None, _) => Some(ThresholdTarget::Other),
        (Some(cut), None) => Some(ThresholdTarget::Cut(cut)),
        (Some(_), Some(_)) => None,
    }
}

/// Check that every counterterm `plan` requires exists, and that it was generated in the loops
/// of the fragment `G^o_{K_b}` that Eq. (9) prescribes.
///
/// A generated counterterm of threshold `l` in the residue of `k` acts on the loops of the side
/// of cut `k` that `l` crosses. `G^o_{K_b}` is contained in `G^o_{k}`, so both spaces coincide
/// on that side exactly when their loop counts agree.
fn validate_plan(
    source: &ObservableSectorGraph<'_>,
    family: &CutFamily,
    cuts: &TiSlice<FamilyCutId, CutId>,
    plan: &CutFamilySectorPlan,
    group_cuts: &TiSlice<CutGroupId, Option<CutId>>,
    residue_thresholds: &TiSlice<CutGroupId, ResidueThresholds>,
) -> Result<(), ObservableSectorSetupError> {
    let underlying = &source.graph.underlying;
    for component in plan
        .blocks()
        .iter()
        .flat_map(|block| &block.kept_masks)
        .flat_map(|kept| &kept.components)
        .filter(|component| !component.remaining_thresholds.is_empty())
    {
        let fragment = family.reduced_graph(underlying, component.cuts);
        for position in component.cuts.iter() {
            let cut = cuts[position];
            let group = group_cuts
                .iter_enumerated()
                .find_map(|(group, &group_cut)| (group_cut == Some(cut)).then_some(group))
                .expect("every family cut belongs to an active cut group");
            let own = family.reduced_graph(underlying, [position].into_iter().collect());
            for threshold in component.remaining_thresholds.iter() {
                if !family.crosses(threshold, &fragment) {
                    continue;
                }
                if !residue_thresholds[group].contains_cut(cuts[threshold]) {
                    return Err(ObservableSectorSetupError::MissingCutThreshold {
                        sector: plan.active(),
                        cut,
                        threshold: cuts[threshold],
                    });
                }
                let side = if threshold < position {
                    &source.cuts[cut].left
                } else {
                    &source.cuts[cut].right
                };
                let loops = |reduced: &ReducedGraph| {
                    underlying
                        .cyclotomatic_number(&reduced.one_particle_irreducible().intersection(side))
                };
                if loops(&fragment) != loops(&own) {
                    return Err(ObservableSectorSetupError::UnsupportedSubtractionSpace {
                        sector: plan.active(),
                        fragment: component.cuts,
                        cut,
                        threshold: cuts[threshold],
                    });
                }
            }
        }
    }
    Ok(())
}
