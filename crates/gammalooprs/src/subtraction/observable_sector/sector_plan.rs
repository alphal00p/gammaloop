//! Combinatorial sector planning: IR blocks, multi-channel partners, kept-cut masks, their IR
//! fragments and remaining thresholds (Sections 2.2 and 2.3, Eqs. (4) and (6)-(9)).

use std::collections::BTreeSet;
use std::sync::Arc;

use thiserror::Error;
use typed_index_collections::{TiSlice, TiVec};

use super::cut_mask::{CutMask, FamilyCutId};
use super::memo_cache::MemoCache;

/// Why an explicit IR-connectivity graph is malformed.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum IrConnectivityError {
    #[error("a cut family holds at most {max} cuts, not {count}", max = CutMask::MAX_CUTS)]
    TooManyCuts { count: usize },
    #[error("IR-connected pair ({first}, {second}) refers to a cut outside a family of {count}")]
    OutOfRange {
        first: usize,
        second: usize,
        count: usize,
    },
    #[error("cut {cut} cannot be IR-connected to itself")]
    SelfConnected { cut: usize },
}

/// The symmetric IR-connectivity relation between the cuts of one family.
///
/// Build it from a graph with [`CutFamily::ir_connectivity`](super::CutFamily::ir_connectivity),
/// or from explicit pairs for purely combinatorial studies:
///
/// ```
/// use gammalooprs::subtraction::observable_sector::{CutMask, FamilyCutId, IrConnectivity};
///
/// let cuts = |positions: &[usize]| positions.iter().copied().map(FamilyCutId).collect::<CutMask>();
/// // The NLO double triangle: cut 1 is IR-connected to both two-particle cuts.
/// let connectivity =
///     IrConnectivity::try_from_pairs(3, [(0, 1), (1, 2)].map(|(a, b)| (FamilyCutId(a), FamilyCutId(b))))?;
/// assert_eq!(connectivity.blocks(cuts(&[0, 1, 2])), [cuts(&[0, 1, 2])]);
/// assert_eq!(connectivity.blocks(cuts(&[0, 2])), [cuts(&[0]), cuts(&[2])]);
/// assert_eq!(connectivity.channel_partners(FamilyCutId(1), cuts(&[0, 1])), cuts(&[2]));
/// # Ok::<(), gammalooprs::subtraction::observable_sector::IrConnectivityError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct IrConnectivity {
    neighbours: TiVec<FamilyCutId, CutMask>,
}

impl IrConnectivity {
    pub(super) fn from_symmetric_neighbours(neighbours: TiVec<FamilyCutId, CutMask>) -> Self {
        debug_assert!(neighbours.iter_enumerated().all(|(cut, adjacent)| {
            !adjacent.contains(cut) && adjacent.iter().all(|other| neighbours[other].contains(cut))
        }));
        Self { neighbours }
    }

    /// Build the relation of a `cut_count`-member family from its IR-connected pairs.
    ///
    /// # Errors
    ///
    /// Returns [`IrConnectivityError`] for a family larger than [`CutMask::MAX_CUTS`], a pair
    /// outside the family, or a cut paired with itself.
    pub fn try_from_pairs(
        cut_count: usize,
        pairs: impl IntoIterator<Item = (FamilyCutId, FamilyCutId)>,
    ) -> Result<Self, IrConnectivityError> {
        if cut_count > CutMask::MAX_CUTS {
            return Err(IrConnectivityError::TooManyCuts { count: cut_count });
        }
        let mut neighbours: TiVec<FamilyCutId, CutMask> =
            (0..cut_count).map(|_| CutMask::EMPTY).collect();
        for (first, second) in pairs {
            if first.0 >= cut_count || second.0 >= cut_count {
                return Err(IrConnectivityError::OutOfRange {
                    first: first.0,
                    second: second.0,
                    count: cut_count,
                });
            }
            if first == second {
                return Err(IrConnectivityError::SelfConnected { cut: first.0 });
            }
            neighbours[first].insert(second);
            neighbours[second].insert(first);
        }
        Ok(Self { neighbours })
    }

    /// The number of cuts in the family.
    #[must_use]
    pub fn len(&self) -> usize {
        self.neighbours.len()
    }

    /// Whether the family is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.neighbours.is_empty()
    }

    /// The cuts IR-connected to `cut`.
    #[must_use]
    pub fn neighbours(&self, cut: FamilyCutId) -> CutMask {
        self.neighbours[cut]
    }

    /// The maximal IR blocks of `cuts`: the connected components of the IR-connectivity graph
    /// restricted to `cuts`, ordered by their first cut. A cut without an IR-connected partner
    /// in `cuts` forms a block by itself.
    #[must_use]
    pub fn blocks(&self, cuts: CutMask) -> Vec<CutMask> {
        let mut remaining = cuts;
        let mut blocks = Vec::new();
        while let Some(seed) = remaining.first() {
            let mut block = CutMask::EMPTY;
            let mut frontier = [seed].into_iter().collect::<CutMask>();
            while let Some(cut) = frontier.first() {
                block.insert(cut);
                frontier = frontier
                    .union(self.neighbours[cut].intersection(cuts))
                    .difference(block);
            }
            remaining = remaining.difference(block);
            blocks.push(block);
        }
        blocks
    }

    /// The multi-channel partners `J_i = { j not in I | j IR-connected to i }` of `cut` in the
    /// sector `active = I`.
    #[must_use]
    pub fn channel_partners(&self, cut: FamilyCutId, active: CutMask) -> CutMask {
        self.neighbours[cut].difference(active)
    }

    /// Plan the sector `active = I` of the family.
    ///
    /// # Panics
    ///
    /// Panics if `active` contains a cut outside the family.
    #[must_use]
    pub fn sector_plan(&self, active: CutMask) -> CutFamilySectorPlan {
        let family = CutMask::all(self.len());
        assert!(
            active.is_subset(family),
            "sector {active} contains cuts outside a family of {}",
            self.len()
        );
        let channel_partners: TiVec<FamilyCutId, CutMask> = family
            .iter()
            .map(|cut| {
                if active.contains(cut) {
                    self.channel_partners(cut, active)
                } else {
                    CutMask::EMPTY
                }
            })
            .collect();
        let blocks = self
            .blocks(active)
            .into_iter()
            .map(|block| self.block_plan(family, block, &channel_partners))
            .collect();
        CutFamilySectorPlan {
            active,
            channel_partners,
            blocks,
        }
    }

    fn block_plan(
        &self,
        family: CutMask,
        block: CutMask,
        channel_partners: &TiSlice<FamilyCutId, CutMask>,
    ) -> IrBlockPlan {
        // A cut without partners has MC_{i,0} = 0 identically: its sigma is fixed to one.
        let always_kept: CutMask = block
            .iter()
            .filter(|&cut| channel_partners[cut].is_empty())
            .collect();
        let kept_masks = block
            .supersets_within(always_kept)
            // The empty kept set has no residue to evaluate (Eq. (7)).
            .filter(|kept| !kept.is_empty())
            .map(|kept| {
                let dropped = block.difference(kept);
                let partners_of_kept = kept.iter().fold(CutMask::EMPTY, |union, cut| {
                    union.union(channel_partners[cut])
                });
                let components = self
                    .blocks(kept)
                    .into_iter()
                    .map(|cuts| SubtractionComponent {
                        cuts,
                        remaining_thresholds: family
                            .difference(cuts)
                            .difference(dropped)
                            .difference(partners_of_kept),
                    })
                    .collect();
                KeptMaskPlan { kept, components }
            })
            .collect();
        IrBlockPlan {
            cuts: block,
            always_kept,
            kept_masks,
        }
    }
}

/// One fragment `K_b` of a kept-cut mask and the thresholds `T_{a,sigma,b}` of Eq. (8) that its
/// residues still meet.
///
/// Every remaining threshold is IR-connected to no cut of `K_b`, so it is non-pinched for each of
/// their residues and is subtracted in the loop space of `G^o_{K_b}`, commonly to all cuts of
/// `K_b` (Eq. (9)).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct SubtractionComponent {
    pub cuts: CutMask,
    pub remaining_thresholds: CutMask,
}

/// One choice `sigma` of Eq. (6) for an IR block, identified by its kept cuts
/// `I_{a,sigma} = { j in I_a | sigma_j = 1 }`, with the maximal IR fragments `K_b` of that set.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct KeptMaskPlan {
    pub kept: CutMask,
    pub components: Vec<SubtractionComponent>,
}

/// The residues of one maximal IR block `I_a` of a sector.
///
/// Only the kept masks with a non-zero multi-channel product are listed: they contain every cut
/// whose partner set `J_i` is empty, because `MC_{i,0}` vanishes identically for such a cut, and
/// they are non-empty, because a mask without kept cuts has no residue.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct IrBlockPlan {
    pub cuts: CutMask,
    pub always_kept: CutMask,
    pub kept_masks: Vec<KeptMaskPlan>,
}

/// The complete residue organisation of one observable sector `I` of a cut family.
///
/// ```
/// use gammalooprs::subtraction::observable_sector::{CutMask, FamilyCutId, IrConnectivity};
///
/// let cuts = |positions: &[usize]| positions.iter().copied().map(FamilyCutId).collect::<CutMask>();
/// let connectivity =
///     IrConnectivity::try_from_pairs(3, [(0, 1), (1, 2)].map(|(a, b)| (FamilyCutId(a), FamilyCutId(b))))?;
/// // In the sector I = {0, 1} cut 1 multi-channels against cut 2.
/// let plan = connectivity.sector_plan(cuts(&[0, 1]));
/// let [block] = plan.blocks() else { unreachable!() };
/// assert_eq!(block.always_kept, cuts(&[0]));
/// // Dropping cut 1 leaves cut 0 alone, whose residue still meets threshold 2.
/// let dropped = &block.kept_masks[0];
/// assert_eq!(dropped.kept, cuts(&[0]));
/// assert_eq!(dropped.components[0].remaining_thresholds, cuts(&[2]));
/// # Ok::<(), gammalooprs::subtraction::observable_sector::IrConnectivityError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct CutFamilySectorPlan {
    active: CutMask,
    channel_partners: TiVec<FamilyCutId, CutMask>,
    blocks: Vec<IrBlockPlan>,
}

impl CutFamilySectorPlan {
    /// The sector `I`.
    #[must_use]
    pub fn active(&self) -> CutMask {
        self.active
    }

    /// The multi-channel partners `J_i` of an active cut, or the empty set for an inactive one.
    #[must_use]
    pub fn channel_partners(&self, cut: FamilyCutId) -> CutMask {
        self.channel_partners[cut]
    }

    /// The partner set of every family cut, empty for inactive cuts.
    #[must_use]
    pub fn all_channel_partners(&self) -> &TiSlice<FamilyCutId, CutMask> {
        &self.channel_partners
    }

    /// The maximal IR blocks `I_a` of the sector, ordered by their first cut.
    #[must_use]
    pub fn blocks(&self) -> &[IrBlockPlan] {
        &self.blocks
    }

    /// The cut sets `K_b` whose one-particle-irreducible graphs `G^o_{K_b}` host at least one
    /// threshold subtraction in this sector.
    #[must_use]
    pub fn subtraction_spaces(&self) -> BTreeSet<CutMask> {
        self.blocks
            .iter()
            .flat_map(|block| &block.kept_masks)
            .flat_map(|kept| &kept.components)
            .filter(|component| !component.remaining_thresholds.is_empty())
            .map(|component| component.cuts)
            .collect()
    }
}

/// Why a [`SectorPlanner`] cannot return a plan.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum SectorPlannerError {
    #[error("a sector cache lock was poisoned by a panicking thread")]
    PoisonedCache,
}

/// IR connectivity of one cut family with its sector plans cached by active mask.
///
/// A sector plan depends only on the family and the active mask `I`, so the planner computes it
/// once per mask and shares the stored plan with every later sample in the same sector. Families
/// of at most [`Self::EAGER_FAMILY_SIZE`] cuts are planned completely on construction; larger
/// families, whose `2^N` sectors are mostly never reached, are planned lazily behind a lock, so
/// the planner can be shared between threads either way.
///
/// # Panics
///
/// Cloning a planner panics when another thread panicked while holding its cache.
#[derive(Clone, Debug)]
pub struct SectorPlanner {
    connectivity: IrConnectivity,
    plans: MemoCache<CutMask, CutFamilySectorPlan>,
}

impl SectorPlanner {
    /// The largest family whose sectors are all planned on construction.
    pub const EAGER_FAMILY_SIZE: usize = 8;

    /// A planner with every sector planned for small families and an empty cache otherwise.
    #[must_use]
    pub fn new(connectivity: IrConnectivity) -> Self {
        let plans = if connectivity.len() <= Self::EAGER_FAMILY_SIZE {
            CutMask::all(connectivity.len())
                .supersets_within(CutMask::EMPTY)
                .map(|active| (active, connectivity.sector_plan(active)))
                .collect()
        } else {
            MemoCache::default()
        };
        Self {
            connectivity,
            plans,
        }
    }

    /// The IR-connectivity relation of the family.
    #[must_use]
    pub fn connectivity(&self) -> &IrConnectivity {
        &self.connectivity
    }

    /// The plan of the sector `active`, computed on first use.
    ///
    /// # Errors
    ///
    /// Returns [`SectorPlannerError::PoisonedCache`] when another thread panicked while
    /// holding the cache.
    ///
    /// # Panics
    ///
    /// Panics if `active` contains a cut outside the family.
    pub fn plan(&self, active: CutMask) -> Result<Arc<CutFamilySectorPlan>, SectorPlannerError> {
        self.plans
            .get_or_try_insert_with(active, || Ok(self.connectivity.sector_plan(active)))
    }

    /// The number of cached sector plans.
    ///
    /// # Errors
    ///
    /// Returns [`SectorPlannerError::PoisonedCache`] for a poisoned cache.
    pub fn cached_plan_count(&self) -> Result<usize, SectorPlannerError> {
        self.plans.len()
    }
}

#[cfg(test)]
mod tests {
    use std::thread;

    use super::*;

    fn cuts(positions: &[usize]) -> CutMask {
        positions.iter().copied().map(FamilyCutId).collect()
    }

    fn connectivity(cut_count: usize, pairs: &[(usize, usize)]) -> IrConnectivity {
        IrConnectivity::try_from_pairs(
            cut_count,
            pairs
                .iter()
                .map(|&(first, second)| (FamilyCutId(first), FamilyCutId(second))),
        )
        .unwrap()
    }

    #[test]
    fn malformed_pairs_are_rejected() {
        assert_eq!(
            IrConnectivity::try_from_pairs(2, [(FamilyCutId(0), FamilyCutId(2))]),
            Err(IrConnectivityError::OutOfRange {
                first: 0,
                second: 2,
                count: 2
            })
        );
        assert_eq!(
            IrConnectivity::try_from_pairs(2, [(FamilyCutId(1), FamilyCutId(1))]),
            Err(IrConnectivityError::SelfConnected { cut: 1 })
        );
    }

    #[test]
    fn blocks_partition_the_active_cuts_into_connected_components() {
        // A chain 0-1-2-3 with an isolated cut 4.
        let relation = connectivity(5, &[(0, 1), (1, 2), (2, 3)]);
        assert_eq!(
            relation.blocks(cuts(&[0, 1, 2, 3, 4])),
            [cuts(&[0, 1, 2, 3]), cuts(&[4])]
        );
        // Removing the middle of the chain splits it: blocks walk only through active cuts.
        assert_eq!(
            relation.blocks(cuts(&[0, 1, 3, 4])),
            [cuts(&[0, 1]), cuts(&[3]), cuts(&[4])]
        );
        assert!(relation.blocks(CutMask::EMPTY).is_empty());
    }

    #[test]
    fn kept_masks_fragment_and_collect_their_remaining_thresholds() {
        // Chain 0-1-2-3-4 with sector I = {0, 1, 3}: cut 2 is a partner of 1 and 3, cut 4 of 3.
        let relation = connectivity(5, &[(0, 1), (1, 2), (2, 3), (3, 4)]);
        let plan = relation.sector_plan(cuts(&[0, 1, 3]));
        assert_eq!(plan.channel_partners(FamilyCutId(0)), CutMask::EMPTY);
        assert_eq!(plan.channel_partners(FamilyCutId(1)), cuts(&[2]));
        assert_eq!(plan.channel_partners(FamilyCutId(3)), cuts(&[2, 4]));
        assert_eq!(plan.channel_partners(FamilyCutId(2)), CutMask::EMPTY);
        let [first, second] = plan.blocks() else {
            panic!("expected two IR blocks, got {:?}", plan.blocks());
        };
        assert_eq!(first.cuts, cuts(&[0, 1]));
        assert_eq!(first.always_kept, cuts(&[0]));
        assert_eq!(second.cuts, cuts(&[3]));
        assert_eq!(second.always_kept, CutMask::EMPTY);

        // Block {0, 1}: sigma_1 = 0 keeps {0}, sigma_1 = 1 keeps {0, 1}.
        let kept = first
            .kept_masks
            .iter()
            .map(|mask| mask.kept)
            .collect::<Vec<_>>();
        assert_eq!(kept, [cuts(&[0]), cuts(&[0, 1])]);
        let only_zero = &first.kept_masks[0].components;
        assert_eq!(only_zero.len(), 1);
        // Cut 1 is dropped, and no partner of cut 0 is suppressed: thresholds 2, 3 and 4 remain.
        assert_eq!(only_zero[0].remaining_thresholds, cuts(&[2, 3, 4]));
        let both = &first.kept_masks[1].components;
        // Cut 2 is now suppressed by MC_{1,1}.
        assert_eq!(both[0].remaining_thresholds, cuts(&[3, 4]));

        // Block {3}: the only non-empty kept mask keeps cut 3 and suppresses its partners.
        assert_eq!(second.kept_masks.len(), 1);
        assert_eq!(
            second.kept_masks[0].components[0].remaining_thresholds,
            cuts(&[0, 1])
        );

        // Remaining thresholds are never IR-connected to their component.
        for block in plan.blocks() {
            for mask in &block.kept_masks {
                for component in &mask.components {
                    for cut in component.cuts.iter() {
                        assert!(
                            relation
                                .neighbours(cut)
                                .intersection(component.remaining_thresholds)
                                .is_empty()
                        );
                    }
                }
            }
        }
        assert_eq!(
            plan.subtraction_spaces(),
            BTreeSet::from([cuts(&[0]), cuts(&[0, 1]), cuts(&[3])])
        );
    }

    #[test]
    fn planner_caches_one_plan_per_active_mask() {
        // Small families are planned completely on construction.
        let planner = SectorPlanner::new(connectivity(3, &[(0, 1), (1, 2)]));
        assert_eq!(planner.cached_plan_count(), Ok(8));
        let first = planner.plan(cuts(&[0, 1])).unwrap();
        assert!(Arc::ptr_eq(&planner.plan(cuts(&[0, 1])).unwrap(), &first));
        assert_eq!(planner.connectivity().len(), 3);

        // Larger families are planned lazily, once per sector, and can be shared by threads.
        let chain = (0..19).map(|cut| (cut, cut + 1)).collect::<Vec<_>>();
        let planner = SectorPlanner::new(connectivity(20, &chain));
        assert_eq!(planner.cached_plan_count(), Ok(0));
        let sector = cuts(&[0, 1, 5, 19]);
        let plans = thread::scope(|scope| {
            let handles = (0..4)
                .map(|_| scope.spawn(|| planner.plan(sector).unwrap()))
                .collect::<Vec<_>>();
            handles
                .into_iter()
                .map(|handle| handle.join().unwrap())
                .collect::<Vec<_>>()
        });
        assert!(plans.iter().all(|plan| **plan == *plans[0]));
        assert_eq!(planner.cached_plan_count(), Ok(1));
        assert_eq!(planner.clone().cached_plan_count(), Ok(1));
    }
}
