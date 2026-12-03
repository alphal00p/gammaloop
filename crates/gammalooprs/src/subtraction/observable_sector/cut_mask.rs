//! Positions within an ordered cut family and small subsets of them.

use std::fmt::{Display, Formatter, Result as FmtResult};
use std::iter;

use crate::define_index;

define_index! {
    /// Position of a Cutkosky cut in a [`CutFamily`](super::CutFamily), counted from the
    /// initial state: cut `i` lies to the left of cut `j` whenever `i < j`.
    pub struct FamilyCutId;
}

/// A subset of the cuts of one family, such as an observable sector `I`, an IR block `I_a`, a
/// multi-channel partner set `J_i` or a remaining-threshold set `T_{a,sigma,b}`.
///
/// Families are limited to [`CutMask::MAX_CUTS`] cuts. A cross-free family of s-channel cuts is a
/// chain of nested vertex sets, so its length is bounded by the vertex count of the
/// forward-scattering graph and stays far below this limit.
///
/// ```
/// use gammalooprs::subtraction::observable_sector::{CutMask, FamilyCutId};
///
/// let active: CutMask = [0, 2, 3].map(FamilyCutId).into_iter().collect();
/// let block: CutMask = [0, 2].map(FamilyCutId).into_iter().collect();
/// assert!(block.is_subset(active));
/// assert_eq!(active.difference(block).iter().collect::<Vec<_>>(), [FamilyCutId(3)]);
/// assert_eq!(active.to_string(), "{0, 2, 3}");
/// ```
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct CutMask(u64);

impl CutMask {
    /// The largest number of cuts a family may contain.
    pub const MAX_CUTS: usize = u64::BITS as usize;

    /// The empty set.
    pub const EMPTY: Self = Self(0);

    /// Every cut of a family with `cut_count` members.
    ///
    /// # Panics
    ///
    /// Panics if `cut_count` exceeds [`Self::MAX_CUTS`].
    #[must_use]
    pub fn all(cut_count: usize) -> Self {
        assert!(
            cut_count <= Self::MAX_CUTS,
            "a cut family holds at most {} cuts, not {cut_count}",
            Self::MAX_CUTS
        );
        match cut_count {
            Self::MAX_CUTS => Self(u64::MAX),
            _ => Self((1 << cut_count) - 1),
        }
    }

    /// The set containing exactly the cuts whose flag is `true`, read in family order.
    ///
    /// This turns the binary observable values `O_i(t_i^* k)` of Eq. (2) into the sector `I`.
    ///
    /// # Panics
    ///
    /// Panics if more than [`Self::MAX_CUTS`] flags are supplied.
    #[must_use]
    pub fn from_flags(flags: impl IntoIterator<Item = bool>) -> Self {
        flags
            .into_iter()
            .enumerate()
            .filter_map(|(position, flag)| flag.then_some(FamilyCutId(position)))
            .collect()
    }

    fn bit(cut: FamilyCutId) -> u64 {
        assert!(
            cut.0 < Self::MAX_CUTS,
            "family cut {} exceeds the cut-mask capacity of {}",
            cut.0,
            Self::MAX_CUTS
        );
        1 << cut.0
    }

    /// Whether `cut` belongs to the set.
    #[must_use]
    pub fn contains(self, cut: FamilyCutId) -> bool {
        self.0 & Self::bit(cut) != 0
    }

    /// Add `cut` to the set.
    pub fn insert(&mut self, cut: FamilyCutId) {
        self.0 |= Self::bit(cut);
    }

    /// The number of cuts in the set.
    #[must_use]
    pub fn len(self) -> usize {
        self.0.count_ones() as usize
    }

    /// Whether the set contains no cut.
    #[must_use]
    pub fn is_empty(self) -> bool {
        self.0 == 0
    }

    /// Cuts in either set.
    #[must_use]
    pub fn union(self, other: Self) -> Self {
        Self(self.0 | other.0)
    }

    /// Cuts in both sets.
    #[must_use]
    pub fn intersection(self, other: Self) -> Self {
        Self(self.0 & other.0)
    }

    /// Cuts in `self` but not in `other`.
    #[must_use]
    pub fn difference(self, other: Self) -> Self {
        Self(self.0 & !other.0)
    }

    /// Whether every cut of `self` belongs to `other`.
    #[must_use]
    pub fn is_subset(self, other: Self) -> bool {
        self.difference(other).is_empty()
    }

    /// The cut with the smallest family position, if any.
    #[must_use]
    pub fn first(self) -> Option<FamilyCutId> {
        (!self.is_empty()).then(|| FamilyCutId(self.0.trailing_zeros() as usize))
    }

    /// The cuts of the set in family order.
    pub fn iter(self) -> impl Iterator<Item = FamilyCutId> {
        let mut remaining = self.0;
        iter::from_fn(move || {
            (remaining != 0).then(|| {
                let position = remaining.trailing_zeros() as usize;
                remaining &= remaining - 1;
                FamilyCutId(position)
            })
        })
    }

    /// Every subset of `self` that contains `required`, in increasing bit order.
    ///
    /// The planner uses this to enumerate the kept-cut masks `I_{a,sigma}` of Eq. (7): `self` is
    /// the block `I_a` and `required` the cuts whose `sigma` is fixed to one.
    pub fn supersets_within(self, required: Self) -> impl Iterator<Item = Self> {
        debug_assert!(required.is_subset(self));
        let free = self.difference(required).0;
        let mut subset = Some(0_u64);
        iter::from_fn(move || {
            let current = subset?;
            // `(s - m) & m` steps through the submasks of `m` in increasing order.
            subset = (current != free).then(|| (current.wrapping_sub(free)) & free);
            Some(Self(current | required.0))
        })
    }
}

impl FromIterator<FamilyCutId> for CutMask {
    fn from_iter<I: IntoIterator<Item = FamilyCutId>>(cuts: I) -> Self {
        let mut mask = Self::EMPTY;
        for cut in cuts {
            mask.insert(cut);
        }
        mask
    }
}

impl Display for CutMask {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        write!(f, "{{")?;
        for (position, cut) in self.iter().enumerate() {
            if position > 0 {
                write!(f, ", ")?;
            }
            write!(f, "{}", cut.0)?;
        }
        write!(f, "}}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mask(cuts: &[usize]) -> CutMask {
        cuts.iter().copied().map(FamilyCutId).collect()
    }

    #[test]
    fn set_operations_follow_family_order() {
        let active = mask(&[5, 0, 3]);
        assert_eq!(
            active.iter().collect::<Vec<_>>(),
            mask(&[0, 3, 5]).iter().collect::<Vec<_>>()
        );
        assert_eq!(active.first(), Some(FamilyCutId(0)));
        assert_eq!(active.len(), 3);
        assert!(CutMask::EMPTY.first().is_none());
        assert_eq!(active.union(mask(&[1])), mask(&[0, 1, 3, 5]));
        assert_eq!(active.intersection(mask(&[1, 3])), mask(&[3]));
        assert_eq!(CutMask::all(4), mask(&[0, 1, 2, 3]));
        assert_eq!(CutMask::all(CutMask::MAX_CUTS).len(), CutMask::MAX_CUTS);
        assert_eq!(CutMask::from_flags([true, false, true]), mask(&[0, 2]));
        assert_eq!(CutMask::EMPTY.to_string(), "{}");
    }

    #[test]
    fn supersets_within_enumerate_every_completion_once() {
        let block = mask(&[1, 4, 6, 9]);
        let required = mask(&[4]);
        let subsets = block.supersets_within(required).collect::<Vec<_>>();
        assert_eq!(subsets.len(), 8);
        assert!(subsets.windows(2).all(|pair| pair[0] < pair[1]));
        assert!(
            subsets
                .iter()
                .all(|subset| required.is_subset(*subset) && subset.is_subset(block))
        );
        assert_eq!(
            CutMask::EMPTY
                .supersets_within(CutMask::EMPTY)
                .collect::<Vec<_>>(),
            [CutMask::EMPTY]
        );
    }

    #[test]
    #[should_panic(expected = "exceeds the cut-mask capacity")]
    fn out_of_capacity_cut_is_rejected() {
        let _ = mask(&[CutMask::MAX_CUTS]);
    }
}
