//! Products of projections `Π` between subspaces of one space.

use spenso::structure::dimension::{Dimension, SliceRelation};
use symbolica::atom::AtomView;

/// The value of `Π(a, m) Π(m, c)` summed over `m`, when it has no summed index.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum ProjectionProduct {
    /// No coordinate belongs to all three spaces.
    Zero,
    /// The middle space contains every coordinate shared by the outer spaces,
    /// so the product is `Π(a, c)`.
    Outer,
}

impl ProjectionProduct {
    /// Sum the middle index of `Π(a, m) Π(m, c)`.
    ///
    /// The product is the identity on the coordinates shared by all three
    /// spaces, while `Π(a, c)` is the identity on those shared by the outer
    /// two. They agree only if the middle space loses none of the latter, so
    /// `Π(d, b) Π(b, d)` for a proper subspace `b` of `d` has no shorter form.
    /// An undecided relation also gives `None`.
    pub(super) fn new(
        first: AtomView<'_>,
        middle: AtomView<'_>,
        second: AtomView<'_>,
    ) -> Option<Self> {
        Self::between(
            Dimension::try_from(first).ok()?,
            Dimension::try_from(middle).ok()?,
            Dimension::try_from(second).ok()?,
        )
    }

    fn between(first: Dimension, middle: Dimension, second: Dimension) -> Option<Self> {
        let shared = match first.relation(second) {
            SliceRelation::Disjoint => return Some(Self::Zero),
            SliceRelation::Unrelated => return None,
            SliceRelation::Same | SliceRelation::Within => Some(first),
            SliceRelation::Contains => Some(second),
            SliceRelation::Overlap(shared) => Some(shared),
            SliceRelation::Unknown => None,
        };
        // Either outer space alone bounds the shared coordinates from above.
        if [Some(first), Some(second), shared]
            .into_iter()
            .flatten()
            .any(|space| {
                matches!(
                    space.relation(middle),
                    SliceRelation::Same | SliceRelation::Within
                )
            })
        {
            return Some(Self::Outer);
        }
        (shared?.relation(middle) == SliceRelation::Disjoint).then_some(Self::Zero)
    }
}

/// Whether every coordinate of `space` is known to belong to `other`.
pub(super) fn is_subspace(space: AtomView<'_>, other: AtomView<'_>) -> bool {
    let (Ok(space), Ok(other)) = (Dimension::try_from(space), Dimension::try_from(other)) else {
        return false;
    };
    matches!(
        space.relation(other),
        SliceRelation::Same | SliceRelation::Within
    )
}

/// The number of coordinates shared by two subspaces of one space, which is the
/// full contraction of `Π` with itself. `None` if it is not known exactly.
pub(super) fn shared_size(first: AtomView<'_>, second: AtomView<'_>) -> Option<Dimension> {
    let first = Dimension::try_from(first).ok()?;
    let second = Dimension::try_from(second).ok()?;
    match first.relation(second) {
        SliceRelation::Same | SliceRelation::Within => Some(first.size()),
        SliceRelation::Contains => Some(second.size()),
        SliceRelation::Overlap(shared) => Some(shared.size()),
        SliceRelation::Disjoint => Some(Dimension::Concrete(0)),
        SliceRelation::Unrelated | SliceRelation::Unknown => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use spenso::structure::dimension::DimensionError;
    use symbolica::symbol;

    #[test]
    fn products_drop_the_middle_space_only_if_it_loses_no_shared_coordinate()
    -> Result<(), DimensionError> {
        let d = Dimension::from(symbol!("projection_product::d"));
        let dh = Dimension::from(symbol!("projection_product::dh"));
        let n = Dimension::from(symbol!("projection_product::n"));
        let physical = d.slice(0, 4)?;
        let extra = d.slice(4, dh)?;
        let product = ProjectionProduct::between;
        for (first, middle, second, expected) in [
            (physical, d, physical, Some(ProjectionProduct::Outer)),
            (physical, d, d, Some(ProjectionProduct::Outer)),
            (physical, d, extra, Some(ProjectionProduct::Zero)),
            (d, physical, d, None),
            (d, extra, d, None),
            (d, d.slice(0, 1)?, physical, None),
            // Neither outer space lies in the middle one, but their overlap does.
            (
                d.slice(0, 3)?,
                d.slice(1, 4)?,
                d.slice(2, 5)?,
                Some(ProjectionProduct::Outer),
            ),
            (
                d.slice(0, 3)?,
                d.slice(1, 1)?,
                d.slice(2, 5)?,
                Some(ProjectionProduct::Zero),
            ),
            // One bound is enough, even if the outer relation is undecided.
            (physical, d, d.slice(n, 2)?, Some(ProjectionProduct::Outer)),
            (d, d.slice(n, 2)?, d, None),
            (physical, d, n, None),
        ] {
            assert_eq!(product(first, middle, second), expected);
            assert_eq!(product(second, middle, first), expected);
        }
        Ok(())
    }
}
