//! Budgeted compact-factor collection of contracted numerator bodies.

#[cfg(test)]
use std::cell::Cell;

use symbolica::prelude::*;

use crate::numerator::symbolica_ext::NumeratorAtomExt;

/// Compact factor collection repeatedly traverses and rebuilds its entire input.
/// Larger bodies keep their exact contracted form instead.
const COMPACT_FACTOR_COLLECTION_MAX_BYTES: usize = 4 << 20;

#[cfg(test)]
thread_local! {
    // Lowers the compact-factor budget so small fixtures exercise oversized lowering.
    pub(super) static COMPACT_FACTOR_COLLECTION_TEST_MAX_BYTES: Cell<Option<usize>> =
        const { Cell::new(None) };
}

/// Largest body, in bytes, whose compact factors are collected.
pub(super) fn compact_factor_collection_max_bytes() -> usize {
    #[cfg(test)]
    if let Some(max_bytes) = COMPACT_FACTOR_COLLECTION_TEST_MAX_BYTES.with(Cell::get) {
        return max_bytes;
    }
    COMPACT_FACTOR_COLLECTION_MAX_BYTES
}

/// Collect compact scalar factors only within the collection budget.
///
/// Collection is an optional simplification. An oversized body is returned
/// unchanged, which is exact and avoids repeated rebuilds of the whole body.
pub(super) fn collect_compact_factors_within_budget(body: AtomView<'_>) -> Atom {
    if body.get_byte_size() > compact_factor_collection_max_bytes() {
        body.to_owned()
    } else {
        body.collect_compact_factors()
    }
}
