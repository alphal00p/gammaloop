//! Exactness references of the retained master combination: the previous
//! whole-term canonicalization and catalogue combination.

use super::*;

/// The previous whole-term canonicalization, kept as an exactness reference.
pub(crate) fn reference_combine_exact(expression: Atom) -> Atom {
    let expression = expression.expand();
    if MasterCatalog::has_floating_coefficients(&expression) {
        expression
    } else {
        expression.together()
    }
}
