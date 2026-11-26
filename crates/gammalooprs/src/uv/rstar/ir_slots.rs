//! Slot and sector diagnostics of IR hard parts, and an exact random-point
//! test (the helpers of the removed closed IR route, `closed.rs`, that the
//! one IR route still uses; lane nocontract). Nothing here contracts.
use eyre::Result;
use idenso::{CookMode, CookSettings, tensor::SymbolicTensor};
use linnet::half_edge::involution::EdgeIndex;
use spenso::structure::{abstract_index::AbstractIndex, partial::PartialStructureExt, slot::IsAbstractSlot};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function,
    id::Replacement,
    symbol,
};

use super::taylor::TaylorExpansion;
use crate::utils::{GS, W_};

fn cooking() -> CookSettings {
    CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true)
}

/// Diagnostics (`GAMMALOOP_IR_HARD_CENSUS` / `GAMMALOOP_IR_HARD_DECLARE`):
/// every open slot of `expression` as `(representation, slot atom)`.
pub(super) fn open_slot_list(
    expression: &Atom,
) -> std::result::Result<Vec<(String, String)>, String> {
    let cooking = cooking();
    let cooked = cooking
        .try_cook(expression.as_view())
        .map_err(|error| format!("cook:{error}"))?;
    let tensor = SymbolicTensor::infer(cooked).map_err(|error| format!("infer:{error}"))?;
    let mut slots = Vec::new();
    for slot in tensor.structure().logical_slots() {
        let spenso::structure::partial::PartialIndex::Explicit(index) = slot.aind else {
            slots.push((format!("{}", slot.rep().rep), "implicit".to_owned()));
            continue;
        };
        let atom = slot.rep().slot::<AbstractIndex, _>(index).to_atom();
        slots.push((
            format!("{}", slot.rep().rep),
            cooking.uncook(atom.as_view()).to_canonical_string(),
        ));
    }
    Ok(slots)
}

/// A fixed rational for every variable and function of `expression` (by its
/// canonical string): one exact random point. Equal expressions give equal
/// numbers; it is a probabilistic equality test for check mode.
pub(super) fn random_point(expression: &Atom) -> Atom {
    use std::hash::{Hash, Hasher};
    let value = |key: String, variable: bool| -> Atom {
        let mut hasher = std::collections::hash_map::DefaultHasher::new();
        key.hash(&mut hasher);
        let n = (hasher.finish() % 1_000_003) as i64 + 2;
        if variable {
            Atom::num(n) / Atom::num(97) + Atom::num(1) / Atom::num(3)
        } else {
            Atom::num(n)
        }
    };
    expression
        .replace_map(|node, _, out| match node {
            AtomView::Fun(_) => **out = value(node.to_canonical_string(), false),
            AtomView::Var(_) => **out = value(node.to_canonical_string(), true),
            _ => {}
        })
        .expand()
}


/// Tests: the IR route selector of the removed `GAMMALOOP_IR_HARD`; only the
/// one remaining route, `child`, exists (lane nocontract).
#[cfg(test)]
pub(crate) fn with_ir_hard<T>(route: &str, f: impl FnOnce() -> T) -> T {
    assert_eq!(route, "child", "the {route} IR route is removed (lane nocontract)");
    f()
}
