//! Lowering closed-loop axial-vector currents to Idenso's typed Larin current.

use eyre::{Result, eyre};
use idenso::dirac::{AGS, Larin};
use idenso::tensor::SymbolicTensor;
use spenso::network::library::symbolic::ETS;
use spenso::structure::IndexedStructure;
use spenso::structure::representation::{LibraryRep, Minkowski};
use spenso::structure::slot::IsAbstractSlot;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::function;

use crate::utils::{GS, W_};

/// Lower closed-loop axial-vector currents of `integrand` to Idenso's typed
/// Larin current `J^mu = epsilon(mu, a, b, c) gamma^a gamma^b gamma^c / 6`
/// before Dirac algebra closes the loop into a cyclic trace.
pub(super) fn lower_closed_axial_currents(
    integrand: SymbolicTensor<IndexedStructure>,
) -> Result<SymbolicTensor<IndexedStructure>> {
    let current = current_head()?;
    let minkowski = LibraryRep::from(Minkowski {}).symbol();
    let ports = integrand
        .structure()
        .logical_slots()
        .iter()
        .map(|slot| slot.to_atom())
        .filter(
            |port| matches!(port.as_view(), AtomView::Fun(rep) if rep.get_symbol() == minkowski),
        )
        .collect::<Vec<_>>();
    let port = W_
        .c_
        .filter(move |index| ports.iter().any(|port| port.as_view() == index));
    let identity = function!(ETS.metric, W_.x_, W_.y_);
    let gamma5 = function!(AGS.gamma5, W_.x_, W_.y_);
    let lowered = integrand
        .expression()
        .replace(function!(AGS.projp, W_.x_, W_.y_))
        .with((&identity + &gamma5) / Atom::num(2))
        .replace(function!(AGS.projm, W_.x_, W_.y_))
        .with((&identity - &gamma5) / Atom::num(2))
        .expand_in(Atom::var(AGS.gamma5))
        .replace(function!(AGS.gamma, W_.a_, W_.x_, W_.c_) * function!(AGS.gamma5, W_.x_, W_.b_))
        .when(port.clone())
        .with(function!(current, W_.a_, W_.b_, W_.c_))
        .replace(function!(AGS.gamma5, W_.a_, W_.x_) * function!(AGS.gamma, W_.x_, W_.b_, W_.c_))
        .when(port)
        .with(-function!(current, W_.a_, W_.b_, W_.c_));
    Ok(integrand.with_checked_expression(lowered)?)
}

/// The head of Idenso's typed Larin axial current, whose leaf carries the spinor
/// row, spinor column, and Lorentz slot of the current.
fn current_head() -> Result<Symbol> {
    let current = Larin::axial_current(GS.dim.into())?;
    match current.expression().as_view() {
        AtomView::Fun(leaf) if leaf.get_nargs() == 3 => Ok(leaf.get_symbol()),
        leaf => Err(eyre!(
            "Idenso's Larin axial current is not a rank-three leaf: {leaf}"
        )),
    }
}
