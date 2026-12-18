//! Explicit slots as a payload writes them, and their exact renaming.
//!
//! These walks read the syntax of one payload only: which explicit identities
//! it writes, whether a use is a tensor port or a bare scalar slot, and which
//! identities a scope closes. They keep no record beyond the payload itself.
use super::ExplicitIndexCounts;
use super::expansion::{CollectionRenaming, ScopeRenaming};
use crate::tensor::inference::InterfaceInference;
use crate::tensor::network::RenamedLeafPorts;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::representation::LibraryRep;
use spenso::structure::slot::{IsAbstractSlot, Slot, SlotMatcher};
use std::borrow::Cow;
#[cfg(test)]
use std::cell::Cell;
use std::collections::HashSet;
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder};

#[cfg(test)]
thread_local! {
    pub(crate) static WRITTEN_SLOT_VISITS: Cell<usize> = const { Cell::new(0) };
}

/// How an explicit slot is written in a payload.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(in crate::tensor) enum WrittenSlot {
    /// A structural port: an index argument of a tensor constructor, including
    /// one inside a composite operand, or a chain endpoint.
    Port,
    /// A slot written as a scalar factor, such as `mink(4, i)`, or as the
    /// operand of a broadcast or projector: opaque scalar metadata which
    /// reserves its name but binds nothing.
    Bare,
}

/// Explicit identities written anywhere in `value`, keyed by base orientation.
/// Only arguments which inference reads as indices count: those of tagged
/// tensors and composite heads. Any other function, including an
/// unregistered one with index-shaped arguments, is an opaque scalar.
pub(in crate::tensor) fn written_slots(
    value: AtomView<'_>,
    slots: &mut SlotMatcher,
) -> HashSet<Slot<LibraryRep, AbstractIndex>> {
    let mut written = HashSet::new();
    visit_written_slots(value, slots, &mut |slot| {
        written.insert(slot);
    });
    written
}

/// Tensor port identities written anywhere in `value`, excluding bare scalar
/// slot literals such as `mink(4, i)`.
pub(super) fn written_port_slots(
    value: AtomView<'_>,
    slots: &mut SlotMatcher,
) -> HashSet<Slot<LibraryRep, AbstractIndex>> {
    let mut written = HashSet::new();
    visit_written_slot_uses(value, slots, &mut |slot, kind| {
        if kind == WrittenSlot::Port {
            written.insert(slot);
        }
    });
    written
}

/// Visit written slots, including those bound in a nested scope. Scalar
/// metadata is opaque, but the operands of `spenso::dot` are written tensors.
/// A bare slot written as a scalar factor, such as `mink(4, i)`, is visited
/// as well: it reserves its name although it is no tensor port.
pub(in crate::tensor) fn visit_written_slots(
    value: AtomView<'_>,
    slots: &mut SlotMatcher,
    visit: &mut impl FnMut(Slot<LibraryRep, AbstractIndex>),
) {
    visit_written_slot_uses(value, slots, &mut |slot, _| visit(slot));
}

/// [`visit_written_slots`], telling tensor ports from bare slots.
pub(in crate::tensor) fn visit_written_slot_uses(
    value: AtomView<'_>,
    slots: &mut SlotMatcher,
    visit: &mut impl FnMut(Slot<LibraryRep, AbstractIndex>, WrittenSlot),
) {
    #[cfg(test)]
    WRITTEN_SLOT_VISITS.with(|count| count.set(count.get() + 1));
    if value
        .get_symbol()
        .is_some_and(|symbol| SPENSO_TAG.is_scalar_metadata(symbol))
    {
        return;
    }
    if let Ok(slot) = slots.parse::<LibraryRep, AbstractIndex>(value) {
        visit(slot.rep().base().slot(slot.aind()), WrittenSlot::Bare);
        return;
    }
    if slots.parse_representation::<LibraryRep>(value).is_ok() {
        // A compact representation owns its dimension metadata, not indices.
        return;
    }
    match value {
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            for (position, argument) in function.iter().enumerate() {
                if !InterfaceInference::explicit_index_argument(symbol, argument, slots) {
                    continue;
                }
                // A slot argument is written directly; nested arguments are
                // tensor operands with ports of their own.
                if let Ok(slot) = slots.parse::<LibraryRep, AbstractIndex>(argument) {
                    let written = if InterfaceInference::structural_port_position(symbol, position)
                    {
                        WrittenSlot::Port
                    } else {
                        WrittenSlot::Bare
                    };
                    visit(slot.rep().base().slot(slot.aind()), written);
                } else {
                    visit_written_slot_uses(argument, slots, visit);
                }
            }
        }
        AtomView::Add(sum) => {
            for term in sum.iter() {
                visit_written_slot_uses(term, slots, visit);
            }
        }
        AtomView::Mul(product) => {
            for factor in product.iter() {
                visit_written_slot_uses(factor, slots, visit);
            }
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            visit_written_slot_uses(base, slots, visit);
            visit_written_slot_uses(exponent, slots, visit);
        }
        _ => {}
    }
}

/// Written port identities which `value` binds internally: none of them is
/// visible to a surrounding product. Bare scalar slots bind nothing and are
/// never treated as closed bindings.
pub(super) fn closed_slots(
    value: AtomView<'_>,
    slots: &mut SlotMatcher,
) -> HashSet<Slot<LibraryRep, AbstractIndex>> {
    let mut closed = HashSet::new();
    visit_written_slot_uses(value, slots, &mut |slot, kind| {
        if kind == WrittenSlot::Port {
            closed.insert(slot);
        }
    });
    if !closed.is_empty() {
        let exported = ExplicitIndexCounts::from_atom(value, slots);
        closed.retain(|slot| exported.count(*slot) == 0);
    }
    closed
}

/// Rename explicit tensor-port indices and carry proofs when rebuilding a leaf.
/// Only structural tensor ports (including the tensor operands of `spenso::dot`)
/// are renamed; bare scalar slots and scalar metadata stay opaque.
/// Collection additionally restricts the rewrite at unopened boundaries.
pub(in crate::tensor) fn rename_index_arguments(
    value: AtomView<'_>,
    renaming: &ScopeRenaming,
    slots: &mut SlotMatcher,
    leaves: &mut RenamedLeafPorts<'_>,
    mut collection: Option<&mut CollectionRenaming<'_>>,
) -> Option<Atom> {
    if renaming.is_empty()
        || collection
            .as_ref()
            .is_some_and(|collection| collection.refused)
        || value
            .get_symbol()
            .is_some_and(|symbol| SPENSO_TAG.is_scalar_metadata(symbol))
    {
        return None;
    }
    if slots.parse::<LibraryRep, AbstractIndex>(value).is_ok()
        || slots.parse_representation::<LibraryRep>(value).is_ok()
    {
        // A bare scalar slot or compact representation is never a tensor port.
        return None;
    }
    let mut renaming = Cow::Borrowed(renaming);
    if let Some(collection) = &mut collection
        && let Some(boundary) = (collection.boundary)(value, slots)
        && renaming.keys().any(|&slot| boundary.count(slot) != 1)
    {
        renaming
            .to_mut()
            .retain(|&slot, _| boundary.count(slot) == 1);
        if renaming.is_empty() {
            return None;
        }
    }
    let rename =
        |child| rename_index_arguments(child, &renaming, slots, leaves, collection.as_deref_mut());
    let rebuilt = match value {
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            let mut position = 0usize;
            let arguments = renamed_children(function.iter(), |argument| {
                let current = position;
                position += 1;
                if !InterfaceInference::explicit_index_argument(symbol, argument, slots) {
                    return None;
                }
                if let Ok(mut slot) = slots.parse::<LibraryRep, AbstractIndex>(argument) {
                    if !InterfaceInference::structural_port_position(symbol, current) {
                        return None;
                    }
                    slot.aind = *renaming.get(&slot.rep().base().slot(slot.aind()))?;
                    return Some(slot.to_atom());
                }
                rename_index_arguments(
                    argument,
                    &renaming,
                    slots,
                    leaves,
                    collection.as_deref_mut(),
                )
            })?;
            if let Some(collection) = &mut collection {
                collection.refused |= !InterfaceInference::intrinsic_normalization_head(symbol);
                if collection.refused {
                    return None;
                }
            }
            let rebuilt = FunctionBuilder::new(symbol).add_args(&arguments).finish();
            leaves.observe(function, &arguments, rebuilt.as_view(), |port| {
                let mut slot = slots.parse::<LibraryRep, AbstractIndex>(port).ok()?;
                slot.aind = *renaming.get(&slot.rep().base().slot(slot.aind()))?;
                Some(slot.to_atom())
            });
            // Symmetry normalization can factor a sign out of a constructor.
            if let Some(collection) = &mut collection
                && let AtomView::Mul(product) = rebuilt.as_view()
                && product.has_coefficient()
                && product.get_nargs() == 2
                && let Some(leaf) = product
                    .iter()
                    .find(|part| part.get_symbol() == Some(symbol))
            {
                collection.record_origin(value, leaf);
            }
            Some(rebuilt)
        }
        AtomView::Add(sum) => renamed_children(sum.iter(), rename).map(Atom::sum),
        AtomView::Mul(product) => renamed_children(product.iter(), rename).map(Atom::product),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            renamed_children([base, exponent].into_iter(), rename)
                .map(|parts| parts[0].pow(&parts[1]))
        }
        _ => None,
    };
    if let Some(collection) = collection
        && let Some(rebuilt) = &rebuilt
    {
        collection.record_origin(value, rebuilt.as_view());
    }
    rebuilt
}

/// Only allocate a rebuilt argument list after the first change.
pub(super) fn renamed_children<'a>(
    children: impl Iterator<Item = AtomView<'a>> + Clone,
    mut rename: impl FnMut(AtomView<'a>) -> Option<Atom>,
) -> Option<Vec<Atom>> {
    let mut output = None;
    for (position, child) in children.clone().enumerate() {
        match rename(child) {
            Some(renamed) => output
                .get_or_insert_with(|| {
                    children
                        .clone()
                        .take(position)
                        .map(|node| node.to_owned())
                        .collect::<Vec<_>>()
                })
                .push(renamed),
            None if let Some(output) = &mut output => output.push(child.to_owned()),
            None => {}
        }
    }
    output
}
