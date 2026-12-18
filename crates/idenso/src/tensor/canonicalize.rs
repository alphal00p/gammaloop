//! Signed tensor canonicalization on Spenso's symbolic network.
//!
//! Tensor syntax, operation grouping, and contraction topology belong to the
//! network parser. Linnet's half-edge canonizer detects negative automorphisms
//! of antisymmetric slots and canonicalizes per-summand tensor graphs directly
//! in `idenso`, assigning dummy labels and rebuilding expressions without
//! delegating to Graphica or Symbolica's `canonize_tensors`. Typed callers
//! carry source leaf facts through those known dummy substitutions.
use super::composition::{self, ExplicitIndexOccurrences};
use super::inference::{InterfaceInference, LeafInference, TensorInferenceError};
use super::{
    PrivateIndexOwners, SymbolicNet, SymbolicNetExt, SymbolicNetParse, SymbolicTensor, TensorProofs,
};
use crate::{CanonicalizationError, IndexTooling, NetworkToolingError};
use ahash::{AHashMap, AHashSet, AHasher};
use linnet::half_edge::builder::{HedgeData, HedgeGraphBuilder};
use linnet::half_edge::canon::{CanonicalForm, KeyedEdge};
use linnet::half_edge::involution::{Flow, Hedge, HedgePair, Orientation};
use linnet::half_edge::subgraph::{ModifySubSet, SuBitGraph};
use linnet::half_edge::tree::SimpleTraversalTree;
use linnet::half_edge::{HedgeGraph, NodeIndex};
use linnet::permutation::Permutation;
use linnet::tree::child_pointer::ParentChildStore;
use linnet::tree::child_vec::ChildVecStore;
use spenso::network::TensorNetworkError;
use spenso::network::graph::{NetworkEdge, NetworkLeaf, NetworkNode, NetworkOp};
use spenso::network::library::DummyLibrary;
use spenso::network::parsing::{LeafInterfaceCache, ParseSettings, StrictTensorFilter};
use spenso::network::store::{NetworkStoreAccess, TensorScalarStore};
use spenso::network::tags::SPENSO_TAG;
use spenso::shadowing;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::dimension::Dimension;
use spenso::structure::partial::{PartialStructure, PartialStructureExt};
use spenso::structure::representation::{LibraryRep, LibrarySlot, RepName, Representation};
use spenso::structure::slot::{
    AbsInd, DualSlotTo, DummyAind, IsAbstractSlot, ParseableAind, Slot, SlotMatcher,
};
use spenso::structure::{HasName, OrderedStructure, TensorStructure};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::hash::{Hash, Hasher};
use std::ops::ControlFlow;
use std::sync::{Arc, LazyLock};
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use symbolica::id::{AliasedAtom, Pattern, Replacement};
use symbolica::symbol;

static ORDERED_TRACE_CUT: LazyLock<Symbol> =
    LazyLock::new(|| SPENSO_TAG.tensor_symbol("idenso::ordered_trace_cut"));

/// Break cyclic symmetry on ordered traces during graph canonicalization by
/// inserting a directed synthetic cut tensor at the reading point.
pub(crate) fn insert_ordered_trace_cuts(value: AtomView<'_>) -> Atom {
    if !value.contains_symbol(*shadowing::ORDERED) {
        return value.to_owned();
    }
    match value {
        AtomView::Add(add) => Atom::sum(add.iter().map(insert_ordered_trace_cuts)),
        AtomView::Mul(mul) => Atom::product(mul.iter().map(insert_ordered_trace_cuts)),
        AtomView::Pow(pow) => {
            let (base, exp) = pow.get_base_exp();
            insert_ordered_trace_cuts(base).pow(insert_ordered_trace_cuts(exp))
        }
        AtomView::Fun(fun) => {
            let head = fun.get_symbol();
            if SPENSO_TAG.is_scalar_metadata(head) {
                return value.to_owned();
            }
            if shadowing::is_ordered_trace(fun)
                && let Some((rep, factors)) = shadowing::trace_parts(fun)
            {
                let cut = FunctionBuilder::new(*ORDERED_TRACE_CUT)
                    .add_arg(Atom::var(SPENSO_TAG.chain_in))
                    .add_arg(Atom::var(SPENSO_TAG.chain_out))
                    .finish();
                let mut cyclic_factors = Vec::with_capacity(factors.len() + 1);
                cyclic_factors.push(cut);
                cyclic_factors.extend(factors.into_iter().map(insert_ordered_trace_cuts));
                return shadowing::trace(rep.to_owned(), cyclic_factors);
            }
            let mut rebuilt = FunctionBuilder::new(head);
            for arg in fun.iter() {
                rebuilt = rebuilt.add_arg(insert_ordered_trace_cuts(arg));
            }
            rebuilt.finish()
        }
        _ => value.to_owned(),
    }
}

fn collect_rep_slots(
    value: AtomView<'_>,
    rep: &Representation<LibraryRep>,
    dual: &Representation<LibraryRep>,
    slots: &mut Vec<Slot<LibraryRep, AbstractIndex>>,
) {
    if let Ok(slot) = Slot::<LibraryRep, AbstractIndex>::try_from(value) {
        if (slot.rep() == *rep || slot.rep() == *dual) && !slots.contains(&slot) {
            slots.push(slot);
        }
        return;
    }
    match value {
        AtomView::Add(add) => {
            for term in add.iter() {
                collect_rep_slots(term, rep, dual, slots);
            }
        }
        AtomView::Mul(mul) => {
            for factor in mul.iter() {
                collect_rep_slots(factor, rep, dual, slots);
            }
        }
        AtomView::Pow(pow) => {
            let (base, _) = pow.get_base_exp();
            collect_rep_slots(base, rep, dual, slots);
        }
        AtomView::Fun(fun) => {
            let head = fun.get_symbol();
            if SPENSO_TAG.is_scalar_metadata(head)
                || head == SPENSO_TAG.chain
                || head == SPENSO_TAG.trace
                || head == SPENSO_TAG.dot
            {
                return;
            }
            for arg in fun.iter() {
                collect_rep_slots(arg, rep, dual, slots);
            }
        }
        _ => {}
    }
}

fn replace_chain_slots(value: AtomView<'_>, in_atom: AtomView<'_>, out_atom: AtomView<'_>) -> Atom {
    if value == in_atom {
        return Atom::var(SPENSO_TAG.chain_in);
    }
    if value == out_atom {
        return Atom::var(SPENSO_TAG.chain_out);
    }
    match value {
        AtomView::Add(add) => Atom::sum(
            add.iter()
                .map(|term| replace_chain_slots(term, in_atom, out_atom)),
        ),
        AtomView::Mul(mul) => Atom::product(
            mul.iter()
                .map(|factor| replace_chain_slots(factor, in_atom, out_atom)),
        ),
        AtomView::Pow(pow) => {
            let (base, exp) = pow.get_base_exp();
            replace_chain_slots(base, in_atom, out_atom).pow(exp.to_owned())
        }
        AtomView::Fun(fun) => {
            let head = fun.get_symbol();
            if SPENSO_TAG.is_scalar_metadata(head)
                || head == SPENSO_TAG.chain
                || head == SPENSO_TAG.trace
                || head == SPENSO_TAG.dot
            {
                return value.to_owned();
            }
            let mut rebuilt = FunctionBuilder::new(head);
            for arg in fun.iter() {
                rebuilt = rebuilt.add_arg(replace_chain_slots(arg, in_atom, out_atom));
            }
            rebuilt.finish()
        }
        _ => value.to_owned(),
    }
}

type OrderedTraceStep = (
    usize,
    Slot<LibraryRep, AbstractIndex>,
    Slot<LibraryRep, AbstractIndex>,
);

fn find_ordered_trace_path(
    current: Slot<LibraryRep, AbstractIndex>,
    stop: Slot<LibraryRep, AbstractIndex>,
    factor_slots: &[Vec<Slot<LibraryRep, AbstractIndex>>],
    used: &mut [bool],
    path: &mut Vec<OrderedTraceStep>,
) -> bool {
    for (idx, slots) in factor_slots.iter().enumerate() {
        if used[idx] || !slots.contains(&current) {
            continue;
        }
        used[idx] = true;
        for &out_slot in slots {
            if out_slot.rep() != stop.rep() || out_slot == current {
                continue;
            }
            path.push((idx, current, out_slot));
            if out_slot == stop
                || find_ordered_trace_path(out_slot.dual(), stop, factor_slots, used, path)
            {
                return true;
            }
            path.pop();
        }
        used[idx] = false;
    }
    false
}

/// Reconstruct `spenso::trace(rep, spenso::ordered(...))` from directed
/// canonicalized cut markers.
pub(crate) fn restore_ordered_trace_cuts(
    value: AtomView<'_>,
) -> Result<Atom, CanonicalizationError> {
    if !value.contains_symbol(*ORDERED_TRACE_CUT) {
        return Ok(value.to_owned());
    }
    match value {
        AtomView::Add(add) => {
            let mut terms = Vec::with_capacity(add.get_nargs());
            for term in add.iter() {
                terms.push(restore_ordered_trace_cuts(term)?);
            }
            Ok(Atom::sum(terms))
        }
        AtomView::Pow(pow) => {
            let (base, exp) = pow.get_base_exp();
            Ok(restore_ordered_trace_cuts(base)?.pow(restore_ordered_trace_cuts(exp)?))
        }
        AtomView::Fun(fun) => {
            let head = fun.get_symbol();
            if SPENSO_TAG.is_scalar_metadata(head) {
                return Ok(value.to_owned());
            }
            if head == *ORDERED_TRACE_CUT {
                let args: Vec<_> = fun.iter().collect();
                if let [cut_in, cut_out] = args.as_slice()
                    && let (Ok(in_slot), Ok(out_slot)) = (
                        Slot::<LibraryRep, AbstractIndex>::try_from(*cut_in),
                        Slot::<LibraryRep, AbstractIndex>::try_from(*cut_out),
                    )
                    && in_slot == out_slot.dual()
                {
                    return Ok(shadowing::trace_ordered(
                        in_slot.rep().to_symbolic([]),
                        std::iter::empty::<Atom>(),
                    ));
                }
                return Err(CanonicalizationError::Prepare {
                    reason: "dangling ordered trace cut marker after canonicalization".into(),
                });
            }
            let mut rebuilt = FunctionBuilder::new(head);
            for arg in fun.iter() {
                rebuilt = rebuilt.add_arg(restore_ordered_trace_cuts(arg)?);
            }
            Ok(rebuilt.finish())
        }
        AtomView::Mul(mul) => {
            let mut factors = Vec::with_capacity(mul.get_nargs());
            for factor in mul.iter() {
                if matches!(
                    factor,
                    AtomView::Fun(fun) if fun.get_symbol() == *ORDERED_TRACE_CUT
                ) {
                    factors.push(factor.to_owned());
                    continue;
                }
                let restored = restore_ordered_trace_cuts(factor)?;
                if let AtomView::Mul(inner) = restored.as_view() {
                    factors.extend(inner.iter().map(|atom| atom.to_owned()));
                } else {
                    factors.push(restored);
                }
            }
            while let Some(cut_idx) = factors.iter().position(|factor| {
                matches!(
                    factor.as_view(),
                    AtomView::Fun(fun) if fun.get_symbol() == *ORDERED_TRACE_CUT
                )
            }) {
                let cut = factors.remove(cut_idx);
                let AtomView::Fun(fun) = cut.as_view() else {
                    unreachable!();
                };
                let args: Vec<_> = fun.iter().collect();
                let [cut_in, cut_out] = args.as_slice() else {
                    return Err(CanonicalizationError::Prepare {
                        reason: "malformed ordered trace cut marker".into(),
                    });
                };
                let in_slot =
                    Slot::<LibraryRep, AbstractIndex>::try_from(*cut_in).map_err(|error| {
                        CanonicalizationError::Prepare {
                            reason: format!("invalid ordered trace cut slot `{cut_in}`: {error}"),
                        }
                    })?;
                let out_slot =
                    Slot::<LibraryRep, AbstractIndex>::try_from(*cut_out).map_err(|error| {
                        CanonicalizationError::Prepare {
                            reason: format!("invalid ordered trace cut slot `{cut_out}`: {error}"),
                        }
                    })?;
                let rep = in_slot.rep();
                let dual = rep.dual();
                let start = out_slot.dual();
                let stop = in_slot.dual();
                if start == stop {
                    factors.push(shadowing::trace_ordered(
                        rep.to_symbolic([]),
                        std::iter::empty::<Atom>(),
                    ));
                    continue;
                }
                let factor_slots: Vec<Vec<_>> = factors
                    .iter()
                    .map(|factor| {
                        let mut slots = Vec::new();
                        collect_rep_slots(factor.as_view(), &rep, &dual, &mut slots);
                        slots
                    })
                    .collect();
                let mut used = vec![false; factors.len()];
                let mut path = Vec::new();
                if !find_ordered_trace_path(start, stop, &factor_slots, &mut used, &mut path) {
                    return Err(CanonicalizationError::Prepare {
                        reason:
                            "could not reconstruct ordered trace factors after canonicalization"
                                .into(),
                    });
                }
                let mut chain_factors = Vec::with_capacity(path.len());
                for &(idx, f_in, f_out) in &path {
                    let in_atom = f_in.to_atom();
                    let out_atom = f_out.to_atom();
                    chain_factors.push(replace_chain_slots(
                        factors[idx].as_view(),
                        in_atom.as_view(),
                        out_atom.as_view(),
                    ));
                }
                let mut remaining = Vec::with_capacity(factors.len() - path.len() + 1);
                for (idx, factor) in factors.into_iter().enumerate() {
                    if !used[idx] {
                        remaining.push(factor);
                    }
                }
                remaining.push(shadowing::trace_ordered(rep.to_symbolic([]), chain_factors));
                factors = remaining;
            }
            Ok(Atom::product(factors))
        }
        _ => Ok(value.to_owned()),
    }
}

impl SymbolicTensor<PartialStructure> {
    /// Canonically label internal indices while retaining the ordered external interface.
    ///
    /// Untagged scalar calls retain their literal arguments, including any
    /// index-shaped data. The shared network canonicalizer owns signed zeros and dummy labels. The
    /// tensor finisher preserves typed zeros. Debug builds check the user-normalizer
    /// free-index preservation contract.
    pub fn canonize(&self) -> Result<Self, CanonicalizationError> {
        self.canonize_with(&mut AbstractIndex::Dummy)
    }

    fn canonize_with<Aind: AbsInd + ParseableAind + DummyAind>(
        &self,
        new_dummy: &mut dyn FnMut(usize) -> Aind,
    ) -> Result<Self, CanonicalizationError> {
        if self.expression.is_zero() {
            return Ok(self.clone());
        }
        if self.expression.contains_symbol(*shadowing::ORDERED) {
            let cut_expression = insert_ordered_trace_cuts(self.expression.as_view());
            let settings =
                ParseSettings::default().with_strict_tensor_filter(StrictTensorFilter::Tagged);
            let network = cut_expression
                .as_view()
                .parse_to_symbolic_net::<Aind>(&settings)
                .map_err(|error| NetworkToolingError::Parse {
                    reason: error.to_string(),
                })?;
            let (canonical_cut, _) = Self::canonize_parsed(network, new_dummy, None)?;
            let restored = restore_ordered_trace_cuts(canonical_cut.as_view())?;
            return Ok(SymbolicTensor::new(restored, self.structure.clone())?);
        }
        let (proofs, leaves) = self.producer_context();
        // Re-parse with the tagged grammar of typed admission: an untagged call
        // is an opaque scalar whose index-shaped arguments are data.
        let settings =
            ParseSettings::default().with_strict_tensor_filter(StrictTensorFilter::Tagged);
        let network = SymbolicNet::<Aind>::try_from_admitted_view_with_context::<
            OrderedStructure<LibraryRep, Aind>,
            _,
        >(
            self.expression.as_view(),
            &DummyLibrary::<SymbolicTensor<OrderedStructure<LibraryRep, Aind>>>::new(),
            &settings,
            leaves,
            Some(&proofs),
        )
        .map_err(|error| NetworkToolingError::Parse {
            reason: error.to_string(),
        })?;
        let (expression, proofs) =
            Self::canonize_parsed(network, new_dummy, Some((self.structure.clone(), proofs)))?;
        let mut proofs = proofs.expect("admitted canonicalization retains its producer facts");
        proofs.private_owners = proofs
            .private_owners
            .and_then(|owners| owners.default_owner)
            .map(|owner| {
                Arc::new(PrivateIndexOwners {
                    default_owner: Some(owner),
                    slots: AHashMap::new(),
                })
            });
        Ok(self
            .borrowed_with_proofs(&proofs)
            .with_materialized_expression("canonize", expression)?)
    }

    fn canonical_stage(
        expression: Atom,
        structure: PartialStructure,
        proofs: &TensorProofs,
    ) -> Self {
        let mut stage = Self::from_validated_parts(
            expression,
            structure,
            Arc::clone(
                proofs
                    .occurrences
                    .get()
                    .expect("canonical source carries index history"),
            ),
        );
        stage.proofs.inherit_interfaces([proofs]);
        stage
    }

    pub(crate) fn canonize_parsed<Aind: AbsInd + ParseableAind + DummyAind>(
        mut net: SymbolicNet<Aind>,
        mut new_dummy: &mut dyn FnMut(usize) -> Aind,
        mut admission: Option<(PartialStructure, TensorProofs)>,
    ) -> Result<(Atom, Option<TensorProofs>), CanonicalizationError> {
        net.remove_antisymmetric_zero_terms();

        // Keep duality wrappers in the expression graph. The canonicalizer
        // follows the same base index inside dind(...), while the wrapper
        // preserves which occurrence is covariant. Erasing that distinction
        // can collapse opposite color metrics into an invalid tensor square.
        let mut dummies = BTreeMap::new();
        for (p, _, d) in net.graph.graph.iter_edges() {
            if p.is_paired()
                && let NetworkEdge::Slot(s) = d.data
            {
                let slot = if s.rep_name().is_dual() { s.dual() } else { *s };
                dummies.insert(slot.to_atom(), slot.rep());
            }
        }
        let dummy_bytes = dummies
            .keys()
            .map(|atom| atom.as_view().get_data())
            .collect::<AHashSet<_>>();

        let external = net.graph.dangling_indices();
        let tree = net.graph.expr_tree().cast::<ChildVecStore<()>>();
        let root = net.graph.graph.node_id(net.graph.head());

        // Fast direct Linnet canonicalization on the already-parsed SymbolicNet:
        // avoids serializing the network back into an Atom, re-parsing it, and
        // running a whole-expression replace_multiple pass.
        if let Some(direct_expression) = try_canonize_network_direct(
            &net,
            &tree,
            root,
            &external,
            &dummies,
            new_dummy,
            &mut admission,
        )? {
            return Ok(direct_expression);
        }

        // Reconstruct the admitted operation graph, without running tensor algebra
        // merely to hand its syntax to the graph canonicalizer.
        let expr = net
            .graph
            .to_expression_at_with_operation(
                &tree,
                root,
                &mut |_, node| match node {
                    NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)) => {
                        Ok(Some(net.store.tensors[*index].expression.clone()))
                    }
                    NetworkNode::Leaf(NetworkLeaf::Scalar(index)) => {
                        Ok(Some(net.store.get_scalar_ref(*index).clone()))
                    }
                    NetworkNode::Op(_) => Ok(None),
                    _ => Err(TensorNetworkError::Other(eyre::eyre!(
                        "canonicalization requires stored symbolic leaves"
                    ))),
                },
                // Rebuilding a positive power of a closed product lets normalization
                // distribute it into powers of its open factors. Keep that
                // contraction atomic, so the alias boundary below finds it.
                // A Power input has slot edges exactly when its base exposes
                // indices; in particular, vector squares are not scalar bases.
                &mut |node, operation, children| {
                    let NetworkOp::Power(power @ 2..) = operation else {
                        return Ok(None);
                    };
                    if net
                        .graph
                        .graph
                        .iter_crown(node)
                        .any(|hedge| matches!(net.graph.graph[[&hedge]], NetworkEdge::Slot(_)))
                        || !contains_any_bytes(children[0].as_view(), &dummy_bytes)
                    {
                        return Ok(None);
                    }
                    Ok(Some(
                        Self::scalar_power_expression(children[0].clone(), Some(true))
                            .pow(Atom::num(*power)),
                    ))
                },
            )
            .map_err(|error| CanonicalizationError::Prepare {
                reason: error.to_string(),
            })?;
        if let Some((interface, proofs)) = &mut admission {
            proofs.publish_interfaces(
                expr.as_view(),
                interface.clone(),
                net.store.tensors.iter().map(|tensor| &tensor.proofs),
            );
        }
        // Graph canonicalization rejects tensor-containing nonpositive powers
        // even when their base is a closed scalar network. Canonicalize those
        // independent contractions recursively, then keep them opaque during
        // outer labeling. Skip the rewrite walk when no power can match.
        let mut needs_scalar_alias = false;
        expr.as_view().visitor(&mut |atom| {
            if needs_scalar_alias {
                return false;
            }
            if let AtomView::Pow(power) = atom {
                let (base, exponent) = power.get_base_exp();
                let positive_int = i64::try_from(exponent).is_ok_and(|n| n > 0);
                if !positive_int || contains_any_bytes(base, &dummy_bytes) {
                    needs_scalar_alias = true;
                    return false;
                }
            }
            true
        });

        let mut aliases = BTreeMap::new();
        let mut alias_proofs = Vec::new();
        let expr = if needs_scalar_alias {
            let mut used = expr.get_all_symbols(true);
            let mut serial = 0;
            let mut failure = None;
            let mut select_alias = |atom: AtomView<'_>| {
                let AtomView::Pow(power) = atom else {
                    return None;
                };
                let (base, exponent) = power.get_base_exp();
                // A closed scalar is one contraction even when a positive power
                // repeats it. Give those powers the same alias boundary as
                // nonpositive powers; an open base, such as a vector square,
                // keeps its ordinary incidence.
                let closed_positive = i64::try_from(exponent).is_ok_and(|n| n > 0);
                if closed_positive
                    && !(contains_any_bytes(base, &dummy_bytes)
                        && match &admission {
                            Some((_, proofs)) => proofs
                                .admitted_interface(base)
                                .is_some_and(|interface| interface.logical_slots().is_empty()),
                            None => ExplicitIndexOccurrences::from_atom(
                                base,
                                &mut SlotMatcher::default(),
                            )
                            .entries()
                            .all(|(_, count)| count != 1),
                        })
                {
                    return None;
                }
                let result = if let Some((_, proofs)) = &admission {
                    proofs
                        .admitted_interface(base)
                        .and_then(|interface| proofs.region_with_interface(base, interface))
                        .ok_or_else(|| CanonicalizationError::Prepare {
                            reason: "canonical scalar scope lacks admitted metadata".into(),
                        })
                        .and_then(|source| {
                            source.canonize_with(&mut new_dummy).map(|canonical| {
                                alias_proofs.push(canonical.proofs);
                                canonical.expression
                            })
                        })
                } else {
                    base.canonize::<Aind>(&mut new_dummy as &mut dyn FnMut(usize) -> Aind)
                };
                let canonical = match result {
                    // Canonical reconstruction may remove an unpowered bracket. Keep
                    // the closed product atomic before exponentiation normalizes it.
                    Ok(canonical) if closed_positive => {
                        Self::scalar_power_expression(canonical, Some(true)).pow(exponent)
                    }
                    Ok(canonical) => canonical.pow(exponent),
                    Err(error) => {
                        failure = Some(error);
                        return None;
                    }
                };
                let alias = aliases.entry(canonical).or_insert_with(|| {
                    loop {
                        let name = symbol!(&format!("idenso::canonical_scalar_{serial}"));
                        serial += 1;
                        if used.insert(name) {
                            break Atom::var(name);
                        }
                    }
                });
                Some(alias.clone())
            };
            let (expr, mapped) = if let Some((interface, proofs)) = &admission {
                let stage = Self::canonical_stage(expr, interface.clone(), proofs);
                let (expression, mapped) = stage.map_admitted_expression(
                    |atom| Ok(select_alias(atom)),
                    |interface| Ok(interface.clone()),
                )?;
                (expression, Some(mapped))
            } else {
                (
                    expr.replace_map(|atom, _, out| {
                        if let Some(alias) = select_alias(atom) {
                            **out = alias;
                        }
                    }),
                    None,
                )
            };
            if let Some(error) = failure {
                return Err(error);
            }
            if let Some((interface, proofs)) = &mut admission {
                proofs.publish_interfaces(expr.as_view(), interface.clone(), mapped.iter());
            }
            expr
        } else {
            expr
        };
        // Sum branches have paired graph edges even for genuine external
        // slots. Graph canonicalization validates their incidence, and
        // template binding keeps their identities fixed.
        let mut reserved = external
            .into_iter()
            .map(|slot| {
                let base = if slot.rep_name().is_dual() {
                    slot.dual()
                } else {
                    slot
                };
                base.to_atom()
            })
            .collect::<BTreeSet<_>>();
        let mut templates = admission
            .as_ref()
            .map(|(_, proofs)| {
                CanonicalLeafTemplates::new(
                    proofs,
                    dummies.keys().filter(|slot| !reserved.contains(*slot)),
                )
            })
            .transpose()?;
        drop(dummy_bytes);
        // Spenso supplies validated incidence and external slots. Linnet's
        // half-edge canonizer canonicalizes each summand of the reconstructed
        // expression, including dummy pairs inside nested sums, without
        // distributing products of sums.
        let canonical = canonize_tensor_atoms(expr.as_view(), dummies)?;

        let surviving = {
            let target_lookup = canonical
                .dummy_indices
                .iter()
                .enumerate()
                .map(|(position, (index, _))| (index.as_view().get_data(), position))
                .collect::<AHashMap<_, _>>();
            let mut present = vec![false; canonical.dummy_indices.len()];
            if !target_lookup.is_empty() {
                canonical.canonical_form.as_view().visitor(&mut |atom| {
                    if let Some(&position) = target_lookup.get(atom.get_data()) {
                        present[position] = true;
                    }
                    true
                });
            }
            present
        };

        let mut reps = Vec::new();
        let mut next_dummy = 0;

        // Only relabel names validated as contracted indices; keep their
        // replacements distinct from the genuine external slots. Canceled terms
        // can leave unused names in the validated index pool.
        for (d, r) in canonical
            .dummy_indices
            .into_iter()
            .zip(surviving)
            .filter_map(|(entry, keep)| keep.then_some(entry))
        {
            let target = loop {
                let candidate = r.slot::<Aind, Aind>(new_dummy(next_dummy)).to_atom();
                next_dummy += 1;
                if reserved.insert(candidate.clone()) {
                    break candidate;
                }
            };
            if admission.is_some() {
                let to = Slot::<LibraryRep, AbstractIndex>::try_from(target.as_view())
                    .map_err(|error| TensorInferenceError::invalid(error.to_string()))?;
                templates
                    .as_mut()
                    .expect("admitted canonicalization has leaf templates")
                    .add_slot(to);
            }
            if d != target {
                reps.push(Replacement::new(
                    Pattern::Literal(d),
                    Pattern::Literal(target),
                ));
            }
        }

        let relabelled = if reps.is_empty() {
            canonical.canonical_form
        } else {
            canonical.canonical_form.replace_multiple(&reps)
        };

        if let Some((interface, mut proofs)) = admission {
            let expression = if aliases.is_empty() {
                relabelled
            } else {
                let mut scalar_definitions = AliasedAtom::from(Atom::Zero);
                for (original, alias) in aliases {
                    scalar_definitions.register_alias(alias, original);
                }
                scalar_definitions.map_root(|_| relabelled).into_inner()
            };
            proofs.publish_interfaces(expression.as_view(), interface.clone(), alias_proofs.iter());
            templates
                .as_ref()
                .expect("admitted canonicalization has leaf templates")
                .retain_output(&expression, &interface, &mut proofs)?;
            Ok((expression, Some(proofs)))
        } else {
            let expression = if aliases.is_empty() {
                relabelled
            } else {
                let mut scalar_definitions = AliasedAtom::from(Atom::Zero);
                for (original, alias) in aliases {
                    scalar_definitions.register_alias(alias, original);
                }
                scalar_definitions.map_root(|_| relabelled).into_inner()
            };
            Ok((expression, None))
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum DirectNodeKey<'a> {
    Tensor {
        head: DetSymbol,
        scalar_args: Vec<(Option<usize>, DetAtom<'a>)>,
    },
    CycleStub,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum DirectEdgeKey {
    Incidence,
    Cycle,
    Internal(DetRep),
    External(DetOwnedAtom),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum DirectHedgeKey {
    Plain,
    Slot(usize, DetRep),
}

#[derive(Clone, Copy)]
enum DirectArg<'a> {
    Scalar(AtomView<'a>),
    Slot(usize),
}

struct DirectTensorLeaf<'a, Aind> {
    head: Symbol,
    unordered: bool,
    is_cyclic: bool,
    expression: AtomView<'a>,
    slots: Vec<LibrarySlot<Aind>>,
    network_slots: Vec<Hedge>,
    args: Vec<DirectArg<'a>>,
    slot_arg_pos: Vec<usize>,
}

struct DirectSummand<'a, Aind> {
    negated: bool,
    scalar_nodes: Vec<NodeIndex>,
    leaves: Vec<DirectTensorLeaf<'a, Aind>>,
}

struct DirectContractedEdge {
    h_src: Hedge,
    h_dst: Hedge,
    base_rep: Representation<LibraryRep>,
    src: (usize, usize, Representation<LibraryRep>),
    dst: (usize, usize, Representation<LibraryRep>),
}

fn is_pure_scalar_subtree<Aind: AbsInd>(
    net: &SymbolicNet<Aind>,
    tree: &SimpleTraversalTree<ChildVecStore<()>>,
    node: NodeIndex,
) -> bool {
    match &net.graph.graph[node] {
        NetworkNode::Leaf(NetworkLeaf::Scalar(_)) => true,
        NetworkNode::Op(
            NetworkOp::Product
            | NetworkOp::Sum
            | NetworkOp::Neg
            | NetworkOp::Power(_)
            | NetworkOp::Function(_),
        ) => tree
            .iter_children(node, net.graph.graph.as_ref())
            .all(|child| is_pure_scalar_subtree(net, tree, child)),
        _ => false,
    }
}

fn scalar_subtree_to_atom<Aind: AbsInd + ParseableAind>(
    net: &SymbolicNet<Aind>,
    tree: &SimpleTraversalTree<ChildVecStore<()>>,
    node: NodeIndex,
) -> Result<Atom, CanonicalizationError> {
    if let NetworkNode::Leaf(NetworkLeaf::Scalar(index)) = net.graph.graph[node] {
        return Ok(net.store.get_scalar_ref(index).clone());
    }
    net.graph
        .to_expression_at_with_operation(
            tree,
            node,
            &mut |_, current| match current {
                NetworkNode::Leaf(NetworkLeaf::Scalar(index)) => {
                    Ok(Some(net.store.get_scalar_ref(*index).clone()))
                }
                NetworkNode::Op(_) => Ok(None),
                _ => Err(TensorNetworkError::Other(eyre::eyre!(
                    "expected scalar leaf inside pure-scalar subtree"
                ))),
            },
            &mut |_, _, _| Ok(None),
        )
        .map_err(|error| CanonicalizationError::Prepare {
            reason: error.to_string(),
        })
}

fn extract_direct_tensor_leaf<'a, Aind: AbsInd + ParseableAind>(
    net: &'a SymbolicNet<Aind>,
    net_node: NodeIndex,
    tensor: &'a SymbolicTensor<OrderedStructure<LibraryRep, Aind>>,
) -> Option<DirectTensorLeaf<'a, Aind>> {
    let AtomView::Fun(function) = tensor.expression.as_view() else {
        return None;
    };
    let head = function.get_symbol();
    let slots: Vec<LibrarySlot<Aind>> = tensor.structure.external_structure_iter().collect();
    let mut network_slots: Vec<Hedge> = net
        .graph
        .graph
        .iter_crown(net_node)
        .filter(|hedge| matches!(net.graph.graph[[hedge]], NetworkEdge::Slot(_)))
        .collect();
    network_slots.sort_unstable_by_key(|hedge| net.graph.slot_order[hedge.0]);
    if network_slots.len() != slots.len() {
        return None;
    }

    let slot_atoms: Vec<Atom> = slots.iter().map(IsAbstractSlot::to_atom).collect();
    let mut used = vec![false; slots.len()];
    let mut args = Vec::with_capacity(function.get_nargs());
    let mut slot_arg_pos = vec![0usize; slots.len()];
    for (arg_pos, arg) in function.iter().enumerate() {
        if let Some(slot_idx) = slot_atoms
            .iter()
            .enumerate()
            .position(|(idx, slot_atom)| !used[idx] && slot_atom.as_view() == arg)
        {
            used[slot_idx] = true;
            slot_arg_pos[slot_idx] = arg_pos;
            args.push(DirectArg::Slot(slot_idx));
        } else {
            args.push(DirectArg::Scalar(arg));
        }
    }
    if used.iter().any(|&matched| !matched) {
        return None;
    }
    let is_cyclic = head.is_cyclesymmetric() && slots.len() > 2;
    if head.is_cyclesymmetric() && args.len() != slots.len() {
        return None;
    }
    let unordered = head.is_symmetric() || head.is_antisymmetric() || head.is_cyclesymmetric();
    Some(DirectTensorLeaf {
        head,
        unordered,
        is_cyclic,
        expression: tensor.expression.as_view(),
        slots,
        network_slots,
        args,
        slot_arg_pos,
    })
}

fn collect_direct_summand<'a, Aind: AbsInd + ParseableAind>(
    net: &'a SymbolicNet<Aind>,
    tree: &SimpleTraversalTree<ChildVecStore<()>>,
    node: NodeIndex,
    negated: &mut bool,
    scalar_nodes: &mut Vec<NodeIndex>,
    leaves: &mut Vec<DirectTensorLeaf<'a, Aind>>,
) -> bool {
    if is_pure_scalar_subtree(net, tree, node) {
        scalar_nodes.push(node);
        return true;
    }
    match &net.graph.graph[node] {
        NetworkNode::Op(NetworkOp::Neg) => {
            *negated = !*negated;
            let mut children = tree.iter_children(node, net.graph.graph.as_ref());
            let Some(child) = children.next() else {
                return false;
            };
            if children.next().is_some() {
                return false;
            }
            collect_direct_summand(net, tree, child, negated, scalar_nodes, leaves)
        }
        NetworkNode::Op(NetworkOp::Product) => {
            for child in tree.iter_children(node, net.graph.graph.as_ref()) {
                if !collect_direct_summand(net, tree, child, negated, scalar_nodes, leaves) {
                    return false;
                }
            }
            true
        }
        NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)) => {
            let Some(leaf) = extract_direct_tensor_leaf(net, node, &net.store.tensors[*index])
            else {
                return false;
            };
            leaves.push(leaf);
            true
        }
        _ => false,
    }
}

#[allow(clippy::too_many_arguments)]
fn try_canonize_network_direct<Aind: AbsInd + ParseableAind + DummyAind>(
    net: &SymbolicNet<Aind>,
    tree: &SimpleTraversalTree<ChildVecStore<()>>,
    root: NodeIndex,
    external: &[LibrarySlot<Aind>],
    dummies: &BTreeMap<Atom, Representation<LibraryRep>>,
    new_dummy: &mut dyn FnMut(usize) -> Aind,
    admission: &mut Option<(PartialStructure, TensorProofs)>,
) -> Result<Option<(Atom, Option<TensorProofs>)>, CanonicalizationError> {
    let mut outer_scalar_nodes = Vec::new();
    let summand_roots: Vec<NodeIndex> = match &net.graph.graph[root] {
        NetworkNode::Op(NetworkOp::Sum) => {
            tree.iter_children(root, net.graph.graph.as_ref()).collect()
        }
        NetworkNode::Op(NetworkOp::Product) => {
            let mut sum_child = None;
            let mut scalars = Vec::new();
            let mut can_split = true;
            for child in tree.iter_children(root, net.graph.graph.as_ref()) {
                if matches!(net.graph.graph[child], NetworkNode::Op(NetworkOp::Sum))
                    && sum_child.is_none()
                {
                    sum_child = Some(child);
                } else if is_pure_scalar_subtree(net, tree, child) {
                    scalars.push(child);
                } else {
                    can_split = false;
                    break;
                }
            }
            if let (true, Some(sum_node)) = (can_split, sum_child) {
                outer_scalar_nodes = scalars;
                tree.iter_children(sum_node, net.graph.graph.as_ref())
                    .collect()
            } else {
                vec![root]
            }
        }
        _ => vec![root],
    };

    let mut summands = Vec::with_capacity(summand_roots.len());
    for summand_root in summand_roots {
        let mut negated = false;
        let mut scalar_nodes = Vec::new();
        let mut leaves = Vec::new();
        if !collect_direct_summand(
            net,
            tree,
            summand_root,
            &mut negated,
            &mut scalar_nodes,
            &mut leaves,
        ) {
            return Ok(None);
        }
        summands.push(DirectSummand {
            negated,
            scalar_nodes,
            leaves,
        });
    }

    let reserved: BTreeSet<Atom> = external
        .iter()
        .map(|slot| {
            let base = if slot.rep_name().is_dual() {
                slot.dual()
            } else {
                *slot
            };
            base.to_atom()
        })
        .collect();
    let mut templates = admission
        .as_ref()
        .map(|(_, proofs)| {
            CanonicalLeafTemplates::new(
                proofs,
                dummies.keys().filter(|slot| !reserved.contains(*slot)),
            )
        })
        .transpose()?;
    let mut added_targets = AHashSet::new();

    let mut canonical_terms = Vec::with_capacity(summands.len());
    for summand in summands {
        let term = canonize_direct_summand(
            net,
            tree,
            summand,
            &reserved,
            new_dummy,
            &mut templates,
            &mut added_targets,
        )?;
        canonical_terms.push(term);
    }

    let sum_atom = if canonical_terms.len() == 1 {
        canonical_terms.pop().unwrap()
    } else {
        Atom::sum(canonical_terms)
    };
    let expression = if outer_scalar_nodes.is_empty() {
        sum_atom
    } else {
        let mut factors = Vec::with_capacity(outer_scalar_nodes.len() + 1);
        for scalar_node in outer_scalar_nodes {
            factors.push(scalar_subtree_to_atom(net, tree, scalar_node)?);
        }
        factors.push(sum_atom);
        Atom::product(factors)
    };

    if let Some((interface, mut proofs)) = admission.take() {
        proofs.publish_interfaces(
            expression.as_view(),
            interface.clone(),
            net.store.tensors.iter().map(|tensor| &tensor.proofs),
        );
        templates
            .as_ref()
            .expect("admitted canonicalization has leaf templates")
            .retain_output(&expression, &interface, &mut proofs)?;
        Ok(Some((expression, Some(proofs))))
    } else {
        Ok(Some((expression, None)))
    }
}

fn canonize_direct_summand<Aind: AbsInd + ParseableAind + DummyAind>(
    net: &SymbolicNet<Aind>,
    tree: &SimpleTraversalTree<ChildVecStore<()>>,
    summand: DirectSummand<'_, Aind>,
    reserved: &BTreeSet<Atom>,
    new_dummy: &mut dyn FnMut(usize) -> Aind,
    templates: &mut Option<CanonicalLeafTemplates>,
    added_targets: &mut AHashSet<Atom>,
) -> Result<Atom, CanonicalizationError> {
    let DirectSummand {
        negated,
        scalar_nodes,
        leaves,
    } = summand;

    let mut scalar_atoms = Vec::with_capacity(scalar_nodes.len());
    for scalar_node in scalar_nodes {
        scalar_atoms.push(scalar_subtree_to_atom(net, tree, scalar_node)?);
    }

    if leaves.is_empty() {
        let mut factors = Vec::with_capacity(scalar_atoms.len() + usize::from(negated));
        if negated {
            factors.push(Atom::num(-1));
        }
        factors.extend(scalar_atoms);
        return Ok(if factors.len() == 1 {
            factors.pop().unwrap()
        } else {
            Atom::product(factors)
        });
    }

    let mut hedge_to_slot: AHashMap<Hedge, (usize, usize)> = AHashMap::new();
    for (t_idx, leaf) in leaves.iter().enumerate() {
        for (s_idx, &net_hedge) in leaf.network_slots.iter().enumerate() {
            hedge_to_slot.insert(net_hedge, (t_idx, s_idx));
        }
    }

    let mut builder = HedgeGraphBuilder::<DirectEdgeKey, DirectNodeKey<'_>, DirectHedgeKey>::new();
    let mut next_hedge = 0usize;
    let mut attach_nodes: Vec<Vec<NodeIndex>> = Vec::with_capacity(leaves.len());

    for leaf in &leaves {
        let mut scalar_args = Vec::new();
        for (arg_pos, arg) in leaf.args.iter().enumerate() {
            if let DirectArg::Scalar(atom) = *arg {
                let pos = if leaf.unordered { None } else { Some(arg_pos) };
                scalar_args.push((pos, DetAtom(atom)));
            }
        }
        if leaf.unordered {
            scalar_args.sort();
        }
        let header = builder.add_node(DirectNodeKey::Tensor {
            head: DetSymbol(leaf.head),
            scalar_args,
        });
        if leaf.is_cyclic {
            let mut stubs = Vec::with_capacity(leaf.slots.len());
            for _ in 0..leaf.slots.len() {
                let stub = builder.add_node(DirectNodeKey::CycleStub);
                next_hedge += 2;
                builder.add_edge(
                    HedgeData {
                        data: DirectHedgeKey::Plain,
                        is_in_subgraph: false,
                        node: header,
                    },
                    HedgeData {
                        data: DirectHedgeKey::Plain,
                        is_in_subgraph: false,
                        node: stub,
                    },
                    DirectEdgeKey::Incidence,
                    Orientation::Default,
                );
                stubs.push(stub);
            }
            for (&left, &right) in stubs
                .iter()
                .zip(stubs.iter().cycle().skip(1))
                .take(stubs.len())
            {
                next_hedge += 2;
                builder.add_edge(
                    HedgeData {
                        data: DirectHedgeKey::Plain,
                        is_in_subgraph: false,
                        node: left,
                    },
                    HedgeData {
                        data: DirectHedgeKey::Plain,
                        is_in_subgraph: false,
                        node: right,
                    },
                    DirectEdgeKey::Cycle,
                    Orientation::Default,
                );
            }
            attach_nodes.push(stubs);
        } else {
            attach_nodes.push(vec![header; leaf.slots.len()]);
        }
    }

    let visible_pos = |leaf: &DirectTensorLeaf<'_, Aind>, slot_idx: usize| {
        if leaf.unordered {
            0
        } else {
            leaf.slot_arg_pos[slot_idx]
        }
    };

    let mut contracted_edges = Vec::new();
    let mut seen_contracted_slots = AHashSet::new();
    for (t_idx, leaf) in leaves.iter().enumerate() {
        for (s_idx, &net_hedge) in leaf.network_slots.iter().enumerate() {
            match net.graph.graph.hedge_pair(net_hedge) {
                HedgePair::Paired { source, sink }
                    if hedge_to_slot.contains_key(&source) && hedge_to_slot.contains_key(&sink) =>
                {
                    if net_hedge != source {
                        continue;
                    }
                    let (t_src, s_src) = hedge_to_slot[&source];
                    let (t_dst, s_dst) = hedge_to_slot[&sink];
                    let slot_src = leaves[t_src].slots[s_src];
                    let slot_dst = leaves[t_dst].slots[s_dst];
                    let orig_base_atom = if slot_src.rep_name().is_dual() {
                        slot_src.dual()
                    } else {
                        slot_src
                    }
                    .to_atom();
                    if reserved.contains(&orig_base_atom)
                        || !seen_contracted_slots.insert(orig_base_atom.clone())
                    {
                        return Err(CanonicalizationError::Indices {
                            reason: format!("index {orig_base_atom} is contracted more than once"),
                        });
                    }
                    let base_rep = if slot_src.rep_name().is_dual() {
                        slot_src.rep().dual()
                    } else {
                        slot_src.rep()
                    };
                    let h_src = Hedge(next_hedge);
                    let h_dst = Hedge(next_hedge + 1);
                    next_hedge += 2;
                    builder.add_edge(
                        HedgeData {
                            data: DirectHedgeKey::Slot(
                                visible_pos(&leaves[t_src], s_src),
                                DetRep(slot_src.rep()),
                            ),
                            is_in_subgraph: false,
                            node: attach_nodes[t_src][s_src],
                        },
                        HedgeData {
                            data: DirectHedgeKey::Slot(
                                visible_pos(&leaves[t_dst], s_dst),
                                DetRep(slot_dst.rep()),
                            ),
                            is_in_subgraph: false,
                            node: attach_nodes[t_dst][s_dst],
                        },
                        DirectEdgeKey::Internal(DetRep(base_rep)),
                        Orientation::Undirected,
                    );
                    contracted_edges.push(DirectContractedEdge {
                        h_src,
                        h_dst,
                        base_rep,
                        src: (t_src, s_src, slot_src.rep()),
                        dst: (t_dst, s_dst, slot_dst.rep()),
                    });
                }
                _ => {
                    let slot = leaf.slots[s_idx];
                    next_hedge += 1;
                    builder.add_external_edge(
                        HedgeData {
                            data: DirectHedgeKey::Slot(
                                visible_pos(leaf, s_idx),
                                DetRep(slot.rep()),
                            ),
                            is_in_subgraph: false,
                            node: attach_nodes[t_idx][s_idx],
                        },
                        DirectEdgeKey::External(DetOwnedAtom(slot.to_atom())),
                        Orientation::Undirected,
                        Flow::Source,
                    );
                }
            }
        }
    }

    if contracted_edges.is_empty() {
        let mut factors =
            Vec::with_capacity(leaves.len() + scalar_atoms.len() + usize::from(negated));
        if negated {
            factors.push(Atom::num(-1));
        }
        factors.extend(scalar_atoms);
        for leaf in leaves {
            factors.push(leaf.expression.to_owned());
        }
        return Ok(if factors.len() == 1 {
            factors.pop().unwrap()
        } else {
            Atom::product(factors)
        });
    }

    let graph: HedgeGraph<DirectEdgeKey, DirectNodeKey<'_>, DirectHedgeKey> = builder.build();
    let canon = graph.canonize_by(|node| node, |edge| edge, |hedge| hedge);
    contracted_edges.sort_unstable_by_key(|edge| {
        canon
            .canonical_hedge(edge.h_src)
            .min(canon.canonical_hedge(edge.h_dst))
    });

    let mut assigned_slots: Vec<Vec<Option<Atom>>> = leaves
        .iter()
        .map(|leaf| vec![None; leaf.slots.len()])
        .collect();
    let mut used_in_summand = AHashSet::new();
    let mut next_dummy = 0usize;

    for edge in contracted_edges {
        let (target_aind, target_base_atom) = loop {
            let aind = new_dummy(next_dummy);
            next_dummy += 1;
            let candidate = edge.base_rep.slot::<Aind, Aind>(aind).to_atom();
            if !reserved.contains(&candidate) && used_in_summand.insert(candidate.clone()) {
                break (aind, candidate);
            }
        };
        if let Some(templates) = templates.as_mut()
            && added_targets.insert(target_base_atom.clone())
        {
            let to = Slot::<LibraryRep, AbstractIndex>::try_from(target_base_atom.as_view())
                .map_err(|error| TensorInferenceError::invalid(error.to_string()))?;
            templates.add_slot(to);
        }
        assigned_slots[edge.src.0][edge.src.1] =
            Some(edge.src.2.slot::<Aind, Aind>(target_aind).to_atom());
        assigned_slots[edge.dst.0][edge.dst.1] =
            Some(edge.dst.2.slot::<Aind, Aind>(target_aind).to_atom());
    }

    let mut factors = Vec::with_capacity(leaves.len() + scalar_atoms.len() + usize::from(negated));
    if negated {
        factors.push(Atom::num(-1));
    }
    factors.extend(scalar_atoms);
    for (t_idx, leaf) in leaves.iter().enumerate() {
        let mut fn_builder = FunctionBuilder::new(leaf.head);
        for arg in &leaf.args {
            match *arg {
                DirectArg::Scalar(atom) => {
                    fn_builder = fn_builder.add_arg(atom);
                }
                DirectArg::Slot(slot_idx) => {
                    if let Some(replacement) = &assigned_slots[t_idx][slot_idx] {
                        fn_builder = fn_builder.add_arg(replacement.as_view());
                    } else {
                        fn_builder = fn_builder.add_arg(leaf.slots[slot_idx].to_atom());
                    }
                }
            }
        }
        factors.push(fn_builder.finish());
    }

    Ok(if factors.len() == 1 {
        factors.pop().unwrap()
    } else {
        Atom::product(factors)
    })
}

/// Canonicalized tensor expression and its validated contracted dummy indices.
pub(crate) struct CanonicalAtom<G> {
    pub(crate) canonical_form: Atom,
    pub(crate) dummy_indices: Vec<(Atom, G)>,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum CanonGraphNode<'a> {
    Mul,
    Add,
    Fun(DetSymbol),
    Slot(Option<DetAtom<'a>>),
}

struct LinnetCanonGraph<'a, 'b, G> {
    nodes: Vec<CanonGraphNode<'a>>,
    edges: Vec<KeyedEdge<(usize, Option<&'b G>), ()>>,
    edge_antisym_pos: Vec<Option<(usize, usize)>>,
    children: Vec<Vec<(usize, usize, usize)>>,
    slot_partners: Vec<Vec<(usize, &'b G)>>,
}

impl<'a, 'b, G> LinnetCanonGraph<'a, 'b, G> {
    fn new() -> Self {
        Self {
            nodes: Vec::new(),
            edges: Vec::new(),
            edge_antisym_pos: Vec::new(),
            children: Vec::new(),
            slot_partners: Vec::new(),
        }
    }

    fn add_node(&mut self, data: CanonGraphNode<'a>) -> usize {
        let idx = self.nodes.len();
        self.nodes.push(data);
        self.children.push(Vec::new());
        self.slot_partners.push(Vec::new());
        idx
    }

    fn add_child_edge(
        &mut self,
        parent: usize,
        child: usize,
        visible_pos: usize,
        hidden_pos: usize,
    ) {
        let is_antisym_parent = matches!(
            self.nodes[parent],
            CanonGraphNode::Fun(head) if head.0.is_antisymmetric()
        );
        self.edges.push(KeyedEdge::Paired {
            source: (NodeIndex(parent), ()),
            sink: (NodeIndex(child), ()),
            key: (visible_pos, None),
            orientation: Orientation::Default,
        });
        self.edge_antisym_pos
            .push(is_antisym_parent.then_some((parent, hidden_pos)));
        self.children[parent].push((child, visible_pos, hidden_pos));
    }

    fn add_cycle_edge(&mut self, left: usize, right: usize) {
        self.edges.push(KeyedEdge::Paired {
            source: (NodeIndex(left), ()),
            sink: (NodeIndex(right), ()),
            key: (CYCLE_SYMMETRY_MARKER, None),
            orientation: Orientation::Default,
        });
        self.edge_antisym_pos.push(None);
    }

    fn add_contraction_edge(&mut self, left: usize, right: usize, group: &'b G) {
        self.edges.push(KeyedEdge::Paired {
            source: (NodeIndex(left), ()),
            sink: (NodeIndex(right), ()),
            key: (0, Some(group)),
            orientation: Orientation::Undirected,
        });
        self.edge_antisym_pos.push(None);
        self.slot_partners[left].push((right, group));
        self.slot_partners[right].push((left, group));
    }
}

fn contains_any_bytes(value: AtomView<'_>, targets: &AHashSet<&[u8]>) -> bool {
    if targets.is_empty() {
        return false;
    }
    let mut found = false;
    value.visitor(&mut |atom| {
        if found {
            return false;
        }
        if targets.contains(atom.get_data()) {
            found = true;
            return false;
        }
        true
    });
    found
}

/// Canonicalize a tensor expression by relabeling contracted indices via Linnet.
///
/// Strips index-free outer scalar factors around products and splits top-level
/// sums so each summand is canonicalized on its own small graph using only the
/// indices occurring in that summand, writing canonical labels directly from
/// the sorted per-group pool.
pub(crate) fn canonize_tensor_atoms<G: Ord + Hash + Clone>(
    expr: AtomView<'_>,
    indices: impl IntoIterator<Item = (Atom, G)>,
) -> Result<CanonicalAtom<G>, CanonicalizationError> {
    if expr.is_zero() {
        return Ok(CanonicalAtom {
            canonical_form: expr.to_owned(),
            dummy_indices: Vec::new(),
        });
    }

    let mut orig_indices = indices.into_iter().collect::<Vec<_>>();
    orig_indices.sort_by(|left, right| left.0.as_view().cmp(&right.0.as_view()));
    orig_indices.dedup_by(|left, right| left.0.as_view() == right.0.as_view());
    if orig_indices.is_empty() {
        return Ok(CanonicalAtom {
            canonical_form: expr.to_owned(),
            dummy_indices: Vec::new(),
        });
    }

    let index_lookup = orig_indices
        .iter()
        .enumerate()
        .map(|(index, (atom, _))| (atom.as_view().get_data(), index))
        .collect::<AHashMap<_, _>>();
    let mut group_pools = AHashMap::<&G, Vec<usize>>::new();
    for (index, (_, group)) in orig_indices.iter().enumerate() {
        group_pools.entry(group).or_default().push(index);
    }

    let mut used_global = vec![false; orig_indices.len()];
    let (canonical_form, external_set) = canonize_expr_scoped(
        expr,
        &orig_indices,
        &index_lookup,
        &group_pools,
        &mut used_global,
    )?;

    let mut dummy_indices = Vec::new();
    for (index, entry) in orig_indices.into_iter().enumerate() {
        if !external_set.contains(&index) && used_global[index] {
            dummy_indices.push(entry);
        }
    }

    Ok(CanonicalAtom {
        canonical_form,
        dummy_indices,
    })
}

fn contains_indexed_non_scalar(value: AtomView<'_>, index_lookup: &AHashMap<&[u8], usize>) -> bool {
    if index_lookup.contains_key(value.get_data()) {
        return true;
    }
    match value {
        AtomView::Fun(function) => {
            !function.get_symbol().is_scalar()
                && function
                    .iter()
                    .any(|arg| contains_indexed_non_scalar(arg, index_lookup))
        }
        AtomView::Mul(product) => product
            .iter()
            .any(|factor| contains_indexed_non_scalar(factor, index_lookup)),
        AtomView::Add(sum) => sum
            .iter()
            .any(|term| contains_indexed_non_scalar(term, index_lookup)),
        AtomView::Pow(power) => {
            let (base, exp) = power.get_base_exp();
            contains_indexed_non_scalar(base, index_lookup)
                || contains_indexed_non_scalar(exp, index_lookup)
        }
        AtomView::Num(_) | AtomView::Var(_) => false,
    }
}

fn canonize_expr_scoped<G: Ord + Hash + Clone>(
    expr: AtomView<'_>,
    orig_indices: &[(Atom, G)],
    index_lookup: &AHashMap<&[u8], usize>,
    group_pools: &AHashMap<&G, Vec<usize>>,
    used_global: &mut [bool],
) -> Result<(Atom, BTreeSet<usize>), CanonicalizationError> {
    if let AtomView::Mul(product) = expr {
        let mut scalars = Vec::new();
        let mut tensors = Vec::new();
        for factor in product.iter() {
            if contains_indexed_non_scalar(factor, index_lookup) {
                tensors.push(factor);
            } else {
                scalars.push(factor);
            }
        }
        if tensors.is_empty() {
            return Ok((expr.to_owned(), BTreeSet::new()));
        }
        let (canonical_tensors, externals) = if tensors.len() == 1 {
            canonize_expr_scoped(
                tensors[0],
                orig_indices,
                index_lookup,
                group_pools,
                used_global,
            )?
        } else {
            canonize_product_factors(
                &tensors,
                orig_indices,
                index_lookup,
                group_pools,
                used_global,
            )?
        };
        if scalars.is_empty() {
            return Ok((canonical_tensors, externals));
        }
        let mut factors = scalars
            .into_iter()
            .map(|factor| factor.to_owned())
            .collect::<Vec<_>>();
        factors.push(canonical_tensors);
        return Ok((Atom::product(factors), externals));
    }

    if let AtomView::Add(sum) = expr {
        let mut expected_externals: Option<BTreeSet<usize>> = None;
        let mut canonical_terms = Vec::with_capacity(sum.get_nargs());
        for term in sum.iter() {
            let (canonical_term, term_externals) =
                canonize_expr_scoped(term, orig_indices, index_lookup, group_pools, used_global)?;
            if let Some(expected) = &expected_externals {
                if &term_externals != expected {
                    let mismatch = *term_externals
                        .symmetric_difference(expected)
                        .next()
                        .expect("different sets have a symmetric difference");
                    return Err(CanonicalizationError::Indices {
                        reason: format!(
                            "{} is not an external index in every term of {expr}",
                            orig_indices[mismatch].0
                        ),
                    });
                }
            } else {
                expected_externals = Some(term_externals);
            }
            canonical_terms.push(canonical_term);
        }
        return Ok((
            Atom::sum(canonical_terms),
            expected_externals.unwrap_or_default(),
        ));
    }

    canonize_product_factors(
        &[expr],
        orig_indices,
        index_lookup,
        group_pools,
        used_global,
    )
}

fn collect_present_and_subtrees<'a>(
    atom: AtomView<'a>,
    index_lookup: &AHashMap<&[u8], usize>,
    present: &mut Vec<usize>,
    has_index: &mut AHashSet<&'a [u8]>,
) -> bool {
    if let Some(&global) = index_lookup.get(atom.get_data()) {
        present.push(global);
        has_index.insert(atom.get_data());
        return true;
    }
    let found = match atom {
        AtomView::Fun(function) => {
            if function.get_symbol().is_scalar() {
                false
            } else {
                let mut any = false;
                for arg in function.iter() {
                    any |= collect_present_and_subtrees(arg, index_lookup, present, has_index);
                }
                any
            }
        }
        AtomView::Mul(product) => {
            let mut any = false;
            for factor in product.iter() {
                any |= collect_present_and_subtrees(factor, index_lookup, present, has_index);
            }
            any
        }
        AtomView::Add(sum) => {
            let mut any = false;
            for term in sum.iter() {
                any |= collect_present_and_subtrees(term, index_lookup, present, has_index);
            }
            any
        }
        AtomView::Pow(power) => {
            let (base, exp) = power.get_base_exp();
            let base_has = collect_present_and_subtrees(base, index_lookup, present, has_index);
            let exp_has = collect_present_and_subtrees(exp, index_lookup, present, has_index);
            base_has || exp_has
        }
        AtomView::Num(_) | AtomView::Var(_) => false,
    };
    if found {
        has_index.insert(atom.get_data());
    }
    found
}

fn canonize_product_factors<G: Ord + Hash + Clone>(
    factors: &[AtomView<'_>],
    orig_indices: &[(Atom, G)],
    index_lookup: &AHashMap<&[u8], usize>,
    group_pools: &AHashMap<&G, Vec<usize>>,
    used_global: &mut [bool],
) -> Result<(Atom, BTreeSet<usize>), CanonicalizationError> {
    let mut present = Vec::new();
    let mut has_index = AHashSet::new();
    for &factor in factors {
        collect_present_and_subtrees(factor, index_lookup, &mut present, &mut has_index);
    }
    present.sort_unstable();
    present.dedup();
    if present.is_empty() {
        let atom = if factors.len() == 1 {
            factors[0].to_owned()
        } else {
            Atom::product(factors.iter().map(|factor| factor.to_owned()))
        };
        return Ok((atom, BTreeSet::new()));
    }

    let local_lookup = present
        .iter()
        .enumerate()
        .map(|(local, &global)| (orig_indices[global].0.as_view().get_data(), local))
        .collect::<AHashMap<_, _>>();

    let mut graph = LinnetCanonGraph::new();
    let mut connections = vec![(Vec::new(), false, 0usize); present.len()];
    let root = if factors.len() == 1 {
        build_canon_graph(
            factors[0],
            orig_indices,
            &present,
            &local_lookup,
            &has_index,
            &mut connections,
            &mut graph,
        )?
    } else {
        let mut nodes = Vec::with_capacity(factors.len());
        for &factor in factors {
            nodes.push(build_canon_graph(
                factor,
                orig_indices,
                &present,
                &local_lookup,
                &has_index,
                &mut connections,
                &mut graph,
            )?);
        }
        let node = graph.add_node(CanonGraphNode::Mul);
        for child in nodes {
            graph.add_child_edge(node, child, 0, 0);
        }
        node
    };

    if let CanonGraphNode::Slot(Some(atom)) = graph.nodes[root] {
        return Ok((atom.0.to_owned(), BTreeSet::new()));
    }

    let mut externals = BTreeSet::new();
    let mut group_counts = AHashMap::<&G, usize>::new();
    for (&global, (open_nodes, contracted, _)) in present.iter().zip(&connections) {
        if !open_nodes.is_empty() && *contracted {
            return Err(CanonicalizationError::Indices {
                reason: format!(
                    "index {} is contracted more than once",
                    orig_indices[global].0
                ),
            });
        } else if !open_nodes.is_empty() {
            externals.insert(global);
            let slot_atom = DetAtom(orig_indices[global].0.as_view());
            for &node_id in open_nodes {
                graph.nodes[node_id] = CanonGraphNode::Slot(Some(slot_atom));
            }
        } else if *contracted {
            *group_counts.entry(&orig_indices[global].1).or_insert(0) += 1;
        }
    }

    let has_add = graph
        .nodes
        .iter()
        .any(|node| matches!(node, CanonGraphNode::Add));
    let mut top_level_factors = AHashSet::new();
    let mut top_level_antisym = Vec::new();
    let mut nested_antisym = Vec::new();
    if !has_add {
        let mut stack = vec![root];
        while let Some(node_idx) = stack.pop() {
            if matches!(graph.nodes[node_idx], CanonGraphNode::Mul) {
                for &(child, _, _) in &graph.children[node_idx] {
                    stack.push(child);
                }
            } else {
                top_level_factors.insert(node_idx);
            }
        }
        for (node_idx, node) in graph.nodes.iter().enumerate() {
            if matches!(node, CanonGraphNode::Fun(head) if head.0.is_antisymmetric()) {
                if top_level_factors.contains(&node_idx) {
                    top_level_antisym.push(node_idx);
                } else {
                    nested_antisym.push(node_idx);
                }
            }
        }
    }

    let rank: Vec<usize> = if !has_add && !top_level_antisym.is_empty() {
        let mut builder =
            HedgeGraphBuilder::<(usize, Option<&G>), CanonGraphNode<'_>, Option<usize>>::new();
        for node in &graph.nodes {
            builder.add_node(node.clone());
        }
        let mut antisym_hedges: AHashMap<usize, Vec<Hedge>> = AHashMap::new();
        for &node_idx in top_level_antisym.iter().chain(&nested_antisym) {
            antisym_hedges.insert(node_idx, vec![Hedge(0); graph.children[node_idx].len()]);
        }
        let mut next_hedge = 0usize;
        for (edge, antisym_pos) in graph.edges.into_iter().zip(graph.edge_antisym_pos) {
            let KeyedEdge::Paired {
                source: (source_node, ()),
                sink: (sink_node, ()),
                key,
                orientation,
            } = edge
            else {
                unreachable!("canonization graph only adds paired edges");
            };
            let src_hedge = Hedge(next_hedge);
            next_hedge += 2;
            let src_meta = antisym_pos.map(|(parent, pos)| {
                antisym_hedges
                    .get_mut(&parent)
                    .expect("antisymmetric Fun node registered")[pos] = src_hedge;
                pos
            });
            builder.add_edge(
                HedgeData {
                    data: src_meta,
                    is_in_subgraph: false,
                    node: source_node,
                },
                HedgeData {
                    data: None,
                    is_in_subgraph: false,
                    node: sink_node,
                },
                key,
                orientation,
            );
        }
        let hedge_graph: HedgeGraph<(usize, Option<&G>), CanonGraphNode<'_>, Option<usize>> =
            builder.build();
        let canon =
            hedge_graph.canonize_by(|node| node, |edge| edge, linnet::half_edge::canon::ignore);
        let is_odd_zero = canon.generators().any(|generator| {
            // Skip a generator if it flips any nested antisymmetric function
            // inside a non-Mul container whose sign behavior is unknown.
            for &node_idx in &nested_antisym {
                let perm: Vec<usize> = antisym_hedges[&node_idx]
                    .iter()
                    .map(|&hedge| {
                        hedge_graph[generator.hedge(hedge)]
                            .expect("automorphism preserves antisymmetric Fun child hedges")
                    })
                    .collect();
                if Permutation::from_map(perm).sign() < 0 {
                    return false;
                }
            }
            let mut odd = false;
            for &node_idx in &top_level_antisym {
                let perm: Vec<usize> = antisym_hedges[&node_idx]
                    .iter()
                    .map(|&hedge| {
                        hedge_graph[generator.hedge(hedge)]
                            .expect("automorphism preserves antisymmetric Fun child hedges")
                    })
                    .collect();
                odd ^= Permutation::from_map(perm).sign() < 0;
            }
            odd
        });
        if is_odd_zero {
            return Ok((Atom::Zero, externals));
        }
        (0..graph.nodes.len())
            .map(|node| canon.canonical_node(NodeIndex(node)).0)
            .collect()
    } else {
        let labelling = CanonicalForm::label_edges(graph.nodes.iter().cloned(), graph.edges)
            .expect("canonicalization graph fits Linnet's u32 index space");
        (0..graph.nodes.len())
            .map(|node| labelling.nodes[NodeIndex(node)].0)
            .collect()
    };

    // Draw only as many non-external target slots per group as this product can
    // assign, preserving the exact sorted order of the global per-group pool.
    let mut target_slots = Vec::new();
    for (&group, &count) in &group_counts {
        let pool = &group_pools[group];
        let mut taken = 0;
        for &global in pool {
            if externals.contains(&global) {
                continue;
            }
            target_slots.push((global, &orig_indices[global].0, group));
            taken += 1;
            if taken == count {
                break;
            }
        }
    }
    target_slots.sort_unstable_by_key(|(global, _, _)| *global);

    let mut used_slots = vec![(false, 0usize); target_slots.len()];
    let mut processed_slots = vec![None; graph.nodes.len()];
    let canonical_atom = reconstruct_canonical(
        &target_slots,
        &graph.nodes,
        &graph.children,
        &graph.slot_partners,
        &rank,
        root,
        &mut used_slots,
        &mut processed_slots,
    );

    for ((used, _), (global, _, _)) in used_slots.into_iter().zip(target_slots) {
        if used {
            used_global[global] = true;
        }
    }

    Ok((canonical_atom, externals))
}

fn build_canon_graph<'a, 'b, G: Ord + Hash>(
    expr: AtomView<'a>,
    orig_indices: &'b [(Atom, G)],
    present: &[usize],
    local_lookup: &AHashMap<&[u8], usize>,
    has_index: &AHashSet<&[u8]>,
    connections: &mut [(Vec<usize>, bool, usize)],
    graph: &mut LinnetCanonGraph<'a, 'b, G>,
) -> Result<usize, CanonicalizationError> {
    if matches!(expr, AtomView::Fun(function) if function.get_symbol().is_scalar())
        || !has_index.contains(expr.get_data())
    {
        return Ok(graph.add_node(CanonGraphNode::Slot(Some(DetAtom(expr)))));
    }

    match expr {
        AtomView::Num(_) | AtomView::Var(_) => Err(CanonicalizationError::Indices {
            reason: format!(
                "dummy index appears as variable instead of as a function argument in {expr}"
            ),
        }),
        AtomView::Pow(power) => {
            let (base, exp) = power.get_base_exp();
            if let Ok(n) = i64::try_from(exp)
                && n > 0
            {
                let mut nodes = Vec::with_capacity(n as usize);
                for _ in 0..n {
                    nodes.push(build_canon_graph(
                        base,
                        orig_indices,
                        present,
                        local_lookup,
                        has_index,
                        connections,
                        graph,
                    )?);
                }
                let node = graph.add_node(CanonGraphNode::Mul);
                for child in nodes {
                    graph.add_child_edge(node, child, 0, 0);
                }
                Ok(node)
            } else {
                Err(CanonicalizationError::Indices {
                    reason: format!(
                        "only tensors raised to positive powers are supported, got {expr}"
                    ),
                })
            }
        }
        AtomView::Fun(function) => {
            let is_symmetric = function.is_symmetric();
            let is_cyclesymmetric = function.is_cyclesymmetric();
            let is_antisymmetric = function.is_antisymmetric();

            let header = graph.add_node(CanonGraphNode::Fun(DetSymbol(function.get_symbol())));
            let mut first_index = 0;
            let mut last_index = 0;
            for (i, arg) in function.iter().enumerate() {
                let new_node = if let Some(&local) = local_lookup.get(arg.get_data()) {
                    let new_node = graph.add_node(CanonGraphNode::Slot(None));
                    if connections[local].1 {
                        return Err(CanonicalizationError::Indices {
                            reason: format!(
                                "index {} is contracted more than once",
                                orig_indices[present[local]].0
                            ),
                        });
                    }
                    if connections[local].0.is_empty() {
                        connections[local].0.push(new_node);
                    } else {
                        let group = &orig_indices[present[local]].1;
                        for n2 in connections[local].0.drain(..) {
                            connections[local].1 = true;
                            graph.add_contraction_edge(new_node, n2, group);
                        }
                    }
                    new_node
                } else {
                    build_canon_graph(
                        arg,
                        orig_indices,
                        present,
                        local_lookup,
                        has_index,
                        connections,
                        graph,
                    )?
                };

                if is_symmetric || is_antisymmetric || is_cyclesymmetric {
                    graph.add_child_edge(header, new_node, 0, i);
                } else {
                    graph.add_child_edge(header, new_node, i, 0);
                }

                if is_cyclesymmetric && i > 0 {
                    graph.add_cycle_edge(last_index, new_node);
                }

                last_index = new_node;
                if i == 0 {
                    first_index = new_node;
                }
            }

            if is_cyclesymmetric && function.get_nargs() > 1 {
                graph.add_cycle_edge(last_index, first_index);
            }

            Ok(header)
        }
        AtomView::Mul(product) => {
            let mut nodes = Vec::with_capacity(product.get_nargs());
            for factor in product.iter() {
                nodes.push(build_canon_graph(
                    factor,
                    orig_indices,
                    present,
                    local_lookup,
                    has_index,
                    connections,
                    graph,
                )?);
            }
            let node = graph.add_node(CanonGraphNode::Mul);
            for child in nodes {
                graph.add_child_edge(node, child, 0, 0);
            }
            Ok(node)
        }
        AtomView::Add(sum) => {
            let mut subgraphs = Vec::with_capacity(sum.get_nargs());
            for term in sum.iter() {
                let mut sub_connections = connections.to_vec();
                let node = build_canon_graph(
                    term,
                    orig_indices,
                    present,
                    local_lookup,
                    has_index,
                    &mut sub_connections,
                    graph,
                )?;
                for (con, sub_con) in connections.iter_mut().zip(&sub_connections) {
                    if con.1 != sub_con.1 {
                        con.2 += 1;
                    }
                }
                subgraphs.push((node, sub_connections));
            }
            if subgraphs.iter().any(|(_, cons)| {
                cons.iter()
                    .zip(&subgraphs[0].1)
                    .any(|(left, right)| left.0.is_empty() != right.0.is_empty())
            }) {
                return Err(CanonicalizationError::Indices {
                    reason: format!("all components of {expr} must have the same open indices"),
                });
            }
            let node = graph.add_node(CanonGraphNode::Add);
            connections.clone_from_slice(&subgraphs[0].1);
            for (child, cons) in subgraphs {
                graph.add_child_edge(node, child, 0, 0);
                for (con, sub_con) in connections.iter_mut().zip(cons) {
                    if con.0 != sub_con.0 {
                        con.0.extend(sub_con.0);
                    }
                    con.1 |= sub_con.1;
                }
            }
            Ok(node)
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn reconstruct_canonical<G: Eq>(
    target_slots: &[(usize, &Atom, &G)],
    nodes: &[CanonGraphNode<'_>],
    children: &[Vec<(usize, usize, usize)>],
    slot_partners: &[Vec<(usize, &G)>],
    rank: &[usize],
    cur_node: usize,
    used_slots: &mut [(bool, usize)],
    processed_slots: &mut [Option<usize>],
) -> Atom {
    let mut ordered_children = children[cur_node].clone();
    ordered_children.sort_unstable_by_key(|&(child, visible_pos, _)| (rank[child], visible_pos));
    match &nodes[cur_node] {
        CanonGraphNode::Mul => {
            let mut factors = Vec::with_capacity(ordered_children.len());
            for (child, _, _) in ordered_children {
                factors.push(reconstruct_canonical(
                    target_slots,
                    nodes,
                    children,
                    slot_partners,
                    rank,
                    child,
                    used_slots,
                    processed_slots,
                ));
            }
            Atom::product(factors)
        }
        CanonGraphNode::Add => {
            let mut cur_used = used_slots.to_vec();
            let mut terms = Vec::with_capacity(ordered_children.len());
            for (child, _, _) in ordered_children {
                let mut available = cur_used.clone();
                let term = reconstruct_canonical(
                    target_slots,
                    nodes,
                    children,
                    slot_partners,
                    rank,
                    child,
                    &mut available,
                    processed_slots,
                );
                for (slot, branch) in cur_used.iter_mut().zip(&available) {
                    if branch.1 == 1 {
                        slot.0 = true;
                    }
                }
                for (slot, branch) in used_slots.iter_mut().zip(&available) {
                    slot.0 |= branch.0;
                    if branch.1 == 1 {
                        assert!(slot.1 < 2);
                    }
                    slot.1 = slot.1.max(branch.1);
                }
                terms.push(term);
            }
            Atom::sum(terms)
        }
        CanonGraphNode::Fun(head) => {
            let head = head.0;
            let unordered =
                head.is_symmetric() || head.is_antisymmetric() || head.is_cyclesymmetric();
            let mut args = Vec::with_capacity(ordered_children.len());
            for (child, visible_pos, hidden_pos) in ordered_children {
                let original_child_index = if unordered { hidden_pos } else { visible_pos };
                let partners = &slot_partners[child];
                if partners.is_empty() {
                    if let CanonGraphNode::Slot(data) = nodes[child] {
                        args.push((original_child_index, data.unwrap().0.to_owned()));
                    } else {
                        let arg = reconstruct_canonical(
                            target_slots,
                            nodes,
                            children,
                            slot_partners,
                            rank,
                            child,
                            used_slots,
                            processed_slots,
                        );
                        args.push((original_child_index, arg));
                    }
                    continue;
                }

                let mut added = false;
                for &(partner, _) in partners {
                    if let Some(assigned) = processed_slots[partner] {
                        if processed_slots[child].is_none() {
                            processed_slots[child] = Some(assigned);
                        }
                        assert_eq!(assigned, processed_slots[child].unwrap());
                        if !added {
                            args.push((original_child_index, target_slots[assigned].1.clone()));
                            used_slots[assigned].1 += 1;
                            added = true;
                        }
                    }
                }

                if processed_slots[child].is_none() {
                    let group = partners[0].1;
                    let (assigned, used) = used_slots
                        .iter_mut()
                        .enumerate()
                        .find(|(position, (used, _))| !*used && target_slots[*position].2 == group)
                        .expect("target slot pool covers every contracted dummy");
                    args.push((original_child_index, target_slots[assigned].1.clone()));
                    *used = (true, 1);
                    processed_slots[child] = Some(assigned);
                    for &(partner, _) in partners {
                        processed_slots[partner] = Some(assigned);
                    }
                }
            }

            args.sort_by_key(|(position, _)| *position);
            let mut builder = FunctionBuilder::new(head);
            for (_, arg) in args {
                builder = builder.add_arg(arg);
            }
            builder.finish()
        }
        CanonGraphNode::Slot(atom) => atom
            .expect("encountered empty slot during canonical reconstruction")
            .0
            .to_owned(),
    }
}

/// Source leaves may only change the dummy slots supplied to the canonicalizer.
/// Keep the immutable source cache alive while publishing a separate output cache;
/// matching never rebuilds a function and uses written order only when the
/// source fact establishes it.
struct CanonicalLeafTemplates {
    source: LeafInterfaceCache,
    pool: AHashMap<Atom, Representation<LibraryRep>>,
    user_normalizers: bool,
}

#[derive(Debug, PartialEq, Eq)]
enum PortMatch {
    Unmatched,
    Matched(Vec<Atom>),
    Ambiguous,
}

#[derive(PartialEq, Eq, Hash)]
enum TemplateToken<'a> {
    Dummy(Representation<LibraryRep>, usize),
    Fun(Symbol, usize),
    Add(usize),
    Mul(usize),
    Pow,
    Literal(&'a [u8]),
    PortSeparator,
}

#[derive(Default)]
struct LeafBinding<'a, 'b> {
    mapped: AHashMap<&'a [u8], AtomView<'b>>,
    used: AHashSet<&'b [u8]>,
    inserted: Vec<(&'a [u8], &'b [u8])>,
}

impl<'a, 'b> LeafBinding<'a, 'b> {
    fn bind_slot(&mut self, source: AtomView<'a>, target: AtomView<'b>) -> bool {
        let source = source.get_data();
        if let Some(previous) = self.mapped.get(source) {
            return *previous == target;
        }
        if !self.used.insert(target.get_data()) {
            return false;
        }
        self.mapped.insert(source, target);
        self.inserted.push((source, target.get_data()));
        true
    }

    fn rollback(&mut self, checkpoint: usize) {
        for (source, target) in self.inserted.drain(checkpoint..) {
            self.mapped.remove(source);
            self.used.remove(target);
        }
    }

    fn mapped_ports<'c>(&'c self, ports: &'c [Atom]) -> impl Iterator<Item = AtomView<'c>> {
        ports.iter().map(|port| {
            self.mapped
                .get(port.as_view().get_data())
                .copied()
                .unwrap_or_else(|| port.as_view())
        })
    }
}

impl CanonicalLeafTemplates {
    fn new<'a>(
        proofs: &TensorProofs,
        dummies: impl IntoIterator<Item = &'a Atom>,
    ) -> Result<Self, TensorInferenceError> {
        let source = proofs.leaf_interfaces.read_cache().unwrap_or_default();
        let user_normalizers = source
            .lock()
            .expect("leaf interface cache is not poisoned")
            .keys()
            .any(|atom| {
                atom.get_all_symbols(true)
                    .into_iter()
                    .any(|head| !InterfaceInference::intrinsic_normalization_head(head))
            });
        let mut result = Self {
            source,
            pool: AHashMap::new(),
            user_normalizers,
        };
        for dummy in dummies {
            let slot = Slot::<LibraryRep, AbstractIndex>::try_from(dummy.as_view())
                .map_err(|error| TensorInferenceError::invalid(error.to_string()))?;
            result.add_slot(slot);
        }
        Ok(result)
    }

    fn add_slot(&mut self, slot: Slot<LibraryRep, AbstractIndex>) {
        for slot in [slot, slot.dual()] {
            self.pool.insert(slot.to_atom(), slot.rep());
        }
    }

    fn children(value: AtomView<'_>) -> Vec<AtomView<'_>> {
        match value {
            AtomView::Fun(function) => function.iter().collect(),
            AtomView::Add(sum) => sum.iter().collect(),
            AtomView::Mul(product) => product.iter().collect(),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                vec![base, exponent]
            }
            _ => Vec::new(),
        }
    }

    fn fingerprint(&self, value: AtomView<'_>) -> u64 {
        fn hash_node<'a>(
            templates: &CanonicalLeafTemplates,
            value: AtomView<'a>,
            labels: &mut AHashMap<&'a [u8], usize>,
            hash: &mut AHasher,
        ) {
            if let Some(rep) = templates.pool.get(value.get_data()) {
                0_u8.hash(hash);
                rep.hash(hash);
                let next = labels.len();
                labels.entry(value.get_data()).or_insert(next).hash(hash);
                return;
            }
            match value {
                AtomView::Fun(function) => {
                    1_u8.hash(hash);
                    function.get_symbol().hash(hash);
                }
                AtomView::Add(_) => 2_u8.hash(hash),
                AtomView::Mul(_) => 3_u8.hash(hash),
                AtomView::Pow(_) => 4_u8.hash(hash),
                _ => {
                    5_u8.hash(hash);
                    value.get_data().hash(hash);
                }
            }
            let children = CanonicalLeafTemplates::children(value);
            children.len().hash(hash);
            for child in children {
                hash_node(templates, child, labels, hash);
            }
        }
        let mut hash = AHasher::default();
        hash_node(self, value, &mut AHashMap::new(), &mut hash);
        hash.finish()
    }

    fn bind<'a, 'b>(
        &self,
        source: AtomView<'a>,
        target: AtomView<'b>,
        binding: &mut LeafBinding<'a, 'b>,
    ) -> bool {
        if let Some(rep) = self.pool.get(source.get_data()) {
            return self.pool.get(target.get_data()) == Some(rep)
                && binding.bind_slot(source, target);
        }
        let same_kind = match (source, target) {
            (AtomView::Fun(left), AtomView::Fun(right)) => left.get_symbol() == right.get_symbol(),
            (AtomView::Add(_), AtomView::Add(_))
            | (AtomView::Mul(_), AtomView::Mul(_))
            | (AtomView::Pow(_), AtomView::Pow(_)) => true,
            _ => return source == target,
        };
        let left = Self::children(source);
        let right = Self::children(target);
        same_kind
            && left.len() == right.len()
            && left
                .into_iter()
                .zip(right)
                .all(|(left, right)| self.bind(left, right, binding))
    }

    fn retain_output(
        &self,
        expression: &Atom,
        interface: &PartialStructure,
        proofs: &mut TensorProofs,
    ) -> Result<(), TensorInferenceError> {
        if self.user_normalizers {
            // The kernel can invoke user code while rebuilding an indexed leaf.
            // Observe that explicit user transformation once, without replaying it.
            let observed = SymbolicTensor::from_observed_parts(
                expression.clone(),
                interface.clone(),
                LeafInference::ObserveEncoded,
            );
            #[cfg(debug_assertions)]
            assert!(
                observed.is_ok(),
                "normalization callback contract violated in canonize: {observed:?}"
            );
            proofs.inherit_interfaces([&observed?.proofs]);
            return Ok(());
        }
        self.retain_matching(expression, proofs, true)
    }

    fn template_key<'a>(&self, value: AtomView<'a>, ports: &'a [Atom]) -> Vec<TemplateToken<'a>> {
        fn encode<'a>(
            templates: &CanonicalLeafTemplates,
            value: AtomView<'a>,
            labels: &mut AHashMap<&'a [u8], usize>,
            out: &mut Vec<TemplateToken<'a>>,
        ) {
            if let Some(&rep) = templates.pool.get(value.get_data()) {
                let next = labels.len();
                let label = *labels.entry(value.get_data()).or_insert(next);
                out.push(TemplateToken::Dummy(rep, label));
                return;
            }
            match value {
                AtomView::Fun(function) => {
                    out.push(TemplateToken::Fun(
                        function.get_symbol(),
                        function.get_nargs(),
                    ));
                    for child in function.iter() {
                        encode(templates, child, labels, out);
                    }
                }
                AtomView::Add(sum) => {
                    out.push(TemplateToken::Add(sum.get_nargs()));
                    for child in sum.iter() {
                        encode(templates, child, labels, out);
                    }
                }
                AtomView::Mul(product) => {
                    out.push(TemplateToken::Mul(product.get_nargs()));
                    for child in product.iter() {
                        encode(templates, child, labels, out);
                    }
                }
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    out.push(TemplateToken::Pow);
                    encode(templates, base, labels, out);
                    encode(templates, exponent, labels, out);
                }
                _ => out.push(TemplateToken::Literal(value.get_data())),
            }
        }
        let mut labels = AHashMap::new();
        let mut out = Vec::new();
        encode(self, value, &mut labels, &mut out);
        out.push(TemplateToken::PortSeparator);
        for port in ports {
            encode(self, port.as_view(), &mut labels, &mut out);
        }
        out
    }

    fn retain_matching(
        &self,
        expression: &Atom,
        proofs: &TensorProofs,
        require_all: bool,
    ) -> Result<(), TensorInferenceError> {
        let source_entries = {
            let source = self
                .source
                .lock()
                .expect("leaf interface cache is not poisoned");
            source
                .iter()
                .filter(|(_, (tensorial, _))| *tensorial)
                .map(|(atom, (_, ports))| (atom.clone(), ports.clone()))
                .collect::<Vec<_>>()
        };
        let mut candidates = AHashMap::<_, Vec<_>>::new();
        let mut permutable = AHashMap::<_, Vec<_>>::new();
        let mut seen_templates = AHashSet::new();
        for (atom, ports) in &source_entries {
            let AtomView::Fun(function) = atom.as_view() else {
                continue;
            };
            // Templates identical up to a representation-preserving bijection
            // on the dummy pool always yield identical `bind_ports` results.
            if !seen_templates.insert(self.template_key(atom.as_view(), ports)) {
                continue;
            }
            let head = function.get_symbol();
            if Self::has_argument_symmetry(head) {
                // Normalization can move a dummy across fixed arguments and
                // change the positional fingerprint.
                permutable.entry(head).or_default().push((function, ports));
            } else {
                candidates
                    .entry(self.fingerprint(atom.as_view()))
                    .or_default()
                    .push((function, ports));
            }
        }
        let target = proofs.parser_leaf_interfaces();
        let mut slots = SlotMatcher::default();
        let mut non_written = AHashMap::new();
        let mut underivable = AHashMap::new();
        let mut visited = AHashSet::new();
        let mut pending = vec![expression.as_view()];
        while let Some(value) = pending.pop() {
            if !visited.insert(value.get_data()) {
                continue;
            }
            let AtomView::Fun(function) = value else {
                pending.extend(Self::children(value));
                continue;
            };
            let head = function.get_symbol();
            if head.is_scalar() {
                continue;
            }
            let permutes = Self::has_argument_symmetry(head);
            let retained = target
                .lock()
                .expect("leaf interface cache is not poisoned")
                .get(value.get_data())
                .and_then(|(tensorial, ports)| tensorial.then(|| ports.clone()));
            let mut matched = if let Some(ports) = &retained {
                // Equal bytes do not pin movable dummies or rule out another
                // summand whose template maps to the same canonical bytes with
                // a conflicting non-written port order.
                let has_non_written = *non_written.entry(head).or_insert_with(|| {
                    source_entries.iter().any(|(atom, ports)| {
                        matches!(atom.as_view(), AtomView::Fun(template)
                            if template.get_symbol() == head
                                && !Self::follows_written_order(template, ports, &mut slots))
                    })
                });
                if !self.has_movable_port(ports) || !has_non_written {
                    continue;
                }
                self.bind_ports(function, function, ports, &mut slots)
            } else {
                PortMatch::Unmatched
            };
            if matched != PortMatch::Ambiguous {
                let templates = if permutes {
                    permutable.get(&head)
                } else {
                    candidates.get(&self.fingerprint(value))
                };
                for &(template, ports) in templates.into_iter().flatten() {
                    if template.get_symbol() != head {
                        continue;
                    }
                    match self.bind_ports(template, function, ports, &mut slots) {
                        PortMatch::Unmatched => {}
                        PortMatch::Matched(ports) => {
                            if let PortMatch::Matched(previous) = &matched
                                && previous != &ports
                            {
                                matched = PortMatch::Ambiguous;
                                break;
                            }
                            matched = PortMatch::Matched(ports);
                        }
                        PortMatch::Ambiguous => {
                            matched = PortMatch::Ambiguous;
                            break;
                        }
                    }
                }
            }
            match matched {
                PortMatch::Matched(ports) => {
                    if retained.as_ref() != Some(&ports) {
                        proofs.retain_leaf_ports(value, ports)?;
                    }
                    continue;
                }
                PortMatch::Ambiguous if require_all => {
                    return Err(TensorInferenceError::invalid(format!(
                        "constructor {value} has a declared port order ambiguous across canonicalized dummies"
                    )));
                }
                PortMatch::Unmatched => {
                    if slots.is_direct_constructor::<AbstractIndex>(function)
                        && !*underivable.entry(head).or_insert_with(|| {
                            source_entries.iter().any(|(atom, ports)| {
                                matches!(atom.as_view(), AtomView::Fun(template)
                                    if template.get_symbol() == head
                                        && !Self::is_syntactically_derivable(template, ports, &mut slots))
                            })
                        })
                    {
                        continue;
                    }
                    if require_all && composition::is_tensor_leaf_head(head) {
                        return Err(TensorInferenceError::invalid(format!(
                            "canonicalizer output leaf {value} has no retained source template"
                        )));
                    }
                }
                PortMatch::Ambiguous => {}
            }
            pending.extend(function.iter());
        }
        Ok(())
    }

    fn has_argument_symmetry(head: Symbol) -> bool {
        head.is_symmetric() || head.is_antisymmetric() || head.is_cyclesymmetric()
    }

    fn is_syntactically_derivable(
        function: FunView<'_>,
        ports: &[Atom],
        slots: &mut SlotMatcher,
    ) -> bool {
        slots
            .direct_constructor_ports::<AbstractIndex>(function)
            .is_some_and(|written| written.into_iter().eq(ports.iter().map(Atom::as_view)))
    }

    fn written_ports<'a>(
        function: FunView<'a>,
        slots: &mut SlotMatcher,
    ) -> impl Iterator<Item = AtomView<'a>> {
        function.iter().filter(move |&argument| {
            InterfaceInference::is_constructor_port::<AbstractIndex>(argument, slots)
        })
    }

    fn follows_written_order(
        function: FunView<'_>,
        ports: &[Atom],
        slots: &mut SlotMatcher,
    ) -> bool {
        Self::written_ports(function, slots).eq(ports.iter().map(Atom::as_view))
    }

    fn has_movable_port(&self, ports: &[Atom]) -> bool {
        ports.iter().any(|port| self.pool.contains_key(port))
    }

    /// Match one template. Check every symmetry-valid substitution when
    /// movable declared ports differ from the written order.
    fn bind_ports(
        &self,
        source: FunView<'_>,
        target: FunView<'_>,
        ports: &[Atom],
        slots: &mut SlotMatcher,
    ) -> PortMatch {
        if source.get_nargs() != target.get_nargs() {
            return PortMatch::Unmatched;
        }
        let permutes = Self::has_argument_symmetry(source.get_symbol());
        let written_order = permutes && Self::follows_written_order(source, ports, slots);
        let check_agreement = permutes && !written_order && self.has_movable_port(ports);
        let mut result: Option<Vec<Atom>> = None;
        let mut observe = |binding: &LeafBinding<'_, '_>| {
            if written_order {
                // Normalization can permute the arguments after relabelling.
                let ports = Self::written_ports(target, slots).map(|port| port.to_owned());
                return ControlFlow::Break(PortMatch::Matched(ports.collect()));
            }
            let mapped = binding.mapped_ports(ports);
            if !check_agreement {
                return ControlFlow::Break(PortMatch::Matched(
                    mapped.map(|port| port.to_owned()).collect(),
                ));
            }
            if let Some(previous) = &result {
                if mapped.ne(previous.iter().map(Atom::as_view)) {
                    return ControlFlow::Break(PortMatch::Ambiguous);
                }
            } else {
                result = Some(mapped.map(|port| port.to_owned()).collect());
            }
            ControlFlow::Continue(())
        };
        match self.visit_bindings(source, target, &mut observe) {
            ControlFlow::Break(matched) => matched,
            ControlFlow::Continue(()) => result.map_or(PortMatch::Unmatched, PortMatch::Matched),
        }
    }

    fn visit_bindings<'a, 'b>(
        &self,
        source: FunView<'a>,
        target: FunView<'b>,
        observe: &mut impl FnMut(&LeafBinding<'a, 'b>) -> ControlFlow<PortMatch>,
    ) -> ControlFlow<PortMatch> {
        let mut binding = LeafBinding::default();
        if self.bind(source.as_view(), target.as_view(), &mut binding) {
            observe(&binding)?;
        }
        binding.rollback(0);
        let head = source.get_symbol();
        if head.is_cyclesymmetric() {
            let targets = target.iter().collect::<Vec<_>>();
            for shift in 1..targets.len() {
                let rotated = targets[shift..].iter().chain(&targets[..shift]).copied();
                if source
                    .iter()
                    .zip(rotated)
                    .all(|(left, right)| self.bind(left, right, &mut binding))
                {
                    observe(&binding)?;
                }
                binding.rollback(0);
            }
        } else if head.is_symmetric() || head.is_antisymmetric() {
            let sources = source.iter().collect::<Vec<_>>();
            let targets = target.iter().collect::<Vec<_>>();
            self.bind_arguments(
                &sources,
                &targets,
                &mut vec![false; targets.len()],
                &mut binding,
                observe,
            )?;
        }
        ControlFlow::Continue(())
    }

    /// Bind each source argument to a distinct target argument, rolling back
    /// only the slot assignments introduced by the current branch.
    fn bind_arguments<'a, 'b>(
        &self,
        sources: &[AtomView<'a>],
        targets: &[AtomView<'b>],
        taken: &mut [bool],
        binding: &mut LeafBinding<'a, 'b>,
        observe: &mut impl FnMut(&LeafBinding<'a, 'b>) -> ControlFlow<PortMatch>,
    ) -> ControlFlow<PortMatch> {
        let Some((source, rest)) = sources.split_first() else {
            return observe(binding);
        };
        for (position, target) in targets.iter().enumerate() {
            if taken[position]
                || targets[..position]
                    .iter()
                    .zip(&taken[..position])
                    .any(|(earlier, taken)| !taken && earlier == target)
            {
                continue;
            }
            let checkpoint = binding.inserted.len();
            if self.bind(*source, *target, binding) {
                taken[position] = true;
                self.bind_arguments(rest, targets, taken, binding, observe)?;
                taken[position] = false;
            }
            binding.rollback(checkpoint);
        }
        ControlFlow::Continue(())
    }
}

impl TensorProofs {
    /// Carry constructor roles through the dummy permutations of a local
    /// identity. The identity supplies the slots it renamed and separately
    /// owns any builtin constructors it creates.
    pub(crate) fn retain_permuted_leaf_ports<'a>(
        &self,
        expression: &Atom,
        slots: impl IntoIterator<Item = &'a Atom>,
        output: &TensorProofs,
    ) -> Result<(), TensorInferenceError> {
        CanonicalLeafTemplates::new(self, slots)?.retain_matching(expression, output, false)
    }
}

const CYCLE_SYMMETRY_MARKER: usize = usize::MAX - 2;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct DetSymbol(Symbol);

impl Ord for DetSymbol {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.get_name().cmp(other.0.get_name())
    }
}

impl PartialOrd for DetSymbol {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct DetAtom<'a>(AtomView<'a>);

impl Ord for DetAtom<'_> {
    fn cmp(&self, other: &Self) -> Ordering {
        cmp_atom_deterministic(self.0, other.0)
    }
}

impl PartialOrd for DetAtom<'_> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct DetOwnedAtom(Atom);

impl Ord for DetOwnedAtom {
    fn cmp(&self, other: &Self) -> Ordering {
        cmp_atom_deterministic(self.0.as_view(), other.0.as_view())
    }
}

impl PartialOrd for DetOwnedAtom {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct DetRep(Representation<LibraryRep>);

impl Ord for DetRep {
    fn cmp(&self, other: &Self) -> Ordering {
        let left_sym = self.0.rep.symbol();
        let right_sym = other.0.rep.symbol();
        left_sym
            .get_name()
            .cmp(right_sym.get_name())
            .then_with(|| self.0.rep.is_dual().cmp(&other.0.rep.is_dual()))
            .then_with(|| cmp_dimension_deterministic(self.0.dim, other.0.dim))
    }
}

impl PartialOrd for DetRep {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

fn cmp_dimension_deterministic(left: Dimension, right: Dimension) -> Ordering {
    match (left, right) {
        (Dimension::Concrete(a), Dimension::Concrete(b)) => a.cmp(&b),
        (
            Dimension::Concrete(_),
            Dimension::Symbolic(_) | Dimension::Expr(_) | Dimension::Slice(_),
        ) => Ordering::Less,
        (
            Dimension::Symbolic(_) | Dimension::Expr(_) | Dimension::Slice(_),
            Dimension::Concrete(_),
        ) => Ordering::Greater,
        (Dimension::Symbolic(a), Dimension::Symbolic(b)) => a.get_name().cmp(b.get_name()),
        (Dimension::Symbolic(_), Dimension::Expr(_) | Dimension::Slice(_)) => Ordering::Less,
        (Dimension::Expr(_) | Dimension::Slice(_), Dimension::Symbolic(_)) => Ordering::Greater,
        (Dimension::Expr(_), Dimension::Slice(_)) => Ordering::Less,
        (Dimension::Slice(_), Dimension::Expr(_)) => Ordering::Greater,
        // The bounds of a slice are never slices themselves.
        (Dimension::Slice(a), Dimension::Slice(b)) => {
            cmp_dimension_deterministic(a.root(), b.root())
                .then_with(|| cmp_dimension_deterministic(a.offset(), b.offset()))
                .then_with(|| cmp_dimension_deterministic(a.len(), b.len()))
        }
        (Dimension::Expr(a), Dimension::Expr(b)) => {
            if a == b {
                Ordering::Equal
            } else {
                cmp_atom_deterministic(a.to_atom().as_view(), b.to_atom().as_view())
            }
        }
    }
}

fn atom_kind_rank(atom: AtomView<'_>) -> u8 {
    match atom {
        AtomView::Num(_) => 0,
        AtomView::Var(_) => 1,
        AtomView::Fun(_) => 2,
        AtomView::Pow(_) => 3,
        AtomView::Mul(_) => 4,
        AtomView::Add(_) => 5,
    }
}

fn cmp_atom_deterministic(left: AtomView<'_>, right: AtomView<'_>) -> Ordering {
    if left == right {
        return Ordering::Equal;
    }
    let rank_cmp = atom_kind_rank(left).cmp(&atom_kind_rank(right));
    if rank_cmp != Ordering::Equal {
        return rank_cmp;
    }
    match (left, right) {
        (AtomView::Num(_), AtomView::Num(_)) => left.cmp(&right),
        (AtomView::Var(a), AtomView::Var(b)) => {
            a.get_symbol().get_name().cmp(b.get_symbol().get_name())
        }
        (AtomView::Fun(a), AtomView::Fun(b)) => a
            .get_symbol()
            .get_name()
            .cmp(b.get_symbol().get_name())
            .then_with(|| a.get_nargs().cmp(&b.get_nargs()))
            .then_with(|| {
                for (la, rb) in a.iter().zip(b.iter()) {
                    let ord = cmp_atom_deterministic(la, rb);
                    if ord != Ordering::Equal {
                        return ord;
                    }
                }
                Ordering::Equal
            }),
        (AtomView::Pow(a), AtomView::Pow(b)) => {
            let (ab, ae) = a.get_base_exp();
            let (bb, be) = b.get_base_exp();
            cmp_atom_deterministic(ab, bb).then_with(|| cmp_atom_deterministic(ae, be))
        }
        (AtomView::Mul(a), AtomView::Mul(b)) => a.get_nargs().cmp(&b.get_nargs()).then_with(|| {
            let mut la: Vec<DetAtom<'_>> = a.iter().map(DetAtom).collect();
            let mut rb: Vec<DetAtom<'_>> = b.iter().map(DetAtom).collect();
            la.sort();
            rb.sort();
            la.cmp(&rb)
        }),
        (AtomView::Add(a), AtomView::Add(b)) => a.get_nargs().cmp(&b.get_nargs()).then_with(|| {
            let mut la: Vec<DetAtom<'_>> = a.iter().map(DetAtom).collect();
            let mut rb: Vec<DetAtom<'_>> = b.iter().map(DetAtom).collect();
            la.sort();
            rb.sort();
            la.cmp(&rb)
        }),
        _ => unreachable!("matching atom ranks share the same variant"),
    }
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct TensorColor {
    head: DetSymbol,
    arguments: Vec<DetOwnedAtom>,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum OddNodeKey {
    Product,
    Tensor(TensorColor),
    /// A nonlinear function, sum, or unresolved leaf, identified per occurrence.
    Opaque(NodeIndex),
    CycleStub,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum OddEdgeKey {
    Incidence,
    Cycle,
    Internal(DetRep),
    External(DetOwnedAtom),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum OddHedgeKey {
    Plain,
    CycleIncidence,
    Slot(usize, DetRep),
}

#[derive(Clone, Copy, Debug)]
struct OddHedge {
    visible: OddHedgeKey,
    written_pos: Option<usize>,
}

impl OddHedge {
    const PLAIN: Self = Self {
        visible: OddHedgeKey::Plain,
        written_pos: None,
    };
}

struct OddGraphBuilder {
    builder: HedgeGraphBuilder<OddEdgeKey, OddNodeKey, OddHedge>,
    next_hedge: usize,
    antisym_hedges: Vec<Vec<Hedge>>,
    has_antisym: bool,
}

impl OddGraphBuilder {
    fn new() -> Self {
        Self {
            builder: HedgeGraphBuilder::new(),
            next_hedge: 0,
            antisym_hedges: Vec::new(),
            has_antisym: false,
        }
    }

    fn add_node(&mut self, data: OddNodeKey) -> NodeIndex {
        self.builder.add_node(data)
    }

    fn add_edge(
        &mut self,
        source: NodeIndex,
        source_hedge: OddHedge,
        sink: NodeIndex,
        sink_hedge: OddHedge,
        edge: OddEdgeKey,
        orientation: Orientation,
    ) -> (Hedge, Hedge) {
        let h0 = Hedge(self.next_hedge);
        let h1 = Hedge(self.next_hedge + 1);
        self.next_hedge += 2;
        self.builder.add_edge(
            HedgeData {
                data: source_hedge,
                is_in_subgraph: false,
                node: source,
            },
            HedgeData {
                data: sink_hedge,
                is_in_subgraph: false,
                node: sink,
            },
            edge,
            orientation,
        );
        (h0, h1)
    }

    fn add_external_edge(&mut self, node: NodeIndex, hedge: OddHedge, edge: OddEdgeKey) -> Hedge {
        let h = Hedge(self.next_hedge);
        self.next_hedge += 1;
        self.builder.add_external_edge(
            HedgeData {
                data: hedge,
                is_in_subgraph: false,
                node,
            },
            edge,
            Orientation::Undirected,
            Flow::Source,
        );
        h
    }
}

#[derive(Clone, Copy)]
struct OddSlotEndpoint {
    node: NodeIndex,
    visible_pos: usize,
    rep: Representation<LibraryRep>,
    antisym_slot: Option<(usize, usize)>,
}

struct SlotCopies<Aind> {
    slot: LibrarySlot<Aind>,
    power_path: Vec<NodeIndex>,
    endpoints: Vec<OddSlotEndpoint>,
    wired: bool,
}

type SlotsByHedge<Aind> = BTreeMap<Hedge, SlotCopies<Aind>>;

#[cfg(test)]
thread_local! {
    static PROJECTED_SLOT_VISITS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Prune signed zeros on the already parsed network, without distributing sums.
///
/// Each mutation removes an operation/subtree, or replaces a nonzero tensor by
/// zero. Rebuild only the graph traversal after compacting node/hedge storage;
/// tensor syntax and interfaces are never parsed again. Nonlinear functions
/// and nonpositive powers retain their opaque boundary.
pub(super) fn remove_antisymmetric_zero_terms<Aind: AbsInd + ParseableAind>(
    network: &mut SymbolicNet<Aind>,
) -> bool {
    if !contains_antisymmetric_tensor(network) {
        return false;
    }
    let mut changed = false;
    loop {
        let tree: SimpleTraversalTree<ParentChildStore<()>> = network.graph.expr_tree().cast();
        let root = network.graph.graph.node_id(network.graph.head());
        if !prune_one(network, &tree, root) {
            return changed;
        }
        changed = true;
    }
}

fn is_zero<Aind: AbsInd>(network: &SymbolicNet<Aind>, node: NodeIndex) -> bool {
    match &network.graph.graph[node] {
        NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)) => {
            network.store.tensors[*index].expression.is_zero()
        }
        NetworkNode::Leaf(NetworkLeaf::Scalar(index)) => network.store.scalar_ref(*index).is_zero(),
        _ => false,
    }
}

fn prune_one<Aind: AbsInd + ParseableAind>(
    network: &mut SymbolicNet<Aind>,
    tree: &SimpleTraversalTree<ParentChildStore<()>>,
    node: NodeIndex,
) -> bool {
    if matches!(
        network.graph.graph[node],
        NetworkNode::Op(NetworkOp::Function(_) | NetworkOp::Power(..=0))
    ) || is_zero(network, node)
    {
        return false;
    }
    let children = tree
        .iter_children(node, network.graph.graph.as_ref())
        .collect::<Vec<_>>();
    for child in &children {
        if prune_one(network, tree, *child) {
            return true;
        }
    }
    let zeros = children
        .iter()
        .filter(|child| is_zero(network, **child))
        .count();
    match network.graph.graph[node] {
        NetworkNode::Op(NetworkOp::Sum) if zeros != 0 => {
            if zeros == children.len() {
                replace_with_zero(network, tree, node);
            } else {
                // A zero child has already become a leaf. Remove both halves
                // of its head and Sum-input slots, leaving the Sum output and
                // every surviving arm's incidence unchanged.
                let mut removed: SuBitGraph = network.graph.graph.empty_subgraph();
                for child in children.iter().filter(|child| is_zero(network, **child)) {
                    for hedge in network.graph.graph.iter_crown(*child) {
                        removed.add(hedge);
                        removed.add(network.graph.graph.inv(hedge));
                    }
                }
                network.graph.delete(&removed);
            }
            return true;
        }
        NetworkNode::Op(NetworkOp::Sum) if children.len() == 1 => {
            return remove_singleton_sum(network, tree, node, children[0]);
        }
        NetworkNode::Op(NetworkOp::Product | NetworkOp::Neg | NetworkOp::Power(1..))
            if zeros != 0 =>
        {
            replace_with_zero(network, tree, node);
            return true;
        }
        _ => {}
    }
    if has_odd_automorphism(network, tree, node) {
        replace_with_zero(network, tree, node);
        return true;
    }
    false
}

fn replace_with_zero<Aind: AbsInd>(
    network: &mut SymbolicNet<Aind>,
    tree: &SimpleTraversalTree<ParentChildStore<()>>,
    root: NodeIndex,
) {
    let nodes = tree
        .iter_preorder_tree_nodes(network.graph.graph.as_ref(), root)
        .collect::<Vec<_>>();
    let inside = nodes
        .iter()
        .copied()
        .collect::<std::collections::BTreeSet<_>>();
    let mut boundary = Vec::new();
    for node in &nodes {
        for hedge in network.graph.graph.iter_crown(*node) {
            let NetworkEdge::Slot(edge_slot) = network.graph.graph[[&hedge]] else {
                continue;
            };
            let other = network.graph.graph.inv(hedge);
            if other != hedge && inside.contains(&network.graph.graph.node_id(other)) {
                continue;
            }
            // Sewing a dual pair can retain the opposite endpoint's descriptor.
            // Recover this endpoint from its already established storage axis.
            let slot = match &network.graph.graph[*node] {
                NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)) => network.store.tensors[*index]
                    .structure
                    .external_structure_iter()
                    .nth(usize::from(network.graph.slot_order[hedge.0]))
                    .expect("a parsed tensor endpoint has a storage axis"),
                NetworkNode::Op(NetworkOp::Sum) => {
                    // A Sum output forwards each arm's identical interface.
                    // Its input seam still carries that descriptor even when
                    // an outer product retained the dual output descriptor.
                    network
                        .graph
                        .graph
                        .iter_crown(*node)
                        .find_map(|input| {
                            let NetworkEdge::Slot(slot) = network.graph.graph[[&input]] else {
                                return None;
                            };
                            let other = network.graph.graph.inv(input);
                            (other != input
                                && inside.contains(&network.graph.graph.node_id(other))
                                && (slot == edge_slot || slot.matches(&edge_slot)))
                            .then_some(slot)
                        })
                        .expect("a parsed Sum output has a matching input port")
                }
                _ => edge_slot,
            };
            boundary.push((hedge, slot));
        }
    }
    let layout = OrderedStructure::new(boundary.iter().map(|(_, slot)| *slot).collect());
    let slots = layout.canonical().external_structure();
    for (position, slot) in slots.iter().enumerate() {
        let found = boundary
            .iter()
            .position(|(_, current)| current == slot)
            .expect("the canonical zero interface permutes its boundary ports");
        let (hedge, _) = boundary.remove(found);
        network.graph.slot_order[hedge.0] =
            u8::try_from(position).expect("parsed slot position fits u8");
    }
    let index = network.store.tensors.len();
    let node = network.graph.identify_nodes_without_self_edges(
        &nodes,
        NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)),
    );
    // Identification intentionally preserves pre-existing self loops. A zero
    // replacement has already consumed those internal contractions, so remove
    // their paired ports too.
    let mut internal: SuBitGraph = network.graph.graph.empty_subgraph();
    for hedge in network.graph.graph.iter_crown(node) {
        let other = network.graph.graph.inv(hedge);
        if other != hedge && network.graph.graph.node_id(other) == node {
            internal.add(hedge);
        }
    }
    network.graph.delete(&internal);
    // Keep the proven boundary until the existing execution owner consumes it;
    // deleting an open zero's ports here would corrupt the enclosing Sum.
    network.store.tensors.push(SymbolicTensor {
        work: Default::default(),
        proofs: Default::default(),
        expression: Atom::zero(),
        structure: layout.into_canonical(),
        is_metric: false,
        is_composite: true,
    });
}

fn remove_singleton_sum<Aind: AbsInd>(
    network: &mut SymbolicNet<Aind>,
    tree: &SimpleTraversalTree<ParentChildStore<()>>,
    node: NodeIndex,
    child: NodeIndex,
) -> bool {
    let descendants = tree
        .iter_preorder_tree_nodes(network.graph.graph.as_ref(), child)
        .collect::<std::collections::BTreeSet<_>>();
    let crown = network.graph.graph.iter_crown(node).collect::<Vec<_>>();
    let mut seams = Vec::new();
    for input in &crown {
        let inside = network.graph.graph.inv(*input);
        if inside == *input || !descendants.contains(&network.graph.graph.node_id(inside)) {
            continue;
        }
        let input_data = network.graph.graph[[input]];
        let Some(output) = crown.iter().copied().find(|output| {
            let outside = network.graph.graph.inv(*output);
            let same_port = match (network.graph.graph[[output]], input_data) {
                (NetworkEdge::Head, NetworkEdge::Head) => true,
                (NetworkEdge::Slot(output), NetworkEdge::Slot(input)) => {
                    output == input || output.matches(&input)
                }
                _ => false,
            };
            same_port
                && (outside == *output
                    || !descendants.contains(&network.graph.graph.node_id(outside)))
        }) else {
            return false;
        };
        seams.push((output, *input));
    }
    if seams.len() * 2 != crown.len() {
        return false;
    }
    // Bypass the existing Sum seams, retaining the outside edge's descriptor
    // and orientation. No tensor storage axis or source logical witness moves.
    for (output, input) in seams {
        let outside = network.graph.graph.inv(output);
        let inside = network.graph.graph.inv(input);
        let input_data = network
            .graph
            .graph
            .get_edge_data_full(input)
            .map(|data| *data);
        network
            .graph
            .graph
            .split_edge(input, input_data)
            .expect("Sum input is paired");
        if outside != output {
            let output_data = network
                .graph
                .graph
                .get_edge_data_full(output)
                .map(|data| *data);
            network
                .graph
                .graph
                .split_edge(output, output_data)
                .expect("Sum output is paired");
            network
                .graph
                .graph
                .connect_identities(outside, inside, |flow, data, _, _| (flow, data));
        }
    }
    let mut removed: SuBitGraph = network.graph.graph.empty_subgraph();
    for hedge in crown {
        removed.add(hedge);
    }
    network.graph.delete(&removed);
    true
}

fn contains_antisymmetric_tensor<Aind: AbsInd>(network: &SymbolicNet<Aind>) -> bool {
    network.graph.graph.iter_nodes().any(|(_, _, node)| {
        let NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)) = node else {
            return false;
        };
        network.store.tensors[*index]
            .name()
            .is_some_and(|head| head.is_antisymmetric())
    })
}

fn has_odd_automorphism<Aind: AbsInd + ParseableAind>(
    network: &SymbolicNet<Aind>,
    tree: &SimpleTraversalTree<ParentChildStore<()>>,
    root: NodeIndex,
) -> bool {
    let Some((graph, antisym_hedges)) = project_network(network, tree, root) else {
        return false;
    };
    // The antisymmetry sign is a homomorphism Aut(G) -> {+1, -1}, so an odd
    // automorphism exists iff at least one generator of Linnet's automorphism
    // group is odd.
    let canon = graph.canonize_by(|node| node, |edge| edge, |hedge| hedge.visible);
    canon.generators().any(|generator| {
        let mut odd = false;
        for hedges in &antisym_hedges {
            let perm: Vec<usize> = hedges
                .iter()
                .map(|&hedge| {
                    graph[generator.hedge(hedge)]
                        .written_pos
                        .expect("an automorphism preserves antisymmetric tensor slot hedges")
                })
                .collect();
            odd ^= Permutation::from_map(perm).sign() < 0;
        }
        odd
    })
}

type OddProjection = (
    HedgeGraph<OddEdgeKey, OddNodeKey, OddHedge>,
    Vec<Vec<Hedge>>,
);

fn project_network<Aind: AbsInd + ParseableAind>(
    network: &SymbolicNet<Aind>,
    tree: &SimpleTraversalTree<ParentChildStore<()>>,
    root: NodeIndex,
) -> Option<OddProjection> {
    let mut graph = OddGraphBuilder::new();
    let mut slot_copies = BTreeMap::new();
    project_expression(network, tree, root, &mut graph, &mut slot_copies)?;
    // An antisymmetric tensor elsewhere in the network cannot make this
    // projected region vanish. Avoid wiring an unrelated region's slots.
    if !graph.has_antisym {
        return None;
    }
    connect_slots(network, &mut graph, &mut slot_copies)?;
    let antisym_hedges = graph.antisym_hedges;
    let built: HedgeGraph<OddEdgeKey, OddNodeKey, OddHedge> = graph.builder.build();
    Some((built, antisym_hedges))
}

fn project_expression<Aind: AbsInd + ParseableAind>(
    network: &SymbolicNet<Aind>,
    tree: &SimpleTraversalTree<ParentChildStore<()>>,
    node: NodeIndex,
    graph: &mut OddGraphBuilder,
    slot_copies: &mut SlotsByHedge<Aind>,
) -> Option<NodeIndex> {
    match &network.graph.graph[node] {
        NetworkNode::Op(NetworkOp::Product) => {
            let header = graph.add_node(OddNodeKey::Product);
            for child in tree.iter_children(node, network.graph.graph.as_ref()) {
                let child = project_expression(network, tree, child, graph, slot_copies)?;
                add_incidence(graph, header, child);
            }
            Some(header)
        }
        NetworkNode::Op(NetworkOp::Power(power)) if *power > 0 => {
            let child = tree
                .iter_children(node, network.graph.graph.as_ref())
                .next()?;
            let header = graph.add_node(OddNodeKey::Product);
            for _ in 0..*power {
                let copy = project_expression(network, tree, child, graph, slot_copies)?;
                add_incidence(graph, header, copy);
            }
            Some(header)
        }
        NetworkNode::Op(NetworkOp::Function(_)) => Some(graph.add_node(OddNodeKey::Opaque(node))),
        NetworkNode::Op(NetworkOp::Neg) => {
            let child = tree
                .iter_children(node, network.graph.graph.as_ref())
                .next()?;
            project_expression(network, tree, child, graph, slot_copies)
        }
        // Sums stay factorized, and function arguments stay opaque. An
        // automorphism confined to one summand does not multiply its parent,
        // but independent factors remain analyzable.
        NetworkNode::Op(NetworkOp::Sum) => Some(graph.add_node(OddNodeKey::Opaque(node))),
        NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)) => add_tensor(
            network,
            node,
            &network.store.tensors[*index],
            tree,
            graph,
            slot_copies,
        ),
        NetworkNode::Leaf(_) => Some(graph.add_node(OddNodeKey::Opaque(node))),
        NetworkNode::Op(NetworkOp::Power(_)) => None,
    }
}

fn add_tensor<Aind: AbsInd + ParseableAind>(
    network: &SymbolicNet<Aind>,
    network_node: NodeIndex,
    tensor: &SymbolicTensor<OrderedStructure<LibraryRep, Aind>>,
    tree: &SimpleTraversalTree<ParentChildStore<()>>,
    graph: &mut OddGraphBuilder,
    slot_copies: &mut SlotsByHedge<Aind>,
) -> Option<NodeIndex> {
    let slots = tensor
        .structure
        .external_structure_iter()
        .collect::<Vec<_>>();
    let color = tensor_color(tensor, &slots)?;
    let head = color.head.0;
    let is_antisym = head.is_antisymmetric();
    let is_cyclic = head.is_cyclesymmetric() && slots.len() > 2;
    let unordered = head.is_symmetric() || is_antisym || head.is_cyclesymmetric();
    let header = graph.add_node(OddNodeKey::Tensor(color));
    let mut network_slots = network
        .graph
        .graph
        .iter_crown(network_node)
        .filter(|hedge| matches!(network.graph.graph[[hedge]], NetworkEdge::Slot(_)))
        .collect::<Vec<_>>();
    network_slots.sort_unstable_by_key(|hedge| network.graph.slot_order[hedge.0]);
    if network_slots.len() != slots.len() {
        return None;
    }
    let power_path = tree
        .ancestor_iter_node(network_node, network.graph.graph.as_ref())
        .skip(1)
        .filter(|ancestor| {
            matches!(
                network.graph.graph[*ancestor],
                NetworkNode::Op(NetworkOp::Power(1..))
            )
        })
        .collect::<Vec<_>>();

    let antisym_index = if is_antisym {
        graph.has_antisym = true;
        let idx = graph.antisym_hedges.len();
        graph.antisym_hedges.push(vec![Hedge(0); slots.len()]);
        Some(idx)
    } else {
        None
    };

    let mut cycle_stubs = Vec::with_capacity(if is_cyclic { slots.len() } else { 0 });
    for (position, (slot, network_slot)) in slots.iter().copied().zip(network_slots).enumerate() {
        let (attach_node, visible_pos, antisym_slot) = if is_cyclic {
            let stub = graph.add_node(OddNodeKey::CycleStub);
            let (header_hedge, _) = graph.add_edge(
                header,
                OddHedge {
                    visible: OddHedgeKey::CycleIncidence,
                    written_pos: is_antisym.then_some(position),
                },
                stub,
                OddHedge::PLAIN,
                OddEdgeKey::Incidence,
                Orientation::Default,
            );
            if let Some(idx) = antisym_index {
                graph.antisym_hedges[idx][position] = header_hedge;
            }
            cycle_stubs.push(stub);
            (stub, 0, None)
        } else {
            (
                header,
                if unordered { 0 } else { position },
                antisym_index.map(|idx| (idx, position)),
            )
        };
        slot_copies
            .entry(network_slot)
            .or_insert_with(|| SlotCopies {
                slot,
                power_path: power_path.clone(),
                endpoints: Vec::new(),
                wired: false,
            })
            .endpoints
            .push(OddSlotEndpoint {
                node: attach_node,
                visible_pos,
                rep: slot.rep(),
                antisym_slot,
            });
    }

    if is_cyclic {
        for (&left, &right) in cycle_stubs
            .iter()
            .zip(cycle_stubs.iter().cycle().skip(1))
            .take(cycle_stubs.len())
        {
            graph.add_edge(
                left,
                OddHedge::PLAIN,
                right,
                OddHedge::PLAIN,
                OddEdgeKey::Cycle,
                Orientation::Default,
            );
        }
    }
    Some(header)
}

fn tensor_color<Aind: AbsInd + ParseableAind>(
    tensor: &SymbolicTensor<OrderedStructure<LibraryRep, Aind>>,
    slots: &[LibrarySlot<Aind>],
) -> Option<TensorColor> {
    let AtomView::Fun(function) = tensor.expression.as_view() else {
        return None;
    };
    let mut slot_atoms = slots
        .iter()
        .map(IsAbstractSlot::to_atom)
        .collect::<Vec<_>>();
    let mut arguments = Vec::new();
    for argument in function.iter() {
        if let Some(position) = slot_atoms
            .iter()
            .position(|slot| slot.as_view() == argument)
        {
            let _ = slot_atoms.swap_remove(position);
        } else {
            arguments.push(DetOwnedAtom(argument.to_owned()));
        }
    }
    if !slot_atoms.is_empty() {
        return None;
    }

    Some(TensorColor {
        head: DetSymbol(function.get_symbol()),
        arguments,
    })
}

fn add_incidence(graph: &mut OddGraphBuilder, parent: NodeIndex, child: NodeIndex) {
    graph.add_edge(
        parent,
        OddHedge::PLAIN,
        child,
        OddHedge::PLAIN,
        OddEdgeKey::Incidence,
        Orientation::Default,
    );
}

fn connect_slots<Aind: AbsInd + ParseableAind>(
    network: &SymbolicNet<Aind>,
    graph: &mut OddGraphBuilder,
    slot_copies: &mut SlotsByHedge<Aind>,
) -> Option<()> {
    // Projected tensor ports already identify every relevant network edge.
    // Visiting the whole network for each small region repeats unrelated sums
    // and opaque leaves. Keep the stored source/sink orientation, including an
    // edge whose only projected endpoint is its sink.
    let hedges: Vec<Hedge> = slot_copies.keys().copied().collect();
    for hedge in hedges {
        #[cfg(test)]
        PROJECTED_SLOT_VISITS.with(|visits| visits.set(visits.get() + 1));
        let HedgePair::Paired { source, sink } = network.graph.graph.hedge_pair(hedge) else {
            continue;
        };
        if hedge == sink && slot_copies.contains_key(&source) {
            continue;
        }
        let NetworkEdge::Slot(slot) = network.graph.graph[[&source]] else {
            continue;
        };
        let group = DetRep(if slot.rep_name().is_dual() {
            slot.rep().dual()
        } else {
            slot.rep()
        });

        let has_source = slot_copies.contains_key(&source);
        let has_sink = slot_copies.contains_key(&sink);
        match (has_source, has_sink) {
            (true, true) => {
                let (src_eps, dst_eps) = {
                    let src = &slot_copies[&source];
                    let dst = &slot_copies[&sink];
                    if src.endpoints.len() != dst.endpoints.len()
                        || (src.endpoints.len() != 1 && src.power_path != dst.power_path)
                    {
                        return None;
                    }
                    (src.endpoints.clone(), dst.endpoints.clone())
                };
                for (src_ep, dst_ep) in src_eps.into_iter().zip(dst_eps) {
                    connect_odd_pair(graph, src_ep, dst_ep, group);
                }
                slot_copies.get_mut(&source).unwrap().wired = true;
                slot_copies.get_mut(&sink).unwrap().wired = true;
            }
            (true, false) if is_power_node(network, sink) => {
                let copies = slot_copies.get_mut(&source).unwrap();
                let [left, right] = copies.endpoints.as_slice() else {
                    return None;
                };
                connect_odd_pair(graph, *left, *right, group);
                copies.wired = true;
            }
            (false, true) if is_power_node(network, source) => {
                let copies = slot_copies.get_mut(&sink).unwrap();
                let [left, right] = copies.endpoints.as_slice() else {
                    return None;
                };
                connect_odd_pair(graph, *left, *right, group);
                copies.wired = true;
            }
            // An opaque subtree can own the other endpoint. Keeping this
            // endpoint fixed as external is conservative and still permits
            // independent factors.
            (true, false) | (false, true) | (false, false) => {}
        }
    }
    if slot_copies.iter().any(|(hedge, copies)| {
        copies.endpoints.len() != 1 && network.graph.graph.as_ref().is_identity(*hedge)
    }) {
        return None;
    }
    for copies in slot_copies.values() {
        if copies.wired {
            continue;
        }
        let external_key = OddEdgeKey::External(DetOwnedAtom(copies.slot.to_atom()));
        for &ep in &copies.endpoints {
            let h = graph.add_external_edge(
                ep.node,
                OddHedge {
                    visible: OddHedgeKey::Slot(ep.visible_pos, DetRep(ep.rep)),
                    written_pos: ep.antisym_slot.map(|(_, pos)| pos),
                },
                external_key.clone(),
            );
            if let Some((idx, pos)) = ep.antisym_slot {
                graph.antisym_hedges[idx][pos] = h;
            }
        }
    }
    Some(())
}

fn is_power_node<Aind: AbsInd>(network: &SymbolicNet<Aind>, hedge: Hedge) -> bool {
    matches!(
        network.graph.graph[network.graph.graph.node_id(hedge)],
        NetworkNode::Op(NetworkOp::Power(_))
    )
}

fn connect_odd_pair(
    graph: &mut OddGraphBuilder,
    source: OddSlotEndpoint,
    sink: OddSlotEndpoint,
    group: DetRep,
) {
    let (h_src, h_dst) = graph.add_edge(
        source.node,
        OddHedge {
            visible: OddHedgeKey::Slot(source.visible_pos, DetRep(source.rep)),
            written_pos: source.antisym_slot.map(|(_, pos)| pos),
        },
        sink.node,
        OddHedge {
            visible: OddHedgeKey::Slot(sink.visible_pos, DetRep(sink.rep)),
            written_pos: sink.antisym_slot.map(|(_, pos)| pos),
        },
        OddEdgeKey::Internal(group),
        Orientation::Undirected,
    );
    if let Some((idx, pos)) = source.antisym_slot {
        graph.antisym_hedges[idx][pos] = h_src;
    }
    if let Some((idx, pos)) = sink.antisym_slot {
        graph.antisym_hedges[idx][pos] = h_dst;
    }
}

#[cfg(test)]
mod typed_tests {
    use super::*;
    use crate::tensor::SymbolicNetParse;
    use crate::tensor::inference::tests::{INFERENCE_CALLS, INFERENCE_VISITS};
    use crate::test_support;
    use spenso::network::parsing::ParseSettings;
    use spenso::structure::partial::{PartialIndex, PartialStructureExt};
    use spenso::structure::representation::Minkowski;
    use spenso::{tensor_symbol, vector_symbol};
    use std::collections::HashMap;
    use std::sync::Arc;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use symbolica::atom::{AtomCore, FunctionBuilder};
    use symbolica::{function, symbol};

    #[test]
    fn signed_zero_projection_visits_only_incident_slots() {
        crate::test_support::test_initialize();
        let rep = LibraryRep::from(Minkowski {}).new_rep(4);
        let [a, b, c] = [86401, 86402, 86403].map(|index| {
            rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(index))
                .to_atom()
        });
        let cycle = spenso::antisym!(a.clone(), b.clone())
            * spenso::antisym!(b, c.clone())
            * spenso::antisym!(c, a);

        for size in [0, 128] {
            let spectator = if size == 0 {
                Atom::one()
            } else {
                Atom::sum((0..size).map(|i| {
                    let slot = rep
                        .slot::<AbstractIndex, _>(AbstractIndex::Normal(86500 + i))
                        .to_atom();
                    spenso::tensor!(signed_projection_spectator_left, slot.clone())
                        * spenso::tensor!(signed_projection_spectator_right, slot)
                }))
            };
            let expression = &cycle * spectator;
            let network = expression
                .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
                .unwrap();
            if size != 0 {
                assert!(network.graph.graph.iter_edges().count() > 2 * size);
            }
            let tree = network.graph.expr_tree().cast();
            let root = network.graph.graph.node_id(network.graph.head());
            PROJECTED_SLOT_VISITS.with(|visits| visits.set(0));
            assert!(has_odd_automorphism(&network, &tree, root));
            // The closed three-cycle has six tensor ports. None of the
            // hundreds of edges inside the opaque spectator is revisited.
            assert_eq!(PROJECTED_SLOT_VISITS.with(|visits| visits.get()), 6);
        }
    }

    #[test]
    fn projection_without_antisymmetric_tensors_skips_slot_connections() {
        crate::test_support::test_initialize();
        let a = spenso::mink!(4, signed_projection_plain_a);
        let b = spenso::mink!(4, signed_projection_plain_b);
        let expression =
            spenso::sym!(a.clone(), b.clone()) * spenso::tensor!(signed_projection_plain, a, b);
        let network = expression
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        let tree = network.graph.expr_tree().cast();
        let root = network.graph.graph.node_id(network.graph.head());
        PROJECTED_SLOT_VISITS.with(|visits| visits.set(0));
        assert!(!has_odd_automorphism(&network, &tree, root));
        assert_eq!(PROJECTED_SLOT_VISITS.with(|visits| visits.get()), 0);
    }

    #[test]
    fn incident_slot_projection_keeps_opaque_sum_endpoints_external() {
        crate::test_support::test_initialize();
        let a = spenso::lor!(4, signed_projection_opaque_a);
        let b = spenso::lor!(4, signed_projection_opaque_b);
        let sum = spenso::sym!(spenso::dind!(a.clone()), spenso::dind!(b.clone()))
            + spenso::tensor!(
                signed_projection_opaque_ordered,
                spenso::dind!(a.clone()),
                spenso::dind!(b.clone())
            );
        let expression = spenso::antisym!(a, b) * &sum;
        let mut network = expression
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        // The symmetric arm would vanish after distribution, but the ordered
        // arm can have a nonzero antisymmetric part. An opaque sum must not
        // identify its parent's distinct boundary ports with internal slots.
        assert!(!remove_antisymmetric_zero_terms(&mut network));
        let canonical = expression
            .canonize::<AbstractIndex>(AbstractIndex::Dummy)
            .unwrap();
        assert!(!canonical.is_zero());
        assert!(matches!(canonical.as_view(), AtomView::Mul(product)
            if product.iter().any(|factor| matches!(factor, AtomView::Add(_)))));
        assert!(
            canonical
                .list_dangling::<AbstractIndex>()
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn typed_canonize_keeps_data_of_opaque_untagged_calls() {
        crate::test_support::test_initialize();
        let rep = LibraryRep::from(spenso::structure::representation::Euclidean {}).new_rep(2);
        let slot = |index: AbstractIndex| rep.slot::<AbstractIndex, _>(index).to_atom();
        let [i, j] = [87_101, 87_102].map(|index| slot(AbstractIndex::Normal(index)));
        let [d0, d1] = [0, 1].map(|index| slot(AbstractIndex::Dummy(index)));
        let call =
            |head: Symbol, argument: &Atom| FunctionBuilder::new(head).add_arg(argument).finish();
        let [u0, u1, w] = ["u0", "u1", "w"].map(|name| symbol!(&format!("typed_opaque_{name}")));
        let [p, q, r] = ["p", "q", "r"].map(|name| {
            spenso::network::tags::SPENSO_TAG
                .rank_one_tensor_symbol(&format!("typed_opaque_{name}"))
        });
        let x = Atom::var(symbol!("typed_opaque_x"));
        // Untagged calls are opaque scalars: the names inside are data. They
        // stay verbatim, they never pair with a tagged index, and tagged pairs
        // are still relabelled.
        let cases = [
            (call(u0, &i) * call(u1, &i), call(u0, &i) * call(u1, &i)),
            (
                call(u0, &i).pow(Atom::num(2)),
                call(u0, &i).pow(Atom::num(2)),
            ),
            (
                (&x + call(u0, &call(p, &i)) * call(u1, &call(q, &i))) * call(p, &j) * call(q, &j),
                (&x + call(u0, &call(p, &i)) * call(u1, &call(q, &i)))
                    * call(p, &d0)
                    * call(q, &d0),
            ),
            (
                call(w, &call(p, &i)) * call(q, &j) * call(r, &j),
                call(w, &call(p, &i)) * call(q, &d0) * call(r, &d0),
            ),
            // The free index `i` of `q(i)` must not pair with the data `i`.
            (
                call(w, &call(p, &i)) * call(q, &i),
                call(w, &call(p, &i)) * call(q, &i),
            ),
            (
                call(w, &call(p, &i)) * call(q, &i) * call(p, &j) * call(r, &j),
                call(w, &call(p, &i)) * call(q, &i) * call(p, &d0) * call(r, &d0),
            ),
        ];
        let _ = &d1;
        // Several opaque calls in inputs that differ only by tagged dummy
        // names canonicalize identically: placeholders follow the literals.
        let k = slot(AbstractIndex::Normal(87_103));
        let pair = |index: &Atom| {
            call(w, &call(p, &i)) * call(u0, &call(q, &i)) * call(p, index) * call(r, index)
                + call(u1, &call(r, &i)) * call(q, index) * call(r, index)
        };
        assert_eq!(
            SymbolicTensor::infer(pair(&j)).unwrap().canonize().unwrap(),
            SymbolicTensor::infer(pair(&k)).unwrap().canonize().unwrap()
        );
        for (source, expected) in cases {
            let typed = SymbolicTensor::infer(source.clone()).unwrap();
            let canonical = typed.canonize().unwrap();
            assert_eq!(canonical.expression(), &expected, "{source}");
            assert_eq!(canonical.structure(), typed.structure(), "{source}");
            assert_eq!(canonical.canonize().unwrap(), canonical, "{source}");
            // No placeholder escapes into the result.
            assert!(
                !canonical
                    .expression()
                    .get_all_symbols(true)
                    .iter()
                    .any(|symbol| symbol.get_name().contains("canonical_opaque")),
                "{source}"
            );
        }
    }

    #[test]
    fn typed_canonize_preserves_open_color_duality() {
        crate::test_support::test_initialize();
        let rep = LibraryRep::from(crate::representations::ColorFundamental {}).new_rep(3);
        let slots = [87001, 87002, 87003, 87004]
            .map(|index| rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(index)));
        let direct = SymbolicTensor::infer(
            spenso::g!(slots[0].to_atom(), slots[1].dual().to_atom())
                * spenso::g!(slots[2].to_atom(), slots[3].dual().to_atom()),
        )
        .unwrap();
        let crossed = SymbolicTensor::infer(
            spenso::g!(slots[0].to_atom(), slots[3].dual().to_atom())
                * spenso::g!(slots[2].to_atom(), slots[1].dual().to_atom()),
        )
        .unwrap();
        for source in [&direct, &crossed] {
            let result = source.canonize().unwrap();
            assert_eq!(result.structure(), source.structure());
            assert_eq!(result.expression(), source.expression());
            assert_eq!(result.canonize().unwrap(), result);
        }
        assert_ne!(
            direct.canonize().unwrap().expression(),
            crossed.canonize().unwrap().expression()
        );
    }

    #[test]
    fn typed_canonize_keeps_dual_endpoints_when_relabeling_color_dummies() {
        crate::test_support::test_initialize();
        let fundamental = LibraryRep::from(crate::representations::ColorFundamental {}).new_rep(3);
        let adjoint = LibraryRep::from(crate::representations::ColorAdjoint {}).new_rep(8);
        let left = fundamental.slot::<AbstractIndex, _>(AbstractIndex::Normal(87101));
        let right = fundamental
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(87102))
            .dual();
        let mut canonical = None;
        for label in [87103, 87104] {
            let a = adjoint.slot::<AbstractIndex, _>(AbstractIndex::Normal(label));
            let internal = fundamental.slot::<AbstractIndex, _>(AbstractIndex::Normal(label));
            let source = SymbolicTensor::infer(
                crate::color_t!(a.to_atom(), left.to_atom(), internal.dual().to_atom())
                    * crate::color_t!(a.to_atom(), internal.to_atom(), right.to_atom()),
            )
            .unwrap();
            let result = source.canonize().unwrap();
            assert_eq!(result.structure(), source.structure());
            assert_eq!(result.canonize().unwrap(), result);
            if let Some(expected) = &canonical {
                assert_eq!(result.expression(), expected);
            }
            canonical = Some(result.expression().clone());
        }
    }

    #[test]
    fn canonical_generic_leaves_retain_raw_ports_without_inference() {
        test_support::test_initialize();
        let rep = LibraryRep::from(Minkowski {}).new_rep(4);
        let [a, b, internal] = [86111, 86112, 86113].map(|index| {
            rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(index))
                .to_atom()
        });
        let expression = function!(
            tensor_symbol!("canonical_generic_loop"),
            &b,
            &internal,
            &a,
            &internal
        );
        let expected = expression
            .canonize::<AbstractIndex>(AbstractIndex::Dummy)
            .unwrap();
        let expected_execution = expected
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap()
            .simple_execute::<()>()
            .unwrap();
        let source = SymbolicTensor::infer(expression).unwrap();
        let source_leaves = source.admitted_leaf_interfaces().lock().unwrap().clone();
        INFERENCE_CALLS.with(|count| count.set(0));
        INFERENCE_VISITS.with(|count| count.set(0));
        let canonical = source.canonize().unwrap();
        let network = canonical
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert_eq!(network.graph.dangling_indices().len(), source.rank());
        let executed = network.simple_execute::<()>().unwrap();
        let second = canonical.canonize().unwrap();
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_eq!(INFERENCE_VISITS.with(|count| count.get()), 0);
        assert_eq!(canonical.expression(), &expected);
        assert_eq!(canonical.structure(), source.structure());
        assert_eq!(executed, expected_execution);
        assert_eq!(second, canonical);
        assert_eq!(
            *source.admitted_leaf_interfaces().lock().unwrap(),
            source_leaves
        );
    }

    #[test]
    fn typed_canonize_preserves_declared_order_and_factorized_spectators() {
        crate::test_support::test_initialize();
        let rep = LibraryRep::from(Minkowski {}).new_rep(4);
        let slots = [86101, 86102, 86103]
            .map(|index| rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(index)));
        let t = function!(
            spenso::tensor_symbol!("typed_canonize_T"),
            slots[0].to_atom(),
            slots[1].to_atom()
        );
        let p = function!(
            spenso::vector_symbol!("typed_canonize_p"),
            slots[2].to_atom()
        );
        let q = function!(
            spenso::vector_symbol!("typed_canonize_q"),
            slots[2].to_atom()
        );
        let spectator = (Atom::var(symbol!("typed_canonize_x")) + Atom::one()).pow(7);
        let expression = t * p * q * &spectator;
        let layout = PartialStructure::from_logical_slots(
            [slots[1], slots[0]].map(|slot| slot.rep().slot(PartialIndex::Explicit(slot.aind))),
        );
        let source = SymbolicTensor::from_produced_parts(expression.clone(), layout).unwrap();
        let result = source.canonize().unwrap();
        assert_eq!(
            result.expression(),
            &expression
                .canonize::<AbstractIndex>(AbstractIndex::Dummy)
                .unwrap()
        );
        assert_eq!(result.structure(), source.structure());
        assert!(result.expression().contains(&spectator));
        assert_eq!(result.canonize().unwrap(), result);
    }

    #[test]
    fn typed_canonize_preserves_auto_component_assignment_and_typed_zero() {
        crate::test_support::test_initialize();
        let rep = LibraryRep::from(Minkowski {}).new_rep(4);
        let head = spenso::tensor_symbol!("typed_canonize_auto_T");
        let source =
            SymbolicTensor::infer(function!(head, rep.to_symbolic([]), rep.to_symbolic([])))
                .unwrap();
        let result = source.canonize().unwrap();
        let bindings = HashMap::from([
            (0, AbstractIndex::Normal(86201)),
            (1, AbstractIndex::Normal(86202)),
        ]);
        assert_eq!(result.structure(), source.structure());
        assert_eq!(
            result.materialize_interface_ports(&bindings).unwrap(),
            source.materialize_interface_ports(&bindings).unwrap()
        );
        let zero = source.with_rewritten_expression(Atom::Zero).unwrap();
        assert_eq!(zero.canonize().unwrap(), zero);
    }

    #[test]
    fn typed_canonize_preserves_compliant_callback_interface() {
        test_support::test_initialize();
        let calls = Arc::new(AtomicUsize::new(0));
        let seen = Arc::clone(&calls);
        // Dummy indices serialize as ordinary named symbols; parsing that atom
        // yields Symbol, not the in-memory Dummy enum variant.
        let canonical_slot = LibraryRep::from(Minkowski {})
            .new_rep(4)
            .slot::<AbstractIndex, _>(AbstractIndex::Dummy(0))
            .to_atom();
        let head = tensor_symbol!(
            "typed_canonize_callback_T",
            norm = move |view, out| {
                if let AtomView::Fun(function) = view
                    && function.iter().any(|arg| arg == canonical_slot.as_view())
                {
                    seen.fetch_add(1, Ordering::SeqCst);
                    **out = Atom::num(2)
                        * FunctionBuilder::new(tensor_symbol!("canonize_compliant_result"))
                            .add_args(function.iter())
                            .finish();
                }
            }
        );
        let rep = LibraryRep::from(Minkowski {}).new_rep(4);
        let a = rep
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(86301))
            .to_atom();
        let b = rep
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(86302))
            .to_atom();
        let expression = FunctionBuilder::new(head).add_arg(&a).add_arg(&b).finish()
            * function!(vector_symbol!("typed_canonize_callback_p"), a);
        let source = SymbolicTensor::infer(expression).unwrap();
        assert_eq!(calls.load(Ordering::SeqCst), 0);
        let canonical = source.canonize().unwrap();
        assert_eq!(canonical.structure(), source.structure());
        assert!(
            source
                .with_checked_expression(canonical.expression().clone())
                .is_ok()
        );
        assert_eq!(
            SymbolicTensor::infer(canonical.expression().clone())
                .unwrap()
                .structure(),
            canonical.structure()
        );
        assert!(calls.load(Ordering::SeqCst) > 0);
    }
    #[cfg(debug_assertions)]
    #[test]
    #[should_panic(expected = "normalization callback contract violated in canonize")]
    fn canonize_checks_callback_contract() {
        test_support::test_initialize();
        let calls = Arc::new(AtomicUsize::new(0));
        let seen = Arc::clone(&calls);
        // Dummy indices serialize as ordinary named symbols; parsing that atom
        // yields Symbol, not the in-memory Dummy enum variant.
        let canonical_slot = LibraryRep::from(Minkowski {})
            .new_rep(4)
            .slot::<AbstractIndex, _>(AbstractIndex::Dummy(0))
            .to_atom();
        let head = tensor_symbol!(
            "typed_canonize_callback_T_violation",
            norm = move |view, out| {
                if let AtomView::Fun(function) = view
                    && function.iter().any(|arg| arg == canonical_slot.as_view())
                {
                    seen.fetch_add(1, Ordering::SeqCst);
                    **out = Atom::one();
                }
            }
        );
        let rep = LibraryRep::from(Minkowski {}).new_rep(4);
        let a = rep
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(86301))
            .to_atom();
        let b = rep
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(86302))
            .to_atom();
        let expression = FunctionBuilder::new(head).add_arg(&a).add_arg(&b).finish()
            * function!(vector_symbol!("typed_canonize_callback_p_violation"), a);
        let source = SymbolicTensor::infer(expression).unwrap();
        assert_eq!(calls.load(Ordering::SeqCst), 0);
        source.canonize().unwrap();
    }

    #[test]
    fn chainified_vector_endpoint_templates_retain_both_channel_ports() {
        test_support::test_initialize();
        let u = spenso::vector_symbol!("chain_endpoint_u");
        let ubar = spenso::vector_symbol!("chain_endpoint_ubar");
        let v = spenso::vector_symbol!("chain_endpoint_v");
        let vbar = spenso::vector_symbol!("chain_endpoint_vbar");
        let q = spenso::vector_symbol!("chain_endpoint_Q");
        let _ = (u, ubar, v, vbar, q);
        let expr = symbolica::parse!(
            "-1i*ee^6*(Me*spenso::g(spenso::bis(4,h2),spenso::bis(4,h3))-chain_endpoint_Q(2,spenso::mink(4,e2))*spenso::gamma(spenso::bis(4,h2),spenso::bis(4,h3),spenso::mink(4,e2)))*(Me*spenso::g(spenso::bis(4,h4),spenso::bis(4,h5))+chain_endpoint_Q(3,spenso::mink(4,e3))*spenso::gamma(spenso::bis(4,h5),spenso::bis(4,h4),spenso::mink(4,e3)))*(Me*spenso::g(spenso::bis(4,h12),spenso::bis(4,h13))+chain_endpoint_Q(7,spenso::mink(4,e7))*spenso::gamma(spenso::bis(4,h13),spenso::bis(4,h12),spenso::mink(4,e7)))*(Me*spenso::g(spenso::bis(4,h14),spenso::bis(4,h15))-chain_endpoint_Q(8,spenso::mink(4,e8))*spenso::gamma(spenso::bis(4,h14),spenso::bis(4,h15),spenso::mink(4,e8)))*chain_endpoint_u(0,spenso::bis(4,h0))*chain_endpoint_ubar(0,spenso::bis(4,h16))*chain_endpoint_v(1,spenso::bis(4,h17))*chain_endpoint_vbar(1,spenso::bis(4,h1))*spenso::gamma(spenso::bis(4,h1),spenso::bis(4,h13),spenso::mink(4,h7))*spenso::gamma(spenso::bis(4,h3),spenso::bis(4,h5),spenso::mink(4,h8))*spenso::gamma(spenso::bis(4,h4),spenso::bis(4,h2),spenso::mink(4,h6))*spenso::gamma(spenso::bis(4,h12),spenso::bis(4,h0),spenso::mink(4,h10))*spenso::gamma(spenso::bis(4,h15),spenso::bis(4,h17),spenso::mink(4,h9))*spenso::gamma(spenso::bis(4,h16),spenso::bis(4,h14),spenso::mink(4,h11))*spenso::g(spenso::mink(4,h6),spenso::mink(4,h7))*spenso::g(spenso::mink(4,h8),spenso::mink(4,h9))*spenso::g(spenso::mink(4,h10),spenso::mink(4,h11))"
        );
        let complete = SymbolicTensor::infer(expr).unwrap();
        let algebra = crate::tensor::AlgebraSettings {
            color: Some(
                crate::color::ColorSimplifySettings::default().with_cof_dimension_invariants(),
            ),
            contract: crate::tensor::AlgebraContraction::Fully,
            ..Default::default()
        };
        let simplified = complete.simplify_algebra(&algebra).unwrap();
        let fresh = SymbolicTensor::infer(simplified.expression().clone()).unwrap();
        let canonical = simplified.canonize().unwrap();
        assert_eq!(
            canonical.expression(),
            fresh.canonize().unwrap().expression()
        );
    }

    #[test]
    fn factored_scalar_trace_sum_canonizes_per_summand() {
        test_support::test_initialize();
        let q = spenso::vector_symbol!("factored_trace_Q");
        let _ = q;
        let sum = symbolica::parse!(
            "spenso::trace(spenso::bis(4),spenso::cyclic(spenso::gamma(spenso::in,spenso::out,factored_trace_Q(1,spenso::mink(4))),spenso::gamma(spenso::in,spenso::out,factored_trace_Q(2,spenso::mink(4))),spenso::gamma(spenso::in,spenso::out,factored_trace_Q(3,spenso::mink(4))),spenso::gamma(spenso::in,spenso::out,factored_trace_Q(4,spenso::mink(4))))) - spenso::trace(spenso::bis(4),spenso::cyclic(spenso::gamma(spenso::in,spenso::out,factored_trace_Q(2,spenso::mink(4))),spenso::gamma(spenso::in,spenso::out,factored_trace_Q(3,spenso::mink(4))),spenso::gamma(spenso::in,spenso::out,factored_trace_Q(4,spenso::mink(4))),spenso::gamma(spenso::in,spenso::out,factored_trace_Q(1,spenso::mink(4))))) + MD^2*spenso::trace(spenso::bis(4),spenso::cyclic(spenso::gamma(spenso::in,spenso::out,factored_trace_Q(1,spenso::mink(4))),spenso::gamma(spenso::in,spenso::out,factored_trace_Q(3,spenso::mink(4)))))"
        );
        let prefactor = symbolica::parse!("-1/729*ee^6");
        let factored = SymbolicTensor::infer(&prefactor * &sum).unwrap();
        let expanded = SymbolicTensor::infer((&prefactor * &sum).expand()).unwrap();
        let expected = SymbolicTensor::infer(symbolica::parse!(
            "-1/729*ee^6*MD^2*spenso::trace(spenso::bis(4),spenso::cyclic(spenso::gamma(spenso::in,spenso::out,factored_trace_Q(1,spenso::mink(4))),spenso::gamma(spenso::in,spenso::out,factored_trace_Q(3,spenso::mink(4)))))"
        ))
        .unwrap();

        let canonical_factored = factored.canonize().unwrap();
        let canonical_expanded = expanded.canonize().unwrap();
        let canonical_expected = expected.canonize().unwrap();
        assert_eq!(
            canonical_factored.expression(),
            canonical_expanded.expression()
        );
        assert_eq!(
            canonical_factored.expression(),
            canonical_expected.expression()
        );
        assert_eq!(canonical_factored.canonize().unwrap(), canonical_factored);

        // Nested sums with shared external index and independent internal dummies.
        let nested_a = SymbolicTensor::infer(symbolica::parse!(
            "c*(spenso::gamma(spenso::bis(4,a),spenso::bis(4,b),spenso::mink(4,ext))*(factored_trace_Q(1,spenso::mink(4,m1))*spenso::gamma(spenso::bis(4,b),spenso::bis(4,a),spenso::mink(4,m1)) + factored_trace_Q(2,spenso::mink(4,m2))*spenso::gamma(spenso::bis(4,b),spenso::bis(4,a),spenso::mink(4,m2))))"
        ))
        .unwrap();
        let nested_b = SymbolicTensor::infer(symbolica::parse!(
            "c*(spenso::gamma(spenso::bis(4,x),spenso::bis(4,y),spenso::mink(4,ext))*(factored_trace_Q(2,spenso::mink(4,n1))*spenso::gamma(spenso::bis(4,y),spenso::bis(4,x),spenso::mink(4,n1)) + factored_trace_Q(1,spenso::mink(4,n2))*spenso::gamma(spenso::bis(4,y),spenso::bis(4,x),spenso::mink(4,n2))))"
        ))
        .unwrap();
        assert_eq!(
            nested_a.canonize().unwrap().expression(),
            nested_b.canonize().unwrap().expression()
        );
    }
}
