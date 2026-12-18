//! Producer owners of the summands of a typed sum.
//!
//! Deferred private ownership keys a binding by its slot alone, so a tensor
//! attributes each raw private key to a single producer. A sum of operands
//! whose producers bind the same key, as `i` of `P_i Q^i` claimed by `a` and
//! `R_i T^i` claimed by `b`, therefore scopes the summands of each producer
//! under that producer before adding them. Scoping is per summand and
//! region-aware, as deferred collision scoping is: a public port, an opaque
//! function argument and a bare scalar literal keep their spelling, while a
//! pair closed inside `dot` or a compound metric moves, so `S_i dot(Q_i, P)`
//! scopes only `Q_i`. It spares summands which combine:
//!
//! - A summand equal to one of the other operand up to its numeric
//!   coefficient keeps its spelling, so identical summands of distinct
//!   producers still combine and cancel, as `A_a - A_b = 0`. The combined
//!   summand keeps the left operand's owner.
//! - A raw summand takes the spelling of a summand of the other operand which
//!   it equals once each of its keys takes the producer scope that summand
//!   writes it in, provided that operand scoped those keys apart, writing each
//!   in several spellings. So `(A_a + B_b) - A_a` cancels the scoped copy of `A`
//!   and keeps `B` under `b`, whichever producer claims the subtracted copy,
//!   and `(A_a B_b + C_c D_d) - A B` aligns both keys of `A B` at once.
//!
//! An operand writing a key in a single producer-scoped spelling, such as an
//! eagerly scoped aggregate, keeps that name distinct from a raw claimed
//! pair, as do summands which earlier sums scoped under distinct producers:
//! `(A_a + B_b) + (A_c + B_d)` stays a sum of four scoped summands, and
//! `((A_a + B_b) - B_b) - A_a` keeps the scoped `A` beside the raw one. A
//! candidate alignment target which a summand already writes, as `i@a` of
//! `P_i Q^i U_{i@a} V^{i@a}`, is skipped while any unoccupied target from the
//! same summand (such as `i@c`) remains eligible; a direct owner conflict
//! whose own producer scope is already written in that summand freshens to a
//! fresh dummy instead of capturing the existing binding. A bare scalar literal of a key, such as `mink(4, i)`, keeps its spelling
//! beside the scoped pair of the same summand, and a key written only as such
//! a literal binds nothing and stays.
//!
//! Each summand is scoped as a region of its operand, with the operand's
//! retained interfaces, and the rebuilt sum keeps the operand's interface,
//! history and owners: neither is admitted again, so a typed product which
//! only its producer accepts, as `F_k^2`, keeps its interface.
use super::{InferenceResult, InterfaceInference, TensorInferenceError};
use crate::tensor::composition::{ExplicitIndexOccurrences, WrittenSlot};
use crate::tensor::{PrivateIndexOwners, SymbolicTensor};
use ahash::AHashSet;
use spenso::network::parsing::ParseState;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::LibraryRep;
use spenso::structure::slot::{IsAbstractSlot, Slot, SlotMatcher};
use std::borrow::Cow;
use std::iter;
use std::sync::{Arc, OnceLock};
use symbolica::atom::{Atom, AtomView, Symbol};

type SlotKey = Slot<LibraryRep, AbstractIndex>;

/// Distinct producer-scoped port spellings `(base_key, scope)` and raw port
/// spellings `base_key` which may appear in a tensor's payload.
///
/// Computed lazily via `visit_written_slot_uses` and propagated across sums
/// (`additive_result`) as a sound union of operand summaries so repeated
/// binary additions do not rescan growing sums when no alignment is possible.
#[derive(Clone, Debug, Default)]
pub(crate) struct ScopedPortSummary {
    scoped: Vec<(SlotKey, Symbol)>,
    raw: Vec<SlotKey>,
}

impl ScopedPortSummary {
    fn for_expression(expression: AtomView<'_>, slots: &mut SlotMatcher) -> Self {
        let mut scoped = Vec::new();
        let mut raw = Vec::new();
        ExplicitIndexOccurrences::visit_written_slot_uses(expression, slots, &mut |slot, use_| {
            if use_ != WrittenSlot::Port {
                return;
            }
            match slot.aind() {
                AbstractIndex::Scoped(entry) => {
                    scoped.push((slot.rep().slot(entry.index()), entry.scope()));
                }
                _ => raw.push(slot),
            }
        });
        scoped.sort_unstable_by(|left, right| {
            ExplicitIndexOccurrences::compare(&left.0, &right.0).then_with(|| left.1.cmp(&right.1))
        });
        scoped.dedup();
        raw.sort_unstable_by(ExplicitIndexOccurrences::compare);
        raw.dedup();
        Self { scoped, raw }
    }

    fn is_subset_scoped(sub: &[(SlotKey, Symbol)], sup: &[(SlotKey, Symbol)]) -> bool {
        sub.len() <= sup.len()
            && sub.iter().all(|needle| {
                sup.binary_search_by(|candidate| {
                    ExplicitIndexOccurrences::compare(&candidate.0, &needle.0)
                        .then_with(|| candidate.1.cmp(&needle.1))
                })
                .is_ok()
            })
    }

    fn is_subset_raw(sub: &[SlotKey], sup: &[SlotKey]) -> bool {
        sub.len() <= sup.len()
            && sub.iter().all(|needle| {
                sup.binary_search_by(|candidate| {
                    ExplicitIndexOccurrences::compare(candidate, needle)
                })
                .is_ok()
            })
    }

    pub(crate) fn union(left: &Arc<Self>, right: &Arc<Self>) -> Arc<Self> {
        if Arc::ptr_eq(left, right)
            || (right.scoped.is_empty() && right.raw.is_empty())
            || (Self::is_subset_scoped(&right.scoped, &left.scoped)
                && Self::is_subset_raw(&right.raw, &left.raw))
        {
            return Arc::clone(left);
        }
        if (left.scoped.is_empty() && left.raw.is_empty())
            || (Self::is_subset_scoped(&left.scoped, &right.scoped)
                && Self::is_subset_raw(&left.raw, &right.raw))
        {
            return Arc::clone(right);
        }
        let mut scoped = Vec::with_capacity(left.scoped.len() + right.scoped.len());
        scoped.extend_from_slice(&left.scoped);
        scoped.extend_from_slice(&right.scoped);
        scoped.sort_unstable_by(|a, b| {
            ExplicitIndexOccurrences::compare(&a.0, &b.0).then_with(|| a.1.cmp(&b.1))
        });
        scoped.dedup();
        let mut raw = Vec::with_capacity(left.raw.len() + right.raw.len());
        raw.extend_from_slice(&left.raw);
        raw.extend_from_slice(&right.raw);
        raw.sort_unstable_by(ExplicitIndexOccurrences::compare);
        raw.dedup();
        Arc::new(Self { scoped, raw })
    }

    fn may_align_for(&self, owners: &PrivateIndexOwners) -> bool {
        if self.scoped.is_empty() {
            return false;
        }
        let mut start = 0;
        while start < self.scoped.len() {
            let key = self.scoped[start].0;
            let mut end = start + 1;
            while end < self.scoped.len() && self.scoped[end].0 == key {
                end += 1;
            }
            let scoped_count = end - start;
            let has_raw = self
                .raw
                .binary_search_by(|candidate| ExplicitIndexOccurrences::compare(candidate, &key))
                .is_ok();
            if scoped_count + usize::from(has_raw) >= 2
                && owners
                    .owner_of(key)
                    .is_some_and(|owner| key.aind().scoped(owner) != key.aind())
            {
                return true;
            }
            start = end;
        }
        false
    }
}

/// The keys and scope symbols which one operand of a sum scopes summands under.
#[derive(Clone, Debug, Default)]
struct SummandScopes {
    /// Raw private keys which both operands claim for distinct producers,
    /// each with this operand's owner.
    conflicting: Vec<(SlotKey, Symbol)>,
    /// Raw private keys of this operand which the other operand scoped apart,
    /// writing them in several spellings, each with one of its producer scopes.
    aligned: Vec<(SlotKey, Symbol)>,
}

impl SymbolicTensor<PartialStructure> {
    /// `left` and `right` with their summands scoped apart wherever distinct
    /// producers own one raw private key, as the module documentation
    /// describes. Operands without owners, or whose owners agree on every
    /// shared key, are borrowed unchanged.
    ///
    /// # Errors
    /// Returns an admission error if an operand's metadata is invalid.
    fn scoped_port_summary(&self, slots: &mut SlotMatcher) -> &Arc<ScopedPortSummary> {
        self.work.scoped_ports.get_or_init(|| {
            Arc::new(ScopedPortSummary::for_expression(
                self.expression.as_view(),
                slots,
            ))
        })
    }

    pub(super) fn summands_with_owners_apart<'s>(
        left: &'s Self,
        right: &'s Self,
    ) -> InferenceResult<[Cow<'s, Self>; 2]> {
        let (left_owners, right_owners) = (
            left.proofs.private_owners.as_deref(),
            right.proofs.private_owners.as_deref(),
        );
        if left_owners.is_none() && right_owners.is_none() {
            return Ok([Cow::Borrowed(left), Cow::Borrowed(right)]);
        }
        // Equal private owners (or a single owned side) can never produce
        // direct owner conflicts; they only trigger alignment when the other
        // operand writes a key in at least two distinct spellings (including a
        // scoped one) that the owned side claims.
        let may_conflict = matches!(
            (&left.proofs.private_owners, &right.proofs.private_owners),
            (Some(a), Some(b)) if !Arc::ptr_eq(a, b) && a != b
        );
        let mut slots = SlotMatcher::default();
        let may_align_left = left_owners
            .is_some_and(|owners| right.scoped_port_summary(&mut slots).may_align_for(owners));
        let may_align_right = right_owners
            .is_some_and(|owners| left.scoped_port_summary(&mut slots).may_align_for(owners));
        if !may_conflict && !may_align_left && !may_align_right {
            return Ok([Cow::Borrowed(left), Cow::Borrowed(right)]);
        }
        let owned = [left.owned_private_keys()?, right.owned_private_keys()?];
        let mut scopes = [SummandScopes::default(), SummandScopes::default()];
        for (side, keys) in owned.iter().enumerate() {
            let other = &owned[1 - side];
            scopes[side].conflicting = keys
                .iter()
                .copied()
                .filter(|&(key, owner)| {
                    other
                        .iter()
                        .any(|&(candidate, other_owner)| candidate == key && other_owner != owner)
                })
                .collect();
            if keys.is_empty() {
                continue;
            }
            let written = [left, right][1 - side];
            let owns = |key: SlotKey| keys.iter().any(|&(owned, _)| owned == key);
            let mut raw = Vec::new();
            let aligned = &mut scopes[side].aligned;
            ExplicitIndexOccurrences::visit_written_slot_uses(
                written.expression.as_view(),
                &mut slots,
                &mut |slot, use_| match (use_, slot.aind()) {
                    (WrittenSlot::Port, AbstractIndex::Scoped(scoped)) => {
                        let key = slot.rep().slot(scoped.index());
                        if owns(key) {
                            aligned.push((key, scoped.scope()));
                        }
                    }
                    (WrittenSlot::Port, _) if owns(slot) => raw.push(slot),
                    _ => {}
                },
            );
            aligned.sort_unstable_by(|left, right| {
                ExplicitIndexOccurrences::compare(&left.0, &right.0)
                    .then_with(|| left.1.cmp(&right.1))
            });
            aligned.dedup();
            // Only an operand which scoped a key apart writes it in several
            // spellings. A single producer-scoped spelling, as an aggregate
            // written before deferred ownership, stays a distinct name.
            let spellings = |key: SlotKey| {
                aligned.iter().filter(|(scoped, _)| *scoped == key).count()
                    + usize::from(raw.contains(&key))
            };
            let separated = aligned
                .iter()
                .map(|&(key, _)| spellings(key) >= 2)
                .collect::<Vec<_>>();
            let mut separated = separated.into_iter();
            aligned.retain(|_| separated.next().expect("one flag per aligned key"));
        }
        let [left_scopes, right_scopes] = scopes;
        let mut fresh = None;
        Ok([
            left.with_summands_scoped(right, &left_scopes, &mut slots, &mut fresh)?,
            right.with_summands_scoped(left, &right_scopes, &mut slots, &mut fresh)?,
        ])
    }

    /// The raw private keys of this operand which a producer owns, with
    /// their owners.
    fn owned_private_keys(&self) -> InferenceResult<Vec<(SlotKey, Symbol)>> {
        let Some(owners) = self.proofs.private_owners.as_deref() else {
            return Ok(Vec::new());
        };
        let keys = self.collect_factor_index_keys(&mut SlotMatcher::default())?;
        Ok(keys
            .unprotected_keys
            .iter()
            .filter_map(|&key| {
                owners
                    .owner_of(key)
                    .filter(|&owner| key.aind().scoped(owner) != key.aind())
                    .map(|owner| (key, owner))
            })
            .collect())
    }

    /// This operand with each summand scoped as `scopes` selects against the
    /// summands of `other`, or borrowed when no summand changes.
    ///
    /// Each scoped summand is opened as a region of this operand and scoped
    /// with its retained facts, and the rebuilt sum keeps this operand's
    /// interface, history and owners together with the regional facts of the
    /// scoped summands. No summand or sum is admitted again: a typed product
    /// such as `F_k^2`, which only its producer accepts, keeps its interface.
    ///
    /// # Errors
    /// Returns an admission error if this operand lacks the retained facts of
    /// a scoped summand or a scoped multiplicity is invalid.
    fn with_summands_scoped<'s>(
        &'s self,
        other: &Self,
        scopes: &SummandScopes,
        slots: &mut SlotMatcher,
        fresh: &mut Option<ParseState<AbstractIndex>>,
    ) -> InferenceResult<Cow<'s, Self>> {
        if scopes.conflicting.is_empty() && scopes.aligned.is_empty() {
            return Ok(Cow::Borrowed(self));
        }
        let others = Self::summands(other.expression.as_view())
            .map(Self::summand_body)
            .collect::<AHashSet<_>>();
        // The aligned keys and producer scopes which each summand of `other`
        // writes, so a raw summand takes all spellings of one of them at once.
        let mut alignments = Vec::<Vec<(SlotKey, Symbol)>>::new();
        if !scopes.aligned.is_empty() {
            for summand in Self::summands(other.expression.as_view()) {
                let mut alignment = Vec::new();
                ExplicitIndexOccurrences::visit_written_slot_uses(
                    summand,
                    slots,
                    &mut |slot, use_| {
                        if let (WrittenSlot::Port, AbstractIndex::Scoped(scoped)) =
                            (use_, slot.aind())
                        {
                            let aligned = (slot.rep().slot(scoped.index()), scoped.scope());
                            if scopes.aligned.contains(&aligned) && !alignment.contains(&aligned) {
                                alignment.push(aligned);
                            }
                        }
                    },
                );
                if !alignment.is_empty() && !alignments.contains(&alignment) {
                    alignments.push(alignment);
                }
            }
        }
        let mut scoped_terms = Vec::new();
        let mut replaced = Vec::new();
        for term in Self::summands(self.expression.as_view()) {
            let mut ports = Vec::new();
            let mut written = Vec::new();
            ExplicitIndexOccurrences::visit_written_slot_uses(term, slots, &mut |key, use_| {
                if use_ == WrittenSlot::Port {
                    ports.push(key);
                }
                written.push(key);
            });
            // A key binds only where a structural port writes it. Its bare
            // scalar literals keep their spelling as the owner target moves
            // the bound uses, and a key written only as a literal stays.
            let scopable = |key: &SlotKey| ports.contains(key);
            // A candidate moving a key onto a name the summand already writes
            // would capture that binding, so it cannot match a summand.
            let collides = |&(key, scope): &(SlotKey, Symbol)| {
                written.contains(&key.rep().slot(key.aind().scoped(scope)))
            };
            let mut realigned = None;
            for alignment in &alignments {
                // Skip scopes this summand already writes: if `other` has both
                // `i@c` and `i@a` while this summand already binds `i@a`, only
                // the unoccupied `i@c` is a valid target for raw `i`.
                let keys = alignment
                    .iter()
                    .copied()
                    .filter(|entry| scopable(&entry.0) && !collides(entry))
                    .collect::<Vec<_>>();
                // One raw key cannot take two distinct unoccupied scopes in the
                // same summand.
                if keys.is_empty()
                    || keys.iter().enumerate().any(|(index, &(key, _))| {
                        keys[index + 1..].iter().any(|&(other, _)| other == key)
                    })
                {
                    continue;
                }
                if let Some(scoped) = self.scoped_summand(term, keys, &[], || {
                    fresh.get_or_insert_with(|| Self::reserved_dummies([self, other]))
                })? && others.contains(&Self::summand_body(scoped.expression.as_view()))
                {
                    realigned = Some(scoped);
                    break;
                }
            }
            let scoped = match realigned {
                Some(scoped) => Some(scoped),
                None if !others.contains(&Self::summand_body(term)) => {
                    let mut direct = Vec::new();
                    let mut colliding = Vec::new();
                    for entry in scopes
                        .conflicting
                        .iter()
                        .copied()
                        .filter(|(key, _)| scopable(key))
                    {
                        if collides(&entry) {
                            colliding.push(entry.0);
                        } else {
                            direct.push(entry);
                        }
                    }
                    self.scoped_summand(term, direct, &colliding, || {
                        fresh.get_or_insert_with(|| Self::reserved_dummies([self, other]))
                    })?
                }
                None => None,
            }
            .filter(|scoped| scoped.expression.as_view() != term);
            // Each summand is kept, or replaced by the next scoped summand.
            replaced.push(scoped.is_some());
            scoped_terms.extend(scoped);
        }
        if scoped_terms.is_empty() {
            return Ok(Cow::Borrowed(self));
        }
        let term_owners = scoped_terms
            .iter()
            .filter_map(|summand| summand.proofs.private_owners.as_ref())
            .cloned()
            .collect::<Vec<_>>();
        let mut scoped = if matches!(self.expression.as_view(), AtomView::Add(_)) {
            let mut replacements = scoped_terms.iter();
            let expression =
                Atom::sum(Self::summands(self.expression.as_view()).zip(replaced).map(
                    |(term, replaced)| {
                        if replaced {
                            replacements
                                .next()
                                .expect("one scoped summand per replaced summand")
                                .expression
                                .as_view()
                        } else {
                            term
                        }
                    },
                ));
            self.with_scoped_summands(expression, &scoped_terms)?
        } else {
            // A single summand was scoped as the whole operand.
            scoped_terms
                .pop()
                .expect("one scoped summand of a single-term operand")
        };
        if !scoped.expression.is_zero() {
            let sources = term_owners.iter().collect::<Vec<_>>();
            scoped.proofs.private_owners =
                PrivateIndexOwners::merged(self.proofs.private_owners.clone(), &sources);
        }
        Ok(Cow::Owned(scoped))
    }

    /// This sum operand rebuilt as `expression` from its summands, of which
    /// `scoped` replace some, as [`Self::additive_result`] publishes a sum: the
    /// operand's interface, its history joined with the boundary which each
    /// scoped summand exports, and the regional facts of the operand and of
    /// every scoped summand. Nothing is admitted again.
    ///
    /// # Errors
    /// Returns an admission error if a history is missing or overflows.
    fn with_scoped_summands(&self, expression: Atom, scoped: &[Self]) -> InferenceResult<Self> {
        let mut occurrences = self.explicit_index_occurrences()?.clone();
        for summand in scoped {
            occurrences.branch_max(
                &summand
                    .explicit_index_occurrences()?
                    .scoped(&self.structure),
            );
        }
        // Normalization can merge the rebuilt summands into one product,
        // whose pairs then meet surrounding factors.
        if let Some(root) = ExplicitIndexOccurrences::root_product(expression.as_view()) {
            occurrences.branch_max(&root);
        }
        occurrences.validate()?;
        let mut result =
            Self::from_validated_parts(expression, self.structure.clone(), Arc::new(occurrences));
        result.proofs.inherit_interfaces(
            iter::once(&self.proofs).chain(scoped.iter().map(|summand| &summand.proofs)),
        );
        result.retire_zero_history();
        Ok(result)
    }

    /// The top-level summands of `value`, or `value` itself.
    fn summands(value: AtomView<'_>) -> impl Iterator<Item = AtomView<'_>> {
        let (sum, single) = match value {
            AtomView::Add(sum) => (Some(sum.iter()), None),
            value => (None, Some(value)),
        };
        sum.into_iter().flatten().chain(single)
    }

    /// A summand without its numeric coefficient: summands with equal bodies
    /// combine when added.
    fn summand_body(term: AtomView<'_>) -> Atom {
        match term {
            AtomView::Mul(product) => Atom::product(
                product
                    .iter()
                    .filter(|factor| !matches!(factor, AtomView::Num(_))),
            ),
            AtomView::Num(_) => Atom::one(),
            term => term.to_owned(),
        }
    }

    /// The summand `term` of this operand with the private uses of each key
    /// put in its producer scope, region by region as
    /// [`Self::with_private_keys_scoped`] scopes them, and each key in
    /// `freshen` (whose producer scope is already written in `term`) renamed
    /// to a fresh dummy so it cannot capture that binding. Public ports,
    /// opaque function arguments and bare scalar literals keep their spelling,
    /// while pairs closed inside `dot` or a compound metric move. `None` when
    /// no key is given.
    ///
    /// # Errors
    /// Returns an admission error if this operand lacks the summand's retained
    /// facts or a scoped multiplicity is invalid.
    fn scoped_summand<'f>(
        &self,
        term: AtomView<'_>,
        keys: impl IntoIterator<Item = (SlotKey, Symbol)>,
        freshen: &[SlotKey],
        fresh: impl FnOnce() -> &'f ParseState<AbstractIndex>,
    ) -> InferenceResult<Option<Self>> {
        let mut by_scope = Vec::<(Symbol, Vec<SlotKey>)>::new();
        for (key, scope) in keys {
            match by_scope
                .iter_mut()
                .find(|(candidate, _)| *candidate == scope)
            {
                Some((_, keys)) => keys.push(key),
                None => by_scope.push((scope, vec![key])),
            }
        }
        if by_scope.is_empty() && freshen.is_empty() {
            return Ok(None);
        }
        // The only summand of an operand which is no sum is the operand itself,
        // scoped with its own history.
        let mut summand = if term == self.expression.as_view() {
            Cow::Borrowed(self)
        } else {
            Cow::Owned(self.summand_region(term)?)
        };
        for (scope, keys) in by_scope {
            summand =
                Cow::Owned(summand.with_private_keys_scoped(scope, |key| keys.contains(&key))?);
        }
        if !freshen.is_empty() {
            let fresh = fresh();
            if let Cow::Owned(freshened) =
                summand.freshened_private_bindings(|key| freshen.contains(&key), fresh)?
            {
                summand = Cow::Owned(freshened);
            }
        }
        Ok(Some(summand.into_owned()))
    }

    /// The summand `term` of this sum operand as a region carrying the
    /// operand's retained facts: the summand's admitted interface, or the
    /// additive interface which every summand shares, and the producer's
    /// account of the summand as its history.
    ///
    /// # Errors
    /// Returns an admission error if this operand lacks the summand's retained
    /// facts or index history.
    fn summand_region(&self, term: AtomView<'_>) -> InferenceResult<Self> {
        let interface = self
            .admitted_interface(term)
            .unwrap_or_else(|| self.structure.clone());
        let history = InterfaceInference::produced_occurrences(
            term,
            &mut SlotMatcher::default(),
            &self.proofs,
        )?;
        let mut region = self
            .proofs
            .region_with_interface(term, interface)
            .ok_or_else(|| TensorInferenceError::invalid("a scoped summand lacks index history"))?;
        region.proofs.occurrences = OnceLock::from(Arc::new(history));
        region
            .proofs
            .private_owners
            .clone_from(&self.proofs.private_owners);
        Ok(region)
    }
}
