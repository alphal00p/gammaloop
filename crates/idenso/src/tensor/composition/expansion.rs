//! Preserve tensor binding scopes while scalar expansion distributes terms.
use super::{ExplicitIndexCounts, PortRewriteState, compare_slot_key, written};
use crate::tensor::inference::{InterfaceInference, TensorInferenceError};
use crate::tensor::network::RenamedLeafPorts;
use crate::tensor::simplification::observation::DomainObservations;
use crate::tensor::{PrivateIndexOwners, SymbolicTensor, TensorProofs};
use ahash::{AHashMap, AHashSet};
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{PartialStructure, PartialStructureExt};
use spenso::structure::representation::{LibraryRep, RepName};
use spenso::structure::slot::{IsAbstractSlot, Slot, SlotMatcher};
use std::borrow::Cow;

use std::cell::OnceCell;
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::sync::Arc;
use symbolica::atom::{Atom, AtomCore, AtomOrView, AtomView, Symbol};
use symbolica::coefficient::CoefficientView;

/// One dummy renaming, keyed by the base orientation of the renamed slots.
pub(in crate::tensor) type ScopeRenaming = HashMap<Slot<LibraryRep, AbstractIndex>, AbstractIndex>;

/// Where region-aware wrapping moves the written and retained uses of a
/// selected identity which no enclosing region protects.
#[derive(Clone, Copy, Debug)]
pub(crate) enum WrapTarget<'a> {
    /// Into a named scope, as [`AbstractIndex::scoped`]; a bare scalar slot
    /// moves too, as an explicit wrapping request asks.
    Scope(Symbol),
    /// Into the producer scope of a private owner, as [`Self::Scope`], when
    /// private bindings are scoped apart. A bare scalar slot binds nothing,
    /// so it keeps its spelling and reservation.
    Owner(Symbol),
    /// Onto the fresh dummy which the renaming gives the base key. A bare
    /// scalar slot binds nothing, so it keeps its spelling and reservation.
    Dummy(&'a ScopeRenaming),
}

impl WrapTarget<'_> {
    /// The index which `slot` takes when it moves.
    pub(crate) fn index(self, slot: Slot<LibraryRep, AbstractIndex>) -> AbstractIndex {
        match self {
            Self::Scope(scope) | Self::Owner(scope) => slot.aind().scoped(scope),
            Self::Dummy(renaming) => renaming
                .get(&slot.rep().base().slot(slot.aind()))
                .copied()
                .unwrap_or(slot.aind()),
        }
    }

    /// Whether bare slots, scalar literals such as `mink(4, i)`, move too.
    pub(crate) fn moves_bare_slots(self) -> bool {
        matches!(self, Self::Scope(_))
    }

    /// Whether moving a slot discharges its private `owner`: scoping into the
    /// owner's own scope does, while a dummy keeps the owner of its source.
    pub(crate) fn discharges(self, owner: Symbol) -> bool {
        matches!(self, Self::Scope(scope) | Self::Owner(scope) if scope == owner)
    }
}

type ScopeBoundary<'a> =
    dyn FnMut(AtomView<'_>, &mut SlotMatcher) -> Option<ExplicitIndexCounts> + 'a;

/// Collection keeps unopened scopes private and defers if an exposed rename
/// would replay a user normalizer.
pub(in crate::tensor) struct CollectionRenaming<'a> {
    pub(in crate::tensor) boundary: &'a mut ScopeBoundary<'a>,
    pub(in crate::tensor) origins: Option<&'a mut HashMap<Atom, Atom>>,
    pub(in crate::tensor) refused: bool,
}

impl CollectionRenaming<'_> {
    pub(super) fn record_origin(&mut self, original: AtomView<'_>, rebuilt: AtomView<'_>) {
        if let Some(origins) = &mut self.origins
            && !matches!(rebuilt, AtomView::Num(_) | AtomView::Var(_))
            && rebuilt != original
        {
            origins
                .entry(rebuilt.to_owned())
                .or_insert_with(|| original.to_owned());
        }
    }
}

/// The fresh dummies which scope separation allocated for one producer: the
/// binding each dummy replaced, and the raw ports which a renamed leaf
/// occurrence carries because its syntax cannot reproduce them. The producer
/// [transports](Self::transport) both onto its published result, so a dummy
/// keeps the producer owner of its binding and every rebuilt leaf keeps its
/// facts. A producer which separates several expansions before publishing
/// keeps one record, so a later renaming of an already rebuilt leaf starts
/// from the ports that the record carries. The default record has no source
/// proofs, for a producer of raw syntax.
#[derive(Default)]
pub(crate) struct SeparatedDummies<'a> {
    leaves: RenamedLeafPorts<'a>,
    origins: AHashMap<Slot<LibraryRep, AbstractIndex>, Slot<LibraryRep, AbstractIndex>>,
    candidates: AHashMap<Slot<LibraryRep, AbstractIndex>, Vec<AbstractIndex>>,
    had_hidden_bare: bool,
}

/// Fresh dummy names for scope separation, recorded in [`SeparatedDummies`].
pub(in crate::tensor) struct FreshDummies<'r, 'a, F> {
    next: F,
    record: &'r mut SeparatedDummies<'a>,
}

impl<'r, 'a, F: FnMut() -> AbstractIndex> FreshDummies<'r, 'a, F> {
    pub(in crate::tensor) fn new(next: F, record: &'r mut SeparatedDummies<'a>) -> Self {
        Self { next, record }
    }

    fn allocate(&mut self, slot: Slot<LibraryRep, AbstractIndex>) -> AbstractIndex {
        let fresh = (self.next)();
        self.record.allocated(slot, fresh)
    }
}

impl<'a> SeparatedDummies<'a> {
    /// An empty record whose renamings read the raw ports of the leaves that
    /// `tensor` admitted.
    pub(crate) fn of(tensor: &'a SymbolicTensor<PartialStructure>) -> Self {
        Self::of_proofs(&tensor.proofs)
    }

    /// An empty record whose renamings read the raw ports of the leaves that
    /// `proofs` record, for a producer which rewrites a payload prepared in a
    /// producer context of its own.
    pub(crate) fn of_proofs(proofs: &'a TensorProofs) -> Self {
        Self {
            leaves: RenamedLeafPorts::new(proofs),
            ..Self::default()
        }
    }

    pub(in crate::tensor) fn had_hidden_bare(&self) -> bool {
        self.had_hidden_bare
    }

    /// Record the `fresh` dummy which replaces the binding of `slot`.
    fn allocated(
        &mut self,
        slot: Slot<LibraryRep, AbstractIndex>,
        fresh: AbstractIndex,
    ) -> AbstractIndex {
        let root = self.origins.get(&slot).copied().unwrap_or(slot);
        let temp_slot = root.rep().slot(fresh);
        self.origins.insert(temp_slot, root);
        let pool = self
            .candidates
            .entry(root)
            .or_insert_with(|| vec![root.aind()]);
        if !pool.contains(&fresh) {
            pool.push(fresh);
        }
        fresh
    }

    /// Publish the record onto `result`, the producer's output: its owners
    /// gain the [transported owners](Self::transported_owners) and every
    /// rebuilt leaf which survives in its payload keeps its raw ports.
    ///
    /// # Errors
    /// Returns an admission error if a carried leaf fact is invalid.
    pub(crate) fn transport(
        self,
        result: &mut SymbolicTensor<PartialStructure>,
    ) -> Result<(), TensorInferenceError> {
        result.proofs.private_owners =
            Self::transported_owners(&self.origins, result.proofs.private_owners.as_ref());
        self.leaves
            .retain(result.expression.as_view(), &result.proofs)
    }

    /// Publish `expression`, an identity rewrite of `source`, as
    /// [`SymbolicTensor::with_identity_result`] does. That derives the
    /// regional interfaces of the rewrite, so every rebuilt leaf whose syntax
    /// cannot reproduce its raw ports first carries them in a producer
    /// context of `source`. The result gains the
    /// [transported owners](Self::transported_owners), and the producer's
    /// `observations` as [`SymbolicTensor::with_identity_result`] takes them.
    ///
    /// # Errors
    /// Returns an admission error if a carried leaf fact is invalid or the
    /// rewrite does not publish.
    pub(crate) fn identity_result(
        self,
        source: &SymbolicTensor<PartialStructure>,
        expression: Atom,
        observations: Option<DomainObservations>,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        let Self {
            leaves, origins, ..
        } = self;
        let mut result = if leaves.is_empty() {
            source.with_identity_result(expression, observations)?
        } else {
            // Stage the carried facts in this producer's own proofs, so that
            // they cannot accumulate on the retained source.
            let mut staged = source.clone();
            staged.proofs = source.producer_context().0;
            leaves.retain(expression.as_view(), &staged.proofs)?;
            staged.with_identity_result(expression, observations)?
        };
        result.proofs.private_owners =
            Self::transported_owners(&origins, result.proofs.private_owners.as_ref());
        Ok(result)
    }

    /// `owners` with an explicit slot entry for every temporary dummy whose
    /// origin has one, so a binding which separation moved apart, as the pair
    /// of the second summand in a cross term of `bracket(A_i B_i + C_i D_i)^2`,
    /// keeps the producer of the binding it replaced. A default owner already
    /// covers every other dummy.
    fn transported_owners(
        origins: &AHashMap<Slot<LibraryRep, AbstractIndex>, Slot<LibraryRep, AbstractIndex>>,
        owners: Option<&Arc<PrivateIndexOwners>>,
    ) -> Option<Arc<PrivateIndexOwners>> {
        let owners = owners?;
        let added = origins
            .iter()
            .filter_map(|(&temporary, &origin)| {
                let owner = owners.slots.get(&origin.rep().base().slot(origin.aind()))?;
                let key = temporary.rep().base().slot(temporary.aind());
                (!owners.slots.contains_key(&key)).then_some((key, *owner))
            })
            .collect::<Vec<_>>();
        if added.is_empty() {
            return Some(Arc::clone(owners));
        }
        let mut slots = owners.slots.clone();
        slots.extend(added);
        Some(Arc::new(PrivateIndexOwners {
            default_owner: owners.default_owner,
            slots,
        }))
    }

    /// Reassign temporary expansion dummies in each expanded summand back to
    /// the earliest non-colliding candidate from `[origin, temp_1, ...]`,
    /// ordered by `temp`-erased factor skeletons so cross terms cancel or merge.
    pub(in crate::tensor) fn compact_expanded(&mut self, expression: Atom) -> Atom {
        if self.origins.is_empty() {
            return expression;
        }
        let mut slots = SlotMatcher::default();
        if let AtomView::Add(sum) = expression.as_view() {
            let mut changed = false;
            let mut terms = Vec::with_capacity(sum.get_nargs());
            for term in sum.iter() {
                if let Some(rebuilt) = self.compact_term(term, &mut slots) {
                    changed = true;
                    terms.push(AtomOrView::Atom(rebuilt));
                } else {
                    terms.push(AtomOrView::View(term));
                }
            }
            if !changed {
                return expression;
            }
            if terms.iter().all(|term| {
                !matches!(term.as_view(), AtomView::Add(_))
                    && PortRewriteState::exact_arithmetic(term.as_view())
            }) {
                Atom::sum(terms)
            } else {
                terms
                    .iter()
                    .fold(Atom::Zero, |acc, term| acc + term.as_view())
            }
        } else {
            self.compact_term(expression.as_view(), &mut slots)
                .unwrap_or(expression)
        }
    }

    fn compact_term(&mut self, term: AtomView<'_>, slots: &mut SlotMatcher) -> Option<Atom> {
        let mut used_slots = AHashSet::new();
        let mut present_temps = Vec::new();
        let mut seen_temps = AHashSet::new();
        written::visit_written_slots(term, slots, &mut |slot| {
            if self.origins.contains_key(&slot) {
                if seen_temps.insert(slot) {
                    present_temps.push(slot);
                }
            } else {
                used_slots.insert(slot);
            }
        });
        if present_temps.is_empty() || !InterfaceInference::normalization_is_intrinsic(term) {
            return None;
        }
        if present_temps.len() > 1 {
            self.order_temps_by_skeleton(term, &mut present_temps, slots);
        }
        let mut renaming = ScopeRenaming::with_capacity(present_temps.len());
        let mut any_changed = false;
        for temp in present_temps {
            let root = self.origins[&temp];
            let target = self.candidates[&root]
                .iter()
                .copied()
                .find(|&cand| !used_slots.contains(&root.rep().slot(cand)))
                .unwrap_or_else(|| temp.aind());
            used_slots.insert(root.rep().slot(target));
            any_changed |= target != temp.aind();
            renaming.insert(temp, target);
        }
        if !any_changed {
            return None;
        }
        written::rename_index_arguments(term, &renaming, slots, &mut self.leaves, None)
    }

    fn order_temps_by_skeleton(
        &self,
        term: AtomView<'_>,
        present_temps: &mut [Slot<LibraryRep, AbstractIndex>],
        slots: &mut SlotMatcher,
    ) {
        let factors: Vec<AtomView<'_>> = match term {
            AtomView::Mul(product) => product.iter().collect(),
            other => vec![other],
        };
        let mut sorted_indices: Vec<usize> = (0..factors.len()).collect();
        sorted_indices.sort_by(|&i, &j| {
            Self::cmp_temp_erased(factors[i], true, factors[j], true, &self.origins, slots)
        });
        let mut skeleton_rank = vec![0usize; factors.len()];
        let mut current_rank = 0usize;
        for window in 0..sorted_indices.len() {
            if window > 0 {
                let prev = factors[sorted_indices[window - 1]];
                let curr = factors[sorted_indices[window]];
                if Self::cmp_temp_erased(prev, true, curr, true, &self.origins, slots)
                    != Ordering::Equal
                {
                    current_rank += 1;
                }
            }
            skeleton_rank[sorted_indices[window]] = current_rank;
        }
        let mut incidences: AHashMap<Slot<LibraryRep, AbstractIndex>, Vec<(usize, usize)>> =
            AHashMap::with_capacity(present_temps.len());
        for (factor_idx, &factor) in factors.iter().enumerate() {
            let rank = skeleton_rank[factor_idx];
            let mut local_pos = 0usize;
            written::visit_written_slots(factor, slots, &mut |slot| {
                if self.origins.contains_key(&slot) {
                    incidences.entry(slot).or_default().push((rank, local_pos));
                }
                local_pos += 1;
            });
        }
        for list in incidences.values_mut() {
            list.sort_unstable();
        }
        present_temps.sort_by(|left, right| {
            compare_slot_key(&self.origins[left], &self.origins[right])
                .then_with(|| incidences.get(left).cmp(&incidences.get(right)))
                .then_with(|| compare_slot_key(left, right))
        });
    }

    fn cmp_temp_erased(
        left: AtomView<'_>,
        left_in_idx: bool,
        right: AtomView<'_>,
        right_in_idx: bool,
        origins: &AHashMap<Slot<LibraryRep, AbstractIndex>, Slot<LibraryRep, AbstractIndex>>,
        slots: &mut SlotMatcher,
    ) -> Ordering {
        let left_slot = left_in_idx
            .then(|| slots.parse::<LibraryRep, AbstractIndex>(left).ok())
            .flatten();
        let right_slot = right_in_idx
            .then(|| slots.parse::<LibraryRep, AbstractIndex>(right).ok())
            .flatten();
        match (left_slot, right_slot) {
            (Some(sa), Some(sb)) => {
                let base_a = sa.rep().base().slot(sa.aind());
                let base_b = sb.rep().base().slot(sb.aind());
                let norm_a = origins.get(&base_a).copied().unwrap_or(base_a);
                let norm_b = origins.get(&base_b).copied().unwrap_or(base_b);
                compare_slot_key(&norm_a, &norm_b)
                    .then_with(|| sa.rep().rep.is_base().cmp(&sb.rep().rep.is_base()))
            }
            (Some(_), None) => Ordering::Less,
            (None, Some(_)) => Ordering::Greater,
            (None, None) => {
                let variant_rank = |view: AtomView<'_>| -> u8 {
                    match view {
                        AtomView::Num(_) => 0,
                        AtomView::Var(_) => 1,
                        AtomView::Fun(_) => 2,
                        AtomView::Pow(_) => 3,
                        AtomView::Mul(_) => 4,
                        AtomView::Add(_) => 5,
                    }
                };
                let rank_ord = variant_rank(left).cmp(&variant_rank(right));
                if rank_ord != Ordering::Equal {
                    return rank_ord;
                }
                match (left, right) {
                    (AtomView::Num(_), AtomView::Num(_)) | (AtomView::Var(_), AtomView::Var(_)) => {
                        left.get_data().cmp(right.get_data())
                    }
                    (AtomView::Fun(fa), AtomView::Fun(fb)) => {
                        let sym = fa.get_symbol();
                        sym.cmp(&fb.get_symbol())
                            .then_with(|| fa.get_nargs().cmp(&fb.get_nargs()))
                            .then_with(|| {
                                if SPENSO_TAG.is_scalar_metadata(sym) {
                                    return left.get_data().cmp(right.get_data());
                                }
                                for (ca, cb) in fa.iter().zip(fb.iter()) {
                                    let ca_idx =
                                        InterfaceInference::explicit_index_argument(sym, ca, slots);
                                    let cb_idx =
                                        InterfaceInference::explicit_index_argument(sym, cb, slots);
                                    let ord = Self::cmp_temp_erased(
                                        ca, ca_idx, cb, cb_idx, origins, slots,
                                    );
                                    if ord != Ordering::Equal {
                                        return ord;
                                    }
                                }
                                Ordering::Equal
                            })
                    }
                    (AtomView::Pow(pa), AtomView::Pow(pb)) => {
                        let (ba, ea) = pa.get_base_exp();
                        let (bb, eb) = pb.get_base_exp();
                        Self::cmp_temp_erased(ba, false, bb, false, origins, slots).then_with(
                            || Self::cmp_temp_erased(ea, false, eb, false, origins, slots),
                        )
                    }
                    (AtomView::Mul(ma), AtomView::Mul(mb)) => {
                        ma.get_nargs().cmp(&mb.get_nargs()).then_with(|| {
                            for (ca, cb) in ma.iter().zip(mb.iter()) {
                                let ord = Self::cmp_temp_erased(ca, true, cb, true, origins, slots);
                                if ord != Ordering::Equal {
                                    return ord;
                                }
                            }
                            Ordering::Equal
                        })
                    }
                    (AtomView::Add(sa), AtomView::Add(sb)) => {
                        sa.get_nargs().cmp(&sb.get_nargs()).then_with(|| {
                            for (ca, cb) in sa.iter().zip(sb.iter()) {
                                let ord = Self::cmp_temp_erased(ca, true, cb, true, origins, slots);
                                if ord != Ordering::Equal {
                                    return ord;
                                }
                            }
                            Ordering::Equal
                        })
                    }
                    _ => unreachable!("matched equal variant ranks"),
                }
            }
        }
    }
}

impl SymbolicTensor<PartialStructure> {
    /// Write each closed scalar bracket with a positive integer power as
    /// independent copies, so that explicit expansion meets them: a bare
    /// `bracket(s)` is `s`, and `bracket(s)^n` with `n >= 2` is `n` copies of
    /// `s` whose private bindings, flat and scoped, take fresh dummies.
    ///
    /// A closed scalar sum is distributed before it is copied:
    /// `bracket(s)^n` of a sum `s` is `s^n`, whose multinomial expansion keeps
    /// each closed term bracketed in its own power, so `(A + C)^12` yields 13
    /// terms `C(12, k) bracket(A)^k bracket(C)^(12 - k)` and a further call
    /// copies each term's power, instead of distributing `2^12` products of
    /// differently renamed sums.
    ///
    /// Only the scalar algebra of sums, products and powers is lowered, and
    /// only powers which the backend expands, of a positive integer exponent
    /// whose magnitude fits in `u32`. Negative, symbolic and larger powers,
    /// inverses included, stay atomic together with their base and exponent,
    /// as do open brackets, brackets of tensor-free payloads and every
    /// function argument, opaque scalar metadata included. The copies are
    /// renamed admitted regions of this payload, so their facts are
    /// transported, never re-inferred. One call lowers the outermost
    /// brackets; a copy can still hold a nested power, which a further call
    /// lowers. `None` when nothing was lowered.
    ///
    /// # Errors
    /// Returns an admission error if the retained regional facts are invalid.
    pub(in crate::tensor) fn with_closed_powers_lowered(
        &self,
    ) -> Result<Option<Self>, TensorInferenceError> {
        if !self.expression.contains_symbol(SPENSO_TAG.bracket) {
            return Ok(None);
        }
        let (proofs, _) = self.producer_context();
        let fresh = OnceCell::new();
        let mut generated = Vec::new();
        let mut lower = |base: AtomView<'_>, copies: u32| {
            let Some(region) = Self::closed_bracket_region(&proofs, base)? else {
                return Ok(None);
            };
            if copies == 1 {
                return Ok(Some(region.expression));
            }
            if matches!(region.expression.as_view(), AtomView::Add(_)) {
                return Ok(Some(region.expression.pow(Atom::num(copies))));
            }
            let fresh = fresh.get_or_init(|| Self::reserved_dummies([self]));
            (0..copies)
                .map(
                    |_| match region.freshened_private_bindings(|_| true, fresh)? {
                        Cow::Owned(copy) => {
                            generated.push(copy.proofs);
                            Ok(copy.expression)
                        }
                        Cow::Borrowed(_) => Ok(region.expression.clone()),
                    },
                )
                .product::<Result<Atom, TensorInferenceError>>()
                .map(Some)
        };
        let mut failure = None;
        let expression = self.expression.replace_map(|value, _, output| {
            if failure.is_some() {
                return;
            }
            let lowered = match value {
                AtomView::Fun(_) => lower(value, 1),
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    match expanded_power(exponent) {
                        Some((false, copies)) if copies >= 2 => {
                            if !matches!(base, AtomView::Fun(_)) {
                                // The algebra of a lowerable power is visited.
                                return;
                            }
                            lower(base, copies)
                        }
                        _ => Ok(None),
                    }
                }
                _ => return,
            };
            **output = match lowered {
                Ok(Some(lowered)) => lowered,
                Ok(None) => value.to_owned(),
                Err(error) => {
                    failure = Some(error);
                    value.to_owned()
                }
            };
        });
        if let Some(error) = failure {
            return Err(error);
        }
        if expression == self.expression {
            return Ok(None);
        }
        self.borrowed_with_proofs(&proofs)
            .with_generated_expression("lowered_closed_powers", expression, &generated)
            .map(Some)
    }

    /// The most `bracket` scopes nested inside one another in `value`, which
    /// bounds the rounds of [`Self::with_closed_powers_lowered`]: each round
    /// lowers the outermost brackets, and the power of a closed sum takes a
    /// second round to copy the powers of its bracketed terms.
    pub(in crate::tensor) fn bracket_depth(value: AtomView<'_>) -> usize {
        let deepest = |children: &mut dyn Iterator<Item = AtomView<'_>>| {
            children.map(Self::bracket_depth).max().unwrap_or(0)
        };
        match value {
            AtomView::Fun(function) => {
                usize::from(function.get_symbol() == SPENSO_TAG.bracket)
                    + deepest(&mut function.iter())
            }
            AtomView::Add(sum) => deepest(&mut sum.iter()),
            AtomView::Mul(product) => deepest(&mut product.iter()),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                deepest(&mut [base, exponent].into_iter())
            }
            _ => 0,
        }
    }
}

/// Raise a rewritten tensor base without sharing its internal sums between
/// copies. Ports exported by the base retain their names and contract across
/// the power. The original scalar boundary keeps closed powers compact.
///
/// Each copy renames the pairs which the base binds with `fresh` dummies,
/// recorded in `record` with the raw ports of every leaf they rebuild. A
/// dummy which an earlier separation of the same producer allocated keeps
/// that origin, so the producer's one record transports every final name.
pub(crate) fn rewritten_power(
    original: AtomView<'_>,
    rewritten: Atom,
    exponent: AtomView<'_>,
    record: &mut SeparatedDummies<'_>,
    fresh: &mut impl FnMut() -> AbstractIndex,
) -> Result<Atom, TensorInferenceError> {
    let mut slots = SlotMatcher::default();
    if InterfaceInference::replacement_interface(original)?
        .logical_slots()
        .is_empty()
    {
        return Ok(
            SymbolicTensor::<PartialStructure>::scalar_power_expression(rewritten, None)
                .pow(exponent),
        );
    }
    let Ok(multiplicity @ (-2 | 2)) = i64::try_from(exponent) else {
        // Admission lowers automatic tensor powers before a rewrite. A
        // raw higher power of explicitly indexed data inside an opaque
        // argument has no established pairing.
        return Err(TensorInferenceError::invalid(format!(
            "cannot contract the open tensor `{original}` at exponent `{exponent}` without an established pairing"
        )));
    };
    let base = rewritten.as_view();
    let exported = ExplicitIndexCounts::from_atom(base, &mut slots);
    let mut bound = written::written_slots(base, &mut slots);
    bound.retain(|slot| exported.count(*slot) != 1);
    let square = if bound.is_empty() {
        rewritten.pow(2)
    } else {
        let mut dummies = FreshDummies::new(fresh, record);
        let copies = (0..2).map(|_| renamed(base, &bound, &mut slots, &mut dummies));
        Atom::product(copies)
    };
    if multiplicity == -2 {
        // Take the reciprocal of the contracted scalar. A raw negative
        // power of its product would invert its individual tensor factors.
        Ok(SymbolicTensor::<PartialStructure>::scalar_power_expression(square, None).pow(-1))
    } else {
        Ok(square)
    }
}

/// The product of `factors` with only the factors at the sorted `selected`
/// positions fully expanded; every other factor stays an undistributed
/// spectator.
///
/// Each closed scope which the expansion distributes keeps its own pairs, as
/// in [`separate_expansion_scopes`]: a closed pair of a distributed sum that
/// collides with a name written anywhere in the product, spectators and their
/// bare scalar slots included, takes a `fresh` dummy before the backend
/// multiplies it out. Cancellation can leave one term of the selected factors,
/// whose pairs then meet the spectators directly. The fresh dummies and the
/// raw ports of the leaves they rebuild are recorded in `record`, which the
/// producer transports onto its result.
pub(crate) fn distributed_factors(
    factors: &[AtomView<'_>],
    selected: &[usize],
    record: &mut SeparatedDummies<'_>,
    fresh: impl FnMut() -> AbstractIndex,
) -> Atom {
    let mut dummies = FreshDummies::new(fresh, record);
    let mut slots = SlotMatcher::default();
    let mut position = 0;
    let mut rewritten = written::renamed_children(factors.iter().copied(), |factor| {
        let inner = selected
            .contains(&position)
            .then(|| separate_scopes(factor, None, None, &mut slots, &mut dummies))
            .flatten();
        position += 1;
        inner
    });
    let distributing = (0..factors.len())
        .map(|position| {
            selected.contains(&position)
                && distributes(factor_at(factors, &rewritten, position), None)
        })
        .collect::<Vec<_>>();
    separate_product_factors(
        factors,
        &mut rewritten,
        &distributing,
        &mut slots,
        &mut dummies,
    );
    let (chosen, spectators): (Vec<_>, Vec<_>) =
        (0..factors.len()).partition(|position| selected.contains(position));
    let expanded = Atom::product(
        chosen
            .into_iter()
            .map(|position| factor_at(factors, &rewritten, position)),
    )
    .expand();
    spectators.into_iter().fold(expanded, |product, position| {
        product * factor_at(factors, &rewritten, position)
    })
}

/// The factor at `position` of a product whose factors scope separation may
/// have `rewritten`.
fn factor_at<'a>(
    factors: &[AtomView<'a>],
    rewritten: &'a Option<Vec<Atom>>,
    position: usize,
) -> AtomView<'a> {
    match rewritten {
        Some(rewritten) => rewritten[position].as_view(),
        None => factors[position],
    }
}

/// Keep each closed scope which an expansion distributes in its own factors.
///
/// A sum binds its internal pairs, so the same name may also occur in a
/// neighbouring factor or in another term of that sum. Expansion moves
/// those scopes into one product, where equal names would contract across
/// the former boundary. Only scopes which the selected expansion actually
/// distributes are rewritten, following the backend's rules: with `var`,
/// subexpressions without it stay untouched, and only integer powers whose
/// magnitude fits in `u32` are expanded. A colliding closed pair of a
/// distributed sum is renamed with fresh `dummies`, which carry the raw
/// ports of each renamed leaf. A distributed power of a closed scalar sum
/// keeps the terms' names disjoint and brackets each closed term, so the
/// multinomial expansion keeps every pair inside its own power scope.
/// Returns `None` when nothing can collide.
pub(in crate::tensor) fn separate_expansion_scopes(
    value: AtomView<'_>,
    var: Option<AtomView<'_>>,
    via_poly: bool,
    dummies: &mut FreshDummies<'_, '_, impl FnMut() -> AbstractIndex>,
) -> Option<Atom> {
    let mut slots = SlotMatcher::default();
    if via_poly {
        separate_polynomial_scopes(value, var, &mut slots, dummies)
    } else {
        separate_scopes(value, var, var, &mut slots, dummies)
    }
}

/// Polynomial expansion keeps expanded terms and terms without `var`, and
/// converts every other term of the outer sum as a whole.
fn separate_polynomial_scopes(
    value: AtomView<'_>,
    var: Option<AtomView<'_>>,
    slots: &mut SlotMatcher,
    dummies: &mut FreshDummies<'_, '_, impl FnMut() -> AbstractIndex>,
) -> Option<Atom> {
    if let AtomView::Add(sum) = value {
        return separate_terms(sum.iter(), |term| {
            separate_polynomial_scopes(term, var, slots, dummies)
        });
    }
    if AtomCore::is_expanded(&value, var) || !expands_in(value, var) {
        return None;
    }
    // Coefficients of a selected variable may still be multiplied out.
    separate_scopes(value, None, var, slots, dummies)
}

fn separate_terms<'a>(
    terms: impl Iterator<Item = AtomView<'a>> + Clone,
    separate: impl FnMut(AtomView<'a>) -> Option<Atom>,
) -> Option<Atom> {
    written::renamed_children(terms, separate).map(Atom::sum)
}

/// Whether expansion in `var` visits `value`, as the backend decides.
fn expands_in(value: AtomView<'_>, var: Option<AtomView<'_>>) -> bool {
    match var {
        None => true,
        Some(AtomView::Var(variable)) => AtomCore::contains_symbol(&value, variable.get_symbol()),
        Some(var) => AtomCore::contains(&value, var),
    }
}

/// The integer power which the backend expands, with its sign.
fn expanded_power(exponent: AtomView<'_>) -> Option<(bool, u32)> {
    if let AtomView::Num(number) = exponent
        && let CoefficientView::Natural(power, 1, 0, 1) = number.get_coeff_view()
    {
        return u32::try_from(power.unsigned_abs())
            .ok()
            .map(|magnitude| (power < 0, magnitude));
    }
    None
}

/// Whether a product factor is distributed over the other factors.
fn distributes(factor: AtomView<'_>, var: Option<AtomView<'_>>) -> bool {
    match factor {
        AtomView::Add(_) => expands_in(factor, var),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            matches!(base, AtomView::Add(_))
                && expands_in(base, var)
                && expanded_power(exponent).is_some_and(|(negative, power)| !negative && power > 1)
        }
        _ => false,
    }
}

fn separate_scopes(
    value: AtomView<'_>,
    var: Option<AtomView<'_>>,
    preserve: Option<AtomView<'_>>,
    slots: &mut SlotMatcher,
    dummies: &mut FreshDummies<'_, '_, impl FnMut() -> AbstractIndex>,
) -> Option<Atom> {
    if !expands_in(value, var) {
        return None;
    }
    match value {
        AtomView::Add(sum) => separate_terms(sum.iter(), |term| {
            separate_scopes(term, var, preserve, slots, dummies)
        }),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let separated_base = separate_scopes(base, var, preserve, slots, dummies);
            let separated_exponent = separate_scopes(exponent, var, preserve, slots, dummies);
            let base_view = separated_base.as_ref().map_or(base, Atom::as_view);
            let exponent_view = separated_exponent.as_ref().map_or(exponent, Atom::as_view);
            // An admitted square has exactly two copies. Freshen only
            // its closed internal pairs in those two copies;
            // closed scalar powers keep the compact multinomial path below.
            if matches!(base_view, AtomView::Add(_))
                && expanded_power(exponent_view) == Some((false, 2))
            {
                let closed = written::closed_slots(base_view, slots);
                let ports = written::written_port_slots(base_view, slots);
                if closed != ports {
                    let mut hidden_bare = HashSet::new();
                    written::visit_written_slot_uses(base_view, slots, &mut |slot, kind| {
                        if kind == written::WrittenSlot::Bare {
                            hidden_bare.insert(slot);
                        }
                    });
                    let mut open_renamed = None;
                    if !hidden_bare.is_empty() {
                        dummies.record.had_hidden_bare = true;
                        let colliding_open = ports
                            .iter()
                            .copied()
                            .filter(|slot| {
                                !closed.contains(slot)
                                    && slot.rep().rep.is_self_dual()
                                    && hidden_bare.contains(slot)
                            })
                            .collect::<HashSet<_>>();
                        if !colliding_open.is_empty() {
                            open_renamed =
                                Some(renamed(base_view, &colliding_open, slots, dummies));
                        }
                    }
                    let square_base = open_renamed.as_ref().map_or(base_view, Atom::as_view);
                    if !closed.is_empty() {
                        let left = renamed(square_base, &closed, slots, dummies);
                        let right = renamed(square_base, &closed, slots, dummies);
                        return Some(Atom::product([left, right]));
                    }
                    if let Some(updated) = open_renamed {
                        return Some(updated.pow(exponent_view));
                    }
                }
            }
            let raised = match (base_view, expanded_power(exponent_view)) {
                (AtomView::Add(sum), Some((_, power))) if power > 1 => {
                    separate_raised_terms(base_view, sum.iter(), var, preserve, slots, dummies)
                }
                _ => None,
            };
            if raised.is_none() && separated_base.is_none() && separated_exponent.is_none() {
                return None;
            }
            Some(
                raised
                    .as_ref()
                    .map_or(base_view, Atom::as_view)
                    .pow(exponent_view),
            )
        }
        AtomView::Mul(product) => {
            let factors = product.iter().collect::<Vec<_>>();
            let mut rewritten = written::renamed_children(product.iter(), |factor| {
                separate_scopes(factor, var, preserve, slots, dummies)
            });
            let distributing = (0..factors.len())
                .map(|position| distributes(factor_at(&factors, &rewritten, position), var))
                .collect::<Vec<_>>();
            separate_product_factors(&factors, &mut rewritten, &distributing, slots, dummies);
            rewritten.map(Atom::product)
        }
        _ => None,
    }
}

/// Keep each closed scope of the `distributing` factors of a product apart
/// from the names which the other factors write. A closed pair of a
/// distributing factor that collides with a name written by another factor,
/// as a port or as a bare scalar slot, takes a fresh dummy, and so does a
/// contracted pair which a bare slot hidden in a distributing factor would
/// meet, see [`separate_bare_sibling_pairs`]. Any other factor keeps its own
/// pairs. Once one factor changes, `rewritten` holds every factor.
fn separate_product_factors(
    factors: &[AtomView<'_>],
    rewritten: &mut Option<Vec<Atom>>,
    distributing: &[bool],
    slots: &mut SlotMatcher,
    dummies: &mut FreshDummies<'_, '_, impl FnMut() -> AbstractIndex>,
) {
    if !distributing.contains(&true) {
        return;
    }
    let views: Vec<AtomView<'_>> = (0..factors.len())
        .map(|position| factor_at(factors, rewritten, position))
        .collect();
    if distributing.iter().filter(|&&flag| flag).count() == 1 {
        let sole = distributing
            .iter()
            .position(|&flag| flag)
            .expect("counted one distributing factor");
        let mut sibling_slots = HashSet::new();
        for (index, &factor) in views.iter().enumerate() {
            if index != sole {
                written::visit_written_slots(factor, slots, &mut |slot| {
                    sibling_slots.insert(slot);
                });
            }
        }
        if sibling_slots.is_empty() {
            return;
        }
        let sole_view = views[sole];
        let mut shared = HashSet::new();
        written::visit_written_slots(sole_view, slots, &mut |slot| {
            if sibling_slots.contains(&slot) {
                shared.insert(slot);
            }
        });
        if shared.is_empty() {
            return;
        }
        let closed = written::closed_slots(sole_view, slots);
        let mut closed_shared = shared.clone();
        closed_shared.retain(|slot| closed.contains(slot));
        if !closed_shared.is_empty() {
            let renamed_sole = renamed(sole_view, &closed_shared, slots, dummies);
            rewritten.get_or_insert_with(|| owned_factors(factors))[sole] = renamed_sole;
        }
        separate_bare_sibling_pairs(factors, rewritten, distributing, slots, dummies);
        return;
    }
    let mut written: Vec<HashSet<Slot<LibraryRep, AbstractIndex>>> = views
        .iter()
        .map(|&factor| written::written_slots(factor, slots))
        .collect();
    for position in 0..factors.len() {
        if !distributing[position] {
            continue;
        }
        let mut shared = written[position]
            .iter()
            .filter(|slot| {
                written
                    .iter()
                    .enumerate()
                    .any(|(other, names)| other != position && names.contains(slot))
            })
            .copied()
            .collect::<HashSet<_>>();
        if shared.is_empty() {
            continue;
        }
        let current = factor_at(factors, rewritten, position);
        let closed = written::closed_slots(current, slots);
        shared.retain(|slot| closed.contains(slot));
        if shared.is_empty() {
            continue;
        }
        let renamed_factor = renamed(current, &shared, slots, dummies);
        written[position] = written::written_slots(renamed_factor.as_view(), slots);
        rewritten.get_or_insert_with(|| owned_factors(factors))[position] = renamed_factor;
    }
    separate_bare_sibling_pairs(factors, rewritten, distributing, slots, dummies);
}

fn owned_factors(factors: &[AtomView<'_>]) -> Vec<Atom> {
    factors.iter().map(|factor| factor.to_owned()).collect()
}

/// When a distributing factor hides a bare scalar slot (such as `mink(4, i)`
/// inside `(mink(4, i) + x)`), the bare literal cannot move; instead, freshen
/// any colliding contracted private pair across the product's structural ports
/// (including contractions spanning distributing factors such as
/// `(mink(4, i) + x)(P_i + R_i) Q_i`, while never touching public ports or bare
/// literals) so every expanded summand stays valid.
fn separate_bare_sibling_pairs(
    factors: &[AtomView<'_>],
    rewritten: &mut Option<Vec<Atom>>,
    distributing: &[bool],
    slots: &mut SlotMatcher,
    dummies: &mut FreshDummies<'_, '_, impl FnMut() -> AbstractIndex>,
) {
    let mut hidden_bare = HashSet::new();
    for (position, &is_distributing) in distributing.iter().enumerate() {
        if !is_distributing {
            continue;
        }
        let factor = factor_at(factors, rewritten, position);
        written::visit_written_slot_uses(factor, slots, &mut |slot, kind| {
            if kind == written::WrittenSlot::Bare {
                hidden_bare.insert(slot);
            }
        });
    }
    if hidden_bare.is_empty() {
        return;
    }
    dummies.record.had_hidden_bare = true;
    let mut port_counts = ExplicitIndexCounts::default();
    for position in 0..factors.len() {
        port_counts.append(&ExplicitIndexCounts::from_atom_ports(
            factor_at(factors, rewritten, position),
            slots,
        ));
    }
    let mut renaming = ScopeRenaming::new();
    for (slot, total, base, dual) in port_counts.oriented_entries() {
        let key = slot.rep().base().slot(slot.aind());
        let is_contracted_pair =
            total == 2 && (slot.rep().rep.is_self_dual() || (base == 1 && dual == 1));
        if is_contracted_pair && hidden_bare.contains(&key) {
            renaming.insert(key, dummies.allocate(key));
        }
    }
    if renaming.is_empty() {
        return;
    }
    for position in 0..factors.len() {
        if let Some(updated) = written::rename_index_arguments(
            factor_at(factors, rewritten, position),
            &renaming,
            slots,
            &mut dummies.record.leaves,
            None,
        ) {
            rewritten.get_or_insert_with(|| owned_factors(factors))[position] = updated;
        }
    }
}

/// Prepare a closed scalar sum for a multinomial power. The backend raises
/// each term containing `var` separately, together with a sole remaining
/// term; several remaining terms stay one closed sum. Raised terms receive
/// disjoint dummy names, and each indexed product is bracketed so that its
/// powers remain closed scalars instead of distributing over its factors.
fn separate_raised_terms<'a>(
    base: AtomView<'a>,
    terms: impl Iterator<Item = AtomView<'a>>,
    var: Option<AtomView<'_>>,
    preserve: Option<AtomView<'_>>,
    slots: &mut SlotMatcher,
    dummies: &mut FreshDummies<'_, '_, impl FnMut() -> AbstractIndex>,
) -> Option<Atom> {
    let closed = written::closed_slots(base, slots);
    if closed.is_empty() || closed != written::written_port_slots(base, slots) {
        return None;
    }
    let (mut raised, rest): (Vec<_>, Vec<_>) = terms.partition(|term| expands_in(*term, var));
    let kept = if let [term] = rest.as_slice() {
        raised.push(*term);
        Vec::new()
    } else {
        rest
    };
    let mut changed = false;
    let mut used = HashSet::new();
    written::visit_written_slot_uses(base, slots, &mut |slot, kind| {
        if kind == written::WrittenSlot::Bare {
            used.insert(slot);
        }
    });
    let mut terms = kept.iter().map(|term| term.to_owned()).collect::<Vec<_>>();
    for term in raised {
        let written = written::written_port_slots(term, slots);
        if written.is_empty() {
            terms.push(term.to_owned());
            continue;
        }
        let shared = written.intersection(&used).copied().collect::<HashSet<_>>();
        let renamed = (!shared.is_empty()).then(|| renamed(term, &shared, slots, dummies));
        let term = renamed.as_ref().map_or(term, Atom::as_view);
        used.extend(written::written_port_slots(term, slots));
        let scalar = raised_scalar_expression(term, preserve, slots, dummies);
        changed |= renamed.is_some() || scalar.as_view() != term;
        terms.push(scalar);
    }
    changed.then(|| Atom::sum(&terms))
}

/// Bracket indexed factors together while keeping the selected scalar
/// coefficient visible to polynomial conversion. Already closed selected
/// sums remain outside; each of their indexed terms is bracketed, since
/// the backend raises such a sum with its term rather than as a power base.
fn raised_scalar_expression(
    term: AtomView<'_>,
    preserve: Option<AtomView<'_>>,
    slots: &mut SlotMatcher,
    dummies: &mut FreshDummies<'_, '_, impl FnMut() -> AbstractIndex>,
) -> Atom {
    if let (AtomView::Mul(product), Some(selected)) = (term, preserve) {
        let mut coefficients = Vec::new();
        let mut indexed = Vec::new();
        for factor in product.iter() {
            let written = written::written_port_slots(factor, slots);
            if expands_in(factor, Some(selected))
                && (written.is_empty()
                    || written::closed_slots(factor, slots) == written
                    || (matches!(factor, AtomView::Fun(_))
                        && dummies.record.leaves.is_closed_leaf(factor)))
            {
                // This closed sum is raised with its term, not as the base
                // of a power, so the backend does not keep its terms
                // without the selector together: bracket each indexed term.
                let prepared = if let AtomView::Add(sum) = factor {
                    separate_raised_terms(factor, sum.iter(), None, preserve, slots, dummies)
                } else if written.is_empty() {
                    None
                } else {
                    Some(SymbolicTensor::<PartialStructure>::scalar_power_expression(
                        factor.to_owned(),
                        Some(true),
                    ))
                };
                coefficients.push(prepared.unwrap_or_else(|| factor.to_owned()));
            } else {
                indexed.push(factor.to_owned());
            }
        }
        if !coefficients.is_empty() {
            if !indexed.is_empty() {
                coefficients.push(SymbolicTensor::<PartialStructure>::scalar_power_expression(
                    Atom::product(indexed),
                    Some(true),
                ));
            }
            return Atom::product(coefficients);
        }
    }
    SymbolicTensor::<PartialStructure>::scalar_power_expression(term.to_owned(), Some(true))
}

/// Keep each closed scope which factor collection opens apart from the
/// factors it joins.
///
/// [`AtomCore::collect_factors`] moves a factor common to every term of a sum
/// into the enclosing product, and on through each enclosing sum whose terms
/// all share it. A sum binds its internal pairs, so a factor of an enclosing
/// product may write the same name, as `V_i` of `V_i (x A_i B_i + y A_i B_i)`,
/// where collecting `A_i B_i` would write `i` three times. Each closed pair of
/// a sum which a factor of an enclosing product also writes is renamed with
/// fresh `dummies`, the same in every term, so the terms still share their
/// factors. A pair which no enclosing factor writes stays: extracting it keeps
/// both of its uses in the product that replaces the sum. A bare scalar slot
/// binds nothing and keeps its name, so when a sum factor writes one, as `b`
/// of `A_i B_i (b C_j D_j + b E_j F_j)` with `b = mink(4, i)`, the pair which
/// the product contracts under that name is renamed instead, as expansion
/// renames it beside a distributing factor. Functions and powers are not
/// entered: collection keeps functions whole, and its caller
/// keeps tensor-bearing powers whole. Returns `None` when nothing can collide.
pub(in crate::tensor) fn separate_collection_scopes(
    value: AtomView<'_>,
    dummies: &mut FreshDummies<'_, '_, impl FnMut() -> AbstractIndex>,
) -> Option<Atom> {
    separate_collected(value, &HashSet::new(), &mut SlotMatcher::default(), dummies)
}

/// [`separate_collection_scopes`] for `value`, whose enclosing products
/// write the keys of `enclosing` beside it.
fn separate_collected(
    value: AtomView<'_>,
    enclosing: &HashSet<Slot<LibraryRep, AbstractIndex>>,
    slots: &mut SlotMatcher,
    dummies: &mut FreshDummies<'_, '_, impl FnMut() -> AbstractIndex>,
) -> Option<Atom> {
    match value {
        AtomView::Add(_) => {
            let mut colliding = written::closed_slots(value, slots);
            colliding.retain(|slot| enclosing.contains(slot));
            let renamed_sum =
                (!colliding.is_empty()).then(|| renamed(value, &colliding, slots, dummies));
            let AtomView::Add(sum) = renamed_sum.as_ref().map_or(value, Atom::as_view) else {
                // Renaming merged the terms into one.
                return renamed_sum;
            };
            separate_terms(sum.iter(), |term| {
                separate_collected(term, enclosing, slots, dummies)
            })
            .or(renamed_sum)
        }
        AtomView::Mul(product) => {
            // A bare scalar slot which every term of a sum factor writes moves
            // beside the other factors, so a pair which this product contracts
            // under its name takes a fresh dummy first, as in expansion.
            let original = product.iter().collect::<Vec<_>>();
            let distributing = original
                .iter()
                .map(|factor| matches!(factor, AtomView::Add(_)))
                .collect::<Vec<_>>();
            let mut freshened = None;
            separate_bare_sibling_pairs(&original, &mut freshened, &distributing, slots, dummies);
            let mut changed = freshened.is_some();
            let mut factors = match freshened {
                Some(factors) => factors.into_iter().map(AtomOrView::Atom).collect(),
                None => original
                    .into_iter()
                    .map(AtomOrView::from)
                    .collect::<Vec<_>>(),
            };
            for position in 0..factors.len() {
                if !matches!(
                    factors[position].as_view(),
                    AtomView::Add(_) | AtomView::Mul(_)
                ) {
                    continue;
                }
                let mut beside = enclosing.clone();
                for (other, factor) in factors.iter().enumerate() {
                    if other != position {
                        written::visit_written_slots(factor.as_view(), slots, &mut |slot| {
                            beside.insert(slot);
                        });
                    }
                }
                if let Some(separated) =
                    separate_collected(factors[position].as_view(), &beside, slots, dummies)
                {
                    factors[position] = AtomOrView::Atom(separated);
                    changed = true;
                }
            }
            changed.then(|| Atom::product(factors))
        }
        _ => None,
    }
}

fn renamed(
    value: AtomView<'_>,
    closed: &HashSet<Slot<LibraryRep, AbstractIndex>>,
    slots: &mut SlotMatcher,
    dummies: &mut FreshDummies<'_, '_, impl FnMut() -> AbstractIndex>,
) -> Atom {
    let mut ordered = closed.iter().copied().collect::<Vec<_>>();
    ordered.sort_by(compare_slot_key);
    let renaming = ordered
        .into_iter()
        .map(|slot| (slot, dummies.allocate(slot)))
        .collect::<ScopeRenaming>();
    written::rename_index_arguments(value, &renaming, slots, &mut dummies.record.leaves, None)
        .unwrap_or_else(|| value.to_owned())
}
