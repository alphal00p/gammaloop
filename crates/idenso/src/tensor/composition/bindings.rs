//! Live explicit-index bindings of an admitted payload and exact freshening of
//! its private bindings.
//!
//! The retained [`ExplicitIndexOccurrences`] history is the collision record of
//! composition. It can be conservative, as an unobserved identity result keeps
//! names which its payload no longer writes, while zeros, sums and checked
//! rewrites retire such dead bindings.
//! [`IndexBindings`] instead describes only the current payload, so a product
//! can rename exactly the private bindings that would capture a name of its
//! other operand. [`SymbolicTensor::hygienic_product_factors`] performs that
//! renaming for every typed product and explicit composition.
use super::product::KeyCollision;
use super::{ExplicitIndexOccurrences, ScopeRenaming, TensorCompositionError, WrittenSlot};
use crate::tensor::SymbolicTensor;
use crate::tensor::inference::{
    InterfaceInference, OptionalPrivateOwners, ResolvedPartialGroup, TensorInferenceError,
};
use spenso::network::parsing::ParseState;
use spenso::structure::TensorStructure;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
use spenso::structure::representation::LibraryRep;
use spenso::structure::slot::{IsAbstractSlot, Slot, SlotMatcher};
use std::borrow::Cow;
use std::sync::Arc;

type SlotKey = Slot<LibraryRep, AbstractIndex>;

/// Explicit index identities of one admitted payload, keyed by base-oriented
/// slot: representation, dimension and index, shared by base and dual ends.
///
/// - Public ports are the explicit named free ports of the declared interface,
///   including repeated same-variance ports such as the two `i` of `V_i W_i`,
///   and the nominal ports of a ranked zero. Unresolved positional ports and
///   materialized open markers have no named identity and are never listed.
/// - Flat private bindings are pairs which the payload's outermost product
///   contracts, so a surrounding product would meet them. The explicit pairs
///   of chain and trace factors belong to that product; a chain scopes only
///   its positional placeholders.
/// - Scoped private bindings are bound only inside a nested scope: a summand,
///   a closed scalar power such as `bracket(s)^n`, or an inverse.
/// - Shadowed private bindings share their key with a public port: the
///   outermost product uses and the history retains more uses than the
///   ports, as `S_i dot(Q_i, P)` binds the consumed operand `Q_i` beside the
///   port `S_i`. Only their private uses are renamed, region by region.
///
/// Only tensor ports bind. Index-shaped arguments of opaque scalar metadata,
/// bare slots written as scalar factors such as `mink(4, i)` or as operands of
/// a broadcast or projector, and every slot of a tensor-free payload are never
/// bindings. Pairs erased by cancellation are not live, even where a
/// conservative history still retains them.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct IndexBindings {
    ports: Vec<SlotKey>,
    flat: Vec<SlotKey>,
    scoped: Vec<SlotKey>,
    shadowed: Vec<SlotKey>,
    /// Bare slots written with a key which the history retains.
    bare: Vec<SlotKey>,
}

impl IndexBindings {
    /// Sorted base keys of the explicit, named ports of `interface`.
    pub(crate) fn port_keys(interface: &PartialStructure) -> Vec<SlotKey> {
        let mut keys = interface
            .logical_slots()
            .into_iter()
            .filter(|slot| SymbolicTensor::index_is_named(slot.aind))
            .filter_map(|slot| match slot.aind {
                PartialIndex::Explicit(index) => Some(slot.rep().base().slot(index)),
                PartialIndex::Open(_) => None,
            })
            .collect::<Vec<_>>();
        Self::sort(&mut keys);
        keys
    }

    /// Whether base `key` is an explicit port of `interface`, in either
    /// orientation, scanning the ports without allocating.
    pub(crate) fn is_port(interface: &PartialStructure, key: SlotKey) -> bool {
        interface.canonical().external_structure_iter().any(|slot| {
            slot.aind == PartialIndex::Explicit(key.aind()) && slot.rep().base() == key.rep()
        })
    }

    /// Whether the history of `tensor` retains more uses of base `key` than
    /// its interface writes as ports, reading neither payload nor bindings.
    /// An ordinary port, such as each `i` of `A_i * B_i`, retains none beyond.
    pub(crate) fn retained_beyond_ports(
        tensor: &SymbolicTensor<PartialStructure>,
        key: SlotKey,
    ) -> Result<bool, TensorInferenceError> {
        let ports = Self::port_uses(&tensor.structure, key);
        Ok(tensor.explicit_index_occurrences()?.count(key) > ports)
    }

    /// The ports of `interface` written with base `key`, in either orientation.
    fn port_uses(interface: &PartialStructure, key: SlotKey) -> usize {
        interface
            .canonical()
            .external_structure_iter()
            .filter(|slot| {
                slot.aind == PartialIndex::Explicit(key.aind()) && slot.rep().base() == key.rep()
            })
            .count()
    }

    /// Classify the current payload. Flat bindings follow the producer's own
    /// account of its outermost product, so retained regional facts decide
    /// what a sum or closed power exports.
    fn of(tensor: &SymbolicTensor<PartialStructure>) -> Result<Self, TensorInferenceError> {
        let ports = Self::port_keys(&tensor.structure);
        let payload = tensor.expression.as_view();
        // Admission keeps tensor-free input opaque, without index history.
        if payload.is_zero() || !InterfaceInference::contains_tensor_symbol(payload) {
            return Ok(Self {
                ports,
                ..Self::default()
            });
        }
        let published;
        let proofs = if tensor.proofs.owns_expression(payload) {
            &tensor.proofs
        } else {
            published = tensor.producer_context().0;
            &published
        };
        let mut slots = SlotMatcher::default();
        let outer = InterfaceInference::produced_port_occurrences(payload, &mut slots, proofs)?;
        let is_private = |key: SlotKey| Self::is_named(key) && !Self::contains(&ports, key);
        let flat = outer
            .entries()
            .map(|(slot, _)| slot.rep().base().slot(slot.aind()))
            .filter(|&key| is_private(key))
            .collect::<Vec<_>>();
        let mut scoped = Vec::new();
        let mut bare = Vec::new();
        ExplicitIndexOccurrences::visit_written_slot_uses(
            payload,
            &mut slots,
            &mut |key, written| match written {
                WrittenSlot::Port if outer.count(key) == 0 && is_private(key) => scoped.push(key),
                WrittenSlot::Port => {}
                WrittenSlot::Bare => bare.push(key),
            },
        );
        // Freshening keeps bare slots, but history is keyed by slot and cannot
        // tell their spellings apart. A bare spelling which history retains,
        // written beside the nested scope rather than inside a closed one,
        // would move with the binding, so it shadows the binding as a free
        // port does. A flat pair cannot meet such a spelling: admission
        // rejects its third occurrence.
        let history = tensor.explicit_index_occurrences()?;
        bare.retain(|&key| history.count(key) != 0);
        Self::sort(&mut bare);
        scoped.retain(|&key| !Self::contains(&bare, key));
        Self::sort(&mut scoped);
        // A port key which the outermost product uses more often than the
        // interface exposes is also bound beside the port, inside a region
        // consuming it, and the history retains that use as its collision
        // record. Alternative summands, as in `V_i + mink(4, i) V_i`, bind
        // nothing beyond their port.
        let shadowed = ports
            .iter()
            .copied()
            .filter(|&key| {
                let exposed = Self::port_uses(&tensor.structure, key);
                outer.count(key) > exposed && history.count(key) > exposed
            })
            .collect();
        Ok(Self {
            ports,
            flat,
            scoped,
            shadowed,
            bare,
        })
    }

    #[cfg_attr(
        not(test),
        expect(
            dead_code,
            reason = "only binding classification tests read this query"
        )
    )]
    pub(crate) fn ports(&self) -> &[SlotKey] {
        &self.ports
    }

    pub(crate) fn flat_private(&self) -> &[SlotKey] {
        &self.flat
    }

    /// Non-port identities bound only inside nested scopes which a global,
    /// slot-keyed renaming may move.
    ///
    /// A key bound inside a nested scope but also written as a free port, such
    /// as the pair `i` of `S_i^2 V_i` or the summand pair `a` of
    /// `V_a (P_a Q_a + x)`, is shadowed by that port and excluded: renaming it
    /// globally would also move the port. A bare slot written beside the
    /// scope, as in `mink(4, i) (P_i Q_i + x)`, shadows a nested key in the
    /// same way, while one inside a closed scope, as in
    /// `(mink(4, i) + x) (P_i Q_i + x)`, does not. Such region-local bindings
    /// are renamed only when their scope is reopened. A port key whose history
    /// retains its nested use, as that of the consumed `Q_i` in
    /// `S_i dot(Q_i, P)`, is a [shadowed binding](Self::shadowed_private)
    /// instead.
    #[cfg_attr(
        not(test),
        expect(
            dead_code,
            reason = "only binding classification tests read this query"
        )
    )]
    pub(crate) fn scoped_private(&self) -> &[SlotKey] {
        &self.scoped
    }

    /// Public ports which the payload also binds privately beside the port.
    pub(crate) fn shadowed_private(&self) -> &[SlotKey] {
        &self.shadowed
    }

    /// Every private binding, flat ones first, then scoped and shadowed ones,
    /// each group in key order.
    pub(crate) fn private(&self) -> impl Iterator<Item = SlotKey> + '_ {
        self.flat
            .iter()
            .chain(&self.scoped)
            .chain(&self.shadowed)
            .copied()
    }

    /// Whether a public port or a bare slot also writes `key`, so renaming it
    /// must keep those uses and move only the private ones.
    fn shares(&self, key: SlotKey) -> bool {
        Self::contains(&self.ports, key) || Self::contains(&self.bare, key)
    }

    /// Whether a surrounding product meets `key`: a public port or a flat
    /// private binding, in either orientation.
    #[cfg_attr(
        not(test),
        expect(
            dead_code,
            reason = "only binding classification tests read this query"
        )
    )]
    pub(crate) fn exposes(&self, key: SlotKey) -> bool {
        let key = key.rep().base().slot(key.aind());
        Self::contains(&self.ports, key) || Self::contains(&self.flat, key)
    }

    fn is_named(key: SlotKey) -> bool {
        SymbolicTensor::index_is_named(PartialIndex::Explicit(key.aind()))
    }

    fn sort(keys: &mut Vec<SlotKey>) {
        keys.sort_unstable_by(ExplicitIndexOccurrences::compare);
        keys.dedup();
    }

    fn contains(keys: &[SlotKey], key: SlotKey) -> bool {
        keys.binary_search_by(|candidate| ExplicitIndexOccurrences::compare(candidate, &key))
            .is_ok()
    }
}

impl SymbolicTensor<PartialStructure> {
    /// The most renaming rounds of one hygienic preparation or one reopening
    /// reconciliation, matching the producer-scope rounds of
    /// [`Self::resolve_private_collisions_for_product`]. A round renames
    /// further bindings only when an earlier one rebuilt a payload which
    /// exposed them, as merging the spellings `h(7)` and `h(7,0)` can.
    pub(super) const FRESHENING_ROUNDS: usize = 16;

    /// The live index bindings of this payload, classified once per tensor.
    ///
    /// # Errors
    /// Returns an admission error if the retained regional facts are invalid.
    pub(crate) fn index_bindings(&self) -> Result<Arc<IndexBindings>, TensorInferenceError> {
        if let Some(bindings) = self.work.index_bindings.get() {
            return Ok(Arc::clone(bindings));
        }
        let bindings = Arc::new(IndexBindings::of(self)?);
        let _ = self.work.index_bindings.set(Arc::clone(&bindings));
        Ok(bindings)
    }

    /// Rename the private bindings selected by `collides` to dummies from
    /// `fresh`, which must reserve every name of the operands involved.
    ///
    /// Public ports, including repeated and unresolved ones, never move, so
    /// the interface is unchanged. Renaming is by exact slot key: a private
    /// colour `i` moves while a free Lorentz `i` stays, and both ends of a
    /// pair take the same dummy in their own orientation. Scalar metadata and
    /// bare slots, such as `mink(4, i)` in `(mink(4, i) + x) P_i Q_i`, stay
    /// opaque. Regional and raw leaf facts, index history and private owners
    /// are transported by [`Self::renamed_slot_keys`], or, when a public port
    /// or a bare slot shares a selected key, by the region-aware
    /// [`Self::freshened_slot_keys`], which moves only the private uses and
    /// leaves the others their history. Without a selected binding the tensor
    /// is borrowed unchanged.
    ///
    /// The result's bindings are classified afresh when first queried: Spenso
    /// accepts several spellings of one named index, such as `h(7)` and
    /// `h(7,0)`, so rebuilding the payload on a fresh name may merge or cancel
    /// terms which were distinct before.
    ///
    /// # Errors
    /// Returns an admission error if the retained metadata is invalid.
    pub(crate) fn freshened_private_bindings(
        &self,
        mut collides: impl FnMut(SlotKey) -> bool,
        fresh: &ParseState<AbstractIndex>,
    ) -> Result<Cow<'_, Self>, TensorInferenceError> {
        let bindings = self.index_bindings()?;
        let renaming = bindings
            .private()
            .filter(|&key| collides(key))
            .map(|key| (key, fresh.fresh_index()))
            .collect::<ScopeRenaming>();
        if renaming.is_empty() {
            return Ok(Cow::Borrowed(self));
        }
        let freshened = if renaming.keys().any(|&key| bindings.shares(key)) {
            self.freshened_slot_keys(&renaming)?
        } else {
            self.renamed_slot_keys(&renaming)?
        };
        debug_assert_eq!(freshened.structure, self.structure);
        Ok(Cow::Owned(freshened))
    }

    /// Prepare the factors of one product so that each keeps its own live
    /// private bindings: the hygienic step shared by binary, batched and outer
    /// products and by every explicit composition.
    ///
    /// An admitted operand whose spelling is unfinished, such as a declared
    /// `s + bracket(s)`, is finished first, so that the pairs which merging
    /// it into `2 s` exposes take part; see
    /// [`Self::finished_operand_spellings`]. Producer-claimed private indices
    /// then take their producer scope, as
    /// [`Self::resolve_private_collisions_for_product`] decides. A named key
    /// which several factors retain is then resolved by renaming flat private
    /// bindings, never public ports, when the product would use it more than
    /// twice or when a factor retains it without exposing it as a port, as
    /// the operand `Q_i` of `dot(Q_i, P)` with a compact partner `P` binds `i`
    /// with a single retained use:
    ///
    /// - When another factor writes the key otherwise, as a public port, a
    ///   bare slot or retained dead history, every factor binding it
    ///   privately takes a fresh dummy, so the port keeps its name.
    /// - When every factor writing the key binds it privately, the leftmost
    ///   keeps its spelling and every later one takes its own fresh dummy.
    ///
    /// Renaming can expose further bindings. Spenso reads `h(7)` and
    /// `h(7,0)` as one index, so renaming `h` in
    /// `B_h (A_h R_j S_j + A_{h(7,0)} R_j S_j)` merges the summands, and the
    /// pair `j`, scoped in each summand before, becomes flat and joins the
    /// history. Collisions are therefore resolved to a fixed point; see
    /// [`Self::freshen_colliding_private_bindings`].
    ///
    /// Collisions which renaming cannot resolve, such as an ambiguous public
    /// port or a port meeting dead history, reach product planning unchanged
    /// and are reported there. Candidates come from the sorted histories
    /// alone, so a product without one classifies no binding and walks no
    /// payload; a binary product without one is decided by a two-pointer scan
    /// and borrows both factors without allocating. Otherwise only a factor
    /// retaining a candidate without exposing it as a public port is
    /// classified, dummies are reserved once per round across all factors,
    /// and each affected factor is renamed once per round.
    ///
    /// A pair which the history does not retain, such as one which
    /// normalization reopens from `bracket(s)^2 * bracket(s)^-1`, is not a
    /// candidate. [`Self::with_reopened_scopes_reconciled`] freshens such a
    /// pair once the product is normalized.
    ///
    /// # Errors
    /// Returns an admission error if the retained metadata is invalid.
    pub(crate) fn hygienic_product_factors<'s, 'a>(
        factors: &'s [&'a Self],
    ) -> Result<HygienicFactors<'s, 'a>, TensorInferenceError> {
        let finished = Self::finished_operand_spellings(factors)?;
        let factor = |position: usize| match &finished {
            Some(finished) => finished[position].as_ref(),
            None => factors[position],
        };
        let claimed = factors.len() >= 2
            && (0..factors.len()).any(|position| factor(position).proofs.private_owners.is_some());
        let may_collide = match factors.len() {
            0 | 1 => false,
            2 if !claimed => ExplicitIndexOccurrences::pair_collides([factor(0), factor(1)])?,
            _ => true,
        };
        if !claimed && !may_collide {
            return Ok(HygienicFactors {
                sources: factors,
                prepared: finished,
                owners: None,
            });
        }
        let prepared =
            finished.unwrap_or_else(|| factors.iter().copied().map(Cow::Borrowed).collect());
        let (mut prepared, owners) = if claimed {
            let (factors, owners) = Self::resolve_private_collisions_for_product(prepared)?;
            (factors, Some(owners))
        } else {
            (prepared, None)
        };
        Self::freshen_colliding_private_bindings(&mut prepared)?;
        Ok(HygienicFactors {
            sources: factors,
            prepared: Some(prepared),
            owners,
        })
    }

    /// The `factors` with each unfinished admitted spelling finished, as
    /// [`Self::finish_parts`], or `None` when every spelling is finished.
    ///
    /// Observation of a declared `s + bracket(s)` scopes the pairs of `s` in
    /// each summand. Finishing merges the sum into `2 s`, whose pairs are flat,
    /// and records them, so collision planning sees the bindings which the
    /// product's own normalization would expose. Every product normalizes
    /// its payload in the same way, so an operand finished earlier leaves the
    /// product's spelling unchanged. Operands already finished stay borrowed.
    /// Whether a spelling is finished is cached with each operand; see
    /// [`Self::product_spelling_is_finished`].
    ///
    /// # Errors
    /// Returns an admission error if an operand's metadata is invalid.
    fn finished_operand_spellings<'a>(
        factors: &[&'a Self],
    ) -> Result<Option<ResolvedPartialGroup<'a>>, TensorInferenceError> {
        let mut finished: Option<ResolvedPartialGroup<'a>> = None;
        for (position, &factor) in factors.iter().enumerate() {
            if !factor.proofs.is_admitted() || factor.product_spelling_is_finished() {
                continue;
            }
            let value = factor.clone().finish_parts()?;
            finished.get_or_insert_with(|| factors.iter().copied().map(Cow::Borrowed).collect())
                [position] = Cow::Owned(value);
        }
        Ok(finished)
    }

    /// Apply the binary composition `compose` to hygienically prepared
    /// operands, giving the result their producer owners.
    ///
    /// Preparation never renames or reorders a public port, so explicitly
    /// selected wiring, such as port positions or matrix channels, stays valid
    /// and strict.
    ///
    /// # Errors
    /// Returns an admission error if the retained metadata is invalid, and
    /// otherwise the error of `compose`.
    pub(crate) fn hygienic_binary(
        &self,
        right: &Self,
        compose: impl FnOnce(&Self, &Self) -> Result<Self, TensorCompositionError>,
    ) -> Result<Self, TensorCompositionError> {
        let operands = [self, right];
        let prepared = Self::hygienic_product_factors(&operands)?;
        let value = compose(prepared.factor(0), prepared.factor(1))?;
        Ok(prepared.finish(value)?)
    }

    /// Rename colliding private bindings of `factors` to a fixed point,
    /// as [`Self::hygienic_product_factors`] selects them.
    ///
    /// Each round renames every selected binding onto a dummy which no factor
    /// writes, so a renamed binding never collides again. Rebuilding a
    /// renamed factor whose sums or powers merged can still expose a binding
    /// which was scoped before, even when the history already retained its
    /// key and so records no new use. Rounds therefore repeat until none
    /// selects a binding: once renaming exposed nothing, the next round finds
    /// no collision in the histories, or one which selects no binding, and
    /// stops. [`Self::FRESHENING_ROUNDS`] bounds the rounds; a collision left
    /// after them reaches product planning unchanged and is reported there.
    fn freshen_colliding_private_bindings(
        factors: &mut ResolvedPartialGroup<'_>,
    ) -> Result<(), TensorInferenceError> {
        for _ in 0..Self::FRESHENING_ROUNDS {
            let collisions = ExplicitIndexOccurrences::product_collisions(factors)?;
            let selected = Self::selected_private_bindings(factors, &collisions)?;
            if selected.iter().all(Vec::is_empty) {
                return Ok(());
            }
            let fresh = Self::reserved_dummies(factors.iter().map(Cow::as_ref));
            for (factor, keys) in factors.iter_mut().zip(&selected) {
                if keys.is_empty() {
                    continue;
                }
                if let Cow::Owned(freshened) =
                    factor.freshened_private_bindings(|key| keys.contains(&key), &fresh)?
                {
                    *factor = Cow::Owned(freshened);
                }
            }
        }
        Ok(())
    }

    /// The colliding keys which each factor renames: every flat or shadowed
    /// private binding of a key which another factor writes otherwise, and
    /// when every holder binds the key privately without a port, all but the
    /// leftmost.
    fn selected_private_bindings(
        factors: &[Cow<'_, Self>],
        collisions: &[KeyCollision],
    ) -> Result<Vec<Vec<SlotKey>>, TensorInferenceError> {
        let mut selected = vec![Vec::new(); factors.len()];
        for KeyCollision {
            key,
            factors: holders,
        } in collisions
        {
            // A holder exposing the key as a port binds it privately only
            // beside the port, which its history alone rules out for an
            // ordinary port: such a holder never classifies its payload.
            let private = holders
                .iter()
                .map(|holder| {
                    let factor = &factors[holder.factor];
                    Ok(if holder.port {
                        IndexBindings::retained_beyond_ports(factor, *key)?
                            && IndexBindings::contains(
                                factor.index_bindings()?.shadowed_private(),
                                *key,
                            )
                    } else {
                        IndexBindings::contains(factor.index_bindings()?.flat_private(), *key)
                    })
                })
                .collect::<Result<Vec<_>, TensorInferenceError>>()?;
            let kept = usize::from(
                holders
                    .iter()
                    .zip(&private)
                    .all(|(holder, &private)| private && !holder.port),
            );
            for (holder, private) in holders.iter().zip(private).skip(kept) {
                if private {
                    selected[holder.factor].push(*key);
                }
            }
        }
        Ok(selected)
    }
}

/// Product factors after hygienic preparation, in their original order.
#[derive(Clone, Debug)]
pub(crate) struct HygienicFactors<'s, 'a> {
    sources: &'s [&'a SymbolicTensor<PartialStructure>],
    /// The prepared factors, or `None` when every source is used unchanged.
    prepared: Option<ResolvedPartialGroup<'a>>,
    /// The producer owners of the product, when any factor claimed private
    /// indices; otherwise the product inherits its factors' owners.
    owners: Option<OptionalPrivateOwners>,
}

impl HygienicFactors<'_, '_> {
    /// The prepared factor at `position` of the sources.
    pub(crate) fn factor(&self, position: usize) -> &SymbolicTensor<PartialStructure> {
        match &self.prepared {
            Some(prepared) => prepared[position].as_ref(),
            None => self.sources[position],
        }
    }

    /// The prepared factors, in their original order.
    pub(crate) fn factors(
        &self,
    ) -> impl Iterator<Item = &SymbolicTensor<PartialStructure>> + Clone {
        (0..self.sources.len()).map(|position| self.factor(position))
    }

    /// Finish the normalized `product` of the prepared factors: give it their
    /// merged producer owners, then retire the history of a zero or reconcile
    /// the closed scalar factors which normalization reopened; see
    /// [`SymbolicTensor::with_reopened_scopes_reconciled`].
    ///
    /// # Errors
    /// Returns an admission error if the retained regional facts are invalid.
    pub(crate) fn finish(
        &self,
        mut product: SymbolicTensor<PartialStructure>,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        if let Some(owners) = &self.owners {
            product.proofs.private_owners = owners.clone();
        }
        if product.is_zero() {
            product.retire_zero_history();
            return Ok(product);
        }
        product.with_reopened_scopes_reconciled(self.factors())
    }
}
