//! Live explicit-index bindings of an admitted payload and exact freshening of
//! its private bindings.
//!
//! An admitted tensor keeps no record of the indices its payload once wrote.
//! [`OuterBindings`] lists the uses which the payload's outermost product
//! writes beyond its public ports, and [`IndexBindings`] classifies every live
//! binding of the current payload, so a product can rename exactly the private
//! bindings that would capture a name of its other operand.
//! [`SymbolicTensor::hygienic_product_factors`] performs that renaming for
//! every typed product and explicit composition.
use super::product::{KeyCollision, RetainingFactor};
use super::{
    ExplicitIndexCounts, ScopeRenaming, TensorCompositionError, WrittenSlot, compare_slot_key,
    visit_written_slot_uses,
};
use crate::CookSettings;
use crate::tensor::SymbolicTensor;
use crate::tensor::composition;
#[cfg(all(test, debug_assertions))]
use crate::tensor::inference::DebugInference;
use crate::tensor::inference::{
    InterfaceInference, OptionalPrivateOwners, ResolvedPartialGroup, TensorInferenceError,
};
use spenso::network::parsing::ParseState;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::TensorStructure;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
use spenso::structure::representation::{LibraryRep, RepName};
use spenso::structure::slot::{IsAbstractSlot, Slot, SlotMatcher};
use std::borrow::Cow;
use std::sync::{Arc, LazyLock};
use symbolica::atom::AtomView;
use symbolica::atom::representation::FunView;

type SlotKey = Slot<LibraryRep, AbstractIndex>;

/// The shared bindings of a payload which writes nothing beyond its ports.
static NO_OUTER_BINDINGS: LazyLock<Arc<OuterBindings>> = LazyLock::new(Default::default);

/// The uses which the outermost product of an admitted payload writes beyond
/// its public ports, keyed by base-oriented slot in [`compare_slot_key`]
/// order, each with its number of uses.
///
/// - Flat bindings are written at tensor ports with a key which no public
///   port has, as the pair `i` of `P_i Q^i V_j` or the single consumed use
///   `i` of `dot(Q_i, P)` with a compact partner `P`.
/// - Shadowed bindings are extra port uses of a public port key, as the
///   consumed `Q_i` beside the port `S_i` of `S_i dot(Q_i, P)`; the extra
///   uses are stored.
/// - Bare uses are slots written as scalar factors, such as `mink(4, i)` in
///   `mink(4, i) (P_j Q^j + x)` or in a summand of `V_i + mink(4, i) V_i`.
///   They bind nothing, but reserve their name. A bare slot inside a closed
///   scope, as in `(mink(4, i) + x) (P_i Q^i + x)`, is not an outer use.
///
/// Sums and closed powers export only their boundary ports, so their internal
/// pairs are never outer uses. Pairs erased by cancellation are not written,
/// so they are not listed either.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct OuterBindings {
    flat: Vec<(SlotKey, u8)>,
    shadowed: Vec<(SlotKey, u8)>,
    bare: Vec<(SlotKey, u8)>,
}

impl OuterBindings {
    /// The shared bindings of a payload without outer uses beyond its ports.
    pub(crate) fn empty() -> Arc<Self> {
        Arc::clone(&NO_OUTER_BINDINGS)
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.flat.is_empty() && self.shadowed.is_empty() && self.bare.is_empty()
    }

    /// Whether a product could rename a binding: a flat or shadowed one.
    pub(crate) fn has_private(&self) -> bool {
        !self.flat.is_empty() || !self.shadowed.is_empty()
    }

    pub(crate) fn flat(&self) -> &[(SlotKey, u8)] {
        &self.flat
    }

    pub(crate) fn shadowed(&self) -> &[(SlotKey, u8)] {
        &self.shadowed
    }

    pub(crate) fn bare(&self) -> &[(SlotKey, u8)] {
        &self.bare
    }

    /// These bindings with every key renamed by `rename`, which must be
    /// injective on collision keys, so each binding keeps its class.
    pub(crate) fn renamed(&self, mut rename: impl FnMut(SlotKey) -> SlotKey) -> Self {
        let mut group = |keys: &[(SlotKey, u8)]| {
            let mut renamed = keys
                .iter()
                .map(|&(key, count)| (rename(key), count))
                .collect::<Vec<_>>();
            renamed.sort_by(|(left, _), (right, _)| compare_slot_key(left, right));
            renamed
        };
        Self {
            flat: group(&self.flat),
            shadowed: group(&self.shadowed),
            bare: group(&self.bare),
        }
    }

    /// Every outer use beyond the ports: flat, shadowed and bare, by group.
    pub(crate) fn uses(&self) -> impl Iterator<Item = (SlotKey, usize)> + '_ {
        self.flat
            .iter()
            .chain(&self.shadowed)
            .chain(&self.bare)
            .map(|&(key, count)| (key, usize::from(count)))
    }

    fn base_key(slot: SlotKey) -> SlotKey {
        slot.rep().base().slot(slot.aind())
    }

    fn contains(keys: &[(SlotKey, u8)], key: SlotKey) -> bool {
        keys.binary_search_by(|(candidate, _)| compare_slot_key(candidate, &key))
            .is_ok()
    }

    /// Classify the port-written `ports` and all `uses` of an outermost
    /// product against the public ports of `structure`.
    fn classify(
        structure: &PartialStructure,
        ports: impl IntoIterator<Item = (SlotKey, usize)>,
        uses: impl IntoIterator<Item = (SlotKey, usize, usize)>,
    ) -> Self {
        let mut bindings = Self::default();
        for (key, count) in ports {
            let exposed = IndexBindings::port_uses(structure, key);
            if exposed == 0 {
                bindings.flat.push((key, count.min(3) as u8));
            } else if count > exposed {
                bindings
                    .shadowed
                    .push((key, (count - exposed).min(3) as u8));
            }
        }
        for (key, all, ports) in uses {
            if all > ports {
                bindings.bare.push((key, (all - ports).min(3) as u8));
            }
        }
        bindings
    }

    fn from_counts(
        structure: &PartialStructure,
        ports: &ExplicitIndexCounts,
        all: &ExplicitIndexCounts,
    ) -> Self {
        Self::classify(
            structure,
            ports
                .entries()
                .map(|(slot, count)| (Self::base_key(slot), count)),
            all.entries().map(|(slot, count)| {
                let key = Self::base_key(slot);
                (key, count, ports.count(key))
            }),
        )
    }

    /// The outer bindings of the current payload of `tensor`.
    ///
    /// A number, symbol, zero or tensor-free payload binds nothing, and a
    /// direct tensor constructor is read from its arguments; other payloads
    /// follow the producer's own account of their outermost product.
    ///
    /// # Errors
    /// Returns an admission error if the retained regional facts are invalid.
    pub(crate) fn compute(
        tensor: &SymbolicTensor<PartialStructure>,
    ) -> Result<Self, TensorInferenceError> {
        let payload = tensor.expression.as_view();
        if matches!(payload, AtomView::Num(_) | AtomView::Var(_))
            || (matches!(payload, AtomView::Add(_))
                && tensor.structure.canonical().is_scalar()
                && tensor.proofs.owns_expression(payload))
        {
            #[cfg(all(test, debug_assertions))]
            if matches!(payload, AtomView::Add(_)) {
                let _debug = DebugInference::enter();
                debug_assert_eq!(
                    Self::default(),
                    Self::observed(tensor)?,
                    "scalar sum outer bindings of {payload}"
                );
            }
            return Ok(Self::default());
        }
        if let AtomView::Fun(function) = payload
            && let Some(direct) = Self::direct_leaf(function, &tensor.structure)
        {
            #[cfg(all(test, debug_assertions))]
            {
                let _debug = DebugInference::enter();
                debug_assert_eq!(
                    direct,
                    Self::observed(tensor)?,
                    "direct leaf bindings of {payload}"
                );
            }
            return Ok(direct);
        }
        Self::observed(tensor)
    }

    /// [`Self::compute`] through the producer's account of the payload.
    fn observed(tensor: &SymbolicTensor<PartialStructure>) -> Result<Self, TensorInferenceError> {
        let payload = tensor.expression.as_view();
        // Admission keeps tensor-free input opaque, without bindings.
        if payload.is_zero() || !InterfaceInference::contains_tensor_symbol(payload) {
            return Ok(Self::default());
        }
        let published;
        let proofs = if tensor.proofs.owns_expression(payload) {
            &tensor.proofs
        } else {
            published = tensor.producer_context().0;
            &published
        };
        let mut slots = SlotMatcher::default();
        let ports = InterfaceInference::produced_port_occurrences(payload, &mut slots, proofs)?;
        let all = InterfaceInference::produced_occurrences(payload, &mut slots, proofs)?;
        Ok(Self::from_counts(&tensor.structure, &ports, &all))
    }

    /// The bindings of a direct tensor constructor whose arguments are slots,
    /// compact representations, numbers or symbols, read without a scoped
    /// observation; `None` for any other call.
    fn direct_leaf(function: FunView<'_>, structure: &PartialStructure) -> Option<Self> {
        let symbol = function.get_symbol();
        let tags = &*SPENSO_TAG;
        if tags.is_scalar_metadata(symbol) {
            return Some(Self::default());
        }
        if !composition::is_tensor_leaf_head(symbol) || symbol == tags.dot {
            return None;
        }
        let mut slots = SlotMatcher::default();
        let mut uses = ExplicitIndexCounts::default();
        for argument in function.iter() {
            match argument {
                AtomView::Num(_) => continue,
                AtomView::Var(variable) => {
                    if [tags.chain_in, tags.chain_out].contains(&variable.get_symbol()) {
                        return None;
                    }
                    continue;
                }
                _ => {}
            }
            if let Ok(slot) = slots.parse::<LibraryRep, AbstractIndex>(argument) {
                uses.add(slot, 1);
            } else if slots.parse_representation::<LibraryRep>(argument).is_err() {
                return None;
            }
        }
        Some(Self::from_counts(structure, &uses, &uses))
    }

    /// The bindings of a product whose payload is the plain product of the
    /// payloads of `factors`, each with its public interface, and whose free
    /// interface is `result`: every outer use of a factor is an outer use of
    /// the product, so port-written and bare uses add per key and are
    /// classified against `result`. Contracted public ports become flat
    /// bindings, as do the shadowed uses of a contracted port.
    pub(crate) fn of_product<'a>(
        factors: impl IntoIterator<Item = (&'a PartialStructure, &'a Self)>,
        result: &PartialStructure,
    ) -> Self {
        // (key, port-written uses, bare uses)
        let mut contributions = Vec::new();
        for (structure, bindings) in factors {
            contributions.extend(structure.logical_slots().into_iter().filter_map(|slot| {
                match slot.aind {
                    PartialIndex::Explicit(index) => Some((slot.rep().base().slot(index), 1, 0)),
                    PartialIndex::Open(_) => None,
                }
            }));
            contributions.extend(
                bindings
                    .flat
                    .iter()
                    .chain(&bindings.shadowed)
                    .map(|&(key, count)| (key, usize::from(count), 0)),
            );
            contributions.extend(
                bindings
                    .bare
                    .iter()
                    .map(|&(key, count)| (key, 0, usize::from(count))),
            );
        }
        contributions.sort_by(|left, right| compare_slot_key(&left.0, &right.0));
        let mut totals = Vec::<(SlotKey, usize, usize)>::with_capacity(contributions.len());
        for (key, ports, bare) in contributions {
            match totals.last_mut() {
                Some((last, last_ports, last_bare)) if compare_slot_key(last, &key).is_eq() => {
                    *last_ports += ports;
                    *last_bare += bare;
                }
                _ => totals.push((key, ports, bare)),
            }
        }
        Self::classify(
            result,
            totals
                .iter()
                .filter(|&&(_, ports, _)| ports != 0)
                .map(|&(key, ports, _)| (key, ports.min(3))),
            totals
                .iter()
                .map(|&(key, ports, bare)| (key, ports.saturating_add(bare).min(3), ports.min(3))),
        )
    }
}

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
///   outermost product uses the key more often than the ports, as
///   `S_i dot(Q_i, P)` binds the consumed operand `Q_i` beside the port
///   `S_i`. Only their private uses are renamed, region by region.
///
/// Only tensor ports bind. Index-shaped arguments of opaque scalar metadata,
/// bare slots written as scalar factors such as `mink(4, i)` or as operands of
/// a broadcast or projector, and every slot of a tensor-free payload are never
/// bindings. Pairs erased by cancellation are not live and are never listed.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct IndexBindings {
    ports: Vec<SlotKey>,
    flat: Vec<SlotKey>,
    scoped: Vec<SlotKey>,
    shadowed: Vec<SlotKey>,
    /// Keys which the outermost product writes as bare slots.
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

    /// The ports of `interface` written with base `key`, in either orientation.
    pub(crate) fn port_uses(interface: &PartialStructure, key: SlotKey) -> usize {
        let count_in = |slice: &[spenso::structure::partial::PartialSlot],
                        target: spenso::structure::partial::PartialSlot|
         -> usize {
            let start = slice.partition_point(|slot| *slot < target);
            slice[start..]
                .iter()
                .take_while(|&&slot| slot == target)
                .count()
        };
        let canonical = interface.canonical();
        let base_slot = key.rep().slot(PartialIndex::Explicit(key.aind()));
        if key.rep().rep.is_self_dual() {
            count_in(canonical.self_dual_slice(), base_slot)
        } else {
            let dual_slot = key.rep().dual().slot(PartialIndex::Explicit(key.aind()));
            count_in(canonical.base_slice(), base_slot)
                + count_in(canonical.dual_slice(), dual_slot)
        }
    }

    /// Classify the current payload. Flat, shadowed and bare uses are the
    /// payload's [`OuterBindings`]; a scoped binding is a private key written
    /// at a tensor port only inside a nested scope.
    fn of(tensor: &SymbolicTensor<PartialStructure>) -> Result<Self, TensorInferenceError> {
        let ports = Self::port_keys(&tensor.structure);
        let payload = tensor.expression.as_view();
        let outer = tensor.outer_bindings()?;
        if payload.is_zero() || !InterfaceInference::contains_tensor_symbol(payload) {
            return Ok(Self {
                ports,
                ..Self::default()
            });
        }
        let is_named =
            |key: SlotKey| SymbolicTensor::index_is_named(PartialIndex::Explicit(key.aind()));
        let flat = outer
            .flat()
            .iter()
            .map(|&(key, _)| key)
            .filter(|&key| is_named(key))
            .collect::<Vec<_>>();
        let bare = outer.bare().iter().map(|&(key, _)| key).collect::<Vec<_>>();
        let mut scoped = Vec::new();
        // A bare spelling written beside the nested scope rather than inside a
        // closed one would move with a global renaming of the binding, so it
        // shadows the binding as a free port does. A flat pair cannot meet
        // such a spelling: admission rejects its third occurrence.
        visit_written_slot_uses(payload, &mut SlotMatcher::default(), &mut |key, written| {
            if written == WrittenSlot::Port
                && is_named(key)
                && !Self::contains(&ports, key)
                && !OuterBindings::contains(outer.flat(), key)
                && !Self::contains(&bare, key)
            {
                scoped.push(key);
            }
        });
        Self::sort(&mut scoped);
        let shadowed = outer.shadowed().iter().map(|&(key, _)| key).collect();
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
    /// are renamed only when their scope is reopened. A port key which the
    /// outermost product also uses beside the port, as that of the consumed
    /// `Q_i` in `S_i dot(Q_i, P)`, is a shadowed binding instead.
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

    fn sort(keys: &mut Vec<SlotKey>) {
        keys.sort_unstable_by(compare_slot_key);
        keys.dedup();
    }

    fn contains(keys: &[SlotKey], key: SlotKey) -> bool {
        keys.binary_search_by(|candidate| compare_slot_key(candidate, &key))
            .is_ok()
    }
}

/// One outer use of a key by one product factor.
#[derive(Clone, Copy, Debug)]
struct FactorUse {
    key: SlotKey,
    factor: usize,
    /// Port-written, shadowed, flat and bare uses together.
    uses: usize,
    port: bool,
}

impl FactorUse {
    /// The factors of one key group, in factor order.
    fn holders(group: &[Self]) -> Vec<RetainingFactor> {
        group
            .iter()
            .map(|holder| RetainingFactor {
                factor: holder.factor,
                port: holder.port,
            })
            .collect()
    }
}

impl SymbolicTensor<PartialStructure> {
    /// The most renaming rounds of one hygienic preparation or one reopening
    /// reconciliation, matching the producer-scope rounds of
    /// [`Self::resolve_private_collisions_for_product`]. A round renames
    /// further bindings only when an earlier one rebuilt a payload which
    /// exposed them, as merging the spellings `h(7)` and `h(7,0)` can.
    pub(super) const FRESHENING_ROUNDS: usize = 16;

    /// The outer bindings of this payload, computed once per tensor unless a
    /// producer already supplied them.
    ///
    /// # Errors
    /// Returns an admission error if the tensor is unpublished or its
    /// retained regional facts are invalid.
    pub(crate) fn outer_bindings(&self) -> Result<Arc<OuterBindings>, TensorInferenceError> {
        if let Some(bindings) = self.work.outer_bindings.get() {
            return Ok(Arc::clone(bindings));
        }
        self.proofs.require_admitted()?;
        let computed = OuterBindings::compute(self)?;
        let bindings = if computed.is_empty() {
            OuterBindings::empty()
        } else {
            Arc::new(computed)
        };
        let _ = self.work.outer_bindings.set(Arc::clone(&bindings));
        Ok(bindings)
    }

    /// Supply the outer bindings which a producer derived for this payload.
    /// Unit-test debug builds check them against [`OuterBindings::compute`].
    pub(crate) fn seed_outer_bindings(&self, bindings: Arc<OuterBindings>) {
        #[cfg(all(test, debug_assertions))]
        if let Ok(computed) = {
            let _debug = DebugInference::enter();
            OuterBindings::compute(self)
        } {
            debug_assert_eq!(
                *bindings, computed,
                "propagated outer bindings of {}",
                self.expression
            );
        }
        let _ = self.work.outer_bindings.set(bindings);
    }

    /// Every explicit use which a surrounding product meets: the explicit
    /// ports and the [outer bindings](Self::outer_bindings).
    ///
    /// # Errors
    /// Returns an admission error if the tensor is unpublished or its
    /// retained regional facts are invalid.
    pub(crate) fn outer_index_counts(&self) -> Result<ExplicitIndexCounts, TensorInferenceError> {
        let mut counts = ExplicitIndexCounts::from_interface(&self.structure);
        for (key, count) in self.outer_bindings()?.uses() {
            counts.add(key, count);
        }
        Ok(counts)
    }

    /// Every live explicit use of this published payload, with its public
    /// ports, counted as the producer accounts for it: each additive branch
    /// and closed power base in its own scope. Nothing is retained.
    ///
    /// # Errors
    /// Returns an admission error for an unpublished payload or missing
    /// regional facts, and a multiplicity error for an invalid nested scope.
    pub(crate) fn live_index_counts(&self) -> Result<ExplicitIndexCounts, TensorInferenceError> {
        self.proofs.require_admitted()?;
        let mut counts = ExplicitIndexCounts::from_interface(&self.structure);
        let payload = self.expression.as_view();
        if matches!(payload, AtomView::Add(_))
            && self.structure.canonical().is_scalar()
            && self.proofs.owns_expression(payload)
        {
            return Ok(counts);
        }
        if !payload.is_zero() && InterfaceInference::contains_tensor_symbol(payload) {
            let (proofs, _) = self.producer_context();
            counts.branch_max(&InterfaceInference::produced_occurrences(
                payload,
                &mut SlotMatcher::default(),
                &proofs,
            )?);
        }
        Ok(counts)
    }

    /// Bare outer slot reservations of a tensor-free factor when it joins a
    /// product containing tensor symbols. Alone, a tensor-free scalar is
    /// opaque; beside a tensor, its bare slots reserve their names in the
    /// enclosing product.
    fn product_factor_bare_counts(&self) -> Option<ExplicitIndexCounts> {
        let payload = self.expression.as_view();
        if matches!(payload, AtomView::Num(_) | AtomView::Var(_))
            || !self.is_scalar()
            || InterfaceInference::contains_tensor_symbol(payload)
        {
            return None;
        }
        let counts = ExplicitIndexCounts::from_atom(payload, &mut SlotMatcher::default());
        (!counts.is_empty() || counts.overflow().is_some()).then_some(counts)
    }

    fn factors_contain_tensor(factors: &[&Self]) -> bool {
        factors.iter().any(|factor| {
            !factor.is_scalar()
                || InterfaceInference::contains_tensor_symbol(factor.expression.as_view())
        })
    }

    /// Reject a product of `sources` which would use an explicit key more
    /// than twice in its outermost product. Materialized open markers of a
    /// positional source are positional occurrences, not named uses.
    ///
    /// # Errors
    /// Returns an admission error for unpublished or invalid sources and a
    /// multiplicity error for a third use.
    pub(crate) fn validate_outer_product(sources: &[&Self]) -> Result<(), TensorCompositionError> {
        let has_tensor = Self::factors_contain_tensor(sources);
        let mut product = ExplicitIndexCounts::default();
        for source in sources {
            let mut counts = source.outer_index_counts()?;
            if has_tensor && let Some(bare) = source.product_factor_bare_counts() {
                counts.append(&bare);
            }
            if source.structure.has_unresolved_ports() {
                let mut failure = None;
                counts.retain(
                    |slot| match CookSettings::index_has_open_port(slot.aind()) {
                        Ok(open) => !open,
                        Err(error) => {
                            failure.get_or_insert(error);
                            true
                        }
                    },
                );
                if let Some(error) = failure {
                    return Err(error.into());
                }
            }
            product.append(&counts);
        }
        product.validate()
    }

    /// The outer uses of every factor, by key, in key and then factor order.
    fn factor_uses(factors: &[&Self]) -> Result<Vec<FactorUse>, TensorInferenceError> {
        let has_tensor = Self::factors_contain_tensor(factors);
        let mut uses = Vec::new();
        for (factor, source) in factors.iter().enumerate() {
            let bindings = source.outer_bindings()?;
            let start = uses.len();
            for slot in source.structure.logical_slots() {
                if let PartialIndex::Explicit(index) = slot.aind {
                    uses.push(FactorUse {
                        key: slot.rep().base().slot(index),
                        factor,
                        uses: 1,
                        port: true,
                    });
                }
            }
            for (key, count) in bindings.uses() {
                uses.push(FactorUse {
                    key,
                    factor,
                    uses: count,
                    port: false,
                });
            }
            if has_tensor && let Some(bare) = source.product_factor_bare_counts() {
                for (slot, count) in bare.entries() {
                    uses.push(FactorUse {
                        key: OuterBindings::base_key(slot),
                        factor,
                        uses: count,
                        port: false,
                    });
                }
                if let Some(slot) = bare.overflow() {
                    uses.push(FactorUse {
                        key: OuterBindings::base_key(slot),
                        factor,
                        uses: 3,
                        port: false,
                    });
                }
            }
            let own = &mut uses[start..];
            own.sort_by(|left, right| compare_slot_key(&left.key, &right.key));
            let mut merged = start;
            for position in start..uses.len() {
                let current = uses[position];
                if merged > start && compare_slot_key(&uses[merged - 1].key, &current.key).is_eq() {
                    let previous = &mut uses[merged - 1];
                    previous.uses += current.uses;
                    previous.port |= current.port;
                } else {
                    uses[merged] = current;
                    merged += 1;
                }
            }
            uses.truncate(merged);
        }
        uses.sort_by(|left, right| {
            compare_slot_key(&left.key, &right.key).then_with(|| left.factor.cmp(&right.factor))
        });
        Ok(uses)
    }

    /// Visit every key which several `factors` use, with each factor's use,
    /// in key order.
    fn shared_factor_uses(
        factors: &[&Self],
        mut visit: impl FnMut(SlotKey, &[FactorUse]),
    ) -> Result<(), TensorInferenceError> {
        let uses = Self::factor_uses(factors)?;
        for group in uses.chunk_by(|left, right| compare_slot_key(&left.key, &right.key).is_eq()) {
            if group.len() >= 2 {
                visit(group[0].key, group);
            }
        }
        Ok(())
    }

    /// Whether a product of exactly two factors shares a named key which it
    /// must resolve, as [`KeyCollision::requires_resolution`] decides.
    ///
    /// Factors without a flat or shadowed binding have nothing to rename, so
    /// the common binary product of such factors prepares nothing.
    ///
    /// # Errors
    /// Returns an admission error if either factor's metadata is invalid.
    pub(super) fn pair_collides(factors: [&Self; 2]) -> Result<bool, TensorInferenceError> {
        let mut renamable = false;
        for factor in factors {
            renamable |= factor.outer_bindings()?.has_private();
        }
        if !renamable {
            return Ok(false);
        }
        let mut collides = false;
        Self::shared_factor_uses(&factors, |key, group| {
            collides |= KeyCollision::requires_resolution(
                key,
                group.iter().map(|holder| holder.uses).sum(),
                &FactorUse::holders(group),
            );
        })?;
        Ok(collides)
    }

    /// The named keys which a product of `factors` must resolve, as
    /// [`KeyCollision::requires_resolution`] decides, in exact key order.
    ///
    /// Only the public ports and outer bindings of each factor are read. Keys
    /// without a named identity, such as materialized open markers, are never
    /// bindings and are skipped.
    ///
    /// # Errors
    /// Returns an admission error if a factor's metadata is invalid.
    pub(super) fn product_collisions(
        factors: &[Cow<'_, Self>],
    ) -> Result<Vec<KeyCollision>, TensorInferenceError> {
        let factors = factors.iter().map(Cow::as_ref).collect::<Vec<_>>();
        let mut collisions = Vec::new();
        Self::shared_factor_uses(&factors, |key, group| {
            let holders = FactorUse::holders(group);
            if KeyCollision::requires_resolution(
                key,
                group.iter().map(|holder| holder.uses).sum(),
                &holders,
            ) {
                collisions.push(KeyCollision {
                    key,
                    factors: holders,
                });
            }
        })?;
        Ok(collisions)
    }

    /// The first key, in exact key order, which a product of `factors`
    /// would use more than twice in its outermost product.
    ///
    /// # Errors
    /// Returns an admission error if a factor's metadata is invalid.
    pub(super) fn first_product_overflow(
        factors: &[&Self],
    ) -> Result<Option<SlotKey>, TensorInferenceError> {
        let uses = Self::factor_uses(factors)?;
        let mut overflow = None::<SlotKey>;
        for group in uses.chunk_by(|left, right| compare_slot_key(&left.key, &right.key).is_eq()) {
            let key = group[0].key;
            if group.iter().map(|holder| holder.uses).sum::<usize>() > 2
                && overflow.is_none_or(|first| key < first)
            {
                overflow = Some(key);
            }
        }
        Ok(overflow)
    }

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
    /// opaque. Regional and raw leaf facts and private owners are transported
    /// by [`Self::renamed_slot_keys`], or, when a public port or a bare slot
    /// shares a selected key, by the region-aware
    /// [`Self::freshened_slot_keys`], which moves only the private uses.
    /// Without a selected binding the tensor is borrowed unchanged.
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
    /// - When another factor writes the key otherwise, as a public port or a
    ///   bare slot, every factor binding it privately takes a fresh dummy, so
    ///   the port keeps its name.
    /// - When every factor writing the key binds it privately, the leftmost
    ///   keeps its spelling and every later one takes its own fresh dummy.
    ///
    /// Renaming can expose further bindings. Spenso reads `h(7)` and
    /// `h(7,0)` as one index, so renaming `h` in
    /// `B_h (A_h R_j S_j + A_{h(7,0)} R_j S_j)` merges the summands, and the
    /// pair `j`, scoped in each summand before, becomes flat. Collisions are
    /// therefore resolved to a fixed point; see
    /// [`Self::freshen_colliding_private_bindings`].
    ///
    /// Collisions which renaming cannot resolve, such as an ambiguous public
    /// port, reach product planning unchanged and are reported there.
    /// Candidates come from the public ports and
    /// [outer bindings](Self::outer_bindings) of the factors alone, so a
    /// binary product whose factors bind nothing beyond their ports prepares
    /// nothing. Otherwise only a factor using a candidate without exposing it
    /// as a public port is classified, dummies are reserved once per round
    /// across all factors, and each affected factor is renamed once per round.
    ///
    /// A pair which no factor's outermost product writes, such as one which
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
            2 if !claimed => Self::pair_collides([factor(0), factor(1)])?,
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
    /// which was scoped before. Rounds therefore repeat until none selects a
    /// binding: once renaming exposed nothing, the next round finds no
    /// collision, or one which selects no binding, and stops.
    /// [`Self::FRESHENING_ROUNDS`] bounds the rounds; a collision left after
    /// them reaches product planning unchanged and is reported there.
    fn freshen_colliding_private_bindings(
        factors: &mut ResolvedPartialGroup<'_>,
    ) -> Result<(), TensorInferenceError> {
        for _ in 0..Self::FRESHENING_ROUNDS {
            let collisions = Self::product_collisions(factors)?;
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
            // beside the port, which its outer bindings alone rule out for
            // an ordinary port: such a holder never classifies its payload.
            let private = holders
                .iter()
                .map(|holder| {
                    let factor = &factors[holder.factor];
                    Ok(if holder.port {
                        OuterBindings::contains(factor.outer_bindings()?.shadowed(), *key)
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
    /// merged producer owners, then retire the owners of a zero or reconcile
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
            product.retire_zero_owners();
            return Ok(product);
        }
        product.with_reopened_scopes_reconciled(self.factors())
    }
}
