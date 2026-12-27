//! Transient explicit-index multiplicities of one payload scope.
//!
//! Admission and checked rewrites count the explicit identities which one
//! multiplicative scope writes, reject a third use of any of them, and then
//! discard the counts: an admitted tensor keeps only its public interface, its
//! live private bindings and its payload, never a record of erased indices.
use super::TensorCompositionError;
use crate::tensor::inference::InterfaceInference;
use ahash::AHashMap;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
use spenso::structure::representation::{LibraryRep, RepName, Representation};
use spenso::structure::slot::{IsAbstractSlot, Slot, SlotMatcher};
use std::cmp::Ordering;
use std::mem;
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder};

type SlotKey = Slot<LibraryRep, AbstractIndex>;

/// Exact base-representation, dimension and index ordering for collision keys.
/// Opposite orientations share a key while retaining independent use bounds.
pub(crate) fn compare_slot_key(left: &SlotKey, right: &SlotKey) -> Ordering {
    left.rep()
        .base()
        .rep
        .cmp(&right.rep().base().rep)
        .then_with(|| left.rep().dim.cmp(&right.rep().dim))
        .then_with(|| left.aind().cmp(&right.aind()))
}

/// Packed total, base-orientation and dual-orientation bounds of one key.
///
/// Each field saturates at three, the first invalid multiplicity. Alternative
/// branches take per-field maxima, so both orientation bounds can be present
/// without their sum reaching the total.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Bounds(u8);

impl Bounds {
    fn new(total: usize, base: usize, dual: usize) -> Self {
        let field = |value: usize| value.min(3) as u8;
        Self(field(total) | (field(base) << 2) | (field(dual) << 4))
    }

    fn total(self) -> usize {
        usize::from(self.0 & 3)
    }

    fn base(self) -> usize {
        usize::from((self.0 >> 2) & 3)
    }

    fn dual(self) -> usize {
        usize::from((self.0 >> 4) & 3)
    }

    fn combine(self, other: Self, alternatives: bool) -> Self {
        let merge = |left: usize, right: usize| {
            if alternatives {
                left.max(right)
            } else {
                left.saturating_add(right)
            }
        };
        Self::new(
            merge(self.total(), other.total()),
            merge(self.base(), other.base()),
            merge(self.dual(), other.dual()),
        )
    }
}

/// Explicit identities visible in one multiplicative scope, in total key order.
///
/// Each entry keeps the first observed orientation of its key as its
/// representative and packs the total use count with independent per-variance
/// bounds. Additive and closed power scopes hide their internal identities
/// before exporting their boundary observations, so these counts describe one
/// payload at one time and are never persisted with a tensor.
#[derive(Clone, Debug, Default)]
pub(crate) struct ExplicitIndexCounts {
    entries: Vec<(SlotKey, Bounds)>,
    /// Admission defers its first third-occurrence error until scope validation
    /// finishes. Invalid local branches must not disappear during scoping.
    overflow: Option<SlotKey>,
    /// A queried pair may live in a closed power scope rather than the outer scope.
    pub(crate) selected_pair: bool,
}

impl ExplicitIndexCounts {
    /// Count the explicit identities of `value`, keeping every additive branch
    /// and closed power base in its own scope.
    pub(crate) fn from_atom(value: AtomView<'_>, slots: &mut SlotMatcher) -> Self {
        InterfaceInference::index_occurrences(value, slots, &mut AHashMap::new())
    }

    /// [`Self::from_atom`] counting only structural tensor ports, skipping bare
    /// scalar slots such as `mink(4, i)`.
    pub(crate) fn from_atom_ports(value: AtomView<'_>, slots: &mut SlotMatcher) -> Self {
        InterfaceInference::index_port_occurrences(value, slots, &mut AHashMap::new())
    }

    /// Seed explicitly declared public ports, including the nominal ports of zero.
    pub(crate) fn from_interface(interface: &PartialStructure) -> Self {
        let mut counts = Self::default();
        for slot in interface.logical_slots() {
            if let PartialIndex::Explicit(index) = slot.aind {
                counts.add(slot.rep().slot(index), 1);
            }
        }
        counts
    }

    /// Counts of a product whose graph edges contract `left` with `right`.
    ///
    /// With both retained `interfaces`, the product of the two projections
    /// onto their exported ports records collisions between those ports. The
    /// result is the branch maximum with both sources, so an identity which
    /// either side binds internally is still checked against the other side's
    /// exported uses of the same key.
    pub(crate) fn contracted(
        left: &Self,
        right: &Self,
        interfaces: Option<(&PartialStructure, &PartialStructure)>,
    ) -> Self {
        let mut counts = interfaces.map_or_else(Self::default, |(left_scope, right_scope)| {
            let mut active = left.exported_through(left_scope);
            active.append(&right.exported_through(right_scope));
            active
        });
        counts.branch_max(left);
        counts.branch_max(right);
        counts
    }

    /// The keys of `interface` with their counts here, bounded below by the
    /// declared ports themselves.
    fn exported_through(&self, interface: &PartialStructure) -> Self {
        let boundary = Self::from_interface(interface);
        let mut exported = self.clone();
        exported.retain(|slot| boundary.count(*slot) != 0);
        exported.branch_max(&boundary);
        exported
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Every key with its total multiplicity, saturated at three.
    pub(crate) fn entries(&self) -> impl Iterator<Item = (SlotKey, usize)> + '_ {
        self.entries
            .iter()
            .map(|&(slot, bounds)| (slot, bounds.total()))
    }

    /// Total multiplicity and independent per-variance branch bounds.
    pub(crate) fn oriented_entries(
        &self,
    ) -> impl Iterator<Item = (SlotKey, usize, usize, usize)> + '_ {
        self.entries
            .iter()
            .map(|&(slot, bounds)| (slot, bounds.total(), bounds.base(), bounds.dual()))
    }

    fn position(&self, slot: &SlotKey) -> Result<usize, usize> {
        self.entries
            .binary_search_by(|(candidate, _)| compare_slot_key(candidate, slot))
    }

    /// The total multiplicity of the key of `target`, in either orientation.
    pub(crate) fn count(&self, target: SlotKey) -> usize {
        self.position(&target)
            .map_or(0, |position| self.entries[position].1.total())
    }

    /// Whether these counts bound no more uses than `source` for every key,
    /// total and orientation alike, and introduce no key it lacks.
    pub(crate) fn is_bounded_by(&self, source: &Self) -> bool {
        (self.overflow.is_none() || source.overflow.is_some())
            && self.entries.iter().all(|(slot, bounds)| {
                source.position(slot).is_ok_and(|position| {
                    let limit = source.entries[position].1;
                    bounds.total() <= limit.total()
                        && bounds.base() <= limit.base()
                        && bounds.dual() <= limit.dual()
                })
            })
    }

    pub(crate) fn add(&mut self, slot: SlotKey, count: usize) {
        let (base, dual) = if slot.rep().rep.is_base() {
            (count, 0)
        } else {
            (0, count)
        };
        self.add_oriented(slot, count, base, dual);
    }

    pub(crate) fn add_oriented(&mut self, slot: SlotKey, count: usize, base: usize, dual: usize) {
        if count == 0 {
            return;
        }
        let bounds = Bounds::new(count, base, dual);
        let combined = match self.position(&slot) {
            Ok(position) => {
                let combined = self.entries[position].1.combine(bounds, false);
                self.entries[position].1 = combined;
                combined
            }
            Err(position) => {
                self.entries.insert(position, (slot, bounds));
                bounds
            }
        };
        if combined.total() > 2 {
            self.overflow.get_or_insert(slot);
        }
    }

    /// Multiply by `other`: totals and bounds add per key.
    pub(crate) fn append(&mut self, other: &Self) {
        self.merge(other, false);
    }

    /// Take the per-key maxima with an alternative branch `other`.
    pub(crate) fn branch_max(&mut self, other: &Self) {
        self.merge(other, true);
    }

    fn merge(&mut self, other: &Self, alternatives: bool) {
        self.selected_pair |= other.selected_pair;
        if self.overflow.is_none() {
            self.overflow = other.overflow;
        }
        if other.entries.is_empty() {
            return;
        }
        if self.entries.is_empty() {
            self.entries.clone_from(&other.entries);
            return;
        }
        let mut merged = Vec::with_capacity(self.entries.len() + other.entries.len());
        let mut left = self.entries.iter().copied().peekable();
        let mut right = other.entries.iter().copied().peekable();
        loop {
            let entry = match (left.peek(), right.peek()) {
                (Some(&(left_slot, left_bounds)), Some(&(right_slot, right_bounds))) => {
                    match compare_slot_key(&left_slot, &right_slot) {
                        Ordering::Less => left.next(),
                        Ordering::Greater => right.next(),
                        Ordering::Equal => {
                            left.next();
                            right.next();
                            Some((left_slot, left_bounds.combine(right_bounds, alternatives)))
                        }
                    }
                }
                (Some(_), None) => left.next(),
                (None, Some(_)) => right.next(),
                (None, None) => break,
            };
            let (slot, bounds) = entry.expect("peek established a remaining entry");
            if bounds.total() > 2 {
                self.overflow.get_or_insert(slot);
            }
            merged.push((slot, bounds));
        }
        self.entries = merged;
    }

    pub(crate) fn retain(&mut self, mut keep: impl FnMut(&SlotKey) -> bool) {
        self.entries.retain(|(slot, _)| keep(slot));
    }

    /// Repeat every use `repetitions` times, as an open power base does.
    pub(crate) fn repeat(&mut self, repetitions: usize) {
        if repetitions == 0 {
            self.entries.clear();
        } else if repetitions > 1 {
            for (slot, bounds) in &mut self.entries {
                *bounds = Bounds::new(
                    bounds.total().saturating_mul(repetitions),
                    bounds.base().saturating_mul(repetitions),
                    bounds.dual().saturating_mul(repetitions),
                );
                if bounds.total() > 2 {
                    self.overflow.get_or_insert(*slot);
                }
            }
        }
    }

    /// Transport every identity with `map`. Opposite orientations of one key
    /// which map to different keys keep their own bounds; orientations which
    /// map onto one key add, bounded by the source total.
    #[cfg(any(test, debug_assertions))]
    pub(crate) fn mapped<E>(
        &self,
        mut map: impl FnMut(SlotKey) -> Result<SlotKey, E>,
    ) -> Result<Self, E> {
        let mut mapped = Self {
            selected_pair: self.selected_pair,
            ..Self::default()
        };
        for (slot, total, base, dual) in self.oriented_entries() {
            let representation = slot.rep().base();
            let images = [
                (base, representation.slot(slot.aind())),
                (dual, representation.dual().slot(slot.aind())),
            ];
            let mut targets = Vec::with_capacity(2);
            for (count, source) in images {
                if count != 0 {
                    targets.push((map(source)?, count));
                }
            }
            match targets.as_slice() {
                [(left, left_count), (right, right_count)]
                    if compare_slot_key(left, right).is_eq() =>
                {
                    let mut bounds = [0usize; 2];
                    for (target, count) in [(left, left_count), (right, right_count)] {
                        let orientation = usize::from(!target.rep().rep.is_base());
                        bounds[orientation] = bounds[orientation].saturating_add(*count).min(total);
                    }
                    let representative = if bounds[0] != 0 {
                        left.rep().base().slot(left.aind())
                    } else {
                        left.rep().base().dual().slot(left.aind())
                    };
                    mapped.add_oriented(representative, total, bounds[0], bounds[1]);
                }
                targets => {
                    for &(target, count) in targets {
                        let count = count.min(total);
                        let (base, dual) = if target.rep().rep.is_base() {
                            (count, 0)
                        } else {
                            (0, count)
                        };
                        mapped.add_oriented(target, count, base, dual);
                    }
                }
            }
        }
        if mapped.overflow.is_none()
            && let Some(slot) = self.overflow
        {
            mapped.overflow = Some(map(slot)?);
        }
        Ok(mapped)
    }

    pub(crate) fn overflow(&self) -> Option<SlotKey> {
        self.overflow
    }

    pub(crate) fn validate(&self) -> Result<(), TensorCompositionError> {
        if let Some(slot) = self.overflow {
            return Err(TensorCompositionError::InvalidExplicitMultiplicity {
                index: slot.aind(),
                occurrences: 3,
            });
        }
        Ok(())
    }

    /// Every explicit slot written in `value` (with exact orientation and
    /// positive integer power repetition, taking branch maxima over sums)
    /// without stripping summand- or power-local pairs.
    #[cfg(debug_assertions)]
    pub(crate) fn unscoped_from_atom(value: AtomView<'_>, slots: &mut SlotMatcher) -> Self {
        WrittenIndexUses::distributed(value, slots).into()
    }
}

impl From<WrittenIndexUses> for ExplicitIndexCounts {
    fn from(written: WrittenIndexUses) -> Self {
        let mut entries = written.uses.into_values().collect::<Vec<_>>();
        entries.sort_unstable_by(|(left, _), (right, _)| compare_slot_key(left, right));
        let overflow = entries
            .iter()
            .find(|(_, bounds)| bounds.total() > 2)
            .map(|&(slot, _)| slot);
        Self {
            entries,
            overflow,
            selected_pair: false,
        }
    }
}

/// The identity of an explicit index under [`compare_slot_key`], shared by
/// both orientations of its base representation and dimension.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct IndexIdentity {
    representation: Representation<LibraryRep>,
    index: AbstractIndex,
}

impl From<SlotKey> for IndexIdentity {
    fn from(slot: SlotKey) -> Self {
        Self {
            representation: slot.rep().base(),
            index: slot.aind(),
        }
    }
}

/// Which pairs a [`WrittenIndexUses`] walk keeps inside nested scopes.
#[derive(Clone, Copy, Debug)]
enum WrittenScope {
    /// Every use in one term of the distributed expression, including the
    /// pairs that a summand or a power base closes. Positive integer powers
    /// repeat their base.
    Distributed,
    /// Only the uses of the outermost term itself. A summand, power base or
    /// exponent exports just its unpaired indices, which an integer power
    /// repeats, as admission scopes them.
    Term,
}

impl WrittenScope {
    fn exported(self, mut uses: WrittenIndexUses) -> WrittenIndexUses {
        if let Self::Term = self {
            uses.uses.retain(|_, (_, bounds)| bounds.total() == 1);
        }
        uses
    }

    fn repetitions(self, exponent: AtomView<'_>) -> Option<usize> {
        let exponent = i64::try_from(exponent).ok()?;
        let repetitions = match self {
            Self::Distributed => u64::try_from(exponent).ok()?,
            Self::Term => exponent.unsigned_abs(),
        };
        // Saturated bounds stop at three uses.
        (repetitions > 1).then(|| repetitions.min(3) as usize)
    }
}

/// Explicit-index uses that one term of an expression writes, read from its
/// syntax alone: no interface is inferred. A self-loop counts both of its
/// slots, a product adds the uses of its factors and a sum takes the most
/// uses of any summand.
///
/// Each identity keeps one of its written orientations as a representative,
/// with packed [`Bounds`]. Uses accumulate in hashed entries and merges fold
/// the smaller side into the larger, so a wide sum or product costs one
/// linear pass.
#[derive(Clone, Debug, Default)]
pub(crate) struct WrittenIndexUses {
    uses: AHashMap<IndexIdentity, (SlotKey, Bounds)>,
}

/// A function that [`WrittenIndexUses::renamed_in_term`] rebuilt with a
/// renamed port: its exact source and its renamed form.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct RenamedLeaf {
    pub(crate) source: Atom,
    pub(crate) renamed: Atom,
}

impl WrittenIndexUses {
    /// Every use in one term of `value` written out, including the pairs that
    /// its summands and power bases close.
    pub(crate) fn distributed(value: AtomView<'_>, slots: &mut SlotMatcher) -> Self {
        Self::written(value, slots, WrittenScope::Distributed)
    }

    /// The uses of the term `value` itself. A pair that one of its summands,
    /// power bases or exponents closes stays in that scope, while a self-loop
    /// leaf or an indexed power uses its index twice in the term.
    pub(crate) fn term(value: AtomView<'_>, slots: &mut SlotMatcher) -> Self {
        Self::written(value, slots, WrittenScope::Term)
    }

    /// Rename the index of `from` to `to` in every slot that [`Self::term`]
    /// counts for it in `value`, keeping each slot's representation,
    /// dimension and orientation. A summand, power base or exponent which
    /// closes that index itself keeps its own pair, and scalar metadata is
    /// unchanged. Returns `None` if a bare slot outside any tensor writes the
    /// index: such a reservation cannot be renamed.
    ///
    /// Each function with a renamed port is pushed to `leaves` with its exact
    /// source, so that no caller rebuilds the source from its slots. Only
    /// functions with a renamed argument are rebuilt: unchanged ones are
    /// copied, without replaying their normalization callbacks.
    pub(crate) fn renamed_in_term(
        value: AtomView<'_>,
        from: SlotKey,
        to: AbstractIndex,
        slots: &mut SlotMatcher,
        leaves: &mut Vec<RenamedLeaf>,
    ) -> Option<Atom> {
        Self::renamed(value, IndexIdentity::from(from), to, slots, true, leaves)
    }

    fn renamed(
        value: AtomView<'_>,
        from: IndexIdentity,
        to: AbstractIndex,
        slots: &mut SlotMatcher,
        bare: bool,
        leaves: &mut Vec<RenamedLeaf>,
    ) -> Option<Atom> {
        if value
            .get_symbol()
            .is_some_and(|symbol| SPENSO_TAG.is_scalar_metadata(symbol))
        {
            return Some(value.to_owned());
        }
        if let Ok(mut slot) = slots.parse::<LibraryRep, AbstractIndex>(value) {
            if IndexIdentity::from(slot) != from {
                return Some(value.to_owned());
            }
            if bare {
                return None;
            }
            slot.aind = to;
            return Some(slot.to_atom());
        }
        if slots.parse_representation::<LibraryRep>(value).is_ok() {
            return Some(value.to_owned());
        }
        match value {
            AtomView::Fun(function) => {
                let symbol = function.get_symbol();
                let mut arguments = Vec::with_capacity(function.get_nargs());
                let mut changed = false;
                let mut renamed_port = false;
                for (position, argument) in function.iter().enumerate() {
                    // A slot operand off a structural port position, as of a
                    // broadcast, is a bare scalar literal like one in a
                    // product: it reserves its name and cannot be renamed.
                    if !InterfaceInference::explicit_index_argument(symbol, argument, slots) {
                        arguments.push(argument.to_owned());
                        continue;
                    }
                    let bare = !InterfaceInference::structural_port_position(symbol, position);
                    let renamed = Self::renamed(argument, from, to, slots, bare, leaves)?;
                    if renamed.as_view() != argument {
                        changed = true;
                        renamed_port |= slots.parse::<LibraryRep, AbstractIndex>(argument).is_ok();
                    }
                    arguments.push(renamed);
                }
                if !changed {
                    return Some(value.to_owned());
                }
                let renamed = FunctionBuilder::new(symbol).add_args(&arguments).finish();
                if renamed_port {
                    leaves.push(RenamedLeaf {
                        source: value.to_owned(),
                        renamed: renamed.clone(),
                    });
                }
                Some(renamed)
            }
            AtomView::Add(sum) => sum
                .iter()
                .map(|term| Self::renamed_export(term, from, to, slots, bare, leaves))
                .collect::<Option<Vec<_>>>()
                .map(Atom::sum),
            AtomView::Mul(product) => product
                .iter()
                .map(|factor| Self::renamed(factor, from, to, slots, bare, leaves))
                .collect::<Option<Vec<_>>>()
                .map(Atom::product),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let base = Self::renamed_export(base, from, to, slots, bare, leaves)?;
                Some(base.pow(Self::renamed_export(
                    exponent, from, to, slots, bare, leaves,
                )?))
            }
            _ => Some(value.to_owned()),
        }
    }

    /// Rename a nested scope only if it exports its single use of `from`, as
    /// [`WrittenScope::exported`] does. A pair it closes is its own.
    fn renamed_export(
        value: AtomView<'_>,
        from: IndexIdentity,
        to: AbstractIndex,
        slots: &mut SlotMatcher,
        bare: bool,
        leaves: &mut Vec<RenamedLeaf>,
    ) -> Option<Atom> {
        let exported = Self::term(value, slots)
            .uses
            .get(&from)
            .is_some_and(|(_, bounds)| bounds.total() == 1);
        if exported {
            Self::renamed(value, from, to, slots, bare, leaves)
        } else {
            Some(value.to_owned())
        }
    }

    fn written(value: AtomView<'_>, slots: &mut SlotMatcher, scope: WrittenScope) -> Self {
        let mut uses = Self::default();
        if value
            .get_symbol()
            .is_some_and(|symbol| SPENSO_TAG.is_scalar_metadata(symbol))
        {
            return uses;
        }
        if let Ok(slot) = slots.parse::<LibraryRep, AbstractIndex>(value) {
            uses.add(slot);
            return uses;
        }
        if slots.parse_representation::<LibraryRep>(value).is_ok() {
            return uses;
        }
        match value {
            AtomView::Fun(function) => {
                let symbol = function.get_symbol();
                for argument in function.iter() {
                    if InterfaceInference::explicit_index_argument(symbol, argument, slots) {
                        uses.append(Self::written(argument, slots, scope));
                    }
                }
            }
            AtomView::Add(sum) => {
                for term in sum.iter() {
                    uses.branch_max(scope.exported(Self::written(term, slots, scope)));
                }
            }
            AtomView::Mul(product) => {
                for factor in product.iter() {
                    uses.append(Self::written(factor, slots, scope));
                }
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let mut base_uses = scope.exported(Self::written(base, slots, scope));
                if let Some(repetitions) = scope.repetitions(exponent) {
                    base_uses.repeat(repetitions);
                }
                uses.append(base_uses);
                uses.append(scope.exported(Self::written(exponent, slots, scope)));
            }
            _ => {}
        }
        uses
    }

    /// The uses of the identity of `slot`, in either orientation, saturated
    /// at three.
    pub(crate) fn count(&self, slot: SlotKey) -> usize {
        self.uses
            .get(&IndexIdentity::from(slot))
            .map_or(0, |(_, bounds)| bounds.total())
    }

    /// The most uses of any one index, saturated at three.
    pub(crate) fn most(&self) -> usize {
        self.uses
            .values()
            .map(|(_, bounds)| bounds.total())
            .max()
            .unwrap_or(0)
    }

    /// Whether these uses close, by using it more than once, an index that
    /// `other` uses.
    pub(crate) fn closes_any(&self, other: &Self) -> bool {
        other.uses.keys().any(|identity| {
            self.uses
                .get(identity)
                .is_some_and(|(_, bounds)| bounds.total() > 1)
        })
    }

    /// The indices used more than once.
    pub(crate) fn repeated(&self) -> impl Iterator<Item = SlotKey> + '_ {
        self.uses
            .values()
            .filter(|(_, bounds)| bounds.total() > 1)
            .map(|&(slot, _)| slot)
    }

    fn add(&mut self, slot: SlotKey) {
        let (base, dual) = if slot.rep().rep.is_base() {
            (1, 0)
        } else {
            (0, 1)
        };
        let bounds = Bounds::new(1, base, dual);
        self.uses
            .entry(IndexIdentity::from(slot))
            .and_modify(|(_, merged)| *merged = merged.combine(bounds, false))
            .or_insert((slot, bounds));
    }

    /// Multiply by `other`: uses add per index.
    pub(crate) fn append(&mut self, other: Self) {
        self.merge(other, false);
    }

    /// Take the per-index maxima with an alternative branch `other`.
    pub(crate) fn branch_max(&mut self, other: Self) {
        self.merge(other, true);
    }

    /// Repeat every use `repetitions` times, as an open power base does.
    pub(crate) fn repeat(&mut self, repetitions: usize) {
        if repetitions == 0 {
            self.uses.clear();
        } else if repetitions > 1 {
            for (_, bounds) in self.uses.values_mut() {
                *bounds = Bounds::new(
                    bounds.total().saturating_mul(repetitions),
                    bounds.base().saturating_mul(repetitions),
                    bounds.dual().saturating_mul(repetitions),
                );
            }
        }
    }

    fn merge(&mut self, mut other: Self, alternatives: bool) {
        // Both combinations are symmetric, so the larger side can absorb the
        // smaller one.
        if other.uses.len() > self.uses.len() {
            mem::swap(self, &mut other);
        }
        for (identity, (slot, bounds)) in other.uses {
            self.uses
                .entry(identity)
                .and_modify(|(_, merged)| *merged = merged.combine(bounds, alternatives))
                .or_insert((slot, bounds));
        }
    }
}

/// Reject Einstein indices that occur more than twice in any additive branch.
///
/// The walk follows tensor-bearing arguments only, so representation-valued
/// scalar metadata is not mistaken for a structural port. Additive branches
/// are checked independently because each summand owns the same public
/// interface rather than contributing another occurrence of it.
pub fn validate_explicit_index_occurrences(atom: &Atom) -> Result<(), TensorCompositionError> {
    ExplicitIndexCounts::from_atom(atom.as_view(), &mut SlotMatcher::default()).validate()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support;
    use spenso::broadcast_symbol;
    use symbolica::parser::ParseSettings;
    use symbolica::symbol;

    fn parse(source: &str) -> Atom {
        test_support::test_initialize();
        SPENSO_TAG.tensor_symbol("written_uses::T");
        for head in ["p", "q"] {
            SPENSO_TAG.rank_one_tensor_symbol(&format!("written_uses::{head}"));
        }
        Atom::parse(source, "written_uses", ParseSettings::symbolica()).unwrap()
    }

    fn uses(source: &str, index: &str) -> (usize, usize) {
        let value = parse(source);
        let mut slots = SlotMatcher::default();
        let slot = slots
            .parse::<LibraryRep, AbstractIndex>(
                parse(&format!("spenso::mink(4,{index})")).as_view(),
            )
            .unwrap();
        (
            WrittenIndexUses::term(value.as_view(), &mut slots).count(slot),
            WrittenIndexUses::distributed(value.as_view(), &mut slots).count(slot),
        )
    }

    #[test]
    fn term_uses_keep_pairs_of_nested_scopes_inside_them() {
        let m = |index: &str| format!("spenso::mink(4,{index})");
        let (i, j) = (m("i"), m("j"));
        // Each entry gives the uses of i by the term itself and by one term of
        // its distributed expansion.
        for (source, expected) in [
            // A self-loop and an indexed power use i twice in their own term.
            (format!("T({i},{i})"), (2, 2)),
            (format!("T({i},{j})^2"), (2, 2)),
            (format!("T({i},{j})^-2"), (2, 1)),
            // Factors joined by i, and an open sum beside a factor.
            (format!("p({i})*T({i},{j})"), (2, 2)),
            (format!("(p({i})+q({i}))*T({i},{j})"), (2, 2)),
            // A summand, a closed power base and an exponent close their own
            // pairs, which their written expansion still meets.
            (format!("(p({i})*q({i})+x)*T({i},{j})"), (1, 3)),
            (format!("spenso::bracket(T({i},{i}))^2*p({i})"), (1, 3)),
            (format!("x^(p({i})*q({i}))*p({i})"), (1, 3)),
        ] {
            assert_eq!(uses(&source, "i"), expected, "{source}");
        }
    }

    #[test]
    fn renaming_a_term_index_keeps_the_pairs_of_nested_scopes() {
        let metadata = symbol!("written_uses::meta"; Scalar);
        assert!(SPENSO_TAG.is_scalar_metadata(metadata));
        let m = |index: &str| format!("spenso::mink(4,{index})");
        let (i, d) = (m("i"), m("d"));
        let (c, e) = ("spenso::cof(3,i)", "spenso::cof(3,d)");
        let mut slots = SlotMatcher::default();
        let from = slots
            .parse::<LibraryRep, AbstractIndex>(parse(&i).as_view())
            .unwrap();
        let to = slots
            .parse::<LibraryRep, AbstractIndex>(parse(&d).as_view())
            .unwrap()
            .aind();
        for (source, expected) in [
            // A summand or an exponent which closes i keeps its pair.
            (
                format!("T({i},{i})*(x+p({i})*q({i}))"),
                format!("T({d},{d})*(x+p({i})*q({i}))"),
            ),
            (
                format!("T({i},{i})*x^(p({i})*q({i}))"),
                format!("T({d},{d})*x^(p({i})*q({i}))"),
            ),
            // An open use inside a sum joins the pair of the term.
            (
                format!("p({i})*(p({i})+q({i}))"),
                format!("p({d})*(p({d})+q({d}))"),
            ),
            // Scalar metadata writes no port.
            (
                format!("T(meta({i}),{i},{i})"),
                format!("T(meta({i}),{d},{d})"),
            ),
        ] {
            let value = parse(&source);
            let mut leaves = Vec::new();
            let renamed = WrittenIndexUses::renamed_in_term(
                value.as_view(),
                from,
                to,
                &mut slots,
                &mut leaves,
            )
            .unwrap();
            assert_eq!(renamed, parse(&expected), "{source}");
            // Each leaf with a renamed port keeps its exact source; a leaf of
            // a nested scope that keeps its pair is not rebuilt.
            let tensors = |value: &Atom| {
                let mut tensors = Vec::new();
                value.visitor(&mut |node| {
                    if let AtomView::Fun(function) = node
                        && function
                            .get_symbol()
                            .get_name()
                            .starts_with("written_uses::")
                    {
                        tensors.push(node.to_owned());
                        return false;
                    }
                    true
                });
                tensors
            };
            let (written, rewritten) = (tensors(&value), tensors(&renamed));
            for leaf in &leaves {
                assert!(written.contains(&leaf.source), "{source}: {leaf:?}");
                assert!(rewritten.contains(&leaf.renamed), "{source}: {leaf:?}");
                assert_ne!(leaf.source, leaf.renamed, "{source}");
            }
            assert!(!leaves.is_empty(), "{source}");
        }
        // Both orientations of a representation share an identity, and each
        // keeps its orientation.
        let from = slots
            .parse::<LibraryRep, AbstractIndex>(parse(c).as_view())
            .unwrap();
        let value = parse(&format!("T({c},spenso::dind({c}))"));
        assert_eq!(
            WrittenIndexUses::renamed_in_term(
                value.as_view(),
                from,
                to,
                &mut slots,
                &mut Vec::new()
            )
            .unwrap(),
            parse(&format!("T({e},spenso::dind({e}))"))
        );
        // A bare reservation cannot be renamed.
        let value = parse(&format!("{i}*p({i})"));
        let from = slots
            .parse::<LibraryRep, AbstractIndex>(parse(&i).as_view())
            .unwrap();
        assert!(
            WrittenIndexUses::renamed_in_term(
                value.as_view(),
                from,
                to,
                &mut slots,
                &mut Vec::new()
            )
            .is_none()
        );
    }

    #[test]
    fn bare_operands_of_composite_functions_refuse_renaming() {
        let broadcast = broadcast_symbol!("written_uses::B");
        let m = |index: &str| format!("spenso::mink(4,{index})");
        let (i, d) = (m("i"), m("d"));
        let mut slots = SlotMatcher::default();
        let from = slots
            .parse::<LibraryRep, AbstractIndex>(parse(&i).as_view())
            .unwrap();
        let to = slots
            .parse::<LibraryRep, AbstractIndex>(parse(&d).as_view())
            .unwrap()
            .aind();
        // A slot operand of a broadcast is no port but a bare scalar literal
        // which reserves its name, as it does in a product.
        let bare = FunctionBuilder::new(broadcast)
            .add_arg(parse(&i))
            .add_arg(parse(&i))
            .finish();
        assert_eq!(
            WrittenIndexUses::term(bare.as_view(), &mut slots).count(from),
            2
        );
        assert!(
            WrittenIndexUses::renamed_in_term(
                bare.as_view(),
                from,
                to,
                &mut slots,
                &mut Vec::new()
            )
            .is_none()
        );
        // The ports of a tensor operand of that broadcast still rename.
        let operand = FunctionBuilder::new(broadcast)
            .add_arg(parse(&format!("T({i},{i})")))
            .finish();
        assert_eq!(
            WrittenIndexUses::renamed_in_term(
                operand.as_view(),
                from,
                to,
                &mut slots,
                &mut Vec::new()
            )
            .unwrap(),
            FunctionBuilder::new(broadcast)
                .add_arg(parse(&format!("T({d},{d})")))
                .finish()
        );
    }

    #[test]
    fn wide_sums_count_every_summand_once() {
        // Independently named contractions, as a long amplitude writes them.
        let terms = 20_000;
        let source = (0..terms)
            .map(|term| format!("p(spenso::mink(4,i{term}))*q(spenso::mink(4,i{term}))"))
            .collect::<Vec<_>>()
            .join("+");
        let value = parse(&format!("({source})*p(spenso::mink(4,j))"));
        let mut slots = SlotMatcher::default();
        let distributed = WrittenIndexUses::distributed(value.as_view(), &mut slots);
        assert_eq!(distributed.most(), 2);
        assert_eq!(distributed.repeated().count(), terms);
        assert_eq!(
            WrittenIndexUses::term(value.as_view(), &mut slots).most(),
            1
        );
        let counts = ExplicitIndexCounts::from(distributed);
        assert_eq!(counts.entries().count(), terms + 1);
        assert!(counts.overflow().is_none());
        assert!(
            counts
                .entries()
                .zip(counts.entries().skip(1))
                .all(|((left, _), (right, _))| compare_slot_key(&left, &right).is_lt())
        );
    }
}
