//! Transient explicit-index multiplicities of one payload scope.
//!
//! Admission and checked rewrites count the explicit identities which one
//! multiplicative scope writes, reject a third use of any of them, and then
//! discard the counts: an admitted tensor keeps only its public interface, its
//! live private bindings and its payload, never a record of erased indices.
use super::TensorCompositionError;
use crate::tensor::inference::InterfaceInference;
use ahash::AHashMap;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
use spenso::structure::representation::{LibraryRep, RepName};
use spenso::structure::slot::{IsAbstractSlot, Slot, SlotMatcher};
use std::cmp::Ordering;
use symbolica::atom::{Atom, AtomView};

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
        use spenso::network::tags::SPENSO_TAG;
        use symbolica::atom::AtomCore;

        let mut counts = Self::default();
        if value
            .get_symbol()
            .is_some_and(|symbol| SPENSO_TAG.is_scalar_metadata(symbol))
        {
            return counts;
        }
        if let Ok(slot) = slots.parse::<LibraryRep, AbstractIndex>(value) {
            counts.add(slot, 1);
            return counts;
        }
        if slots.parse_representation::<LibraryRep>(value).is_ok() {
            return counts;
        }
        match value {
            AtomView::Fun(function) => {
                let symbol = function.get_symbol();
                for argument in function.iter() {
                    if !InterfaceInference::explicit_index_argument(symbol, argument, slots) {
                        continue;
                    }
                    counts.append(&Self::unscoped_from_atom(argument, slots));
                }
            }
            AtomView::Add(sum) => {
                for term in sum.iter() {
                    counts.branch_max(&Self::unscoped_from_atom(term, slots));
                }
            }
            AtomView::Mul(product) => {
                for factor in product.iter() {
                    counts.append(&Self::unscoped_from_atom(factor, slots));
                }
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let mut base_counts = Self::unscoped_from_atom(base, slots);
                if let Ok(repeat) = i64::try_from(exponent)
                    && repeat > 1
                {
                    base_counts.repeat(repeat.min(3) as usize);
                }
                counts.append(&base_counts);
                counts.append(&Self::unscoped_from_atom(exponent, slots));
            }
            _ => {}
        }
        counts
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
