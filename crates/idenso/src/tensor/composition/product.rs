//! Sorted metadata products, with expression assembly independent of index history.
//!
//! Public ports and interior index history are merged separately: the free
//! interface, contractions and port ambiguity depend only on the factors'
//! public interfaces. Binary and batched products share the sorted canonical
//! orientation partitions; binary planning merges them pairwise.

use super::bindings::IndexBindings;
use super::{ExplicitIndexOccurrences, PortPair, ProductPlan, TensorCompositionError};
use crate::tensor::composition;
use crate::tensor::inference::TensorInferenceError;
use crate::tensor::{SymbolicTensor, TensorProofs};
use itertools::Itertools;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{
    PartialIndex, PartialSlot, PartialStructure, PartialStructureExt,
};
use spenso::structure::representation::{LibraryRep, RepName};
use spenso::structure::slot::{IsAbstractSlot, Slot};
use spenso::structure::{Canonicalized, OrderedStructure, SlotIndex, TensorStructure};
use std::borrow::Cow;
use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;
use std::iter;
use std::sync::Arc;
use symbolica::atom::{Atom, AtomView};

/// An exact named key: the base representation, dimension and index.
type NamedKey = Slot<LibraryRep, AbstractIndex>;

/// Canonical public ports of one factor in one orientation partition.
/// Splitting canonical ports by orientation makes every borrowed stream monotone
/// in exact base representation, dimension and index, including the dual stream.
#[derive(Clone, Copy, Debug)]
struct PortStream<'a> {
    slots: &'a [PartialSlot],
    interface: &'a PartialStructure,
    canonical_offset: usize,
}

impl<'a> PortStream<'a> {
    /// The canonical self-dual, base and dual partitions of an interface. Each
    /// is sorted in both exact key and canonical slot order, and the canonical
    /// order of all ports is their concatenation.
    fn partitions(interface: &'a PartialStructure) -> [Self; 3] {
        let ports = interface.canonical();
        let self_dual = ports.self_dual_slice();
        let base = ports.base_slice();
        [
            (self_dual, 0),
            (base, self_dual.len()),
            (ports.dual_slice(), self_dual.len() + base.len()),
        ]
        .map(|(slots, canonical_offset)| Self {
            slots,
            interface,
            canonical_offset,
        })
    }

    /// The logical operand position of a port of this stream.
    fn logical_position(self, position: usize) -> usize {
        self.interface
            .layout()
            .canonical_to_logical_position(self.canonical_offset + position)
    }

    /// The ports of this stream not marked in canonical `contracted`, in order.
    fn free_ports(self, contracted: &'a [bool]) -> impl Iterator<Item = PartialSlot> + 'a {
        self.slots
            .iter()
            .enumerate()
            .filter(move |(position, _)| !contracted[self.canonical_offset + position])
            .map(|(_, slot)| *slot)
    }
}

/// One cursor per nonempty stream; no per-port inventory survives a key.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct NamedCursor {
    key: NamedKey,
    factor: usize,
    stream: usize,
    position: usize,
}

/// A k-way merge of key-sorted streams, yielding each exact key once.
struct NamedKeyMerge(BinaryHeap<Reverse<NamedCursor>>);

impl NamedKeyMerge {
    fn new(cursors: Vec<NamedCursor>) -> Self {
        Self(cursors.into_iter().map(Reverse).collect())
    }

    /// Collect the cursors of the next smallest key in factor order, advancing
    /// each stream through `key`, which reads a stream position.
    fn next_group(
        &mut self,
        group: &mut Vec<NamedCursor>,
        key: impl Fn(&NamedCursor) -> Option<NamedKey>,
    ) -> Option<NamedKey> {
        group.clear();
        let first = self.0.peek()?.0.key;
        while let Some(&Reverse(cursor)) = self.0.peek()
            && cursor.key == first
        {
            self.0.pop();
            group.push(cursor);
            let next = NamedCursor {
                position: cursor.position + 1,
                ..cursor
            };
            if let Some(key) = key(&next) {
                self.0.push(Reverse(NamedCursor { key, ..next }));
            }
        }
        Some(first)
    }
}

#[derive(Clone, Copy, Debug)]
struct SourcePort {
    slot: PartialSlot,
    factor: usize,
    /// Logical source ports flattened in factor order, used only in diagnostics.
    position: usize,
}

impl SourcePort {
    /// Base and self-dual ports share orientation zero; dual ports use one.
    fn orientation(&self) -> usize {
        usize::from(!self.slot.rep().rep.is_base())
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct NamedStep {
    contractions: usize,
    /// An actual rank-one contraction needs this port, not a prefix interface.
    left_slot: Option<PartialSlot>,
}

/// The free interface and per-factor contractions of named public ports.
#[derive(Debug)]
struct NamedPorts {
    interface: PartialStructure,
    steps: Vec<NamedStep>,
}

/// The first ambiguous exact key, with a witness of flattened logical positions.
#[derive(Debug)]
struct NamedAmbiguity {
    key: NamedKey,
    pairs: Vec<PortPair>,
}

#[derive(Debug, Default)]
struct ProductOccurrence {
    representative: Option<Slot<LibraryRep, AbstractIndex>>,
    total: usize,
    base: usize,
    dual: usize,
}

impl ProductOccurrence {
    fn include(&mut self, history: &ExplicitIndexOccurrences, position: usize) {
        self.representative.get_or_insert(history.indices[position]);
        self.total = self
            .total
            .saturating_add(1 + usize::from(history.dummies[SlotIndex(position)]));
        let orientations = history.orientations[position];
        // Alternative branches can carry both bounds without carrying their sum.
        self.base = self.base.saturating_add(usize::from(orientations & 3));
        self.dual = self
            .dual
            .saturating_add(usize::from((orientations >> 2) & 3));
    }
}

#[derive(Debug)]
struct NamedProduct {
    interface: PartialStructure,
    occurrences: ExplicitIndexOccurrences,
    steps: Vec<NamedStep>,
}

impl ProductPlan {
    fn named_key(slot: PartialSlot) -> NamedKey {
        let PartialIndex::Explicit(index) = slot.aind else {
            unreachable!("a named stream contains only explicit indices");
        };
        slot.rep().base().slot(index)
    }

    /// Merge the uncontracted named ports of two interfaces in canonical order.
    ///
    /// `contracted` marks canonical storage positions of each operand. Merging
    /// the sorted orientation partitions pairwise reproduces the stable
    /// canonical sort of the free ports without sorting them again.
    pub(super) fn merge_free_ports(
        left: &PartialStructure,
        right: &PartialStructure,
        contracted: &[Vec<bool>; 2],
    ) -> PartialStructure {
        let [left_ports, right_ports] = [left, right].map(PortStream::partitions);
        let slots = (0..3).flat_map(|partition| {
            left_ports[partition]
                .free_ports(&contracted[0])
                .merge(right_ports[partition].free_ports(&contracted[1]))
        });
        Canonicalized::identity(OrderedStructure::from_sorted_slots(slots))
    }

    /// Plan a product of named interfaces and derive its free interface.
    /// Named slots determine every pairing, without the unresolved matching
    /// solver or any inspection of the tensor payloads.
    ///
    /// Self-dual ports can only contract with self-dual ports and valid base
    /// dualizable ports with dual ports, so one sorted pass per partition pair
    /// finds every candidate in `O(rank_l + rank_r)` time. Sorting `k`
    /// contracted pairs into logical `(left, right)` order adds `O(k log k)`;
    /// an ambiguous product falls back to [`composition::compatible_pairs`] to
    /// report all compatible pairs.
    pub(super) fn named(
        left: &PartialStructure,
        right: &PartialStructure,
    ) -> Result<(Self, PartialStructure), TensorCompositionError> {
        let [left_ports, right_ports] = [left, right].map(PortStream::partitions);
        let mut contracted =
            [left, right].map(|interface| vec![false; interface.canonical().order()]);
        let mut pairs = Vec::new();
        for (left_partition, right_partition) in [(0, 0), (1, 2), (2, 1)] {
            let (left_stream, right_stream) =
                (left_ports[left_partition], right_ports[right_partition]);
            let (left_slots, right_slots) = (left_stream.slots, right_stream.slots);
            let (mut i, mut j) = (0, 0);
            while let (Some(&left_slot), Some(&right_slot)) =
                (left_slots.get(i), right_slots.get(j))
            {
                match Self::named_key(left_slot).cmp(&Self::named_key(right_slot)) {
                    Ordering::Less => i += 1,
                    Ordering::Greater => j += 1,
                    Ordering::Equal => {
                        // Ports of one key and orientation are identical slots.
                        let run = |slots: &[PartialSlot], start: usize| {
                            slots[start..]
                                .iter()
                                .take_while(|slot| **slot == slots[start])
                                .count()
                        };
                        let (left_run, right_run) = (run(left_slots, i), run(right_slots, j));
                        if composition::automatically_contractible(&left_slot, &right_slot) {
                            if left_run + right_run > 2 {
                                return Err(TensorCompositionError::Ambiguous(
                                    composition::compatible_pairs(left, right),
                                ));
                            }
                            contracted[0][left_stream.canonical_offset + i] = true;
                            contracted[1][right_stream.canonical_offset + j] = true;
                            pairs.push(PortPair {
                                left: left_stream.logical_position(i),
                                right: right_stream.logical_position(j),
                            });
                        }
                        i += left_run;
                        j += right_run;
                    }
                }
            }
        }
        let interface = Self::merge_free_ports(left, right, &contracted);
        let plan = if left.canonical().is_scalar() || right.canonical().is_scalar() {
            Self::Scalar
        } else if pairs.is_empty() {
            Self::Outer
        } else {
            pairs.sort_unstable_by_key(|pair| (pair.left, pair.right));
            Self::Contract(pairs)
        };
        Ok((plan, interface))
    }

    /// Merge the public ports of named interfaces in exact key order.
    ///
    /// Each canonical orientation partition is one sorted stream, so the work
    /// is proportional to the total rank times the logarithm of the number of
    /// streams, independent of payloads and index history.
    fn merge_named_ports<'a>(
        interfaces: impl IntoIterator<Item = &'a PartialStructure>,
    ) -> Result<NamedPorts, NamedAmbiguity> {
        let mut streams = Vec::new();
        let mut cursors = Vec::new();
        let mut offsets = Vec::new();
        let mut rank = 0;
        for (factor, interface) in interfaces.into_iter().enumerate() {
            offsets.push(rank);
            rank += interface.canonical().order();
            for stream in PortStream::partitions(interface) {
                if let Some(&first) = stream.slots.first() {
                    cursors.push(NamedCursor {
                        key: Self::named_key(first),
                        factor,
                        stream: streams.len(),
                        position: 0,
                    });
                    streams.push(stream);
                }
            }
        }
        let mut merge = NamedKeyMerge::new(cursors);
        let mut group = Vec::with_capacity(2);
        let mut ports = Vec::with_capacity(2);
        let mut survivors = [Vec::with_capacity(rank), Vec::new()];
        let mut steps = vec![NamedStep::default(); offsets.len()];
        let stream_key = |cursor: &NamedCursor| {
            streams[cursor.stream]
                .slots
                .get(cursor.position)
                .copied()
                .map(Self::named_key)
        };
        while let Some(key) = merge.next_group(&mut group, stream_key) {
            ports.clear();
            ports.extend(group.iter().map(|cursor| {
                let stream = streams[cursor.stream];
                SourcePort {
                    slot: stream.slots[cursor.position],
                    factor: cursor.factor,
                    position: offsets[cursor.factor] + stream.logical_position(cursor.position),
                }
            }));
            if let Some(pairs) = Self::named_group_ambiguity(&ports) {
                return Err(NamedAmbiguity { key, pairs });
            }
            Self::named_group_survivors(&ports, &mut steps, &mut survivors);
        }
        let [survivors, dual_survivors] = survivors;
        Ok(NamedPorts {
            interface: Canonicalized::identity(OrderedStructure::from_sorted_slots(
                survivors.into_iter().chain(dual_survivors),
            )),
            steps,
        })
    }

    /// Find a cross-factor ambiguity witness in linear work, even for a large
    /// invalid key. Matching policy remains the same as binary named planning.
    fn named_group_ambiguity(ports: &[SourcePort]) -> Option<Vec<PortPair>> {
        if ports.len() <= 2 {
            return None;
        }
        let mut totals = [0usize; 2];
        let mut representatives = [None; 2];
        for port in ports {
            totals[port.orientation()] += 1;
            representatives[port.orientation()].get_or_insert(port.slot);
        }
        let mut start = 0;
        while start < ports.len() {
            let factor = ports[start].factor;
            let end = start
                + ports[start..]
                    .iter()
                    .take_while(|port| port.factor == factor)
                    .count();
            let mut local = [0usize; 2];
            for port in &ports[start..end] {
                local[port.orientation()] += 1;
            }
            for port in &ports[start..end] {
                let partners = representatives
                    .iter()
                    .enumerate()
                    .filter(|(_, representative)| {
                        representative.is_some_and(|slot| {
                            composition::automatically_contractible(&port.slot, &slot)
                        })
                    })
                    .map(|(orientation, _)| totals[orientation] - local[orientation])
                    .sum::<usize>();
                if partners > 1 {
                    return Some(
                        ports
                            .iter()
                            .filter(|other| {
                                other.factor != factor
                                    && composition::automatically_contractible(
                                        &port.slot,
                                        &other.slot,
                                    )
                            })
                            .take(2)
                            .map(|other| PortPair {
                                left: port.position,
                                right: other.position,
                            })
                            .collect(),
                    );
                }
            }
            start = end;
        }
        None
    }

    /// The first public ambiguity of a batch whose named ports may sit beside
    /// unresolved ones, in exact key order, with the witness of
    /// [`Self::merge_named_ports`]: logical source ports flattened in factor
    /// order. Unresolved ports and materialized open markers are skipped.
    fn batch_named_ambiguity<'a>(
        interfaces: impl IntoIterator<Item = &'a PartialStructure>,
    ) -> Option<Vec<PortPair>> {
        let mut ports = Vec::new();
        let mut offset = 0;
        for (factor, interface) in interfaces.into_iter().enumerate() {
            let slots = interface.logical_slots();
            ports.extend(
                slots
                    .iter()
                    .enumerate()
                    .filter(|(_, slot)| SymbolicTensor::index_is_named(slot.aind))
                    .map(|(position, &slot)| SourcePort {
                        slot,
                        factor,
                        position: offset + position,
                    }),
            );
            offset += slots.len();
        }
        // The stable sort keeps the ports of each key in factor order.
        ports.sort_by_key(|port| Self::named_key(port.slot));
        ports
            .chunk_by(|left, right| Self::named_key(left.slot) == Self::named_key(right.slot))
            .find_map(Self::named_group_ambiguity)
    }

    /// A valid admitted exact key has at most two public occurrences. Repeated
    /// ports of one factor remain distinct; only different factors can contract.
    fn named_group_survivors(
        ports: &[SourcePort],
        steps: &mut [NamedStep],
        survivors: &mut [Vec<PartialSlot>; 2],
    ) {
        if let [left, right] = ports
            && left.factor != right.factor
            && composition::automatically_contractible(&left.slot, &right.slot)
        {
            let step = &mut steps[right.factor];
            step.contractions += 1;
            step.left_slot = Some(left.slot);
            return;
        }
        for port in ports {
            survivors[port.orientation()].push(port.slot);
        }
    }

    /// Merge public ports and index histories of named factors.
    ///
    /// Errors follow global exact-key order. At one key, public ambiguity
    /// precedes excessive index multiplicity.
    fn merge_named(
        sources: &[&SymbolicTensor<PartialStructure>],
    ) -> Result<NamedProduct, TensorCompositionError> {
        let histories = sources
            .iter()
            .map(|source| source.explicit_index_occurrences())
            .collect::<Result<Vec<_>, _>>()?;
        let ports = Self::merge_named_ports(sources.iter().map(|source| &source.structure));
        let multiplicity = |key: NamedKey| TensorCompositionError::InvalidExplicitMultiplicity {
            index: key.aind(),
            occurrences: 3,
        };
        match (ports, ExplicitIndexOccurrences::sorted_product(&histories)) {
            (
                Ok(NamedPorts {
                    interface, steps, ..
                }),
                Ok(occurrences),
            ) => Ok(NamedProduct {
                interface,
                occurrences,
                steps,
            }),
            (Err(ambiguity), Err(key)) if key < ambiguity.key => Err(multiplicity(key)),
            (Err(ambiguity), _) => Err(TensorCompositionError::Ambiguous(ambiguity.pairs)),
            (Ok(_), Err(key)) => Err(multiplicity(key)),
        }
    }
}

impl ExplicitIndexOccurrences {
    /// Visit every exact key of the factor histories once, in key order, with
    /// the cursors of the factors retaining it, in factor order, and their
    /// combined product occurrence. Visiting stops at the first error.
    fn try_for_each_product_key<E>(
        histories: &[&Self],
        mut visit: impl FnMut(NamedKey, &[NamedCursor], ProductOccurrence) -> Result<(), E>,
    ) -> Result<(), E> {
        let history_key = |history: &Self, position: usize| {
            history
                .indices
                .get(position)
                .map(|slot| slot.rep().base().slot(slot.aind()))
        };
        let cursors = histories
            .iter()
            .enumerate()
            .filter_map(|(factor, history)| {
                history_key(history, 0).map(|key| NamedCursor {
                    key,
                    factor,
                    stream: factor,
                    position: 0,
                })
            })
            .collect();
        let mut merge = NamedKeyMerge::new(cursors);
        let mut group = Vec::new();
        while let Some(key) = merge.next_group(&mut group, |cursor| {
            history_key(histories[cursor.stream], cursor.position)
        }) {
            let mut occurrence = ProductOccurrence::default();
            for cursor in &group {
                occurrence.include(histories[cursor.stream], cursor.position);
            }
            visit(key, &group, occurrence)?;
        }
        Ok(())
    }

    /// Merge factor histories in exact key order, independent of public ports.
    /// Groups keep the first factor's representative. Hidden pairs and
    /// cancelled indices need no public port to reach this output.
    ///
    /// # Errors
    ///
    /// Returns the first key with more than two occurrences.
    fn sorted_product(histories: &[&Self]) -> Result<Self, NamedKey> {
        let mut product = Self {
            selected_pair: histories.iter().any(|history| history.selected_pair),
            ..Self::default()
        };
        Self::try_for_each_product_key(histories, |key, _, occurrence| {
            if occurrence.total > 2 {
                return Err(key);
            }
            product.indices.push(
                occurrence
                    .representative
                    .expect("admitted public indices have retained occurrence metadata"),
            );
            product.dummies.push(occurrence.total == 2);
            product
                .orientations
                .push((occurrence.base as u8) | ((occurrence.dual as u8) << 2));
            Ok(())
        })?;
        if histories.iter().any(|history| history.has_branch_expr()) {
            product.set_product_expr(histories.iter().copied());
        }
        Ok(product)
    }

    /// Whether a product of exactly two factors shares a named key which it
    /// must resolve, as [`KeyCollision::requires_resolution`] decides.
    ///
    /// One sorted two-pointer scan of both histories without allocating, so
    /// the common binary product without such a key prepares nothing.
    ///
    /// # Errors
    /// Returns an admission error if either history is invalid.
    pub(super) fn pair_collides(
        [left, right]: [&SymbolicTensor<PartialStructure>; 2],
    ) -> Result<bool, TensorInferenceError> {
        let mut lefts = left.explicit_index_occurrences()?.entries();
        let mut rights = right.explicit_index_occurrences()?.entries();
        let (mut next_left, mut next_right) = (lefts.next(), rights.next());
        while let (Some((left_slot, left_count)), Some((right_slot, right_count))) =
            (next_left, next_right)
        {
            match Self::compare(&left_slot, &right_slot) {
                Ordering::Less => next_left = lefts.next(),
                Ordering::Greater => next_right = rights.next(),
                Ordering::Equal => {
                    let key = left_slot.rep().base().slot(left_slot.aind());
                    let holders = [(0, left), (1, right)]
                        .map(|(factor, source)| RetainingFactor::new(factor, source, key));
                    if KeyCollision::requires_resolution(key, left_count + right_count, &holders) {
                        return Ok(true);
                    }
                    (next_left, next_right) = (lefts.next(), rights.next());
                }
            }
        }
        Ok(false)
    }

    /// The named keys which a product of `factors` must resolve, as
    /// [`KeyCollision::requires_resolution`] decides, in exact key order.
    ///
    /// Only the sorted histories, and the public ports of factors sharing a
    /// key, are read without any payload walk: the history of an admitted
    /// factor retains each of its flat private bindings. Keys without a named
    /// identity, such as materialized open markers, are never bindings and
    /// are skipped.
    ///
    /// # Errors
    /// Returns an admission error if a history is invalid.
    pub(super) fn product_collisions(
        factors: &[Cow<'_, SymbolicTensor<PartialStructure>>],
    ) -> Result<Vec<KeyCollision>, TensorInferenceError> {
        let histories = factors
            .iter()
            .map(|factor| factor.explicit_index_occurrences())
            .collect::<Result<Vec<_>, _>>()?;
        let mut collisions = Vec::new();
        Self::try_for_each_product_key(&histories, |key, group, occurrence| {
            if group.len() >= 2 {
                let holders = group
                    .iter()
                    .map(|cursor| RetainingFactor::new(cursor.factor, &factors[cursor.factor], key))
                    .collect::<Vec<_>>();
                if KeyCollision::requires_resolution(key, occurrence.total, &holders) {
                    collisions.push(KeyCollision {
                        key,
                        factors: holders,
                    });
                }
            }
            Ok::<_, TensorInferenceError>(())
        })?;
        Ok(collisions)
    }
}

/// A named key which a product must resolve before planning.
#[derive(Clone, Debug)]
pub(super) struct KeyCollision {
    pub(super) key: NamedKey,
    /// The factors retaining the key, in factor order.
    pub(super) factors: Vec<RetainingFactor>,
}

impl KeyCollision {
    /// Whether a product must resolve a named `key` which several `holders`
    /// retain with `total` combined uses: the product would use it more than
    /// twice, or a holder retains it without exposing it as a public port.
    /// Such a holder may bind the key privately even with a single retained
    /// use, as the operand `Q_i` of `dot(Q_i, P)` or `g(Q_i, P)` with a
    /// compact partner `P` does. A key which every holder exposes as a port,
    /// such as the contraction of `A_i * B_i`, needs no resolution.
    fn requires_resolution(key: NamedKey, total: usize, holders: &[RetainingFactor]) -> bool {
        holders.len() >= 2
            && SymbolicTensor::index_is_named(PartialIndex::Explicit(key.aind()))
            && (total > 2 || holders.iter().any(|holder| !holder.port))
    }
}

/// A factor whose history retains a shared key.
#[derive(Clone, Copy, Debug)]
pub(super) struct RetainingFactor {
    pub(super) factor: usize,
    /// Whether the key is a public port of the factor. The port itself is
    /// never a private binding, so such a holder is classified only when its
    /// history retains a use of the key beyond its ports.
    pub(super) port: bool,
}

impl RetainingFactor {
    fn new(factor: usize, source: &SymbolicTensor<PartialStructure>, key: NamedKey) -> Self {
        Self {
            factor,
            port: IndexBindings::is_port(&source.structure, key),
        }
    }
}

impl SymbolicTensor<PartialStructure> {
    /// Whether this is the literal scalar one with neutral history and no
    /// retained leaf interface, so that a product may skip it.
    fn is_neutral_unit(&self) -> bool {
        self.is_scalar()
            && self.expression == Atom::one()
            && self
                .proofs
                .occurrences
                .get()
                .is_some_and(|occurrences| occurrences.is_neutral())
            && !self.proofs.leaf_interfaces.is_present()
    }

    /// Flush arithmetic only where an actual rank-one contraction can choose
    /// the operation owner's compact dot spelling.
    fn named_product_expression(
        sources: &[&Self],
        steps: &[NamedStep],
        generated: &TensorProofs,
    ) -> Result<Atom, TensorCompositionError> {
        let mut expression = Atom::one();
        let mut pending = 0;
        let mut rank = 0;
        for (factor, (source, step)) in sources.iter().zip(steps).enumerate() {
            if rank == 1
                && source.rank() == 1
                && step.contractions == 1
                && matches!(source.expression.as_view(), AtomView::Fun(vector)
                    if vector.get_symbol().has_tag(&SPENSO_TAG.rank1))
            {
                expression = Atom::product(
                    iter::once(&expression).chain(
                        sources[pending..factor]
                            .iter()
                            .map(|source| &source.expression),
                    ),
                );
                pending = factor;
                if matches!(expression.as_view(), AtomView::Fun(vector)
                    if vector.get_symbol().has_tag(&SPENSO_TAG.rank1))
                {
                    expression = Self::compact_dot_parts(
                        &expression,
                        step.left_slot
                            .expect("a selected contraction has a left port"),
                        sources[..factor]
                            .iter()
                            .rev()
                            .find(|source| source.expression == expression)
                            .map(|source| &source.proofs),
                        source,
                        generated,
                    )?;
                    pending += 1;
                }
            }
            rank = rank + source.rank() - 2 * step.contractions;
        }
        if pending == 0 {
            if sources.len() == 1 {
                return Ok(sources[0].expression.clone());
            }
            return Ok(Atom::product(
                sources.iter().map(|source| &source.expression),
            ));
        }
        Ok(Atom::product(iter::once(&expression).chain(
            sources[pending..].iter().map(|source| &source.expression),
        )))
    }

    /// Multiply borrowed tensors, using one sorted metadata merge per named run.
    ///
    /// Inputs own complete public interfaces and scoped explicit-index histories.
    /// Named runs merge those borrowed streams without inspecting payloads for
    /// admission, reconstructing prefixes or sorting output. Duplicates in one
    /// factor remain separate ports; contractions join different factors. Open
    /// ports and channels use the existing multiplication operation. Expression
    /// assembly uses Symbolica arithmetic and the existing compact-dot owner.
    ///
    /// Empty input returns scalar one. A singleton receives canonical named-axis
    /// order, including the nominal ports of zero. Iteration stops at its first
    /// `None`, including for non-fused sources.
    ///
    /// # Scoping
    ///
    /// Every factor is one scope and owns its live private dummies, as for
    /// [`Self::multiply`]; all factors are prepared together before planning.
    /// A private dummy which would meet another factor's port is renamed to a
    /// fresh dummy, so `[S_i, S_i, V_i]`, with `S_i = P_i Q^i` admitted on its
    /// own, keeps `V_i` free, and `[V_i, S_i, W_i]` contracts `V_i W_i`. When
    /// only private dummies meet, the leftmost keeps its spelling and later
    /// ones are renamed apart: `[X_{ab}, Y_{bc}]`, with `X_{ab} = A_{aij}
    /// B^{ij}_b` and `Y_{bc} = C_{bij} D^{ij}_c`, contracts only `b`. Public
    /// ports are never renamed, so the batch `[A_i, B_i, C_i]` stays
    /// ambiguous, even beside unresolved ports as in `[A_i, B_i, C_{i,·}]`;
    /// group a pair as a factor, such as `[A_i * B_i, C_i]`, to close it first.
    /// A running product which binds pairs no prepared factor held, as the
    /// `P_i Q^i` which `[S^2, S^-1, O_·, W_·, V_i]` reopens before the
    /// positional `O_· W_·` closes it into a named scalar, is prepared again
    /// as one factor of the next named run, so `V_i` stays free.
    ///
    /// # Errors
    ///
    /// Returns multiplication errors for newly ambiguous pairings, excessive
    /// explicit multiplicity or unsupported channel composition. Named errors are
    /// selected in global exact-key order; a batch with unresolved ports reports
    /// public ambiguity of the whole batch before any other error. Witnesses
    /// of named ambiguity identify logical source ports flattened in factor
    /// order. Ambiguity met only while pairing unresolved positional ports is
    /// reported by the binary step which meets it, with positions local to
    /// that step: the logical ports of the running product and of the next
    /// factor. No earliest-prefix error is promised.
    /// Excessive multiplicity remains only where no private binding can be
    /// renamed, such as a port meeting a pair retained by a conservative history.
    ///
    /// ```
    /// use idenso::tensor::SymbolicTensor;
    /// use symbolica::atom::Atom;
    ///
    /// let factors = [SymbolicTensor::infer(Atom::num(2))?,
    ///                SymbolicTensor::infer(Atom::num(3))?];
    /// let product = SymbolicTensor::multiply_many(&factors)?;
    /// assert_eq!(product.expression(), &Atom::num(6));
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn multiply_many<'a>(
        factors: impl IntoIterator<Item = &'a Self>,
    ) -> Result<Self, TensorCompositionError> {
        let factors = factors
            .into_iter()
            .fuse()
            .filter(|factor| !factor.is_neutral_unit())
            .collect::<Vec<_>>();
        // A positional factor splits the batch into named runs, whose
        // products close their pairs before later runs see them. Public
        // ambiguity is a property of the whole batch, so check it first.
        if !factors
            .iter()
            .all(|factor| Self::interface_is_named(&factor.structure))
            && let Some(pairs) =
                ProductPlan::batch_named_ambiguity(factors.iter().map(|factor| &factor.structure))
        {
            return Err(TensorCompositionError::Ambiguous(pairs));
        }
        let prepared = Self::hygienic_product_factors(&factors)?;
        let factors = prepared.factors().collect::<Vec<_>>();
        let mut product = Self::from_validated_parts(
            Atom::one(),
            Canonicalized::identity(OrderedStructure::default()),
            Arc::new(ExplicitIndexOccurrences::default()),
        );
        let mut position = 0;
        while position < factors.len() {
            if Self::interface_is_named(&product.structure)
                && Self::interface_is_named(&factors[position].structure)
            {
                let start = position;
                position += 1;
                while position < factors.len()
                    && Self::interface_is_named(&factors[position].structure)
                {
                    position += 1;
                }
                let run = if product.is_neutral_unit() {
                    factors[start..position].to_vec()
                } else {
                    iter::once(&product)
                        .chain(factors[start..position].iter().copied())
                        .collect::<Vec<_>>()
                };
                // A running product formed after the batch was prepared can
                // bind pairs which no prepared history held, as the reopened
                // `P_i Q^i` of `[s^2, s^-1, O, W, V_i]` once the positional
                // `O W` closed it to a named scalar again. It is prepared
                // against this run as one more factor.
                let rerun = (run.len() > position - start)
                    .then(|| Self::hygienic_product_factors(&run))
                    .transpose()?;
                let prepared_run;
                let sources: &[&Self] = match &rerun {
                    Some(prepared) => {
                        prepared_run = prepared.factors().collect::<Vec<_>>();
                        &prepared_run
                    }
                    None => &run,
                };
                let NamedProduct {
                    interface,
                    occurrences,
                    steps,
                } = ProductPlan::merge_named(sources)?;
                let generated = TensorProofs::default();
                let expression = Self::named_product_expression(sources, &steps, &generated)?;
                let mut result =
                    Self::from_validated_parts(expression, interface, Arc::new(occurrences));
                result.proofs.inherit_interfaces(
                    iter::once(&generated).chain(sources.iter().map(|source| &source.proofs)),
                );
                // A later positional step sees this run as one operand
                // without powers, so it would not find a scope which the
                // run reopened, such as `bracket(s)` of `[s^2, s^-1]`.
                product = if position < factors.len() {
                    result.with_reopened_scopes_reconciled(sources.iter().copied())?
                } else {
                    result
                };
            } else {
                product = product.multiply(factors[position])?;
                position += 1;
            }
        }
        Ok(prepared.finish(product)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::representations::ColorFundamental;
    use crate::test_support;
    use spenso::mink;
    use spenso::structure::dimension::Dimension;
    use spenso::structure::partial::PartialStructureExt;
    use spenso::structure::representation::{ExtendibleReps, Representation};
    use symbolica::{function, symbol};

    fn rep() -> Representation<LibraryRep> {
        ExtendibleReps::EUCLIDEAN.new_rep(4).cast()
    }

    fn admitted_zero(
        slots: impl IntoIterator<Item = PartialSlot>,
    ) -> SymbolicTensor<PartialStructure> {
        let interface = PartialStructure::from_logical_slots(slots);
        let occurrences = ExplicitIndexOccurrences::from_interface(&interface);
        occurrences.validate().unwrap();
        SymbolicTensor::from_validated_parts(Atom::Zero, interface, Arc::new(occurrences))
    }

    #[test]
    fn merge_keeps_same_factor_duplicates_and_only_contracts_different_factors() {
        test_support::test_initialize();
        let base: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let [i, j, k] = [99901, 99903, 99905].map(AbstractIndex::Normal);
        let slot = |representation: Representation<LibraryRep>, index| {
            representation.slot(PartialIndex::Explicit(index))
        };
        let left = admitted_zero([
            slot(rep(), i),
            slot(rep(), i),
            slot(base, j),
            slot(base.dual(), j),
            slot(base.dual(), k),
        ]);
        let right = admitted_zero([slot(base, k)]);
        let merged = ProductPlan::merge_named(&[&left, &right]).unwrap();
        assert_eq!(merged.steps[0].contractions, 0);
        assert_eq!(merged.steps[1].contractions, 1);
        assert_eq!(merged.steps[1].left_slot, Some(slot(base.dual(), k)));
        assert_eq!(
            merged.interface.logical_slots(),
            [
                slot(rep(), i),
                slot(rep(), i),
                slot(base, j),
                slot(base.dual(), j)
            ]
        );
        for (representation, index) in [(rep(), i), (base, j), (base, k)] {
            assert_eq!(merged.occurrences.count(representation.slot(index)), 2);
        }
    }

    #[test]
    fn merge_keeps_equal_orientation_ports_from_different_factors() {
        test_support::test_initialize();
        let base: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let index = AbstractIndex::Normal(99907);
        for representation in [base, base.dual()] {
            let slot = representation.slot(PartialIndex::Explicit(index));
            let left = admitted_zero([slot]);
            let right = admitted_zero([slot]);
            let merged = ProductPlan::merge_named(&[&left, &right]).unwrap();
            assert_eq!(merged.interface.logical_slots(), [slot, slot]);
            assert_eq!(merged.steps[1].contractions, 0);
            assert_eq!(merged.occurrences.count(base.slot(index)), 2);
        }
    }

    #[test]
    fn duplicate_partners_report_a_cross_factor_ambiguity_witness() {
        test_support::test_initialize();
        let slot = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(99909)));
        let repeated = admitted_zero([slot, slot]);
        let single = admitted_zero([slot]);
        for sources in [[&repeated, &single], [&single, &repeated]] {
            let Err(TensorCompositionError::Ambiguous(pairs)) = ProductPlan::merge_named(&sources)
            else {
                panic!("two cross-factor partners must be ambiguous");
            };
            assert_eq!(pairs.len(), 2);
            assert_eq!(pairs[0].left, pairs[1].left);
            assert_ne!(pairs[0].right, pairs[1].right);
            let boundary = sources[0].rank();
            assert!(pairs.iter().all(|pair| {
                (pair.left < boundary && pair.right >= boundary)
                    || (pair.right < boundary && pair.left >= boundary)
            }));
        }
    }

    #[test]
    fn history_preserves_first_orientation_independent_bounds_scopes_and_selected_pair() {
        test_support::test_initialize();
        let base: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let index = AbstractIndex::Normal(99911);
        let scoped = index.scoped(symbol!("sorted_product_history_scope"));
        let symbolic = Representation {
            rep: base.rep,
            dim: Dimension::Symbolic(symbol!("sorted_product_history_dimension").into()),
        };
        let mut alternatives = ExplicitIndexOccurrences::default();
        alternatives.add_oriented(base.dual().slot(index), 1, 1, 1);
        alternatives.add(symbolic.slot(index), 1);
        alternatives.selected_pair = true;
        let mut fundamental = ExplicitIndexOccurrences::default();
        fundamental.add(base.slot(index), 1);
        fundamental.add(base.slot(scoped), 1);
        let left = SymbolicTensor::from_validated_parts(
            Atom::Zero,
            Canonicalized::identity(OrderedStructure::default()),
            Arc::new(alternatives),
        );
        let right = SymbolicTensor::from_validated_parts(
            Atom::Zero,
            Canonicalized::identity(OrderedStructure::default()),
            Arc::new(fundamental),
        );
        for (sources, representative) in [
            ([&left, &right], base.dual().slot(index)),
            ([&right, &left], base.slot(index)),
        ] {
            let merged = ProductPlan::merge_named(&sources).unwrap();
            assert!(merged.interface.logical_slots().is_empty());
            assert!(merged.occurrences.selected_pair);
            assert_eq!(merged.occurrences.entries().count(), 3);
            assert_eq!(merged.occurrences.count(symbolic.slot(index)), 1);
            assert_eq!(merged.occurrences.count(base.slot(scoped)), 1);
            assert!(
                merged
                    .occurrences
                    .oriented_entries()
                    .any(|entry| { entry == (representative, 2, 2, 1) })
            );
        }
    }

    #[test]
    fn hidden_history_collisions_follow_global_key_order() {
        test_support::test_initialize();
        let [low, high] = [99913, 99915].map(AbstractIndex::Normal);
        let hidden = |index, count| {
            let mut history = ExplicitIndexOccurrences::default();
            history.add(rep().slot(index), count);
            SymbolicTensor::from_validated_parts(
                Atom::Zero,
                Canonicalized::identity(OrderedStructure::default()),
                Arc::new(history),
            )
        };
        let first = hidden(high, 2);
        let second = hidden(high, 1);
        let third = hidden(low, 2);
        let fourth = hidden(low, 1);
        assert!(matches!(
            ProductPlan::merge_named(&[&first, &second, &third, &fourth]),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { index, occurrences: 3 })
                if index == low
        ));
    }

    #[test]
    fn mixed_ambiguity_and_hidden_multiplicity_follow_global_key_order() {
        test_support::test_initialize();
        let [low, high] = [99914, 99916].map(AbstractIndex::Normal);
        let hidden = |index, count| {
            let mut history = ExplicitIndexOccurrences::default();
            history.add(rep().slot(index), count);
            SymbolicTensor::from_validated_parts(
                Atom::Zero,
                Canonicalized::identity(OrderedStructure::default()),
                Arc::new(history),
            )
        };
        let public = |index| admitted_zero([rep().slot(PartialIndex::Explicit(index))]);

        // Hidden multiplicity at the lower key precedes public ambiguity at the higher key.
        let low_hidden_2 = hidden(low, 2);
        let low_hidden_1 = hidden(low, 1);
        let high_a = public(high);
        let high_b = public(high);
        let high_c = public(high);
        assert!(matches!(
            ProductPlan::merge_named(&[&high_a, &high_b, &high_c, &low_hidden_2, &low_hidden_1]),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { index, occurrences: 3 })
                if index == low
        ));

        // Public ambiguity at the lower key precedes hidden multiplicity at the higher key.
        let low_a = public(low);
        let low_b = public(low);
        let low_c = public(low);
        let high_hidden_2 = hidden(high, 2);
        let high_hidden_1 = hidden(high, 1);
        assert!(matches!(
            ProductPlan::merge_named(&[&high_hidden_2, &high_hidden_1, &low_a, &low_b, &low_c]),
            Err(TensorCompositionError::Ambiguous(_))
        ));

        // At the same key, public ambiguity wins over multiplicity.
        assert!(matches!(
            ProductPlan::merge_named(&[&low_a, &low_b, &low_c]),
            Err(TensorCompositionError::Ambiguous(_))
        ));
    }

    #[test]
    fn sorted_output_distinguishes_dimensions_and_appends_dual_survivors() {
        test_support::test_initialize();
        let base: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let index = AbstractIndex::Normal(99917);
        let dimensions = [
            Dimension::Concrete(2),
            Dimension::Concrete(5),
            Dimension::Symbolic(symbol!("sorted_product_dim_a").into()),
            Dimension::Symbolic(symbol!("sorted_product_dim_b").into()),
        ];
        let slot = |representation, dim| {
            Representation {
                rep: representation,
                dim,
            }
            .slot(PartialIndex::Explicit(index))
        };
        let paired =
            dimensions.map(|dim| admitted_zero([slot(base.rep, dim), slot(base.dual().rep, dim)]));
        let independent = dimensions
            .into_iter()
            .rev()
            .flat_map(|dim| {
                [rep().rep, LibraryRep::Dummy]
                    .map(|representation| admitted_zero([slot(representation, dim)]))
            })
            .collect::<Vec<_>>();
        let borrowed = independent.iter().chain(paired.iter()).collect::<Vec<_>>();
        let merged = ProductPlan::merge_named(&borrowed).unwrap();
        let mut expected = dimensions
            .into_iter()
            .flat_map(|dim| {
                [rep().rep, base.rep, base.dual().rep, LibraryRep::Dummy]
                    .map(|representation| slot(representation, dim))
            })
            .collect::<Vec<_>>();
        expected.sort_unstable();
        assert_eq!(merged.interface.logical_slots(), expected);
        assert_eq!(merged.occurrences.entries().count(), 12);
        let history_keys = merged
            .occurrences
            .indices
            .iter()
            .map(|slot| slot.rep().base().slot::<AbstractIndex, _>(slot.aind()))
            .collect::<Vec<_>>();
        assert!(history_keys.windows(2).all(|pair| pair[0] < pair[1]));
    }

    #[test]
    fn multiply_many_skips_trivial_unit_factors_but_keeps_history() {
        test_support::test_initialize();
        let unit = SymbolicTensor::infer(Atom::one()).unwrap();
        let vector = SymbolicTensor::infer(function!(
            SPENSO_TAG.rank_one_tensor_symbol("product_unit_skip_p"),
            mink!(4, 71810)
        ))
        .unwrap();
        let product = SymbolicTensor::multiply_many([&unit, &vector, &unit]).unwrap();
        assert_eq!(product.expression(), vector.expression());
        assert_eq!(product.structure(), vector.structure());
        let left_head = SPENSO_TAG.rank_one_tensor_symbol("product_unit_skip_q");
        let right_head = SPENSO_TAG.rank_one_tensor_symbol("product_unit_skip_r");
        let with_hidden = SymbolicTensor::infer(
            function!(left_head, mink!(4, 71811)) * function!(right_head, mink!(4, 71811)),
        )
        .unwrap()
        .with_rewritten_expression(Atom::one())
        .unwrap();
        assert_eq!(with_hidden.expression(), &Atom::one());
        assert_eq!(with_hidden.explicit_indices().unwrap().count(), 1);
        let kept = SymbolicTensor::multiply_many([&with_hidden, &vector]).unwrap();
        assert_eq!(kept.explicit_indices().unwrap().count(), 2);
        // A unit without indices whose history selected a pair is not neutral,
        // as for binary multiplication.
        let selected = SymbolicTensor::from_validated_parts(
            Atom::one(),
            Canonicalized::identity(OrderedStructure::default()),
            Arc::new(ExplicitIndexOccurrences {
                selected_pair: true,
                ..ExplicitIndexOccurrences::default()
            }),
        );
        for product in [
            SymbolicTensor::multiply_many([&selected, &vector]).unwrap(),
            SymbolicTensor::multiply_many([&vector, &selected]).unwrap(),
            selected.multiply(&vector).unwrap(),
        ] {
            assert!(product.explicit_index_occurrences().unwrap().selected_pair);
        }
    }
}
