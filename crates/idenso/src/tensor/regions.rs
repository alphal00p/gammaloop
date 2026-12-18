//! Interfaces retained at admission and composed by known arithmetic producers.

use std::borrow::Borrow;
#[cfg(test)]
use std::cell::Cell;
use std::cmp::Ordering;
#[cfg(test)]
use std::collections::HashMap;
use std::collections::VecDeque;
use std::hash::{Hash, Hasher};
use std::mem;
use std::ops::Range;
use std::sync::{Arc, Mutex, OnceLock};

use ahash::{AHashMap, AHashSet};
use spenso::network::parsing::LeafInterfaceCache;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::TensorStructure;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
use spenso::structure::representation::LibraryRep;
use spenso::structure::slot::{IsAbstractSlot, SlotMatch, SlotMatcher};
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomOrView, AtomView, FunctionBuilder, Symbol};

use super::composition;
use super::inference::{InterfaceInference, TensorInferenceError};
use super::raw_leaves::{RawLeafInterfaces, WrittenPorts};
use super::simplification::observation::DomainObservations;
use super::{PrivateIndexOwners, SymbolicTensor, TensorProofs};
use crate::color::simplify::ColorAlgebraSimplifier;
use crate::dirac::AGS;

#[cfg(test)]
thread_local! {
    pub(crate) static REGION_DERIVATIONS: Cell<usize> = const { Cell::new(0) };
    static INDEXED_KEYS: Cell<usize> = const { Cell::new(0) };
    static REGION_PROBES: Cell<usize> = const { Cell::new(0) };
}

/// A fact refers to the exact serialized bytes of a subexpression. All ordinary
/// regions of a published tensor share one allocation for the current payload.
#[derive(Clone, Debug)]
pub(super) struct RegionKey {
    payload: Arc<Atom>,
    range: Range<usize>,
}

impl RegionKey {
    pub(super) fn owned(value: AtomView<'_>) -> Self {
        Self {
            payload: Arc::new(value.to_owned()),
            range: 0..value.get_data().len(),
        }
    }

    /// Compact encodings can synthesize a child outside the payload.
    pub(super) fn within(payload: &Arc<Atom>, value: AtomView<'_>) -> Self {
        let storage = payload.as_view().get_data();
        let bytes = value.get_data();
        if let Some(start) = (bytes.as_ptr() as usize).checked_sub(storage.as_ptr() as usize)
            && let Some(end) = start.checked_add(bytes.len())
            && end <= storage.len()
        {
            Self {
                payload: Arc::clone(payload),
                range: start..end,
            }
        } else {
            Self::owned(value)
        }
    }

    pub(super) fn child(&self, range: &Range<usize>) -> Self {
        debug_assert!(range.end <= self.range.len());
        Self {
            payload: Arc::clone(&self.payload),
            range: self.range.start + range.start..self.range.start + range.end,
        }
    }

    #[cfg(test)]
    pub(super) fn owner(&self) -> &Arc<Atom> {
        &self.payload
    }

    pub(super) fn bytes(&self) -> &[u8] {
        &self.payload.as_view().get_data()[self.range.clone()]
    }
}

impl Borrow<[u8]> for RegionKey {
    fn borrow(&self) -> &[u8] {
        self.bytes()
    }
}

impl Hash for RegionKey {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.bytes().hash(state);
    }
}

impl PartialEq for RegionKey {
    fn eq(&self, other: &Self) -> bool {
        self.bytes() == other.bytes()
    }
}

impl Eq for RegionKey {}

type RegionInterfaces = AHashMap<RegionKey, Arc<PartialStructure>>;

#[derive(Clone, Debug)]
struct RegionPayload {
    atom: Arc<Atom>,
    // During admission, observations borrow the input. This address is only
    // an offset hint into our owned copy. No pointer is dereferenced, and the
    // complete bytes are checked before a range is used.
    source_start: usize,
}

impl RegionPayload {
    fn key(&self, value: AtomView<'_>) -> RegionKey {
        let bytes = value.get_data();
        let payload = self.atom.as_view().get_data();
        for start in [payload.as_ptr() as usize, self.source_start] {
            if let Some(offset) = (bytes.as_ptr() as usize).checked_sub(start)
                && let Some(end) = offset.checked_add(bytes.len())
                && payload.get(offset..end) == Some(bytes)
            {
                return RegionKey {
                    payload: Arc::clone(&self.atom),
                    range: offset..end,
                };
            }
        }
        // Compact powers can synthesize child views outside the root bytes.
        // Explicitly retained off-root derivations also need standalone keys.
        RegionKey::owned(value)
    }
}

/// Projected subexpressions borrow the output's one immutable payload. A scalar
/// or a repeated factor therefore needs only a byte range and its shared boundary.
#[derive(Debug)]
struct ProjectedRegion {
    start: u32,
    length: u32,
    boundary: Arc<PartialStructure>,
}

impl ProjectedRegion {
    fn bytes<'a>(&self, payload: &'a [u8]) -> &'a [u8] {
        let start = self.start as usize;
        &payload[start..start + self.length as usize]
    }
}

/// The root and its reachable facts belong to this payload. The independent
/// values of unchanged interfaces can be shared without retaining an ancestor.
#[derive(Debug, Default)]
pub(crate) struct AdmittedInterfaces {
    root: Option<RegionPayload>,
    interface: Option<Arc<PartialStructure>>,
    observed: RegionInterfaces,
    projected: Box<[ProjectedRegion]>,
    derived: OnceLock<Mutex<RegionInterfaces>>,
    /// The keys whose retained fact is the boundary which regional lookup
    /// reads back from their written ports, with the ports' argument
    /// positions; see [`written_leaf_mask`]. Shared tables do not change, so
    /// products compute this once.
    written_leaves: OnceLock<AHashMap<RegionKey, u64>>,
}

#[derive(Clone, Copy)]
enum MappingOrder {
    BeforeChildren,
    VectorComponents(Symbol),
    TensorArguments,
    AfterChildren,
}

struct RegionMapping<'a, 'e, F, G> {
    order: MappingOrder,
    source: &'a SymbolicTensor<PartialStructure>,
    leaf_map: F,
    interface_map: G,
    matcher: SlotMatcher,
    interfaces: AdmittedInterfaces,
    source_leaves: Option<LeafInterfaceCache>,
    leaves: Option<LeafInterfaceCache>,
    written_slots: AHashSet<Atom>,
    mapped_slots: AHashMap<Atom, Atom>,
    /// Told when the mapping of a node, including its interface, is complete.
    /// Together with the leaf map's entry call it brackets every visited node,
    /// so a caller can keep context that a region sets for its descendants.
    exit: Option<&'e mut dyn FnMut(AtomView<'_>)>,
}

impl<F, G> RegionMapping<'_, '_, F, G> {
    fn map<'a, E>(&mut self, value: AtomView<'a>) -> Result<AtomOrView<'a>, E>
    where
        F: for<'b> FnMut(AtomView<'b>) -> Result<Option<Atom>, E>,
        G: FnMut(&PartialStructure) -> Result<PartialStructure, TensorInferenceError>,
        E: From<TensorInferenceError>,
    {
        let result = self.map_node(value);
        if let Some(exit) = self.exit.as_deref_mut() {
            exit(value);
        }
        result
    }

    fn insert_leaf(&mut self, key: Atom, facts: (bool, Vec<Atom>)) {
        self.leaves
            .get_or_insert_default()
            .lock()
            .expect("leaf interface cache is not poisoned")
            .insert(key, facts);
    }

    fn map_node<'a, E>(&mut self, value: AtomView<'a>) -> Result<AtomOrView<'a>, E>
    where
        F: for<'b> FnMut(AtomView<'b>) -> Result<Option<Atom>, E>,
        G: FnMut(&PartialStructure) -> Result<PartialStructure, TensorInferenceError>,
        E: From<TensorInferenceError>,
    {
        let replacement = match self.order {
            MappingOrder::BeforeChildren | MappingOrder::TensorArguments => (self.leaf_map)(value)?,
            MappingOrder::VectorComponents(head) if value.get_symbol() == Some(head) => {
                (self.leaf_map)(value)?
            }
            MappingOrder::VectorComponents(_) | MappingOrder::AfterChildren => None,
        };
        let mut mapped_arguments = None;
        let mut producer_changed_head = false;
        let mut result = if let Some(replacement) = replacement {
            AtomOrView::Atom(replacement)
        } else {
            match value {
                AtomView::Num(_) | AtomView::Var(_) => AtomOrView::View(value),
                _ => {
                    let children = value
                        .children()
                        .map(|child| {
                            if matches!(self.order, MappingOrder::TensorArguments)
                                && let AtomView::Fun(function) = value
                                && !InterfaceInference::explicit_index_argument(
                                    function.get_symbol(),
                                    child,
                                    &mut self.matcher,
                                )
                            {
                                Ok(AtomOrView::View(child))
                            } else {
                                self.map(child)
                            }
                        })
                        .collect::<Result<Vec<_>, _>>()?;
                    if children
                        .iter()
                        .all(|child| matches!(child, AtomOrView::View(_)))
                    {
                        AtomOrView::View(value)
                    } else {
                        let expression = match value {
                            AtomView::Fun(function) => {
                                let expression = FunctionBuilder::new(function.get_symbol())
                                    .add_args(children.iter().map(AtomCore::as_atom_view))
                                    .finish();
                                mapped_arguments = Some(children);
                                expression
                            }
                            AtomView::Add(_) => Atom::sum(children),
                            AtomView::Mul(_) => Atom::product(children),
                            AtomView::Pow(_) => {
                                let mut children = children.into_iter();
                                let base = children.next().expect("a power has a base");
                                let exponent = children.next().expect("a power has an exponent");
                                base.as_view().pow(exponent.as_view())
                            }
                            _ => unreachable!("leaf nodes are handled before child mapping"),
                        };
                        AtomOrView::Atom(expression)
                    }
                }
            }
        };
        let skip_collapsed_leaf =
            matches!(
                value,
                AtomView::Add(_) | AtomView::Mul(_) | AtomView::Pow(_)
            ) && matches!(result.as_view(), AtomView::Fun(_) | AtomView::Var(_));
        if matches!(self.order, MappingOrder::AfterChildren)
            && !skip_collapsed_leaf
            && let Some(replacement) = (self.leaf_map)(result.as_view())?
        {
            producer_changed_head = match (result.as_view(), replacement.as_view()) {
                (AtomView::Fun(source), AtomView::Fun(target)) => {
                    source.get_symbol() != target.get_symbol()
                }
                _ => false,
            };
            result = AtomOrView::Atom(replacement);
        }
        if !self.written_slots.is_empty() && self.written_slots.contains(value.get_data()) {
            self.mapped_slots
                .insert(value.to_owned(), result.as_view().to_owned());
        }
        if matches!(result, AtomOrView::View(_)) {
            if let Some(source_leaves) = &self.source_leaves {
                let retained = source_leaves
                    .lock()
                    .expect("leaf interface cache is not poisoned")
                    .get_key_value(value.get_data())
                    .map(|(key, facts)| (key.clone(), facts.clone()));
                if let Some((key, facts)) = retained {
                    self.insert_leaf(key, facts);
                }
            }
            return Ok(result);
        }
        let previous = match (value, &self.source_leaves) {
            (AtomView::Fun(_), Some(source_leaves)) => source_leaves
                .lock()
                .expect("leaf interface cache is not poisoned")
                .get(value.get_data())
                .cloned(),
            _ => None,
        };
        let retained_boundary = if value == self.source.expression.as_view() {
            Some(self.source.structure.clone())
        } else {
            self.source.proofs.retained_interface(value).or_else(|| {
                let needs_boundary = match value {
                    AtomView::Fun(source) => {
                        previous.is_some()
                            || producer_changed_head
                            || !matches!(
                                result.as_view(),
                                AtomView::Fun(target) if target.get_symbol() == source.get_symbol()
                            )
                    }
                    _ => false,
                };
                needs_boundary
                    .then(|| self.source.proofs.inspect_interface(value))
                    .flatten()
            })
        };
        if let Some(interface) = retained_boundary {
            self.interfaces
                .insert(result.as_view(), (self.interface_map)(&interface)?);
        }
        if previous.is_none()
            && let AtomView::Fun(source) = value
            && let Some(arguments) = &mapped_arguments
        {
            self.retain_unrecoverable_ports(
                source,
                arguments,
                result.as_view(),
                producer_changed_head,
            )?;
        }
        if let AtomView::Fun(source) = value
            && let Some((tensorial, slots)) = previous
            && let Some(mapped) = slots
                .iter()
                .map(|slot| match self.order {
                    // The momentum producer changes only the component owner
                    // and coefficient. Its original written port stays fixed.
                    MappingOrder::VectorComponents(_) => Some(slot.clone()),
                    _ => self.mapped_slots.get(slot).cloned(),
                })
                .collect::<Option<Vec<_>>>()
        {
            let supplied = mapped_arguments.as_ref().map_or_else(
                || source.iter().collect::<Vec<_>>(),
                |arguments| arguments.iter().map(AtomCore::as_atom_view).collect(),
            );
            if let Some((target, raw)) = TensorProofs::raw_ports_after_argument_permutation(
                &supplied,
                result.as_view(),
                &mapped,
            ) && (source.get_symbol() == target.get_symbol() || producer_changed_head)
            {
                self.insert_leaf(target.as_view().to_owned(), (tensorial, raw));
            }
            if matches!(
                self.order,
                MappingOrder::VectorComponents(_) | MappingOrder::AfterChildren
            ) && source.get_symbol() == AGS.gamma
                && let Some(arguments) = &mapped_arguments
                && let Some(interface) = self.interfaces.get(result.as_view())
            {
                self.carry_routed_gamma(source, arguments, &mapped, result.as_view(), &interface);
            }
            let component = match mapped.as_slice() {
                [port] => Some(port.as_view()),
                [] if matches!(self.order, MappingOrder::VectorComponents(head) if head == source.get_symbol()) =>
                {
                    // A fixed component has no raw graph port. Carry its
                    // scalar declaration only to that same component.
                    self.matcher.vector_argument(source).filter(|&argument| {
                        self.matcher
                            .concrete_component(argument)
                            .is_some_and(|index| index.is_ok())
                    })
                }
                _ => None,
            };
            if source.get_symbol().has_tag(&SPENSO_TAG.rank1)
                && let Some(component) = component
                && let Some(interface) = self.source.proofs.inspect_interface(value)
            {
                let interface = (self.interface_map)(&interface)?;
                let mut pending = vec![result.as_view()];
                while let Some(node) = pending.pop() {
                    match node {
                        AtomView::Add(sum) => pending.extend(sum.iter()),
                        AtomView::Mul(product) => pending.extend(product.iter()),
                        AtomView::Pow(power) => pending.push(power.get_base_exp().0),
                        AtomView::Fun(function)
                            if function.get_symbol().has_tag(&SPENSO_TAG.rank1)
                                && self.matcher.vector_argument(function) == Some(component) =>
                        {
                            // Constructor semantics verify the producer's
                            // port or fixed coordinate on every emitted vector.
                            self.interfaces.insert(node, interface.clone());
                            self.insert_leaf(node.to_owned(), (tensorial, mapped.clone()));
                        }
                        _ => {}
                    }
                }
            }
        }
        Ok(result)
    }

    /// A leaf without a retained fact is read back from its written ports, as
    /// after a binary product released it; see [`written_leaf_ports`]. Its
    /// logical boundary follows those ports through the mapping. When the
    /// mapped leaf no longer reads them back in that order, such as when a
    /// dimension mapping closes a loop or symmetric normalization reorders
    /// the renamed arguments, retain its raw ports and its mapped boundary,
    /// unless a retained source boundary already mapped onto it.
    fn retain_unrecoverable_ports(
        &mut self,
        source: FunView<'_>,
        arguments: &[AtomOrView<'_>],
        result: AtomView<'_>,
        producer_changed_head: bool,
    ) -> Result<(), TensorInferenceError> {
        let Some(ports) = written_leaf_ports(source.as_view(), &mut self.matcher) else {
            return Ok(());
        };
        // Ports are views of their arguments, so positions follow from addresses.
        let mut ports = ports.into_iter().peekable();
        let mut mapped = Vec::with_capacity(ports.len());
        for (argument, image) in source.iter().zip(arguments) {
            if ports
                .next_if(|port| port.get_data().as_ptr() == argument.get_data().as_ptr())
                .is_some()
            {
                mapped.push(image.as_view().to_owned());
            }
        }
        let supplied = arguments
            .iter()
            .map(AtomCore::as_atom_view)
            .collect::<Vec<_>>();
        let Some((target, raw)) =
            TensorProofs::raw_ports_after_argument_permutation(&supplied, result, &mapped)
        else {
            return Ok(());
        };
        if source.get_symbol() != target.get_symbol() && !producer_changed_head {
            return Ok(());
        }
        let target_view = target.as_view();
        // If `self.source` already carries a fact for the target bytes (e.g.
        // simultaneous renaming swapping a released leaf onto a declared one),
        // emit the mapped ports so they override the fallback source tables.
        let shadowed = self.source.proofs.leaf_interfaces.contains(target_view)
            || self
                .source
                .proofs
                .admitted_interfaces
                .get()
                .and_then(|interfaces| interfaces.get(target_view))
                .is_some();
        let recovered = !shadowed
            && written_leaf_ports(target_view, &mut self.matcher).is_some_and(|written| {
                written.iter().copied().eq(raw.iter().map(Atom::as_view))
                    && written.into_iter().eq(mapped.iter().map(Atom::as_view))
            });
        if recovered {
            return Ok(());
        }
        let target = target_view;
        if self.interfaces.observed(target.get_data()).is_none() {
            let boundary =
                TensorProofs::boundary_from_leaf_ports(mapped.iter().map(Atom::as_view))?;
            self.interfaces.insert(target, boundary);
        }
        self.insert_leaf(target.to_owned(), (true, raw));
        Ok(())
    }

    /// Linearity pulls sums and scalar weights out of a slashed momentum.
    /// Check each emitted gamma against the exact replacement vector and both
    /// supplied spinor operands before carrying its written incidences.
    fn carry_routed_gamma(
        &mut self,
        source: FunView<'_>,
        arguments: &[AtomOrView<'_>],
        ports: &[Atom],
        result: AtomView<'_>,
        interface: &PartialStructure,
    ) {
        fn visit_factors(value: AtomView<'_>, visit: &mut impl FnMut(FunView<'_>)) {
            match value {
                AtomView::Add(_) | AtomView::Mul(_) => {
                    for child in value.children() {
                        visit_factors(child, visit);
                    }
                }
                AtomView::Fun(function) => visit(function),
                _ => {}
            }
        }

        let routes_vector = |head: Symbol| match self.order {
            MappingOrder::VectorComponents(vector_head) => head == vector_head,
            MappingOrder::AfterChildren => head.has_tag(&SPENSO_TAG.rank1),
            _ => false,
        };
        let Some((position, old_port)) = source.iter().enumerate().find_map(|(index, argument)| {
            let AtomView::Fun(vector) = argument else {
                return None;
            };
            let port = self.matcher.vector_argument(vector)?;
            (routes_vector(vector.get_symbol())
                && arguments[index].as_view() != argument
                && self
                    .matcher
                    .parse_representation::<LibraryRep>(port)
                    .is_ok())
            .then_some((index, port))
        }) else {
            return;
        };
        let mut vectors = AHashSet::new();
        visit_factors(arguments[position].as_view(), &mut |vector| {
            if vector.get_symbol().has_tag(&SPENSO_TAG.rank1)
                && self.matcher.vector_argument(vector) == Some(old_port)
            {
                vectors.insert(vector.as_view().to_owned());
            }
        });
        let mut leaves = self
            .leaves
            .get_or_insert_default()
            .lock()
            .expect("leaf interface cache is not poisoned");
        visit_factors(result, &mut |gamma| {
            let node = gamma.as_view();
            if gamma.get_symbol() == source.get_symbol()
                && let Some(vector) = gamma.iter().find(|arg| vectors.contains(arg.get_data()))
            {
                let mut supplied = arguments
                    .iter()
                    .map(AtomCore::as_atom_view)
                    .collect::<Vec<_>>();
                supplied[position] = vector;
                if let Some((_, written)) =
                    TensorProofs::raw_ports_after_argument_permutation(&supplied, node, ports)
                {
                    self.interfaces.insert(node, interface.clone());
                    leaves.insert(node.to_owned(), (true, written));
                }
            }
        });
    }
}

impl TensorProofs {
    /// Symmetry normalization may permute the constructor's known arguments and
    /// factor out a numerical sign. Match the surviving leaf exactly. Each
    /// port must correspond to a distinct supplied argument. Written ports
    /// follow the permutation while a separate declared order is preserved.
    /// The caller verifies the constructor head.
    pub(crate) fn raw_ports_after_argument_permutation<'a>(
        supplied: &[AtomView<'_>],
        target: AtomView<'a>,
        ports: &[Atom],
    ) -> Option<(FunView<'a>, Vec<Atom>)> {
        let target = match target {
            AtomView::Fun(function) => function,
            AtomView::Mul(product) if product.has_coefficient() && product.get_nargs() == 2 => {
                match product
                    .iter()
                    .find(|factor| !matches!(factor, AtomView::Num(_)))?
                {
                    AtomView::Fun(function) => function,
                    _ => return None,
                }
            }
            _ => return None,
        };
        let mut arguments = supplied.iter();
        let written_order = ports
            .iter()
            .all(|port| arguments.any(|argument| *argument == port.as_view()));
        if written_order && target.iter().eq(supplied.iter().copied()) {
            return Some((target, ports.to_vec()));
        }
        let mut remaining = supplied.to_vec();
        for argument in target.iter() {
            let position = remaining.iter().position(|&source| source == argument)?;
            remaining.swap_remove(position);
        }
        if !remaining.is_empty() {
            return None;
        }
        let mut remaining = ports.iter().collect::<Vec<_>>();
        let mut reordered = Vec::with_capacity(ports.len());
        for argument in target.iter() {
            if let Some(position) = remaining.iter().position(|port| port.as_view() == argument) {
                reordered.push(remaining.swap_remove(position));
            }
        }
        if !remaining.is_empty() {
            return None;
        }
        let ports = if written_order {
            reordered.into_iter().cloned().collect()
        } else {
            ports.to_vec()
        };
        Some((target, ports))
    }
}

/// Start of a subexpression whose complete bytes lie in the shared output payload.
pub(super) fn payload_offset(payload: &[u8], child: &[u8]) -> Option<u32> {
    let offset = (child.as_ptr() as usize).checked_sub(payload.as_ptr() as usize)?;
    checked_payload_offset(payload.len(), offset, child.len())
}

// A compact record needs both a complete subview and a representable start.
fn checked_payload_offset(payload_length: usize, offset: usize, length: usize) -> Option<u32> {
    if offset.checked_add(length)? > payload_length {
        return None;
    }
    u32::try_from(offset).ok()
}

/// Whether a projection keeps the facts of leaves which regional lookup and
/// parser admission read back from their written arguments.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum WrittenLeafFacts {
    Retain,
    Release,
}

/// The operands whose facts a projection joins, in product order. The region
/// sources before `first` are the producer's own facts: they span the output
/// and establish no leaf. The raw-leaf source at position `p` belongs to an
/// operand after the region sources `..leaf_operands[p]`; a missing entry has
/// no earlier operand.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct OperandOrder {
    first: usize,
    leaf_operands: Vec<usize>,
}

/// The written leaves which earlier operands of a projection that releases
/// them hold as tensor structure. Such an operand decided their written
/// order, even when an earlier product released its fact, so a later
/// operand's conflicting fact for the same bytes does not override it. A leaf
/// written only inside an operand's opaque scalar metadata is not held.
///
/// Only a later operand's unreleased fact for a written leaf consults this.
/// Each operand's structural leaves are collected once, on first need.
struct WrittenClaims<'r> {
    regions: &'r [Arc<AdmittedInterfaces>],
    first: usize,
    held: Vec<Option<AHashSet<&'r [u8]>>>,
    slots: SlotMatcher,
}

impl<'r> WrittenClaims<'r> {
    fn new(regions: &'r [Arc<AdmittedInterfaces>], first: usize) -> Self {
        Self {
            regions,
            first,
            held: vec![None; regions.len()],
            slots: SlotMatcher::default(),
        }
    }

    /// Whether an operand before the region source `operand` holds `bytes`
    /// as a structural leaf with written ports.
    fn claimed(&mut self, operand: usize, bytes: &[u8]) -> bool {
        let mut earlier = self.first..operand.min(self.regions.len());
        if earlier.is_empty()
            || written_leaf_ports(AtomView::from(bytes), &mut self.slots).is_none()
        {
            return false;
        }
        let regions = self.regions;
        earlier.any(|position| {
            self.held[position]
                .get_or_insert_with(|| {
                    let mut held = AHashSet::new();
                    if let Some(root) = &regions[position].root {
                        visit_structural_functions(
                            root.atom.as_view(),
                            &mut self.slots,
                            |function, _| {
                                held.insert(function.as_view().get_data());
                            },
                        );
                    }
                    held
                })
                .contains(bytes)
        })
    }
}

/// The written ports of a generic direct tensor constructor whose ports are
/// all explicit slots, as regional lookup and parser admission read them
/// without a retained fact. Built-in, composite, metadata and
/// special-signature heads, self-loops and positional ports have no reading.
/// Nor has a leaf that can run a user normalizer: canonicalization detects
/// that callback through the leaf's retained fact.
pub(super) fn written_leaf_ports<'a>(
    value: AtomView<'a>,
    slots: &mut SlotMatcher,
) -> Option<Vec<AtomView<'a>>> {
    let AtomView::Fun(function) = value else {
        return None;
    };
    let head = function.get_symbol();
    if [
        SPENSO_TAG.chain,
        SPENSO_TAG.trace,
        SPENSO_TAG.dot,
        AGS.gamma0,
    ]
    .contains(&head)
        || InterfaceInference::is_builtin_tensor(head)
        || composition::is_composite_head(head, &SPENSO_TAG)
        || SPENSO_TAG.is_scalar_metadata(head)
        || InterfaceInference::has_special_port_signature(head)
    {
        return None;
    }
    let ports = slots.direct_constructor_ports::<AbstractIndex>(function)?;
    (ports
        .iter()
        .all(|&port| matches!(slots.classify(port), SlotMatch::Explicit(_)))
        && !InterfaceInference::invokes_user_normalizer(value))
    .then_some(ports)
}

/// Visit each function of `value` which admission reads as tensor structure:
/// below arithmetic, and below the arguments of a function that
/// [`InterfaceInference::explicit_index_argument`] reads. Scalar metadata and
/// other opaque arguments hide their contents, so a leaf written only there
/// has no structural occurrence.
pub(super) fn visit_structural_functions<'a>(
    value: AtomView<'a>,
    slots: &mut SlotMatcher,
    mut visit: impl FnMut(FunView<'a>, &mut SlotMatcher),
) {
    let mut pending = vec![value];
    while let Some(node) = pending.pop() {
        match node {
            AtomView::Add(sum) => pending.extend(sum.iter()),
            AtomView::Mul(product) => pending.extend(product.iter()),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                pending.extend([base, exponent]);
            }
            AtomView::Fun(function) => {
                let head = function.get_symbol();
                if SPENSO_TAG.is_scalar_metadata(head) {
                    continue;
                }
                visit(function, slots);
                pending.extend(function.iter().filter(|&argument| {
                    InterfaceInference::explicit_index_argument(head, argument, slots)
                }));
            }
            AtomView::Num(_) | AtomView::Var(_) => {}
        }
    }
}

/// The argument positions of the [`written_leaf_ports`] of the subexpression
/// `bytes` when `boundary` is their free boundary, which regional lookup
/// therefore reads back. A leaf with more than 64 arguments has no mask.
fn written_leaf_mask(
    bytes: &[u8],
    boundary: &PartialStructure,
    slots: &mut SlotMatcher,
) -> Option<u64> {
    let value = AtomView::from(bytes);
    let ports = written_leaf_ports(value, slots)?;
    TensorProofs::boundary_from_leaf_ports(ports.iter().copied())
        .is_ok_and(|reading| &reading == boundary)
        .then_some(())?;
    let AtomView::Fun(function) = value else {
        return None;
    };
    // Ports are views of their arguments, so positions follow from addresses.
    let mut ports = ports.iter().peekable();
    let mut mask = 0u64;
    for (position, argument) in function.iter().enumerate() {
        if ports
            .next_if(|port| port.get_data().as_ptr() == argument.get_data().as_ptr())
            .is_some()
        {
            mask |= 1u64.checked_shl(u32::try_from(position).ok()?)?;
        }
    }
    ports.peek().is_none().then_some(mask)
}

/// Whether a raw-port fact of `node` lists exactly its [`written_leaf_ports`],
/// at the argument positions `mask` when they are known.
fn has_written_leaf_ports(
    node: AtomView<'_>,
    positive: bool,
    ports: WrittenPorts<'_>,
    mask: Option<u64>,
    slots: &mut SlotMatcher,
) -> bool {
    let AtomView::Fun(function) = node else {
        return false;
    };
    if !positive {
        return false;
    }
    if let Some(mask) = mask {
        let written = function
            .iter()
            .enumerate()
            .filter(|&(position, _)| position < 64 && mask & (1 << position) != 0)
            .map(|(_, argument)| argument);
        return ports.eq(written);
    }
    // Comparing with the arguments first skips reading a declared order.
    let mut arguments = function.iter();
    ports
        .clone()
        .all(|port| arguments.any(|argument| argument == port))
        && written_leaf_ports(node, slots).is_some_and(|written| ports.eq(written))
}

/// Small selections from an enclosing admission probe the source directly.
/// Grow an output index once there are enough distinct nodes to use it.
pub(super) fn output_positions<'a>(
    root: AtomView<'a>,
    try_direct: bool,
) -> (Vec<AtomView<'a>>, Option<AHashMap<&'a [u8], usize>>) {
    const DIRECT_LIMIT: usize = 8;
    let mut nodes = vec![root];
    let mut positions = (!try_direct).then(|| AHashMap::from_iter([(root.get_data(), 0)]));
    let mut cursor = 0;
    while cursor < nodes.len() {
        let node = nodes[cursor];
        let mut add = |child: AtomView<'a>| {
            let bytes = child.get_data();
            if let Some(index) = &mut positions {
                index.entry(bytes).or_insert_with(|| {
                    nodes.push(child);
                    nodes.len() - 1
                });
            } else if !nodes.iter().any(|previous| previous.get_data() == bytes) {
                nodes.push(child);
                if nodes.len() > DIRECT_LIMIT {
                    positions = Some(
                        nodes
                            .iter()
                            .enumerate()
                            .map(|(i, node)| (node.get_data(), i))
                            .collect(),
                    );
                }
            }
        };
        match node {
            AtomView::Fun(function) => function.iter().for_each(add),
            AtomView::Mul(product) => product.iter().for_each(add),
            AtomView::Add(sum) => sum.iter().for_each(add),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                add(base);
                add(exponent);
            }
            AtomView::Num(_) | AtomView::Var(_) => {}
        }
        cursor += 1;
    }
    #[cfg(test)]
    if positions.is_some() {
        INDEXED_KEYS.with(|count| count.set(count.get() + nodes.len()));
    }
    (nodes, positions)
}

impl AdmittedInterfaces {
    pub(crate) fn for_expression(value: AtomView<'_>) -> Self {
        Self {
            root: (!value.is_zero()).then(|| RegionPayload {
                atom: Arc::new(value.to_owned()),
                source_start: value.get_data().as_ptr() as usize,
            }),
            ..Self::default()
        }
    }

    pub(crate) fn from_region(value: AtomView<'_>, interface: PartialStructure) -> Self {
        let mut result = Self::for_expression(value);
        result.insert(value, interface);
        result
    }

    fn owns(&self, bytes: &[u8]) -> bool {
        self.root
            .as_ref()
            .is_some_and(|root| root.atom.as_view().get_data() == bytes)
    }

    fn observed(&self, bytes: &[u8]) -> Option<&Arc<PartialStructure>> {
        if self.owns(bytes) {
            self.interface.as_ref()
        } else {
            self.observed
                .get(bytes)
                .or_else(|| self.projected_interface(bytes))
        }
    }

    fn projected_interface(&self, bytes: &[u8]) -> Option<&Arc<PartialStructure>> {
        if self.projected.is_empty() {
            return None;
        }
        let payload = self.root.as_ref()?.atom.as_view().get_data();
        let position = self
            .projected
            .binary_search_by(|region| {
                (region.length as usize)
                    .cmp(&bytes.len())
                    .then_with(|| region.bytes(payload).cmp(bytes))
            })
            .ok()?;
        Some(&self.projected[position].boundary)
    }

    fn key(&self, value: AtomView<'_>) -> RegionKey {
        self.root
            .as_ref()
            .map_or_else(|| RegionKey::owned(value), |root| root.key(value))
    }

    /// See [`Self::written_leaves`]. Each key's fact is the one that
    /// [`Self::observed`] returns for it.
    fn written_leaf_masks(&self) -> &AHashMap<RegionKey, u64> {
        self.written_leaves.get_or_init(|| {
            let Some(root) = &self.root else {
                return AHashMap::new();
            };
            let key = |range: Range<usize>| RegionKey {
                payload: Arc::clone(&root.atom),
                range,
            };
            let length = root.atom.as_view().get_data().len();
            let mut slots = SlotMatcher::default();
            self.interface
                .iter()
                .map(|boundary| (key(0..length), boundary))
                .chain(
                    self.observed
                        .iter()
                        .map(|(region, boundary)| (region.clone(), boundary)),
                )
                .chain(self.projected.iter().map(|region| {
                    let start = region.start as usize;
                    (key(start..start + region.length as usize), &region.boundary)
                }))
                .filter(|(region, boundary)| {
                    self.observed(region.bytes())
                        .is_some_and(|effective| Arc::ptr_eq(effective, boundary))
                })
                .filter_map(|(region, boundary)| {
                    let mask = written_leaf_mask(region.bytes(), boundary, &mut slots)?;
                    Some((region, mask))
                })
                .collect()
        })
    }

    pub(crate) fn insert(&mut self, value: AtomView<'_>, interface: PartialStructure) {
        if value.is_zero() {
            return;
        }
        self.written_leaves.take();
        if self.owns(value.get_data()) {
            self.interface = Some(Arc::new(interface));
        } else {
            let key = self.key(value);
            self.observed.insert(key, Arc::new(interface));
        }
    }

    pub(crate) fn declare_root(
        &mut self,
        value: AtomView<'_>,
        interface: PartialStructure,
        leaves: LeafInterfaceCache,
    ) -> RawLeafInterfaces {
        if self.owns(value.get_data()) {
            self.insert(value, interface);
            return leaves.into();
        }
        // Product normalization can erase an admitted bracket. Keep the
        // surviving factors' raw ports and release the erased bracket's entry.
        let previous = mem::replace(self, Self::from_region(value, interface));
        self.project(&[Arc::new(previous)], &[leaves.into()])
    }

    fn get(&self, value: AtomView<'_>) -> Option<PartialStructure> {
        let bytes = value.get_data();
        if let Some(interface) = self.observed(bytes) {
            return Some(interface.as_ref().clone());
        }
        self.derived
            .get()?
            .lock()
            .expect("derived interface cache is not poisoned")
            .get(bytes)
            .map(|interface| interface.as_ref().clone())
    }

    fn retain(&self, value: AtomView<'_>, interface: &PartialStructure) {
        if !value.is_zero() {
            self.derived
                .get_or_init(Default::default)
                .lock()
                .expect("derived interface cache is not poisoned")
                .insert(self.key(value), Arc::new(interface.clone()));
        }
    }

    /// Join by exact output bytes. Source precedence applies independently to
    /// region and raw-port facts, and mutexes are acquired one source at a time.
    fn project(
        &mut self,
        regions: &[Arc<Self>],
        leaves: &[RawLeafInterfaces],
    ) -> RawLeafInterfaces {
        self.project_with(
            regions,
            leaves,
            WrittenLeafFacts::Retain,
            &OperandOrder::default(),
        )
    }

    /// [`Self::project`], which with [`WrittenLeafFacts::Release`] keeps no
    /// region or raw-port fact of a leaf below the root that
    /// [`written_leaf_mask`] reads back from its written ports. The first
    /// source's fact for a key still decides it: a released key takes no fact
    /// from a later source, and nor does a leaf which an earlier operand of
    /// `order` holds after an earlier product released it; see
    /// [`WrittenClaims`].
    fn project_with(
        &mut self,
        regions: &[Arc<Self>],
        leaves: &[RawLeafInterfaces],
        written: WrittenLeafFacts,
        order: &OperandOrder,
    ) -> RawLeafInterfaces {
        let Some(root) = &self.root else {
            return LeafInterfaceCache::default().into();
        };
        if regions.is_empty() && leaves.is_empty() {
            return LeafInterfaceCache::default().into();
        }
        let payload = Arc::clone(&root.atom);
        let mut claims = (written == WrittenLeafFacts::Release || regions.len() > order.first + 1)
            .then(|| WrittenClaims::new(regions, order.first));
        let released;
        let leaves = match (written, &mut claims) {
            (WrittenLeafFacts::Release, Some(claims)) => {
                let mut slots = SlotMatcher::default();
                // Precedence applies before release: a later source cannot
                // supply a key whose released fact an earlier source decided.
                let mut decided = AHashSet::<Vec<u8>>::new();
                let last = leaves.len().saturating_sub(1);
                released = leaves
                    .iter()
                    .enumerate()
                    .map(|(position, source)| {
                        let operand = order
                            .leaf_operands
                            .get(position)
                            .copied()
                            .unwrap_or(order.first);
                        source.without(|node, positive, ports| {
                            let key = node.get_data();
                            if decided.contains(key) {
                                return true;
                            }
                            let mask = regions
                                .iter()
                                .find_map(|region| region.written_leaf_masks().get(key).copied());
                            let release =
                                has_written_leaf_ports(node, positive, ports, mask, &mut slots);
                            if release && position < last {
                                decided.insert(key.to_vec());
                            }
                            release || claims.claimed(operand, key)
                        })
                    })
                    .filter(RawLeafInterfaces::is_present)
                    .collect::<Vec<_>>();
                &released
            }
            (WrittenLeafFacts::Retain, Some(claims)) => {
                // An earlier operand whose written leaf was released by a
                // prior binary product still takes precedence over a later
                // operand's declaration for those same leaf bytes.
                released = leaves
                    .iter()
                    .enumerate()
                    .map(|(position, source)| {
                        let operand = order
                            .leaf_operands
                            .get(position)
                            .copied()
                            .unwrap_or(order.first);
                        if operand <= order.first {
                            source.clone()
                        } else {
                            source.without(|node, _, _| claims.claimed(operand, node.get_data()))
                        }
                    })
                    .filter(RawLeafInterfaces::is_present)
                    .collect::<Vec<_>>();
                &released
            }
            _ => leaves,
        };
        let output = payload.as_view().get_data();
        // Kept raw ports decide their leaf's boundary, so only a leaf without
        // one releases its region fact. A claimed leaf takes no fact from the
        // claiming operand's successors.
        let mut releases = |operand: usize, bytes: &[u8], written_leaf: bool| {
            bytes != output
                && ((written_leaf
                    && !leaves
                        .iter()
                        .any(|source| source.contains(AtomView::from(bytes))))
                    || claims
                        .as_mut()
                        .is_some_and(|claims| claims.claimed(operand, bytes)))
        };
        let table_leaf = |source: &Self, bytes: &[u8]| {
            written == WrittenLeafFacts::Release && source.written_leaf_masks().contains_key(bytes)
        };
        let derived_leaf = |bytes: &[u8], boundary: &PartialStructure| {
            written == WrittenLeafFacts::Release
                && written_leaf_mask(bytes, boundary, &mut SlotMatcher::default()).is_some()
        };
        if leaves.iter().all(|leaf| !leaf.is_present())
            && self.project_small_sources(&payload, regions, |operand, source, bytes| {
                releases(operand, bytes, table_leaf(source, bytes))
            })
        {
            return RawLeafInterfaces::default();
        }
        let (nodes, mut positions) =
            output_positions(payload.as_view(), regions.len() <= 2 && leaves.len() <= 1);
        let retained = RawLeafInterfaces::project(&payload, &nodes, positions.as_ref(), leaves);
        let mut projected = Vec::new();
        let mut direct = Vec::new();
        if let Some(index) = &mut positions {
            if self.interface.is_some() {
                index.remove(output);
            }
        } else {
            direct.extend(usize::from(self.interface.is_some())..nodes.len());
        }
        let mut keep = |operand: usize,
                        position: usize,
                        boundary: &Arc<PartialStructure>,
                        written_leaf: bool| {
            if position == 0 {
                self.interface = Some(Arc::clone(boundary));
                return;
            }
            let value = nodes[position];
            let bytes = value.get_data();
            if releases(operand, bytes, written_leaf) {
                return;
            }
            if let Some(start) = payload_offset(output, bytes)
                && let Ok(length) = u32::try_from(bytes.len())
            {
                projected.push(ProjectedRegion {
                    start,
                    length,
                    boundary: Arc::clone(boundary),
                });
            } else {
                // A compact power can synthesize its exponent outside the payload.
                // Large atoms retain the same unrestricted exact-key representation.
                let key = self.key(value);
                self.observed
                    .entry(key)
                    .or_insert_with(|| Arc::clone(boundary));
            }
        };
        for (operand, source) in regions.iter().enumerate() {
            if positions
                .as_ref()
                .map_or(direct.is_empty(), |index| index.is_empty())
            {
                break;
            }
            let derived = source.derived.get().map(|derived| {
                derived
                    .lock()
                    .expect("derived interface cache is not poisoned")
            });
            let mut probe = |bytes: &[u8], position: usize| {
                #[cfg(test)]
                REGION_PROBES.with(|probes| probes.set(probes.get() + 1));
                if let Some(boundary) = source.observed(bytes) {
                    keep(operand, position, boundary, table_leaf(source, bytes));
                    false
                } else if let Some(boundary) =
                    derived.as_ref().and_then(|entries| entries.get(bytes))
                {
                    keep(operand, position, boundary, derived_leaf(bytes, boundary));
                    false
                } else {
                    true
                }
            };
            let Some(positions) = &mut positions else {
                direct.retain(|&position| probe(nodes[position].get_data(), position));
                continue;
            };
            let count = usize::from(source.interface.is_some())
                + source.observed.len()
                + source.projected.len()
                + derived.as_ref().map_or(0, |entries| entries.len());
            if count < positions.len() {
                // A product often inherits many small factors. Read each factor's
                // records once, instead of probing it for every output subexpression.
                let mut take = |bytes: &[u8], boundary: &Arc<PartialStructure>, derived: bool| {
                    #[cfg(test)]
                    REGION_PROBES.with(|probes| probes.set(probes.get() + 1));
                    if let Some(position) = positions.remove(bytes) {
                        let written_leaf = if derived {
                            derived_leaf(bytes, boundary)
                        } else {
                            table_leaf(source, bytes)
                        };
                        keep(operand, position, boundary, written_leaf);
                    }
                };
                if let Some(root) = &source.root
                    && let Some(boundary) = &source.interface
                {
                    take(root.atom.as_view().get_data(), boundary, false);
                }
                for (key, boundary) in &source.observed {
                    take(key.bytes(), boundary, false);
                }
                if let Some(root) = &source.root {
                    let bytes = root.atom.as_view().get_data();
                    for region in &source.projected {
                        take(region.bytes(bytes), &region.boundary, false);
                    }
                }
                if let Some(entries) = &derived {
                    for (key, boundary) in entries.iter() {
                        take(key.bytes(), boundary, true);
                    }
                }
            } else {
                // Selecting a leaf from a large input has the opposite cost.
                positions.retain(|bytes, position| probe(bytes, *position));
            }
        }
        projected.sort_unstable_by(|a, b| {
            a.length
                .cmp(&b.length)
                .then_with(|| a.bytes(output).cmp(b.bytes(output)))
        });
        self.projected = projected.into_boxed_slice();
        retained
    }

    /// When there are few source region records and no derived caches or raw
    /// leaves, match those keys directly against a pruned breadth-first walk of
    /// `payload` instead of hashing every subexpression of `payload`.
    fn project_small_sources<'a>(
        &mut self,
        payload: &Arc<Atom>,
        regions: &'a [Arc<Self>],
        mut releases: impl FnMut(usize, &Self, &[u8]) -> bool,
    ) -> bool {
        const SMALL_SOURCE_LIMIT: usize = 64;
        let mut total_entries = 0usize;
        for source in regions {
            if source.derived.get().is_some() {
                return false;
            }
            total_entries += usize::from(source.interface.is_some())
                + source.observed.len()
                + source.projected.len();
            if total_entries > SMALL_SOURCE_LIMIT {
                return false;
            }
        }
        if total_entries == 0 {
            self.projected = Box::new([]);
            return true;
        }
        let output = payload.as_view().get_data();
        let has_root_interface = self.interface.is_some();
        let mut candidates =
            AHashMap::<&'a [u8], (&'a Arc<PartialStructure>, bool)>::with_capacity(total_entries);
        let mut consider = |operand: usize,
                            source: &Self,
                            bytes: &'a [u8],
                            boundary: &'a Arc<PartialStructure>| {
            #[cfg(test)]
            REGION_PROBES.with(|probes| probes.set(probes.get() + 1));
            if has_root_interface && bytes == output {
                return;
            }
            let is_num = matches!(AtomView::from(bytes), AtomView::Num(_));
            if !is_num
                && (bytes.len() > output.len()
                    || (has_root_interface && bytes.len() == output.len()))
            {
                return;
            }
            candidates
                .entry(bytes)
                .or_insert_with(|| (boundary, releases(operand, source, bytes)));
        };
        for (operand, source) in regions.iter().enumerate() {
            if let Some(root) = &source.root
                && let Some(boundary) = &source.interface
            {
                consider(operand, source, root.atom.as_view().get_data(), boundary);
            }
            for (key, boundary) in &source.observed {
                consider(operand, source, key.bytes(), boundary);
            }
            if let Some(root) = &source.root {
                let bytes = root.atom.as_view().get_data();
                for region in &source.projected {
                    consider(operand, source, region.bytes(bytes), &region.boundary);
                }
            }
        }
        // The first source decides each key, and a released key needs no match.
        let mut wanted = candidates
            .into_iter()
            .filter_map(|(bytes, (boundary, released))| (!released).then_some((bytes, boundary)))
            .collect::<AHashMap<_, _>>();
        let mut min_len = usize::MAX;
        let mut max_len = 0usize;
        let mut has_num = false;
        for bytes in wanted.keys() {
            min_len = min_len.min(bytes.len());
            max_len = max_len.max(bytes.len());
            has_num |= matches!(AtomView::from(bytes), AtomView::Num(_));
        }
        if wanted.is_empty() {
            self.projected = Box::new([]);
            return true;
        }
        let root_view = payload.as_view();
        if !has_root_interface
            && (has_num || (output.len() >= min_len && output.len() <= max_len))
            && let Some(boundary) = wanted.remove(output)
        {
            self.interface = Some(Arc::clone(boundary));
        }
        let mut projected = Vec::new();
        if !wanted.is_empty() && (has_num || output.len() > min_len) {
            struct SmallProjection<'s, 'p> {
                output: &'p [u8],
                root: Option<&'s RegionPayload>,
                min_len: usize,
                max_len: usize,
                has_num: bool,
                wanted: AHashMap<&'s [u8], &'s Arc<PartialStructure>>,
                projected: &'s mut Vec<ProjectedRegion>,
                observed: &'s mut RegionInterfaces,
                queue: VecDeque<AtomView<'p>>,
            }

            impl<'p> SmallProjection<'_, 'p> {
                fn visit(&mut self, child: AtomView<'p>) {
                    if self.wanted.is_empty() {
                        return;
                    }
                    let bytes = child.get_data();
                    if bytes.len() >= self.min_len
                        && bytes.len() <= self.max_len
                        && let Some(boundary) = self.wanted.remove(bytes)
                    {
                        if let Some(start) = payload_offset(self.output, bytes)
                            && let Ok(length) = u32::try_from(bytes.len())
                        {
                            self.projected.push(ProjectedRegion {
                                start,
                                length,
                                boundary: Arc::clone(boundary),
                            });
                        } else {
                            let key = self
                                .root
                                .map_or_else(|| RegionKey::owned(child), |r| r.key(child));
                            self.observed
                                .entry(key)
                                .or_insert_with(|| Arc::clone(boundary));
                        }
                        if self.wanted.is_empty() {
                            return;
                        }
                    }
                    let descend = match child {
                        AtomView::Num(_) | AtomView::Var(_) => false,
                        _ => self.has_num || bytes.len() > self.min_len,
                    };
                    if descend {
                        self.queue.push_back(child);
                    }
                }
            }

            let mut walker = SmallProjection {
                output,
                root: self.root.as_ref(),
                min_len,
                max_len,
                has_num,
                wanted,
                projected: &mut projected,
                observed: &mut self.observed,
                queue: VecDeque::from([root_view]),
            };
            while let Some(node) = walker.queue.pop_front() {
                match node {
                    AtomView::Fun(function) => {
                        for child in function.iter() {
                            walker.visit(child);
                        }
                    }
                    AtomView::Mul(product) => {
                        for child in product.iter() {
                            walker.visit(child);
                        }
                    }
                    AtomView::Add(sum) => {
                        for child in sum.iter() {
                            walker.visit(child);
                        }
                    }
                    AtomView::Pow(power) => {
                        let (base, exponent) = power.get_base_exp();
                        walker.visit(base);
                        walker.visit(exponent);
                    }
                    AtomView::Num(_) | AtomView::Var(_) => {}
                }
                if walker.wanted.is_empty() {
                    break;
                }
            }
        }
        projected.sort_unstable_by(|a, b| {
            a.length
                .cmp(&b.length)
                .then_with(|| a.bytes(output).cmp(b.bytes(output)))
        });
        self.projected = projected.into_boxed_slice();
        true
    }
}

fn counted_slice_cmp(left: &[u8], right: &[u8], touched: &mut usize) -> Ordering {
    #[cfg(test)]
    {
        let prefix = left.iter().zip(right).take_while(|(x, y)| x == y).count();
        let limit = left.len().min(right.len());
        *touched += prefix + usize::from(prefix < limit);
    }
    #[cfg(not(test))]
    let _ = touched;
    left.cmp(right)
}

type SpanEntry = (Arc<PartialStructure>, Option<u32>);
type FallbackLookupMatch = (Option<u32>, Arc<PartialStructure>);
pub(super) type PublishedRootSpan = (u32, u32, Option<u32>, Arc<PartialStructure>);

pub(super) struct RetainedSpanIndex<'a> {
    owner: Option<&'a AdmittedInterfaces>,
    owns_root: bool,
    spans: AHashMap<(usize, usize), SpanEntry>,
    projected_lengths: AHashSet<usize>,
    extra_lengths: AHashSet<usize>,
}

impl<'a> RetainedSpanIndex<'a> {
    pub(super) fn shared_root_atom(&self) -> Option<Arc<Atom>> {
        self.owns_root
            .then_some(self.owner?)
            .and_then(|owner| owner.root.as_ref())
            .map(|r| Arc::clone(&r.atom))
    }

    pub(super) fn get_span(&self, offset: usize, len: usize) -> Option<&SpanEntry> {
        self.spans.get(&(offset, len))
    }

    pub(super) fn has_fallback_length(&self, len: usize, check_projected: bool) -> bool {
        self.extra_lengths.contains(&len)
            || (check_projected && self.projected_lengths.contains(&len))
    }

    pub(super) fn lookup_fallback(
        &self,
        node: AtomView<'_>,
        check_projected: bool,
    ) -> (Option<FallbackLookupMatch>, usize) {
        let Some(owner) = self.owner else {
            return (None, 0);
        };
        let bytes = node.get_data();
        let len = bytes.len();
        if !self.owns_root {
            if !self.extra_lengths.contains(&len) {
                return (None, 0);
            }
            return (owner.get(node).map(|b| (None, Arc::new(b))), len);
        }
        let mut touched = 0usize;
        if self.extra_lengths.contains(&len) {
            touched += len;
            if let Some(boundary) = owner.observed.get(bytes) {
                return (Some((None, Arc::clone(boundary))), touched);
            }
            if let Some(derived) = owner.derived.get()
                && let Some(boundary) = derived
                    .lock()
                    .expect("derived interface cache is not poisoned")
                    .get(bytes)
            {
                return (Some((None, Arc::clone(boundary))), touched);
            }
        }
        if check_projected
            && self.projected_lengths.contains(&len)
            && let Some(root) = &owner.root
        {
            let payload = root.atom.as_view().get_data();
            if let Ok(pos) = owner.projected.binary_search_by(|region| {
                (region.length as usize)
                    .cmp(&len)
                    .then_with(|| counted_slice_cmp(region.bytes(payload), bytes, &mut touched))
            }) {
                let region = &owner.projected[pos];
                return (
                    Some((u32::try_from(pos).ok(), Arc::clone(&region.boundary))),
                    touched,
                );
            }
        }
        (None, touched)
    }
}

impl TensorProofs {
    /// Reuse an admitted payload for the simplifier's scan and its scope keys.
    pub(super) fn observation_payload(&self, value: AtomView<'_>) -> Arc<Atom> {
        self.admitted_interfaces
            .get()
            .and_then(|interfaces| interfaces.root.as_ref())
            .filter(|root| root.atom.as_view() == value)
            .map_or_else(|| Arc::new(value.to_owned()), |root| Arc::clone(&root.atom))
    }

    /// Whether these facts belong to this exact current payload, including its
    /// normalization flags. This does not infer or derive any interface.
    pub(crate) fn owns_expression(&self, value: AtomView<'_>) -> bool {
        self.admitted_interfaces
            .get()
            .is_some_and(|interfaces| interfaces.owns(value.get_data()))
    }

    /// Publish a new authoritative root and retain only its reachable regional
    /// and leaf facts. Input carriers remain independently usable.
    pub(crate) fn publish_interfaces<'a>(
        &mut self,
        value: AtomView<'_>,
        interface: impl Into<Option<PartialStructure>>,
        sources: impl IntoIterator<Item = &'a Self>,
    ) {
        self.project_interfaces(
            Some((value, interface.into().map(Arc::new))),
            sources,
            WrittenLeafFacts::Retain,
        );
    }

    /// A dummy renaming changes the root bytes while keeping its boundary.
    pub(super) fn publish_renamed_interfaces(
        &mut self,
        value: AtomView<'_>,
        source: &SymbolicTensor<PartialStructure>,
    ) {
        let boundary = source
            .proofs
            .admitted_interfaces
            .get()
            .and_then(|owner| owner.observed(source.expression.as_view().get_data()))
            .filter(|boundary| boundary.as_ref() == &source.structure)
            .map_or_else(|| Arc::new(source.structure.clone()), Arc::clone);
        self.project_interfaces(
            Some((value, Some(boundary))),
            [&source.proofs],
            WrittenLeafFacts::Retain,
        );
    }

    /// An operation on typed axes may change the declaration while preserving
    /// the exact expression and its written parser ports.
    pub(super) fn update_root_interface(
        &mut self,
        value: AtomView<'_>,
        interface: &PartialStructure,
    ) {
        if value.is_zero() || self.owns_published_interface(value, interface) {
            return;
        }
        if let Some(owner) = self.admitted_interfaces.get_mut().and_then(Arc::get_mut)
            && owner.owns(value.get_data())
        {
            owner.written_leaves.take();
            owner.interface = Some(Arc::new(interface.clone()));
        } else {
            self.publish_interfaces(value, interface.clone(), []);
        }
    }

    /// Replace only the root of a private projection. Callback validation may
    /// derive child boundaries from its raw leaves after the initial projection.
    /// Promote those reachable facts without walking the expression a second time.
    pub(super) fn set_projected_boundary(
        &mut self,
        value: AtomView<'_>,
        boundary: PartialStructure,
    ) {
        let owner = self
            .admitted_interfaces
            .get_mut()
            .and_then(Arc::get_mut)
            .expect("a freshly projected interface owner is private");
        debug_assert!(owner.owns(value.get_data()));
        owner.written_leaves.take();
        if let Some(derived) = owner.derived.take() {
            let mut derived = derived
                .into_inner()
                .expect("derived interface cache is not poisoned");
            derived.remove(value.get_data());
            for (region, interface) in derived {
                if owner.projected_interface(region.bytes()).is_none() {
                    owner.observed.entry(region).or_insert(interface);
                }
            }
        }
        owner.interface = Some(Arc::new(boundary));
    }

    /// Fetch only previously supplied facts, without deriving any new region.
    pub(crate) fn retained_interface(&self, value: AtomView<'_>) -> Option<PartialStructure> {
        self.admitted_interfaces.get()?.get(value)
    }

    /// Index retained boundaries by `(offset, length)` into `root_bytes` while
    /// tracking projected and auxiliary byte lengths so content-equivalent
    /// duplicate occurrences resolve without quadratic subtree hashing.
    pub(super) fn retained_span_index<'a>(
        &'a self,
        root_bytes: &'a [u8],
    ) -> (RetainedSpanIndex<'a>, usize) {
        let Some(owner) = self.admitted_interfaces.get().map(Arc::as_ref) else {
            return (
                RetainedSpanIndex {
                    owner: None,
                    owns_root: true,
                    spans: AHashMap::new(),
                    projected_lengths: AHashSet::new(),
                    extra_lengths: AHashSet::new(),
                },
                0,
            );
        };
        let mut bytes_processed = if owner.root.is_some() {
            root_bytes.len()
        } else {
            0
        };
        let derived_guard = owner
            .derived
            .get()
            .map(|d| d.lock().expect("derived interface cache is not poisoned"));
        if !owner.owns(root_bytes) {
            let mut extra_lengths = AHashSet::new();
            if let Some(root) = &owner.root {
                if owner.interface.is_some() {
                    extra_lengths.insert(root.atom.as_view().get_data().len());
                }
                for proj in &owner.projected {
                    extra_lengths.insert(proj.length as usize);
                }
            }
            for key in owner.observed.keys() {
                extra_lengths.insert(key.bytes().len());
            }
            if let Some(derived) = &derived_guard {
                for key in derived.keys() {
                    extra_lengths.insert(key.bytes().len());
                }
            }
            bytes_processed += extra_lengths.len() * mem::size_of::<usize>();
            return (
                RetainedSpanIndex {
                    owner: Some(owner),
                    owns_root: false,
                    spans: AHashMap::new(),
                    projected_lengths: AHashSet::new(),
                    extra_lengths,
                },
                bytes_processed,
            );
        }
        let owner_atom = &owner
            .root
            .as_ref()
            .expect("owns(root_bytes) implies an owned root payload")
            .atom;
        let cap = usize::from(owner.interface.is_some())
            + owner.projected.len()
            + owner.observed.len()
            + derived_guard.as_ref().map_or(0, |d| d.len());
        let mut spans = AHashMap::with_capacity(cap);
        let mut projected_lengths = AHashSet::with_capacity(owner.projected.len());
        let mut extra_lengths = AHashSet::new();
        if let Some(boundary) = &owner.interface {
            bytes_processed += mem::size_of::<(usize, usize)>();
            spans.insert((0, root_bytes.len()), (Arc::clone(boundary), None));
        }
        for (idx, proj) in owner.projected.iter().enumerate() {
            bytes_processed += mem::size_of::<(usize, usize)>();
            spans.insert(
                (proj.start as usize, proj.length as usize),
                (Arc::clone(&proj.boundary), u32::try_from(idx).ok()),
            );
            projected_lengths.insert(proj.length as usize);
        }
        for (key, boundary) in &owner.observed {
            if Arc::ptr_eq(&key.payload, owner_atom) {
                bytes_processed += mem::size_of::<(usize, usize)>();
                spans
                    .entry((key.range.start, key.range.len()))
                    .or_insert_with(|| (Arc::clone(boundary), None));
            } else {
                extra_lengths.insert(key.bytes().len());
            }
        }
        if let Some(derived) = &derived_guard {
            for (key, boundary) in derived.iter() {
                if Arc::ptr_eq(&key.payload, owner_atom) {
                    bytes_processed += mem::size_of::<(usize, usize)>();
                    spans
                        .entry((key.range.start, key.range.len()))
                        .or_insert_with(|| (Arc::clone(boundary), None));
                } else {
                    extra_lengths.insert(key.bytes().len());
                }
            }
        }
        (
            RetainedSpanIndex {
                owner: Some(owner),
                owns_root: true,
                spans,
                projected_lengths,
                extra_lengths,
            },
            bytes_processed,
        )
    }

    /// Publish rebuilt regional boundaries directly via root-relative
    /// [`ProjectedRegion`] spans, preserving the source `projected` rank order
    /// so equal-length retained subtrees never rescan shared prefixes.
    pub(super) fn from_rebuilt_spans(
        root_view: AtomView<'_>,
        shared_root: Option<Arc<Atom>>,
        structure: PartialStructure,
        mut in_root_spans: Vec<PublishedRootSpan>,
        external_entries: Vec<(Atom, Arc<PartialStructure>)>,
        leaf_interfaces: RawLeafInterfaces,
    ) -> (Self, usize) {
        let mut pub_bytes = 0usize;
        let root_bytes = root_view.get_data();
        let root = if root_view.is_zero() {
            None
        } else if let Some(existing_atom) = shared_root {
            Some(RegionPayload {
                atom: existing_atom,
                source_start: root_bytes.as_ptr() as usize,
            })
        } else {
            pub_bytes += root_bytes.len();
            Some(RegionPayload {
                atom: Arc::new(root_view.to_owned()),
                source_start: root_bytes.as_ptr() as usize,
            })
        };
        let mut projected = Vec::new();
        if let Some(root_payload) = &root {
            let payload = root_payload.atom.as_view().get_data();
            in_root_spans
                .retain(|&(start, length, _, _)| !(start == 0 && length as usize == payload.len()));
            in_root_spans.sort_unstable_by(|a, b| {
                a.1.cmp(&b.1).then_with(|| match (a.2, b.2) {
                    (Some(ra), Some(rb)) => ra.cmp(&rb),
                    _ if a.0 == b.0 => Ordering::Equal,
                    _ => counted_slice_cmp(
                        &payload[a.0 as usize..a.0 as usize + a.1 as usize],
                        &payload[b.0 as usize..b.0 as usize + b.1 as usize],
                        &mut pub_bytes,
                    ),
                })
            });
            in_root_spans.dedup_by(|a, b| {
                if a.1 != b.1 {
                    return false;
                }
                match (a.2, b.2) {
                    (Some(ra), Some(rb)) => ra == rb,
                    _ if a.0 == b.0 => true,
                    _ => {
                        counted_slice_cmp(
                            &payload[a.0 as usize..a.0 as usize + a.1 as usize],
                            &payload[b.0 as usize..b.0 as usize + b.1 as usize],
                            &mut pub_bytes,
                        ) == Ordering::Equal
                    }
                }
            });
            projected = in_root_spans
                .into_iter()
                .map(|(start, length, _, boundary)| ProjectedRegion {
                    start,
                    length,
                    boundary,
                })
                .collect();
        }
        let mut fresh_interfaces = AdmittedInterfaces {
            root,
            interface: (!root_view.is_zero()).then(|| Arc::new(structure)),
            observed: AHashMap::with_capacity(external_entries.len()),
            projected: projected.into_boxed_slice(),
            derived: OnceLock::new(),
            written_leaves: OnceLock::new(),
        };
        for (ext_atom, boundary) in external_entries {
            let ext_view = ext_atom.as_view();
            if !ext_view.is_zero() && !fresh_interfaces.owns(ext_view.get_data()) {
                pub_bytes += ext_view.get_data().len();
                let key = fresh_interfaces.key(ext_view);
                fresh_interfaces.observed.entry(key).or_insert(boundary);
            }
        }
        let proofs = Self {
            admitted_interfaces: OnceLock::from(Arc::new(fresh_interfaces)),
            leaf_interfaces,
            ..Self::default()
        };
        (proofs, pub_bytes)
    }

    /// A planning leaf may refer back to an immutable published boundary.
    /// Derived facts can be replaced while the plan remains alive.
    pub(super) fn published_interface_matches(
        &self,
        value: AtomView<'_>,
        interface: &PartialStructure,
    ) -> bool {
        self.published_interface(value) == Some(interface)
    }

    pub(super) fn published_interface(&self, value: AtomView<'_>) -> Option<&PartialStructure> {
        self.admitted_interfaces
            .get()?
            .observed(value.get_data())
            .map(Arc::as_ref)
    }

    /// Record the interface supplied by a leaf producer. Publication retains
    /// this fact only while its exact expression belongs to the output tree.
    pub(crate) fn retain_interface(&self, value: AtomView<'_>, interface: PartialStructure) {
        self.record_interface(value, &interface, true);
    }

    /// An enclosing sum or parser storage declaration only supplies the free
    /// boundary. Preserve a composite's independently established written ports.
    pub(super) fn supply_interface(&self, value: AtomView<'_>, interface: &PartialStructure) {
        self.record_interface(value, interface, false);
    }

    fn record_interface(
        &self,
        value: AtomView<'_>,
        interface: &PartialStructure,
        replace_ports: bool,
    ) {
        if matches!(value, AtomView::Fun(function)
            if composition::is_composite_head(function.get_symbol(), &SPENSO_TAG)
                || function.get_symbol() == SPENSO_TAG.dot)
        {
            let mut leaves = self
                .leaf_interfaces
                .get_or_init(Default::default)
                .lock()
                .expect("leaf interface cache is not poisoned");
            if replace_ports
                || !leaves
                    .get(value.get_data())
                    .is_some_and(|(positive, _)| *positive)
            {
                let ports = interface
                    .logical_slots()
                    .into_iter()
                    .map(composition::port_atom)
                    .collect();
                leaves.insert(value.to_owned(), (true, ports));
            }
        }
        self.retain_boundary(value, interface);
    }

    pub(super) fn retain_boundary(&self, value: AtomView<'_>, interface: &PartialStructure) {
        self.admitted_interfaces
            .get_or_init(|| Arc::new(AdmittedInterfaces::default()))
            .retain(value, interface);
    }

    /// Compose a newly constructed metric from its admitted endpoint roles.
    /// Explicit slots survive; representations create positional axes; vector
    /// operands are consumed inside the metric. This never examines its output.
    pub(crate) fn metric_interface(
        &self,
        arguments: [AtomView<'_>; 2],
    ) -> Result<PartialStructure, TensorInferenceError> {
        self.metric_interface_in::<true>(arguments, |argument| self.admitted_interface(argument))
    }

    pub(super) fn metric_interface_in<'a, const RECORD: bool>(
        &self,
        arguments: [AtomView<'a>; 2],
        operand_interface: impl Fn(AtomView<'a>) -> Option<PartialStructure>,
    ) -> Result<PartialStructure, TensorInferenceError> {
        let mut matcher = SlotMatcher::default();
        let mut logical = Vec::new();
        for argument in arguments {
            if let Ok(slot) = matcher.parse::<LibraryRep, AbstractIndex>(argument) {
                logical.push(slot.rep().slot(PartialIndex::Explicit(slot.aind())));
            } else if let Ok(representation) = matcher.parse_representation::<LibraryRep>(argument)
            {
                logical.push(representation.slot(PartialIndex::open(logical.len())));
            } else if !matches!(argument, AtomView::Num(_) | AtomView::Var(_))
                && matcher.concrete_component(argument).is_none()
                && !matches!(argument, AtomView::Fun(operand) if operand.get_symbol().has_tag(&SPENSO_TAG.rank1))
            {
                let interface = if let Some(interface) = operand_interface(argument) {
                    interface
                } else if let AtomView::Fun(operand) = argument
                    && composition::is_tensor_leaf_head(operand.get_symbol())
                    && operand.get_nargs() == 1
                    && let Some(port) = operand.iter().next()
                    && matcher.parse_representation::<LibraryRep>(port).is_ok()
                {
                    // A gamma pairing may expose a generic one-port vector
                    // formerly consumed inside the word. The metric supplies
                    // its single compact endpoint and consumes this entire axis.
                    if RECORD {
                        self.retain_leaf_ports(argument, vec![port.to_owned()])?;
                    }
                    continue;
                } else {
                    return Err(TensorInferenceError::invalid(format!(
                        "metric operand has no retained spectator interface for {argument}"
                    )));
                };
                let (_, spectators) =
                    InterfaceInference::consume_inner_product_axis(&interface, None)?;
                logical.extend(spectators.logical_slots());
            }
        }
        InterfaceInference::merge_explicit_interface_sequence(&[
            PartialStructure::from_logical_slots(logical),
        ])
    }

    pub(crate) fn inherit_interfaces<'a>(&mut self, sources: impl IntoIterator<Item = &'a Self>) {
        self.project_interfaces(None, sources, WrittenLeafFacts::Retain);
    }

    /// [`Self::inherit_interfaces`] for a binary product of the `sources`.
    /// Leaves which regional lookup and parser admission read back from their
    /// written ports keep no fact, so a growing chain of products does not copy
    /// the facts of every earlier factor; see [`written_leaf_mask`]. Batched
    /// products and sums keep them, as their published raw ports are archived.
    pub(crate) fn inherit_product_interfaces<'a>(
        &mut self,
        sources: impl IntoIterator<Item = &'a Self>,
    ) {
        self.project_interfaces(None, sources, WrittenLeafFacts::Release);
    }

    fn project_interfaces<'a>(
        &mut self,
        output: Option<(AtomView<'_>, Option<Arc<PartialStructure>>)>,
        sources: impl IntoIterator<Item = &'a Self>,
        written: WrittenLeafFacts,
    ) {
        let mut leaves = Vec::new();
        let mut order = OperandOrder::default();
        if self.leaf_interfaces.is_present() {
            leaves.push(self.leaf_interfaces.clone());
            order.leaf_operands.push(0);
        }
        let mut predecessors = self
            .admitted_interfaces
            .get()
            .cloned()
            .into_iter()
            .collect::<Vec<_>>();
        order.first = predecessors.len();
        let mut owner_sources = Vec::<&Arc<PrivateIndexOwners>>::new();
        for source in sources {
            if let Some(owners) = &source.private_owners
                && !self
                    .private_owners
                    .as_ref()
                    .is_some_and(|own| Arc::ptr_eq(own, owners))
                && !owner_sources
                    .iter()
                    .any(|existing| Arc::ptr_eq(existing, owners))
            {
                owner_sources.push(owners);
            }
            if source.leaf_interfaces.is_present()
                && !leaves
                    .iter()
                    .any(|existing| existing.same_source(&source.leaf_interfaces))
            {
                leaves.push(source.leaf_interfaces.clone());
                order.leaf_operands.push(predecessors.len());
            }
            if let Some(source) = source.admitted_interfaces.get()
                && !predecessors
                    .iter()
                    .any(|existing| Arc::ptr_eq(existing, source))
            {
                predecessors.push(Arc::clone(source));
            }
        }
        self.private_owners =
            PrivateIndexOwners::merged(self.private_owners.take(), &owner_sources);
        let mut result = if let Some((value, interface)) = output {
            // Copies of the same expression share its immutable bytes. Keep
            // writable derived and raw tables private to the new producer.
            let owner = predecessors
                .iter()
                .find(|source| source.owns(value.get_data()));
            let mut result = owner.map_or_else(
                || AdmittedInterfaces::for_expression(value),
                |source| AdmittedInterfaces {
                    root: source.root.as_ref().map(|root| RegionPayload {
                        atom: Arc::clone(&root.atom),
                        source_start: value.get_data().as_ptr() as usize,
                    }),
                    ..Default::default()
                },
            );
            if !value.is_zero() {
                result.interface = interface;
            }
            result
        } else if let Some(first) = predecessors.first() {
            let mut result = AdmittedInterfaces {
                root: first.root.clone(),
                interface: first.interface.clone(),
                ..Default::default()
            };
            if predecessors.len() == 1 {
                self.leaf_interfaces = result.project_with(&[], &leaves, written, &order);
                self.admitted_interfaces = OnceLock::from(Arc::clone(first));
                return;
            }
            result
        } else {
            return;
        };
        let retained = result.project_with(&predecessors, &leaves, written, &order);
        self.admitted_interfaces = OnceLock::from(Arc::new(result));
        self.leaf_interfaces = retained;
    }

    /// Look up an admitted region, read a direct constructor, or compose
    /// arithmetic from the established boundaries of its children.
    pub(crate) fn admitted_interface(&self, value: AtomView<'_>) -> Option<PartialStructure> {
        self.interface_in::<true>(value, None)
    }

    /// Inspect a candidate rewrite against this admission. Candidate expressions
    /// can be discarded, so their constructor and region facts stay local.
    pub(crate) fn inspect_interface(&self, value: AtomView<'_>) -> Option<PartialStructure> {
        self.interface_in::<false>(value, None)
    }

    fn interface_in<const RECORD: bool>(
        &self,
        value: AtomView<'_>,
        observations: Option<&DomainObservations>,
    ) -> Option<PartialStructure> {
        if let Some(interface) = self
            .admitted_interfaces
            .get()
            .and_then(|interfaces| interfaces.get(value))
        {
            return Some(interface);
        }
        #[cfg(test)]
        REGION_DERIVATIONS.with(|count| count.set(count.get() + 1));
        let leaf = self.leaf_interfaces.with_fact(value, |tensorial, ports| {
            if tensorial {
                Self::boundary_from_leaf_ports(ports)
            } else {
                Ok(PartialStructure::from_logical_slots([]))
            }
        });
        if let Some(boundary) = leaf {
            // Raw ports remain in written order, including internal pairs.
            // A read may memoize their free boundary without changing those ports.
            let boundary = boundary.ok()?;
            if RECORD {
                self.retain_boundary(value, &boundary);
            }
            return Some(boundary);
        }
        let child = |child| self.interface_in::<RECORD>(child, observations);
        let interface = if observations.is_some_and(|observed| {
            observed
                .region(value)
                .is_some_and(|region| region.certifies_scalar_interface_syntax())
        }) {
            Some(PartialStructure::from_logical_slots([]))
        } else {
            match value {
                AtomView::Num(_) | AtomView::Var(_) => {
                    Some(PartialStructure::from_logical_slots([]))
                }
                AtomView::Add(sum) => {
                    let mut terms = sum.iter();
                    let interface = child(terms.next()?)?;
                    terms
                        .all(|term| {
                            child(term).is_some_and(|other| {
                                InterfaceInference::additive_interfaces_match(&interface, &other)
                            })
                        })
                        .then_some(interface)
                }
                AtomView::Mul(product) => {
                    let interfaces = product.iter().map(child).collect::<Option<Vec<_>>>()?;
                    InterfaceInference::merge_explicit_interface_sequence(&interfaces).ok()
                }
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    let interface = child(base)?;
                    InterfaceInference::power_interface(&interface, exponent, || value.to_string())
                        .ok()
                }
                AtomView::Fun(function)
                    if [SPENSO_TAG.chain, SPENSO_TAG.trace].contains(&function.get_symbol()) =>
                {
                    let mut args = function.iter();
                    let header = args.next()?;
                    let mut factors = Vec::new();
                    if function.get_symbol() == SPENSO_TAG.chain {
                        factors.push(
                            self.metric_interface_in::<RECORD>([header, args.next()?], child)
                                .ok()?,
                        );
                    }
                    for factor in args {
                        factors.push(child(factor)?);
                    }
                    InterfaceInference::merge_explicit_interface_sequence(&factors).ok()
                }
                // Brackets and the symmetry projectors carry their operands'
                // combined boundary. Unary broadcast heads preserve it.
                AtomView::Fun(function)
                    if composition::is_composite_head(function.get_symbol(), &SPENSO_TAG) =>
                {
                    let operands = function.iter().map(child).collect::<Option<Vec<_>>>()?;
                    InterfaceInference::merge_explicit_interface_sequence(&operands).ok()
                }
                // Analytic scalar coefficients emitted by integration, such as
                // log(mu^2), retain the known scalar boundary of their argument.
                AtomView::Fun(function)
                    if function.get_nargs() == 1
                        && [
                            Symbol::LOG,
                            Symbol::EXP,
                            Symbol::SIN,
                            Symbol::COS,
                            Symbol::SQRT,
                            Symbol::CONJ,
                        ]
                        .contains(&function.get_symbol()) =>
                {
                    child(function.get(0)).filter(|value| value.canonical().is_scalar())
                }
                AtomView::Fun(function)
                    if SPENSO_TAG.is_scalar_metadata(function.get_symbol())
                        || function.get_symbol() == SPENSO_TAG.dot =>
                {
                    Some(PartialStructure::from_logical_slots([]))
                }
                AtomView::Fun(function)
                    if InterfaceInference::is_pairing_head(function.get_symbol())
                        && function.get_nargs() == 2 =>
                {
                    let mut arguments = function.iter();
                    self.metric_interface_in::<RECORD>(
                        [arguments.next()?, arguments.next()?],
                        child,
                    )
                    .ok()
                }
                AtomView::Fun(function) => {
                    let mut slots = SlotMatcher::default();
                    if let Some(ports) = InterfaceInference::unretained_constructor_ports::<
                        AbstractIndex,
                    >(function, &mut slots)
                    {
                        if RECORD {
                            self.retain_leaf_ports(value, ports).ok()?;
                            self.retained_interface(value)
                        } else {
                            Self::boundary_from_leaf_ports(ports.iter().map(Atom::as_view)).ok()
                        }
                    } else if InterfaceInference::has_special_port_signature(function.get_symbol())
                    {
                        None
                    } else if let Some(ports) =
                        slots.direct_constructor_ports::<AbstractIndex>(function)
                    {
                        // Without a retained fact, admitted parsing reads a
                        // direct constructor's written ports, such as those of
                        // a leaf renamed by expansion. Only its regional
                        // boundary is recorded, so no raw-port fact changes.
                        Self::boundary_from_leaf_ports(ports).ok()
                    } else {
                        // Analytic backends can emit new scalar heads. A
                        // call that hides a tensor still needs a retained fact.
                        ColorAlgebraSimplifier::produced_interface(value).or_else(|| {
                            (!InterfaceInference::contains_tensor_symbol(value))
                                .then(|| PartialStructure::from_logical_slots([]))
                        })
                    }
                }
            }
        }?;
        if RECORD && let Some(cache) = self.admitted_interfaces.get() {
            cache.retain(value, &interface);
        }
        Some(interface)
    }

    /// Open a known graph boundary for a local rewrite. The enclosing carrier
    /// keeps its conservative construction history when this payload returns;
    /// regional results must not be exported as independently admitted values.
    pub(crate) fn region_with_interface(
        &self,
        value: AtomView<'_>,
        interface: PartialStructure,
    ) -> Option<SymbolicTensor<PartialStructure>> {
        self.region_of_payload(value.to_owned(), interface)
    }

    /// [`Self::region_with_interface`] of an owned payload, such as one a
    /// producer assembled from regions of this admission.
    pub(crate) fn region_of_payload(
        &self,
        payload: Atom,
        interface: PartialStructure,
    ) -> Option<SymbolicTensor<PartialStructure>> {
        let occurrences = Arc::clone(self.occurrences.get()?);
        let mut region = SymbolicTensor::from_validated_parts(payload, interface, occurrences);
        region.proofs.inherit_interfaces([self]);
        Some(region)
    }
}

impl SymbolicTensor<PartialStructure> {
    /// Transform payload and retained regional facts in the same traversal.
    /// Rebuilt nodes run their normalizers; metadata follows the producer's
    /// slot map and never comes from observing the rebuilt payload.
    pub(crate) fn map_admitted_expression(
        &self,
        leaf_map: impl for<'a> FnMut(AtomView<'a>) -> Result<Option<Atom>, TensorInferenceError>,
        interface_map: impl FnMut(&PartialStructure) -> Result<PartialStructure, TensorInferenceError>,
    ) -> Result<(Atom, TensorProofs), TensorInferenceError> {
        self.map_producer_draft(self.expression.as_view(), leaf_map, interface_map)
    }

    /// Finish a producer's intermediate syntax with the source's root contract
    /// and its retained facts for each rewritten region. The intermediate
    /// syntax need not itself be a valid tensor constructor.
    pub(crate) fn map_producer_draft(
        &self,
        expression: AtomView<'_>,
        leaf_map: impl for<'a> FnMut(AtomView<'a>) -> Result<Option<Atom>, TensorInferenceError>,
        interface_map: impl FnMut(&PartialStructure) -> Result<PartialStructure, TensorInferenceError>,
    ) -> Result<(Atom, TensorProofs), TensorInferenceError> {
        self.map_expression(
            expression,
            leaf_map,
            interface_map,
            MappingOrder::BeforeChildren,
            None,
        )
    }

    pub(crate) fn map_vector_nodes(
        &self,
        head: Symbol,
        mut route: impl FnMut(AtomView<'_>) -> Option<Atom>,
    ) -> Result<(Atom, TensorProofs), TensorInferenceError> {
        self.map_expression(
            self.expression.as_view(),
            |node| Ok(route(node)),
            |interface| Ok(interface.clone()),
            MappingOrder::VectorComponents(head),
            None,
        )
    }

    pub(crate) fn map_admitted_expression_bottom_up<E>(
        &self,
        node_map: impl for<'a> FnMut(AtomView<'a>) -> Result<Option<Atom>, E>,
        interface_map: impl FnMut(&PartialStructure) -> Result<PartialStructure, TensorInferenceError>,
    ) -> Result<(Atom, TensorProofs), E>
    where
        E: From<TensorInferenceError>,
    {
        self.map_expression(
            self.expression.as_view(),
            node_map,
            interface_map,
            MappingOrder::AfterChildren,
            None,
        )
    }

    /// Map structural indices while keeping tensor metadata and dimensions opaque.
    pub(crate) fn map_admitted_indices(
        &self,
        slot_map: impl for<'a> FnMut(AtomView<'a>) -> Result<Option<Atom>, TensorInferenceError>,
        interface_map: impl FnMut(&PartialStructure) -> Result<PartialStructure, TensorInferenceError>,
    ) -> Result<(Atom, TensorProofs), TensorInferenceError> {
        self.map_expression(
            self.expression.as_view(),
            slot_map,
            interface_map,
            MappingOrder::TensorArguments,
            None,
        )
    }

    /// [`Self::map_admitted_indices`] with region context: `slot_map` sees
    /// every visited node before its descendants and `exit` sees it after its
    /// mapping, including its interface, is complete. A sum or power region can
    /// thus decide the scope of the slots inside it.
    pub(crate) fn map_admitted_indices_in_regions(
        &self,
        slot_map: impl for<'a> FnMut(AtomView<'a>) -> Result<Option<Atom>, TensorInferenceError>,
        mut exit: impl FnMut(AtomView<'_>),
        interface_map: impl FnMut(&PartialStructure) -> Result<PartialStructure, TensorInferenceError>,
    ) -> Result<(Atom, TensorProofs), TensorInferenceError> {
        self.map_expression(
            self.expression.as_view(),
            slot_map,
            interface_map,
            MappingOrder::TensorArguments,
            Some(&mut exit),
        )
    }

    fn map_expression<E>(
        &self,
        expression: AtomView<'_>,
        leaf_map: impl for<'a> FnMut(AtomView<'a>) -> Result<Option<Atom>, E>,
        interface_map: impl FnMut(&PartialStructure) -> Result<PartialStructure, TensorInferenceError>,
        order: MappingOrder,
        exit: Option<&mut dyn FnMut(AtomView<'_>)>,
    ) -> Result<(Atom, TensorProofs), E>
    where
        E: From<TensorInferenceError>,
    {
        let previous = self.proofs.admitted_interfaces.get();
        let source_leaves = self.proofs.leaf_interfaces.read_cache();
        let written_slots = source_leaves
            .as_ref()
            .map(|leaves| {
                leaves
                    .lock()
                    .expect("leaf interface cache is not poisoned")
                    .values()
                    .flat_map(|(_, slots)| slots.iter().cloned())
                    .collect()
            })
            .unwrap_or_default();
        let mut mapping = RegionMapping {
            order,
            source: self,
            leaf_map,
            interface_map,
            matcher: SlotMatcher::default(),
            interfaces: AdmittedInterfaces::default(),
            source_leaves,
            leaves: None,
            written_slots,
            mapped_slots: AHashMap::new(),
            exit,
        };
        let expression = mapping.map(expression)?.into_owned();
        // Keep the declared root order even when normalization returns an
        // already observed child, then retain only still-reachable facts.
        let mut interfaces = AdmittedInterfaces::from_region(
            expression.as_view(),
            (mapping.interface_map)(&self.structure)?,
        );
        let leaves = [mapping.leaves, mapping.source_leaves]
            .into_iter()
            .flatten()
            .map(RawLeafInterfaces::from)
            .collect::<Vec<_>>();
        let has_mapped_regions = !mapping.interfaces.observed.is_empty()
            || !mapping.interfaces.projected.is_empty()
            || mapping.interfaces.interface.is_some();
        let mut sources = Vec::with_capacity(2);
        if has_mapped_regions {
            sources.push(Arc::new(mapping.interfaces));
        }
        if let Some(previous) = previous {
            sources.push(Arc::clone(previous));
        }
        let leaves = if sources.is_empty() && leaves.is_empty() {
            RawLeafInterfaces::default()
        } else {
            interfaces.project(&sources, &leaves)
        };
        let interfaces = Arc::new(interfaces);
        Ok((
            expression,
            TensorProofs {
                admitted_interfaces: OnceLock::from(interfaces),
                leaf_interfaces: leaves,
                private_owners: self.proofs.private_owners.clone(),
                ..TensorProofs::default()
            },
        ))
    }

    pub(crate) fn admitted_interface(&self, value: AtomView<'_>) -> Option<PartialStructure> {
        if value == self.expression.as_view() {
            Some(self.structure.clone())
        } else {
            self.proofs
                .interface_in::<true>(value, self.work.observations().map(AsRef::as_ref))
        }
    }

    #[cfg(test)]
    pub(crate) fn admitted_region(
        &self,
        value: AtomView<'_>,
    ) -> Option<SymbolicTensor<PartialStructure>> {
        self.proofs
            .region_with_interface(value, self.admitted_interface(value)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::color::CS;
    use crate::representations::{ColorAdjoint, ColorFundamental};
    use crate::tensor::SymbolicNetParse;
    use crate::tensor::inference::tests::{INFERENCE_CALLS, INFERENCE_VISITS, SCOPE_VALIDATIONS};
    use crate::tensor::regions;
    use crate::test_support;
    use spenso::network::library::symbolic::ETS;
    use spenso::network::parsing::ParseSettings;
    use spenso::shadowing::Concretize;
    use spenso::structure::abstract_index::AIND_SYMBOLS;
    use spenso::structure::dimension::Dimension;
    use spenso::structure::partial::PartialSlot;
    use spenso::structure::representation::{ExtendibleReps, LibrarySlot, Minkowski, RepName};
    use spenso::structure::{Canonicalized, NamedStructure, OrderedStructure, TensorStructure};
    use spenso::{g, mink, tensor_symbol, vector_symbol};
    use std::hash::BuildHasherDefault;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use symbolica::atom::FunctionBuilder;
    use symbolica::{function, symbol};

    #[test]
    fn argument_permutation_rejects_unrelated_ports_and_unwraps_a_sign() {
        let head = tensor_symbol!("argument_permutation"; Antisymmetric);
        let i = mink!(4, 1);
        let j = mink!(4, 2);
        let unrelated = mink!(4, 3);
        let supplied = [j.as_view(), i.as_view()];
        let target = function!(head, &j, &i);
        assert!(matches!(target.as_view(), AtomView::Mul(_)));
        let (leaf, ports) = TensorProofs::raw_ports_after_argument_permutation(
            &supplied,
            target.as_view(),
            &[j.clone(), i.clone()],
        )
        .unwrap();
        assert_eq!(leaf.get_symbol(), head);
        assert_eq!(ports, [i.clone(), j.clone()]);
        for supplied in [supplied, [i.as_view(), j.as_view()]] {
            for invalid in [vec![unrelated.clone()], vec![i.clone(), i.clone()]] {
                assert!(
                    TensorProofs::raw_ports_after_argument_permutation(
                        &supplied,
                        target.as_view(),
                        &invalid,
                    )
                    .is_none()
                );
            }
        }
    }

    #[test]
    fn unretained_builtin_port_readers_agree_on_constructor_prefixes() {
        test_support::test_initialize();
        let adjoint = LibraryRep::from(ColorAdjoint {}).new_rep(8);
        let [i, j, k] = [1, 2, 3].map(|index| adjoint.slot::<AbstractIndex, _>(index).to_atom());
        let group = ColorFundamental {}.new_rep(3).to_symbolic([]);
        let rank1 = vector_symbol!("bad_rank1_prefix");
        let mink = LibraryRep::from(Minkowski {}).symbol();
        let invariant = function!(CS.d, &group, &i, &j, &k);
        let selector = function!(AIND_SYMBOLS.cind, 0);
        let selected_slot = mink!(4, 1);
        let delta = function!(ETS.delta, &selector, &selected_slot);
        let spatial = vector_symbol!("spatial_component");
        let coefficient = symbol!("basis_selector_coefficient"; Scalar);
        let affine_vector = function!(rank1, 0, &selector) * &delta * function!(coefficient, 0, 0)
            + function!(spatial, 0, &selected_slot);
        let malformed = [
            function!(rank1, function!(AIND_SYMBOLS.cind, -1), mink!(4, 1)),
            function!(rank1, function!(mink, -1, 2), mink!(4, 1)),
            function!(AGS.sigma, mink!(4, 1), function!(AIND_SYMBOLS.cind, -1)),
            function!(AGS.sigma, mink!(4, 1), function!(mink, -1, 2)),
            function!(CS.d, 3, &i, &j, &k),
            function!(CS.d, &group, &i, &j, function!(AIND_SYMBOLS.cind, -1)),
            function!(CS.d, &group, &i, &i, &k),
            function!(ETS.delta, function!(AIND_SYMBOLS.cind, -1), &selected_slot),
        ];
        let cases = [
            (invariant, Some(vec![i, j, k])),
            (
                function!(rank1, 0, &selected_slot),
                Some(vec![selected_slot.clone()]),
            ),
            (delta, Some(vec![selected_slot.clone()])),
            (affine_vector, Some(vec![selected_slot])),
        ]
        .into_iter()
        .chain(malformed.into_iter().map(|expression| (expression, None)))
        .collect::<Vec<_>>();
        for regional_first in [false, true] {
            for (expression, expected) in &cases {
                let value = expression.as_view();
                let proofs = TensorProofs::default();
                assert!(proofs.leaf_interfaces.fact(value).is_none());
                let regional = || {
                    let inspected = proofs.inspect_interface(value);
                    assert_eq!(inspected, proofs.admitted_interface(value), "{value}");
                    inspected.map(|interface| {
                        interface
                            .logical_slots()
                            .iter()
                            .map(|slot| composition::port_atom(*slot))
                            .collect::<Vec<_>>()
                    })
                };
                let parser = || {
                    proofs
                        .parser_structure::<AbstractIndex>(
                            value,
                            &mut SlotMatcher::default(),
                            || panic!("no automatic port in {value}"),
                        )
                        .ok()
                        .map(|structure| {
                            structure
                                .layout()
                                .canonical_to_logical(&structure.canonical().external_structure())
                                .iter()
                                .map(|slot| slot.to_atom())
                                .collect::<Vec<_>>()
                        })
                };
                let (parsed, inspected) = if regional_first {
                    let inspected = regional();
                    (parser(), inspected)
                } else {
                    (parser(), regional())
                };
                assert_eq!(parsed, inspected, "{value}");
                assert_eq!(&parsed, expected, "{value}");
            }
        }
    }

    #[derive(Debug)]
    struct KeyStorage {
        payloads: usize,
        payload_bytes: usize,
        records: usize,
    }

    impl AdmittedInterfaces {
        fn storage(&self) -> KeyStorage {
            let derived = self.derived.get().map(|derived| derived.lock().unwrap());
            let mut payloads = AHashMap::new();
            if let Some(root) = &self.root {
                payloads.insert(Arc::as_ptr(&root.atom), root.atom.as_view().get_byte_size());
            }
            for key in self
                .observed
                .keys()
                .chain(derived.iter().flat_map(|map| map.keys()))
            {
                payloads.insert(
                    Arc::as_ptr(&key.payload),
                    key.payload.as_view().get_byte_size(),
                );
            }
            KeyStorage {
                payloads: payloads.len(),
                payload_bytes: payloads.values().sum(),
                records: self.observed.len()
                    + self.projected.len()
                    + usize::from(self.interface.is_some())
                    + derived.as_ref().map_or(0, |map| map.len()),
            }
        }
    }

    #[cfg(target_pointer_width = "64")]
    #[test]
    fn compact_payload_offsets_leave_large_or_noncontained_ranges_to_owned_keys() {
        let last_offset = u32::MAX as usize;
        assert_eq!(
            regions::checked_payload_offset(last_offset + 2, last_offset, 2),
            Some(u32::MAX)
        );
        assert_eq!(
            regions::checked_payload_offset(last_offset + 2, last_offset + 1, 1),
            None
        );
        assert_eq!(regions::checked_payload_offset(5, 4, 2), None);
        assert_eq!(
            regions::checked_payload_offset(usize::MAX, usize::MAX, 1),
            None
        );
    }

    #[test]
    fn exact_key_collisions_and_normalization_flags_are_checked() {
        #[derive(Default)]
        struct Collision;
        impl Hasher for Collision {
            fn finish(&self) -> u64 {
                0
            }
            fn write(&mut self, _: &[u8]) {}
        }
        let head = symbol!("regional_key_collision");
        let first = function!(head, 1);
        let second = function!(head, 2);
        let mut raw = Atom::new();
        raw.to_fun(head);
        let normalized = FunctionBuilder::new(head).finish();
        assert_ne!(raw.as_view().get_data(), normalized.as_view().get_data());

        let mut keys = HashMap::<_, _, BuildHasherDefault<Collision>>::default();
        for (position, atom) in [&first, &second, &raw, &normalized].into_iter().enumerate() {
            let carrier = AdmittedInterfaces::for_expression(atom.as_view());
            keys.insert(carrier.key(atom.as_view()), position);
        }
        for (position, atom) in [&first, &second, &raw, &normalized].into_iter().enumerate() {
            assert_eq!(keys.get(atom.as_view().get_data()), Some(&position));
        }
    }

    #[test]
    fn projecting_independent_factors_reads_the_smaller_side_of_each_join() {
        let head = symbol!("projected_factor");
        let shared = function!(symbol!("projected_argument"), 997);
        let factors: Vec<_> = (1..=32).map(|i| function!(head, i, &shared)).collect();
        let scalar = PartialStructure::from_logical_slots([]);
        let sources: Vec<_> = factors
            .iter()
            .map(|factor| {
                Arc::new(AdmittedInterfaces::from_region(
                    factor.as_view(),
                    scalar.clone(),
                ))
            })
            .collect();
        let first_boundary = Arc::clone(sources[0].interface.as_ref().unwrap());
        let input = Atom::product(&factors);
        INDEXED_KEYS.with(|count| count.set(0));
        REGION_PROBES.with(|count| count.set(0));
        let mut product = AdmittedInterfaces::from_region(input.as_view(), scalar);
        product.project(&sources, &[]);
        assert_eq!(REGION_PROBES.with(Cell::get), sources.len());
        // Small source sets match directly against a pruned breadth-first walk
        // without building an output subexpression index.
        assert_eq!(INDEXED_KEYS.with(Cell::get), 0);
        assert_eq!(product.projected.len(), factors.len());
        assert!(product.observed.is_empty());
        assert!(Arc::ptr_eq(
            product
                .projected_interface(factors[0].as_view().get_data())
                .unwrap(),
            &first_boundary
        ));
        let product = Arc::new(product);
        INDEXED_KEYS.with(|count| count.set(0));
        let mut extracted = AdmittedInterfaces::for_expression(factors[0].as_view());
        extracted.project(&[Arc::clone(&product)], &[]);
        assert_eq!(INDEXED_KEYS.with(Cell::get), 0);
        assert!(Arc::ptr_eq(
            extracted.interface.as_ref().unwrap(),
            &first_boundary
        ));
        assert!(extracted.get(factors[1].as_view()).is_none());

        // Above the small-source threshold, fall back to indexing the output
        // and still probe each smaller source once.
        let large_factors: Vec<_> = (1..=65).map(|i| function!(head, i, &shared)).collect();
        let large_scalar = PartialStructure::from_logical_slots([]);
        let large_sources: Vec<_> = large_factors
            .iter()
            .map(|factor| {
                Arc::new(AdmittedInterfaces::from_region(
                    factor.as_view(),
                    large_scalar.clone(),
                ))
            })
            .collect();
        let large_input = Atom::product(&large_factors);
        INDEXED_KEYS.with(|count| count.set(0));
        REGION_PROBES.with(|count| count.set(0));
        let mut large_product =
            AdmittedInterfaces::from_region(large_input.as_view(), large_scalar);
        large_product.project(&large_sources, &[]);
        assert_eq!(REGION_PROBES.with(Cell::get), large_sources.len());
        // Root, 65 factors, 65 labels, and the shared two-node argument.
        assert_eq!(INDEXED_KEYS.with(Cell::get), 133);
        assert_eq!(large_product.projected.len(), large_factors.len());
        assert!(large_product.observed.is_empty());
    }

    #[test]
    fn publishing_an_observed_leaf_skips_indexing_its_enclosing_expression() {
        let leaf = Atom::var(symbol!("indexed_leaf"));
        let enclosing = function!(symbol!("indexed_parent"), &leaf, 42);
        let scalar = PartialStructure::from_logical_slots([]);
        let mut previous = AdmittedInterfaces::from_region(enclosing.as_view(), scalar.clone());
        previous.insert(leaf.as_view(), scalar.clone());
        let previous = Arc::new(previous);

        INDEXED_KEYS.with(|count| count.set(0));
        let mut published = AdmittedInterfaces::for_expression(leaf.as_view());
        published.project(&[previous], &[]);
        assert_eq!(INDEXED_KEYS.with(Cell::get), 0);
        assert_eq!(published.get(leaf.as_view()), Some(scalar));
        assert!(published.get(enclosing.as_view()).is_none());
    }

    #[test]
    fn admission_releases_the_raw_ports_of_a_normalized_away_bracket() {
        test_support::test_initialize();
        let head = tensor_symbol!("regional_bracket_factor");
        let [mu, nu] = [mink!(4, 71914), mink!(4, 71915)];
        let left = function!(head, &mu);
        let right = function!(head, &nu);
        let bracket = spenso::bracket!(&left, &right);
        let tensor = SymbolicTensor::infer(bracket.clone()).unwrap();
        assert_eq!(tensor.expression, &left * &right);
        let leaves = tensor.proofs.leaf_interfaces.get().unwrap().lock().unwrap();
        assert!(!leaves.contains_key(bracket.as_view().get_data()));
        for (leaf, port) in [(left, mu), (right, nu)] {
            assert_eq!(
                leaves.get(leaf.as_view().get_data()),
                Some(&(true, vec![port]))
            );
        }
    }

    #[test]
    fn nested_region_keys_store_each_subtree_payload_once() {
        let head = symbol!("regional_key_nested");
        let depth = 128;
        let mut expression = Atom::one();
        for _ in 0..depth {
            expression = function!(head, expression);
        }
        let mut interfaces = AdmittedInterfaces::for_expression(expression.as_view());
        expression.visitor(&mut |value| {
            interfaces.insert(value, PartialStructure::from_logical_slots([]));
            true
        });
        let storage = interfaces.storage();
        assert_eq!(storage.payload_bytes, expression.as_view().get_byte_size());
        assert_eq!(storage.records, depth + 1);
        assert_eq!(storage.payloads, 1);
    }

    #[test]
    fn collected_coefficient_keeps_self_loop_ports_and_releases_the_input_payload() {
        test_support::test_initialize();
        let port = mink!(4, 71823);
        let spectator = function!(tensor_symbol!("coefficient_self_loop"), &port, &port);
        let selected = function!(tensor_symbol!("coefficient_selection"), mink!(4, 71824));
        let input = SymbolicTensor::infer(&selected * &spectator).unwrap();
        let owner = input.proofs.admitted_interfaces.get().unwrap();
        let payload = Arc::downgrade(&owner.root.as_ref().unwrap().atom);
        INFERENCE_CALLS.with(|count| count.set(0));
        INFERENCE_VISITS.with(|count| count.set(0));
        let rows = input
            .coefficient_list_with(|leaf| leaf == selected.as_view())
            .unwrap();
        drop(input);
        assert!(payload.upgrade().is_none());
        let [(monomial, coefficient)] = rows.as_slice() else {
            panic!("expected one selected term and its coefficient");
        };
        assert_eq!(monomial.expression, selected);
        assert_eq!(coefficient.expression, spectator);
        assert!(coefficient.is_scalar());
        assert_eq!(
            coefficient.proofs.leaf_interfaces.fact(spectator.as_view()),
            Some((true, vec![port.clone(), port]))
        );
        assert!(
            coefficient
                .proofs
                .leaf_interfaces
                .fact(selected.as_view())
                .is_none()
        );
        coefficient
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_eq!(INFERENCE_VISITS.with(|count| count.get()), 0);
    }

    #[test]
    fn private_producers_share_the_payload_but_own_their_generated_facts() {
        test_support::test_initialize();
        let leaf = function!(tensor_symbol!("private_context"), mink!(4, 71822));
        let source = SymbolicTensor::infer(leaf).unwrap();
        let (local, _) = source.producer_context();
        let source_owner = source.proofs.admitted_interfaces.get().unwrap();
        let local_owner = local.admitted_interfaces.get().unwrap();
        assert!(Arc::ptr_eq(
            &source_owner.root.as_ref().unwrap().atom,
            &local_owner.root.as_ref().unwrap().atom,
        ));
        let emitted = function!(tensor_symbol!("private_emission"), mink!(4, 71824));
        local
            .retain_leaf_ports(emitted.as_view(), vec![mink!(4, 71824)])
            .unwrap();
        assert!(
            source
                .proofs
                .retained_interface(emitted.as_view())
                .is_none()
        );
        assert!(local.retained_interface(emitted.as_view()).is_some());
        assert!(
            !source
                .admitted_leaf_interfaces()
                .lock()
                .unwrap()
                .contains_key(emitted.as_view().get_data())
        );
    }

    #[test]
    fn derived_keys_after_inheritance_share_the_live_expression_payload() {
        let leaf = Atom::var(symbol!("regional_inherited_scalar"));
        let expression = function!(symbol!("regional_inherited_wrapper"), &leaf, 2);
        let scalar = PartialStructure::from_logical_slots([]);
        let mut source = TensorProofs::default();
        source.publish_interfaces(leaf.as_view(), scalar.clone(), []);
        let mut output = TensorProofs::default();
        output.publish_interfaces(expression.as_view(), scalar.clone(), []);
        output.inherit_interfaces([&source]);
        expression.visitor(&mut |view| {
            output.retain_interface(view, scalar.clone());
            true
        });
        assert_eq!(
            output.admitted_interfaces.get().unwrap().storage().payloads,
            1
        );
    }

    #[test]
    fn successive_producer_roots_share_a_large_scalar_spectator() {
        test_support::test_initialize();
        let head = symbol!("regional_key_large_scalar"; Scalar);
        let spectator = Atom::sum((0..2048).map(|index| function!(head, index)));
        let mut tensor = SymbolicTensor::infer(spectator.clone()).unwrap();
        let initial = tensor.proofs.admitted_interfaces.get().unwrap().storage();
        let repetitions = 48;
        for coefficient in 2..=repetitions + 1 {
            tensor = tensor
                .with_produced_expression(Atom::num(coefficient) * &spectator)
                .unwrap();
        }
        let storage = tensor.proofs.admitted_interfaces.get().unwrap().storage();
        assert!(storage.payload_bytes <= initial.payload_bytes + repetitions * 64);
        assert!(storage.payloads <= initial.payloads + repetitions * 4);
        assert!(storage.records <= initial.records + repetitions * 4);
    }

    #[test]
    fn growing_sums_release_obsolete_roots_and_child_edges() {
        test_support::test_initialize();
        let head = tensor_symbol!("regional_key_growing_sum");
        let slot = mink!(4, 71913);
        let mut tensor = SymbolicTensor::infer(function!(head, 0, &slot)).unwrap();
        for term in 1..256 {
            let previous = Arc::downgrade(tensor.proofs.admitted_interfaces.get().unwrap());
            let next = SymbolicTensor::infer(function!(head, term, &slot)).unwrap();
            tensor = tensor.try_add(&next).unwrap();
            assert!(
                previous.upgrade().is_none(),
                "a result must not own predecessor carriers"
            );
        }
        let storage = tensor.proofs.admitted_interfaces.get().unwrap().storage();
        assert_eq!(
            storage.payload_bytes,
            tensor.expression.as_view().get_byte_size()
        );
        assert_eq!(storage.payloads, 1);
        let mut distinct = AHashSet::new();
        tensor.expression.visitor(&mut |node| {
            distinct.insert(node.to_owned());
            true
        });
        assert!(storage.records <= distinct.len(), "{storage:?}");
        let leaves = tensor.proofs.leaf_interfaces.get().unwrap().lock().unwrap();
        let AtomView::Add(sum) = tensor.expression.as_view() else {
            panic!("distinct terms stay a sum");
        };
        let current_leaf_bytes = sum.iter().map(|term| term.get_byte_size()).sum::<usize>();
        assert_eq!(leaves.len(), sum.get_nargs());
        assert_eq!(
            leaves
                .keys()
                .map(|leaf| leaf.as_view().get_byte_size())
                .sum::<usize>(),
            current_leaf_bytes
        );
        assert!(sum.iter().all(|term| leaves.contains_key(term.get_data())));
        let remaining = sum.iter().next().unwrap().to_owned();
        drop(leaves);
        let previous_root = Arc::downgrade(
            tensor
                .proofs
                .admitted_interfaces
                .get()
                .unwrap()
                .root
                .as_ref()
                .map(|root| &root.atom)
                .unwrap(),
        );
        let reduced = tensor.with_produced_expression(remaining).unwrap();
        assert_eq!(
            tensor
                .proofs
                .admitted_interfaces
                .get()
                .unwrap()
                .storage()
                .records,
            storage.records,
            "publishing a result must not mutate the source facts",
        );
        drop(tensor);
        assert!(previous_root.upgrade().is_none());
        let storage = reduced.proofs.admitted_interfaces.get().unwrap().storage();
        assert_eq!(storage.payloads, 1);
        assert_eq!(
            storage.payload_bytes,
            reduced.expression.as_view().get_byte_size()
        );
        assert!(storage.records < 256);
    }

    fn lorentz_port(index: usize) -> Atom {
        Minkowski {}
            .new_rep(4)
            .to_lib()
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(index))
            .to_atom()
    }

    #[test]
    fn binary_chains_release_written_leaf_facts_and_read_them_back() {
        test_support::test_initialize();
        let links = (0..24)
            .map(|link| {
                SymbolicTensor::infer(function!(
                    SPENSO_TAG.tensor_symbol(&format!("released_chain_{link}")),
                    lorentz_port(71600 + link),
                    lorentz_port(71601 + link)
                ))
                .unwrap()
            })
            .collect::<Vec<_>>();
        let mut product = links[0].clone();
        for link in &links[1..] {
            product = product.multiply(link).unwrap();
            // Only the authoritative root remains, so no step copies the
            // facts of every earlier link.
            let facts = product.proofs.admitted_interfaces.get().unwrap();
            assert!(facts.interface.is_some());
            assert!(facts.observed.is_empty() && facts.projected.is_empty());
            assert!(!product.proofs.leaf_interfaces.is_present());
        }
        INFERENCE_CALLS.with(|count| count.set(0));
        INFERENCE_VISITS.with(|count| count.set(0));
        for link in &links {
            let leaf = link.expression.as_view();
            assert!(product.proofs.retained_interface(leaf).is_none());
            assert_eq!(
                product.admitted_interface(leaf),
                Some(link.structure.clone())
            );
        }
        let network = product
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert_eq!(network.graph.dangling_indices().len(), 2);
        assert_eq!(INFERENCE_CALLS.with(Cell::get), 0);
        assert_eq!(INFERENCE_VISITS.with(Cell::get), 0);
        // A batched product projects its factors once and keeps every fact.
        let batched = SymbolicTensor::multiply_many(&links).unwrap();
        for link in &links {
            let leaf = link.expression.as_view();
            assert_eq!(
                batched.proofs.retained_interface(leaf),
                Some(link.structure.clone())
            );
            assert!(batched.proofs.leaf_interfaces.contains(leaf));
        }
    }

    #[test]
    fn binary_products_keep_leaf_facts_which_written_syntax_cannot_recover() {
        test_support::test_initialize();
        let head = |name: &str| SPENSO_TAG.tensor_symbol(&format!("unrecoverable_{name}"));
        let written = SymbolicTensor::infer(function!(
            head("ordered"),
            lorentz_port(71701),
            lorentz_port(71702)
        ))
        .unwrap();
        let mut slots = written.structure.logical_slots();
        slots.reverse();
        let declared_order = written
            .with_produced_parts(
                written.expression.clone(),
                PartialStructure::from_logical_slots(slots),
                |slot| slot,
            )
            .unwrap();
        let self_loop = SymbolicTensor::infer(function!(
            head("loop"),
            lorentz_port(71703),
            lorentz_port(71703),
            lorentz_port(71704)
        ))
        .unwrap();
        let open = Minkowski {}.new_rep(4).to_lib().slot(PartialIndex::open(0));
        let positional = SymbolicTensor::from_produced_parts(
            function!(head("positional"), composition::port_atom(open)),
            PartialStructure::from_logical_slots([open]),
        )
        .unwrap();
        let colour = ColorFundamental {}.new_rep(3).to_lib();
        let partner = SymbolicTensor::infer(function!(
            head("partner"),
            colour
                .slot::<AbstractIndex, _>(AbstractIndex::Normal(71705))
                .to_atom()
        ))
        .unwrap();
        let products = |operand: &SymbolicTensor<PartialStructure>| {
            [
                operand.multiply(&partner).unwrap(),
                partner.multiply(operand).unwrap(),
            ]
        };
        for operand in [&declared_order, &self_loop, &positional] {
            let leaf = operand.expression.as_view();
            for product in products(operand) {
                assert_eq!(
                    product.proofs.retained_interface(leaf),
                    Some(operand.structure.clone()),
                    "{leaf}"
                );
                assert_eq!(
                    product.admitted_interface(leaf),
                    Some(operand.structure.clone())
                );
            }
        }
        // Raw ports of a self-loop or a positional port differ from a
        // reading of the written arguments.
        for operand in [&self_loop, &positional] {
            let leaf = operand.expression.as_view();
            for product in products(operand) {
                assert!(operand.proofs.leaf_interfaces.contains(leaf));
                assert_eq!(
                    product.proofs.leaf_interfaces.fact(leaf),
                    operand.proofs.leaf_interfaces.fact(leaf),
                    "{leaf}"
                );
            }
        }
        // The named partner is read back from its written ports.
        for operand in [&declared_order, &self_loop] {
            for product in products(operand) {
                let leaf = partner.expression.as_view();
                assert!(product.proofs.retained_interface(leaf).is_none());
                assert_eq!(
                    product.admitted_interface(leaf),
                    Some(partner.structure.clone())
                );
            }
        }
    }

    const RELEASED_HEAD: &str = "released_beside_self_loop";

    /// `name(mink(4, left), mink(4, right))`, admitted from its written ports.
    fn written_pair(name: &str, left: usize, right: usize) -> SymbolicTensor<PartialStructure> {
        SymbolicTensor::infer(function!(
            SPENSO_TAG.tensor_symbol(name),
            lorentz_port(left),
            lorentz_port(right)
        ))
        .unwrap()
    }

    /// [`written_pair`] of [`RELEASED_HEAD`] with the reversed declared order
    /// and the reversed raw ports `[right, left]`.
    fn declared_pair(left: usize, right: usize) -> SymbolicTensor<PartialStructure> {
        let value = written_pair(RELEASED_HEAD, left, right);
        let mut slots = value.structure.logical_slots();
        slots.reverse();
        let declared = value
            .with_produced_parts(
                value.expression.clone(),
                PartialStructure::from_logical_slots(slots),
                |slot| slot,
            )
            .unwrap();
        let leaf = declared.expression.as_view();
        let ports = vec![lorentz_port(right), lorentz_port(left)];
        declared
            .proofs
            .retain_leaf_ports(leaf, ports.clone())
            .unwrap();
        assert_eq!(
            declared.proofs.leaf_interfaces.fact(leaf),
            Some((true, ports))
        );
        declared
    }

    /// The network's open slots and each tensor factor's parser port order.
    #[derive(Debug, PartialEq)]
    struct ParsedLayout {
        dangling: Vec<LibrarySlot<AbstractIndex>>,
        leaves: Vec<Canonicalized<OrderedStructure<LibraryRep, AbstractIndex>>>,
    }

    fn parsed_layout(value: &SymbolicTensor<PartialStructure>) -> ParsedLayout {
        let dangling = value
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap()
            .graph
            .dangling_indices();
        let factors = match value.expression.as_view() {
            AtomView::Mul(product) => product.iter().collect(),
            factor => vec![factor],
        };
        let leaves = factors
            .into_iter()
            .map(|factor| {
                value
                    .proofs
                    .parser_structure::<AbstractIndex>(factor, &mut SlotMatcher::default(), || {
                        unreachable!("named indices")
                    })
                    .unwrap()
            })
            .collect();
        ParsedLayout { dangling, leaves }
    }

    /// Canonize the binary product chain of `operands` as the batched product,
    /// which retains every fact, does.
    fn assert_binary_canonizes_as_batched(operands: &[SymbolicTensor<PartialStructure>]) {
        let binary = operands[1..]
            .iter()
            .try_fold(operands[0].clone(), |product, operand| {
                product.multiply(operand)
            })
            .unwrap();
        let batched = SymbolicTensor::multiply_many(operands).unwrap();
        assert_eq!(binary.expression, batched.expression);
        match (binary.canonize(), batched.canonize()) {
            (Ok(canonical), Ok(reference)) => {
                assert_eq!(canonical.expression, reference.expression);
                assert_eq!(canonical.structure, reference.structure);
                assert_eq!(parsed_layout(&canonical), parsed_layout(&reference));
            }
            (Err(canonical), Err(reference)) => {
                assert_eq!(canonical.to_string(), reference.to_string());
            }
            (canonical, reference) => panic!("{canonical:?} differs from {reference:?}"),
        }
    }

    #[test]
    fn released_leaves_beside_a_same_head_self_loop_canonize() {
        test_support::test_initialize();
        let written = written_pair(RELEASED_HEAD, 71801, 71802);
        let self_loop = written_pair(RELEASED_HEAD, 71803, 71803);
        // An earlier product can already have released the written leaf.
        let spectator = written_pair("released_beside_self_loop_s", 71804, 71805);
        let released = written.multiply(&spectator).unwrap();
        assert!(!released.proofs.leaf_interfaces.is_present());
        for product in [
            written.multiply(&self_loop).unwrap(),
            self_loop.multiply(&written).unwrap(),
            released.multiply(&self_loop).unwrap(),
        ] {
            let canonical = product.canonize().unwrap();
            assert_eq!(canonical.structure, product.structure);
        }
        // A declared order beside a written leaf and a self-loop of the same
        // head, with one port of each pair contracted.
        let vector = |index: usize| {
            SymbolicTensor::infer(function!(
                SPENSO_TAG.tensor_symbol("released_beside_self_loop_p"),
                lorentz_port(index)
            ))
            .unwrap()
        };
        assert_binary_canonizes_as_batched(&[
            declared_pair(71811, 71812),
            written_pair(RELEASED_HEAD, 71813, 71814),
            self_loop,
            vector(71811),
            vector(71813),
        ]);
    }

    #[test]
    fn released_written_leaf_never_takes_a_same_head_declared_order() {
        test_support::test_initialize();
        // With every port contracted, the declared template binds both output
        // leaves of its head. The released written leaf keeps its own order.
        assert_binary_canonizes_as_batched(&[
            declared_pair(71821, 71822),
            written_pair(RELEASED_HEAD, 71823, 71824),
            written_pair("released_beside_self_loop_m", 71821, 71823),
            written_pair("released_beside_self_loop_n", 71822, 71824),
        ]);
    }

    #[test]
    fn released_leaf_canonization_observes_a_normalizer_callback() {
        test_support::test_initialize();
        let canonical_slot = Minkowski {}
            .new_rep(4)
            .to_lib()
            .slot::<AbstractIndex, _>(AbstractIndex::Dummy(0))
            .to_atom();
        let expanded = SPENSO_TAG.tensor_symbol("released_callback_expansion");
        let calls = Arc::new(AtomicUsize::new(0));
        let seen = Arc::clone(&calls);
        // Once its contracted port becomes a canonical dummy, the callback
        // rewrites the leaf with an additional closed pair.
        let head = tensor_symbol!(
            "released_callback_leaf",
            norm = move |view, out| {
                if let AtomView::Fun(function) = view
                    && function.iter().next() == Some(canonical_slot.as_view())
                {
                    seen.fetch_add(1, Ordering::SeqCst);
                    **out = FunctionBuilder::new(expanded)
                        .add_args(function.iter())
                        .add_arg(lorentz_port(71823))
                        .add_arg(lorentz_port(71823))
                        .finish();
                }
            }
        );
        let leaf = SymbolicTensor::infer(function!(head, lorentz_port(71821), lorentz_port(71822)))
            .unwrap();
        let vector = SymbolicTensor::infer(function!(
            SPENSO_TAG.tensor_symbol("released_callback_p"),
            lorentz_port(71821)
        ))
        .unwrap();
        let product = leaf.multiply(&vector).unwrap();
        // A user normalizer may rewrite the leaf, so its fact is never released.
        assert!(
            product
                .proofs
                .leaf_interfaces
                .contains(leaf.expression.as_view())
        );
        assert_eq!(calls.load(Ordering::SeqCst), 0);
        let canonical = product.canonize().unwrap();
        assert!(calls.load(Ordering::SeqCst) > 0);
        assert_eq!(canonical.structure, product.structure);
        assert_eq!(
            SymbolicTensor::infer(canonical.expression.clone())
                .unwrap()
                .structure
                .canonical(),
            canonical.structure.canonical()
        );
    }

    #[test]
    fn dimension_mapping_retains_the_ports_of_a_released_leaf_closing_a_loop() {
        test_support::test_initialize();
        let index = AbstractIndex::Normal(71831);
        let port = |dimension: usize| {
            Minkowski {}
                .new_rep(dimension)
                .to_lib()
                .slot::<AbstractIndex, _>(index)
                .to_atom()
        };
        let leaf = SymbolicTensor::infer(function!(
            SPENSO_TAG.tensor_symbol("released_dimension_loop"),
            port(4),
            port(6)
        ))
        .unwrap();
        assert_eq!(leaf.rank(), 2);
        let spectator = SymbolicTensor::infer(function!(
            SPENSO_TAG.tensor_symbol("released_dimension_spectator"),
            ColorFundamental {}
                .new_rep(3)
                .to_lib()
                .slot::<AbstractIndex, _>(AbstractIndex::Normal(71832))
                .to_atom()
        ))
        .unwrap();
        for product in [
            leaf.multiply(&spectator).unwrap(),
            spectator.multiply(&leaf).unwrap(),
        ] {
            assert!(
                product
                    .proofs
                    .retained_interface(leaf.expression.as_view())
                    .is_none()
            );
            let mapped = product
                .with_lorentz_dimension(Dimension::Concrete(6))
                .unwrap();
            assert_eq!(mapped.rank(), 1);
            let network = mapped
                .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
                .unwrap();
            assert_eq!(network.graph.dangling_indices().len(), 1);
            let canonical = mapped.canonize().unwrap();
            assert_eq!(canonical.structure, mapped.structure);
        }
    }

    #[test]
    fn released_written_fact_keeps_first_source_precedence() {
        test_support::test_initialize();
        let head = SPENSO_TAG.tensor_symbol("released_first_source");
        let written =
            SymbolicTensor::infer(function!(head, lorentz_port(71841), lorentz_port(71842)))
                .unwrap();
        let leaf = written.expression.as_view();
        let written_ports = written.proofs.leaf_interfaces.fact(leaf).unwrap();
        assert_eq!(
            written_ports,
            (true, vec![lorentz_port(71841), lorentz_port(71842)])
        );
        // A later donor of the same bytes declares the reversed raw order.
        let mut slots = written.structure.logical_slots();
        slots.reverse();
        let mut declared = TensorProofs {
            admitted_interfaces: OnceLock::from(Arc::new(AdmittedInterfaces::from_region(
                leaf,
                PartialStructure::from_logical_slots(slots),
            ))),
            ..TensorProofs::default()
        };
        declared.leaf_interfaces = LeafInterfaceCache::default().into();
        declared
            .leaf_interfaces
            .get()
            .unwrap()
            .lock()
            .unwrap()
            .insert(
                leaf.to_owned(),
                (true, vec![lorentz_port(71842), lorentz_port(71841)]),
            );
        let spectator = SymbolicTensor::infer(function!(
            SPENSO_TAG.tensor_symbol("released_first_source_spectator"),
            lorentz_port(71843)
        ))
        .unwrap();
        let product = written.multiply(&spectator).unwrap();
        for (sources, expected) in [
            ([&written.proofs, &declared], written.structure.clone()),
            (
                [&declared, &written.proofs],
                declared.admitted_interface(leaf).unwrap(),
            ),
        ] {
            let mut proofs = TensorProofs {
                admitted_interfaces: OnceLock::from(Arc::new(AdmittedInterfaces::from_region(
                    product.expression.as_view(),
                    product.structure.clone(),
                ))),
                ..TensorProofs::default()
            };
            let mut retained = proofs.clone();
            retained.inherit_interfaces(sources);
            proofs.inherit_product_interfaces(sources);
            assert_eq!(proofs.admitted_interface(leaf), Some(expected));
            let parsed = |proofs: &TensorProofs| {
                proofs
                    .parser_structure::<AbstractIndex>(leaf, &mut SlotMatcher::default(), || {
                        unreachable!("named indices")
                    })
                    .unwrap()
            };
            assert_eq!(parsed(&proofs), parsed(&retained));
        }
        let mut proofs = TensorProofs {
            admitted_interfaces: OnceLock::from(Arc::new(AdmittedInterfaces::from_region(
                product.expression.as_view(),
                product.structure.clone(),
            ))),
            ..TensorProofs::default()
        };
        proofs.inherit_product_interfaces([&written.proofs, &declared]);
        assert!(
            proofs
                .leaf_interfaces
                .fact(leaf)
                .is_none_or(|fact| fact == written_ports)
        );
        let layout = proofs
            .parser_structure::<AbstractIndex>(leaf, &mut SlotMatcher::default(), || {
                unreachable!("named indices")
            })
            .unwrap();
        assert_eq!(
            layout,
            written
                .proofs
                .parser_structure::<AbstractIndex>(leaf, &mut SlotMatcher::default(), || {
                    unreachable!("named indices")
                })
                .unwrap()
        );
    }

    /// The logical order which `value` admits for `leaf`, and the raw port
    /// order which its parser reads.
    fn leaf_layout(
        value: &SymbolicTensor<PartialStructure>,
        leaf: AtomView<'_>,
    ) -> (
        Vec<PartialSlot>,
        Canonicalized<OrderedStructure<LibraryRep, AbstractIndex>>,
    ) {
        let logical = value.admitted_interface(leaf).unwrap().logical_slots();
        let parsed = value
            .proofs
            .parser_structure::<AbstractIndex>(leaf, &mut SlotMatcher::default(), || {
                unreachable!("named indices")
            })
            .unwrap();
        (logical, parsed)
    }

    #[test]
    fn released_written_leaf_keeps_first_source_precedence_across_products() {
        test_support::test_initialize();
        let written = written_pair(RELEASED_HEAD, 71861, 71862);
        let declared = declared_pair(71861, 71862);
        let leaf = written.expression.as_view();
        assert_eq!(declared.expression.as_view(), leaf);
        let spectator = SymbolicTensor::infer(function!(
            SPENSO_TAG.tensor_symbol("released_precedence_s"),
            lorentz_port(71863)
        ))
        .unwrap();
        let reversed = || {
            let mut slots = written.structure.logical_slots();
            slots.reverse();
            slots
        };
        // `(written * S) * declared`: the first product releases the written
        // leaf, which still takes precedence over the later declaration as in
        // the batched product, cold or after a lookup cached its reading.
        let released = written.multiply(&spectator).unwrap();
        assert!(!released.proofs.leaf_interfaces.is_present());
        let reference = leaf_layout(
            &SymbolicTensor::multiply_many([&written, &spectator, &declared]).unwrap(),
            leaf,
        );
        assert_eq!(reference.0, written.structure.logical_slots());
        let cold = released.multiply(&declared).unwrap();
        assert_eq!(leaf_layout(&cold, leaf), reference);
        let cold_batched = SymbolicTensor::multiply_many([&released, &declared]).unwrap();
        assert_eq!(leaf_layout(&cold_batched, leaf), reference);
        assert_eq!(
            released.admitted_interface(leaf),
            Some(written.structure.clone())
        );
        let warm = released.multiply(&declared).unwrap();
        assert_eq!(warm.expression, cold.expression);
        assert_eq!(leaf_layout(&warm, leaf), reference);
        let warm_batched = SymbolicTensor::multiply_many([&released, &declared]).unwrap();
        assert_eq!(leaf_layout(&warm_batched, leaf), reference);
        // An earlier declaration keeps its order.
        let declared_first = declared.multiply(&released).unwrap();
        assert_eq!(leaf_layout(&declared_first, leaf).0, reversed());
        // A leaf inside opaque scalar metadata establishes no written order.
        let metadata = symbol!("released_precedence_metadata"; Scalar);
        let opaque = SymbolicTensor::infer(function!(
            SPENSO_TAG.tensor_symbol("released_precedence_r"),
            function!(metadata, leaf),
            lorentz_port(71864)
        ))
        .unwrap();
        let hidden = opaque.multiply(&spectator).unwrap();
        let product = hidden.multiply(&declared).unwrap();
        assert_eq!(leaf_layout(&product, leaf).0, reversed());
    }

    #[test]
    fn symmetric_renaming_of_a_released_leaf_keeps_its_transported_order() {
        test_support::test_initialize();
        let head = symbol!("released_symmetric_rename"; Symmetric; tags = [&SPENSO_TAG.tensor]);
        let leaf = SymbolicTensor::infer(function!(head, lorentz_port(71871), lorentz_port(71872)))
            .unwrap();
        let spectator = SymbolicTensor::infer(function!(
            SPENSO_TAG.tensor_symbol("released_symmetric_rename_s"),
            lorentz_port(71873)
        ))
        .unwrap();
        let swap = HashMap::from([
            (AbstractIndex::Normal(71871), AbstractIndex::Normal(71872)),
            (AbstractIndex::Normal(71872), AbstractIndex::Normal(71871)),
        ]);
        let mut reversed = leaf.structure.logical_slots();
        reversed.reverse();
        let view = leaf.expression.as_view();
        for product in [
            leaf.multiply(&spectator).unwrap(),
            spectator.multiply(&leaf).unwrap(),
        ] {
            assert!(product.proofs.retained_interface(view).is_none());
            // Symmetric normalization restores the written order of the leaf,
            // while its transported logical order is reversed.
            let cold = product.renamed_indices(&swap).unwrap();
            assert_eq!(cold.expression, product.expression);
            assert_eq!(
                product.admitted_interface(view),
                Some(leaf.structure.clone())
            );
            let warm = product.renamed_indices(&swap).unwrap();
            assert_eq!(warm.expression, cold.expression);
            let layout = leaf_layout(&cold, view);
            assert_eq!(layout.0, reversed);
            assert_eq!(leaf_layout(&warm, view), layout);
        }
    }

    #[test]
    fn simultaneous_renaming_does_not_restore_stale_declared_order() {
        test_support::test_initialize();
        let written = written_pair(RELEASED_HEAD, 71881, 71882);
        let declared = declared_pair(71883, 71884);
        let swap = HashMap::from([
            (AbstractIndex::Normal(71881), AbstractIndex::Normal(71883)),
            (AbstractIndex::Normal(71882), AbstractIndex::Normal(71884)),
            (AbstractIndex::Normal(71883), AbstractIndex::Normal(71881)),
            (AbstractIndex::Normal(71884), AbstractIndex::Normal(71882)),
        ]);
        let retained_product = SymbolicTensor::multiply_many([&written, &declared]).unwrap();
        let expected = retained_product.renamed_indices(&swap).unwrap();
        let target_written = declared.expression.as_view();
        let target_declared = written.expression.as_view();

        for released_product in [
            written.multiply(&declared).unwrap(),
            declared.multiply(&written).unwrap(),
        ] {
            assert!(
                released_product
                    .proofs
                    .retained_interface(written.expression.as_view())
                    .is_none()
            );
            let renamed = released_product.renamed_indices(&swap).unwrap();
            assert_eq!(renamed.expression, expected.expression);
            assert_eq!(
                leaf_layout(&renamed, target_written),
                leaf_layout(&expected, target_written)
            );
            assert_eq!(
                leaf_layout(&renamed, target_declared),
                leaf_layout(&expected, target_declared)
            );
        }
    }

    #[test]
    fn producer_root_order_wins_over_inherited_order() {
        test_support::test_initialize();
        let source = SymbolicTensor::infer(function!(
            tensor_symbol!("regional_ordered_tensor"),
            mink!(4, 71808),
            mink!(4, 71809)
        ))
        .unwrap();
        let mut slots = source.structure.logical_slots();
        slots.reverse();
        let reversed = PartialStructure::from_logical_slots(slots);
        let reordered = source
            .with_produced_parts(source.expression.clone(), reversed.clone(), |slot| slot)
            .unwrap();
        assert_eq!(reordered.structure, reversed);
        assert_eq!(
            reordered
                .proofs
                .retained_interface(reordered.expression.as_view()),
            Some(reversed)
        );
    }

    #[test]
    fn mapped_leaf_caches_keep_only_current_keys() {
        test_support::test_initialize();
        let head = tensor_symbol!("regional_mapped_leaf_cache");
        let x = symbol!("regional_mapped_leaf_x");
        let y = symbol!("regional_mapped_leaf_y");
        let source = SymbolicTensor::infer(function!(head, Atom::var(x), mink!(4, 71810))).unwrap();
        let original = source.proofs.leaf_interfaces.get().unwrap();
        let (expression, mapped) = source
            .map_admitted_expression(
                |value| {
                    Ok(matches!(value, AtomView::Var(var) if var.get_symbol() == x)
                        .then(|| Atom::var(y)))
                },
                |interface| Ok(interface.clone()),
            )
            .unwrap();
        let leaves = mapped.leaf_interfaces.get().unwrap();
        assert!(!Arc::ptr_eq(original, leaves));
        let leaves = leaves.lock().unwrap();
        assert!(!leaves.contains_key(source.expression.as_view().get_data()));
        assert!(leaves.contains_key(expression.as_view().get_data()));
        assert!(
            leaves
                .keys()
                .map(|atom| atom.as_view().get_byte_size())
                .sum::<usize>()
                <= expression.as_view().get_byte_size()
        );
    }

    #[test]
    fn named_constructors_keep_written_ports_without_inference() {
        test_support::test_initialize();
        let head = tensor_symbol!("regional_constructor_written_order");
        let written = [mink!(4, 71916), mink!(4, 71915)];
        let slots = written
            .iter()
            .map(|port| LibrarySlot::<AbstractIndex>::try_from(port.as_view()).unwrap())
            .collect::<Vec<_>>();
        let named = Canonicalized::from_iter(slots).map_canonical(|structure| NamedStructure {
            structure,
            global_name: Some(head),
            additional_args: Some(Vec::<Atom>::new()),
        });
        INFERENCE_CALLS.with(|count| count.set(0));
        INFERENCE_VISITS.with(|count| count.set(0));
        let logical = SymbolicTensor::<OrderedStructure>::from_canonicalized(&named).unwrap();
        let concrete: SymbolicTensor<OrderedStructure> = named
            .canonical()
            .clone()
            .concretize_logical(named.layout())
            .unwrap();
        let canonical = SymbolicTensor::<OrderedStructure>::from_named(named.canonical()).unwrap();
        for value in [&logical, &concrete, &canonical] {
            let AtomView::Fun(function) = value.expression.as_view() else {
                panic!("constructor preserves the tensor head");
            };
            let ports = value.proofs.leaf_interfaces.get().unwrap().lock().unwrap();
            let retained = &ports.get(value.expression.as_view().get_data()).unwrap().1;
            assert_eq!(
                retained
                    .iter()
                    .map(AtomCore::as_atom_view)
                    .collect::<Vec<_>>(),
                function.iter().collect::<Vec<_>>()
            );
            assert!(value.proofs.owns_expression(value.expression.as_view()));
            assert_eq!(retained.len(), 2);
        }
        assert_eq!(
            logical.expression,
            function!(head, &written[0], &written[1])
        );
        assert_eq!(concrete.expression, logical.expression);
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_eq!(INFERENCE_VISITS.with(|count| count.get()), 0);
    }

    #[test]
    fn renamed_generic_contraction_retains_regions_and_network_leaves() {
        test_support::test_initialize();
        let a = tensor_symbol!("regional_rename_a");
        let b = tensor_symbol!("regional_rename_b");
        let old = mink!(4, 71811);
        let new = mink!(4, 71812);
        let source = SymbolicTensor::infer(function!(a, &old) * function!(b, &old)).unwrap();
        INFERENCE_CALLS.with(|calls| calls.set(0));
        let renamed = source
            .renamed_indices(&HashMap::from([(
                AbstractIndex::Normal(71811),
                AbstractIndex::Normal(71812),
            )]))
            .unwrap();
        for head in [a, b] {
            let factor = function!(head, &new);
            assert_eq!(renamed.admitted_region(factor.as_view()).unwrap().rank(), 1);
            assert!(
                renamed
                    .proofs
                    .leaf_interfaces
                    .get()
                    .unwrap()
                    .lock()
                    .unwrap()
                    .contains_key(factor.as_view().get_data())
            );
        }
        let network = renamed
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert!(network.graph.dangling_indices().is_empty());
        assert!(renamed.contract(Default::default()).unwrap().is_scalar());
        INFERENCE_CALLS.with(|calls| assert_eq!(calls.get(), 0));
        // Looking through the result must not evict the original tensor's facts.
        let original = source.proofs.leaf_interfaces.get().unwrap().lock().unwrap();
        assert!(original.contains_key(function!(a, &old).as_view().get_data()));
        assert!(!original.contains_key(function!(a, &new).as_view().get_data()));
    }

    #[test]
    fn routed_slash_carries_written_spinor_ports_to_each_linear_term() {
        test_support::test_initialize();
        let q = vector_symbol!("regional_slash_q");
        let [left, right] = [crate::bis!(4, 71842), crate::bis!(4, 71841)];
        let component = |owner: i64| function!(q, owner, mink!(4));
        let slash = |vector: &Atom| function!(crate::dirac::AGS.gamma, &left, &right, vector);
        let original = component(0);
        let source = SymbolicTensor::infer_indexed(slash(&original)).unwrap();
        let scale = Atom::var(symbol!("regional_slash_scale"; Scalar));
        INFERENCE_CALLS.with(|calls| calls.set(0));
        INFERENCE_VISITS.with(|calls| calls.set(0));
        let routed = source
            .map_produced_vector_components(q, |node| {
                (node == original.as_view()).then(|| &scale * component(1) - component(2))
            })
            .unwrap();
        assert_eq!(
            routed.expression(),
            &(&scale * slash(&component(1)) - slash(&component(2)))
        );
        let routed = SymbolicTensor::<PartialStructure>::from(routed);
        for owner in [1, 2] {
            let leaf = slash(&component(owner));
            let (_, ports) = routed.proofs.leaf_interfaces.get().unwrap().lock().unwrap()
                [leaf.as_view().get_data()]
            .clone();
            assert_eq!(ports, [left.clone(), right.clone()]);
            assert_eq!(routed.admitted_region(leaf.as_view()).unwrap().rank(), 2);
        }
        routed
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert_eq!(INFERENCE_CALLS.with(Cell::get), 0);
        assert_eq!(INFERENCE_VISITS.with(Cell::get), 0);
    }

    #[test]
    fn routed_fixed_components_keep_empty_ports_and_scalar_owners_stay_opaque() {
        test_support::test_initialize();
        let q = vector_symbol!("regional_fixed_q");
        let fixed = function!(spenso::structure::abstract_index::AIND_SYMBOLS.cind, 0);
        let scalar_owner = symbol!("regional_fixed_owner"; Scalar);
        let old = function!(q, 1, &fixed);
        let new = function!(q, function!(scalar_owner, function!(q, 1)), &fixed);
        let metadata = function!(scalar_owner, function!(q, 2));
        let source = SymbolicTensor::infer_indexed(&old * &metadata).unwrap();
        let routed = source
            .map_produced_vector_components(q, |node| {
                if node == old.as_view() {
                    Some(new.clone())
                } else {
                    assert_eq!(node, function!(q, 2).as_view());
                    Some(function!(q, 3))
                }
            })
            .unwrap();
        assert_eq!(
            routed.expression(),
            &(&new * function!(scalar_owner, function!(q, 3)))
        );
        let routed = SymbolicTensor::<PartialStructure>::from(routed);
        assert!(routed.is_scalar());
        let (_, written) =
            &routed.proofs.leaf_interfaces.get().unwrap().lock().unwrap()[new.as_view().get_data()];
        assert!(written.is_empty());
    }

    #[test]
    fn producer_vector_sums_transport_ports_through_generic_scalar_metadata() {
        test_support::test_initialize();
        let q = vector_symbol!("regional_route_q");
        let k = vector_symbol!("regional_route_k");
        let p = vector_symbol!("regional_route_p");
        let port = mink!(4, 71831);
        let tensor = tensor_symbol!("regional_route_generic");
        let owner = symbol!("regional_route_owner"; Scalar);
        let source = SymbolicTensor::infer(
            function!(tensor, function!(owner, function!(q, 0)), &port) * function!(q, 0, &port),
        )
        .unwrap();
        INFERENCE_CALLS.with(|count| count.set(0));
        INFERENCE_VISITS.with(|count| count.set(0));
        let routed = source
            .map_produced_expression(&HashMap::new(), |node| {
                let AtomView::Fun(function) = node else {
                    return Ok(None);
                };
                if function.get_symbol() != q {
                    return Ok(None);
                }
                let arguments = function.iter().skip(1).collect::<Vec<_>>();
                Ok::<_, TensorInferenceError>(Some(
                    FunctionBuilder::new(k)
                        .add_arg(0)
                        .add_args(&arguments)
                        .finish()
                        - FunctionBuilder::new(p)
                            .add_arg(0)
                            .add_args(arguments)
                            .finish(),
                ))
            })
            .unwrap();
        let expected = function!(
            tensor,
            function!(owner, function!(k, 0) - function!(p, 0)),
            &port
        ) * (function!(k, 0, &port) - function!(p, 0, &port));
        assert_eq!(routed.expression, expected);
        let cache = routed.proofs.leaf_interfaces.get().unwrap().lock().unwrap();
        for leaf in [
            function!(
                tensor,
                function!(owner, function!(k, 0) - function!(p, 0)),
                &port
            ),
            function!(k, 0, &port),
            function!(p, 0, &port),
        ] {
            assert_eq!(cache.get(&leaf).unwrap().1, vec![port.clone()]);
        }
        drop(cache);
        let network = routed
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert!(network.graph.dangling_indices().is_empty());
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_eq!(INFERENCE_VISITS.with(|count| count.get()), 0);
    }

    #[test]
    fn symmetric_generic_renaming_reorders_the_carried_raw_port_witness() {
        test_support::test_initialize();
        let head = symbol!("regional_symmetric_rename"; Symmetric; tags = [&SPENSO_TAG.tensor]);
        let first = mink!(4, 71841);
        let second = mink!(4, 71843);
        let source = SymbolicTensor::infer(function!(head, &first, &second)).unwrap();
        INFERENCE_CALLS.with(|count| count.set(0));
        INFERENCE_VISITS.with(|count| count.set(0));
        let renamed = source
            .renamed_indices(&HashMap::from([
                (AbstractIndex::Normal(71841), AbstractIndex::Normal(71847)),
                (AbstractIndex::Normal(71843), AbstractIndex::Normal(71845)),
            ]))
            .unwrap();
        let AtomView::Fun(function) = renamed.expression.as_view() else {
            panic!("symmetric tensor remains a constructor")
        };
        let written = function
            .iter()
            .map(|port| port.to_owned())
            .collect::<Vec<_>>();
        assert_eq!(
            renamed
                .proofs
                .leaf_interfaces
                .get()
                .unwrap()
                .lock()
                .unwrap()
                .get(&renamed.expression)
                .unwrap()
                .1,
            written
        );
        renamed
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_eq!(INFERENCE_VISITS.with(|count| count.get()), 0);
    }

    #[test]
    fn producer_owner_and_index_binding_reuses_generic_leaf_facts() {
        test_support::test_initialize();
        let a = tensor_symbol!("regional_produced_owner_a");
        let b = tensor_symbol!("regional_produced_owner_b");
        let owner = symbol!("regional_produced_owner"; Scalar);
        let old_owner = function!(owner, 0);
        let new_owner = function!(owner, 7);
        let old = mink!(4, 71813);
        let new = mink!(4, 71814);
        let source =
            SymbolicTensor::infer(function!(a, &old_owner, &old) * function!(b, &old)).unwrap();
        let expected = function!(a, &new_owner, &new) * function!(b, &new);
        INFERENCE_CALLS.with(|calls| calls.set(0));
        let result = source
            .map_produced_expression(
                &HashMap::from([(AbstractIndex::Normal(71813), AbstractIndex::Normal(71814))]),
                |node| {
                    Ok::<_, TensorInferenceError>(if node == old.as_view() {
                        Some(new.clone())
                    } else if node == old_owner.as_view() {
                        Some(new_owner.clone())
                    } else {
                        None
                    })
                },
            )
            .unwrap();
        assert_eq!(result.expression(), &expected);
        let leaf = function!(a, &new_owner, &new);
        assert_eq!(result.admitted_region(leaf.as_view()).unwrap().rank(), 1);
        assert!(
            result
                .proofs
                .leaf_interfaces
                .get()
                .unwrap()
                .lock()
                .unwrap()
                .contains_key(leaf.as_view().get_data())
        );
        let network = result
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert!(network.graph.dangling_indices().is_empty());
        INFERENCE_CALLS.with(|calls| assert_eq!(calls.get(), 0));
    }

    #[test]
    fn arithmetic_regions_retain_their_own_boundaries_without_observation() {
        test_support::test_initialize();
        let a = function!(tensor_symbol!("retained_region_a"), mink!(4, 71801));
        let b = function!(tensor_symbol!("retained_region_b"), mink!(4, 71802));
        let left = SymbolicTensor::infer(a.clone()).unwrap();
        let right = SymbolicTensor::infer(b.clone()).unwrap();
        let product = left.outer(&right).unwrap();
        let square = SymbolicTensor::infer(a.pow(2)).unwrap();
        INFERENCE_CALLS.with(|calls| calls.set(0));
        SCOPE_VALIDATIONS.with(|calls| calls.set(0));

        assert_eq!(product.rank(), 2);
        assert_eq!(product.admitted_region(a.as_view()).unwrap().rank(), 1);
        assert_eq!(product.admitted_region(b.as_view()).unwrap().rank(), 1);
        assert!(square.is_scalar());
        assert_eq!(square.admitted_region(a.as_view()).unwrap().rank(), 1);
        let derived = Atom::num(3) * &a * &b;
        assert_eq!(
            product
                .admitted_interface(derived.as_view())
                .unwrap()
                .canonical()
                .order(),
            2
        );
        let unknown = function!(symbol!("retained_region_unknown"), &a);
        assert!(product.admitted_interface(unknown.as_view()).is_none());
        INFERENCE_CALLS.with(|calls| assert_eq!(calls.get(), 0));
        SCOPE_VALIDATIONS.with(|calls| assert_eq!(calls.get(), 0));
    }

    #[test]
    fn shared_region_cache_never_assigns_a_nominal_interface_to_literal_zero() {
        test_support::test_initialize();
        let a = SymbolicTensor::infer(function!(
            tensor_symbol!("retained_region_zero"),
            mink!(4, 71803)
        ))
        .unwrap();
        let zero = a.try_sub(&a).unwrap();
        assert_eq!(
            zero.admitted_interface(Atom::Zero.as_view()),
            Some(a.structure.clone())
        );
        assert!(
            zero.proofs
                .admitted_interface(Atom::Zero.as_view())
                .unwrap()
                .logical_slots()
                .is_empty()
        );
    }

    #[test]
    fn analytic_scalar_weights_preserve_new_tensor_regions() {
        test_support::test_initialize();
        let scale = Atom::var(symbol!("analytic_weight_scale"));
        let vector = function!(tensor_symbol!("analytic_weight_leaf"), mink!(4, 71849));
        let tensor = SymbolicTensor::infer(vector.clone()).unwrap();
        let logarithm = function!(Symbol::LOG, Atom::num(4) / &scale);
        let weighted = &vector * logarithm;
        INFERENCE_CALLS.with(|count| count.set(0));
        assert_eq!(
            tensor.proofs.inspect_interface(weighted.as_view()),
            Some(tensor.structure.clone())
        );
        assert!(
            tensor
                .proofs
                .inspect_interface(function!(Symbol::LOG, &vector).as_view())
                .is_none()
        );
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
    }

    #[test]
    fn inspecting_a_rewrite_does_not_publish_its_temporary_regions_or_ports() {
        test_support::test_initialize();
        let source = SymbolicTensor::infer(Atom::one()).unwrap();
        let head = SPENSO_TAG.rank_one_tensor_symbol("inspected::q");
        let vector = function!(head, mink!(4, 71804));
        let product = &vector * Atom::num(2);
        let interface = source.proofs.inspect_interface(product.as_view()).unwrap();
        assert_eq!(interface.logical_slots().len(), 1);
        assert!(
            source
                .proofs
                .retained_interface(product.as_view())
                .is_none()
        );
        assert!(source.proofs.retained_interface(vector.as_view()).is_none());
        assert!(
            !source
                .admitted_leaf_interfaces()
                .lock()
                .unwrap()
                .contains_key(vector.as_view().get_data())
        );
    }

    #[test]
    fn generated_metric_regions_are_derived_once_and_shared() {
        test_support::test_initialize();
        let source = SymbolicTensor::infer(Atom::one()).unwrap();
        let metric = g!(mink!(4, 71804), mink!(4, 71805));
        REGION_DERIVATIONS.with(|count| count.set(0));
        let first = source.admitted_interface(metric.as_view()).unwrap();
        assert_eq!(first.logical_slots().len(), 2);
        REGION_DERIVATIONS.with(|count| assert_eq!(count.get(), 1));
        let shared = source.clone();
        assert_eq!(shared.admitted_interface(metric.as_view()), Some(first));
        REGION_DERIVATIONS.with(|count| assert_eq!(count.get(), 1));
    }

    #[test]
    fn routed_vector_constructors_preserve_contractible_scalar_regions() {
        test_support::test_initialize();
        let [k, p, q, r, s] = ["k", "p", "q", "r", "s"]
            .map(|name| SPENSO_TAG.rank_one_tensor_symbol(&format!("regional_route::{name}")));
        let port = mink!(4, 71806);
        let source = SymbolicTensor::infer(
            (function!(k, &port) + function!(s, &port)) * function!(p, &port),
        )
        .unwrap();
        let q_component = function!(q, &port);
        let routed = source
            .with_produced_expression(
                (&q_component + function!(r, &port) + function!(s, &port)) * function!(p, &port),
            )
            .unwrap();
        assert_eq!(
            routed
                .admitted_interface(q_component.as_view())
                .unwrap()
                .logical_slots()
                .len(),
            1
        );
        let contracted = routed.contract(Default::default()).unwrap();
        assert!(contracted.is_scalar());
        let expected =
            Atom::sum([q, r, s].map(|head| g!(function!(head, mink!(4)), function!(p, mink!(4)))));
        assert_eq!(contracted.expression(), &expected);
        assert_eq!(contracted.contract(Default::default()).unwrap(), contracted);
    }

    #[test]
    fn mapped_regions_follow_the_single_payload_normalization() {
        test_support::test_initialize();
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let head = tensor_symbol!(
            "regional_map_callback",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let x = symbol!("regional_map_x");
        let y = symbol!("regional_map_y");
        let source =
            SymbolicTensor::infer(Atom::num(2) * function!(head, Atom::var(x), mink!(4, 71807)))
                .unwrap();
        calls.store(0, Ordering::Relaxed);
        let expected = source.expression.replace_map(|node, _, output| {
            if matches!(node, AtomView::Var(variable) if variable.get_symbol() == x) {
                **output = Atom::var(y);
            }
        });
        let expected_calls = calls.load(Ordering::Relaxed);
        assert_eq!(expected_calls, 1);
        calls.store(0, Ordering::Relaxed);
        let (expression, proofs) = source
            .map_admitted_expression(
                |node| {
                    Ok(
                        matches!(node, AtomView::Var(variable) if variable.get_symbol() == x)
                            .then(|| Atom::var(y)),
                    )
                },
                |interface| Ok(interface.clone()),
            )
            .unwrap();
        assert_eq!(expression, expected);
        assert_eq!(calls.load(Ordering::Relaxed), expected_calls);
        assert_eq!(
            proofs.admitted_interface(expression.as_view()),
            Some(source.structure.clone())
        );
    }

    #[test]
    fn bottom_up_sign_flip_collapse_does_not_remap_child_twice() {
        test_support::test_initialize();
        let q = SPENSO_TAG.rank_one_tensor_symbol("regional_sign_flip_q");
        let port = mink!(4, 71808);
        let source = SymbolicTensor::infer(-function!(q, Atom::num(0), &port)).unwrap();
        let mut calls = 0usize;
        let mapped = source
            .map_produced_expression(&HashMap::new(), |node| {
                let AtomView::Fun(function) = node else {
                    return Ok::<_, TensorInferenceError>(None);
                };
                if function.get_symbol() != q {
                    return Ok(None);
                }
                calls += 1;
                let mut args = function.iter();
                let id = usize::try_from(args.next().unwrap()).unwrap();
                let rest = args.collect::<Vec<_>>();
                Ok(Some(
                    -FunctionBuilder::new(q)
                        .add_arg((id + 1) as i64)
                        .add_args(rest)
                        .finish(),
                ))
            })
            .unwrap();
        assert_eq!(calls, 1);
        assert_eq!(mapped.expression(), &function!(q, Atom::num(1), &port));
        assert_eq!(mapped.structure(), source.structure());

        // Newly computed scalar results from arithmetic still invoke the
        // bottom-up callback once at the rebuilt root.
        let x = symbol!("regional_sum_scalar_x");
        let y = symbol!("regional_sum_scalar_y");
        let sum = SymbolicTensor::infer(Atom::var(x) + Atom::var(y)).unwrap();
        let mapped_sum = sum
            .map_produced_expression(&HashMap::new(), |node| match node {
                AtomView::Var(variable) if variable.get_symbol() == x => {
                    Ok::<_, TensorInferenceError>(Some(Atom::num(2)))
                }
                AtomView::Var(variable) if variable.get_symbol() == y => Ok(Some(Atom::num(3))),
                node if node == Atom::num(5).as_view() => Ok(Some(Atom::num(7))),
                _ => Ok(None),
            })
            .unwrap();
        assert_eq!(mapped_sum.expression(), &Atom::num(7));
    }

    #[test]
    fn small_source_projection_preserves_precedence_and_numeric_exponents() {
        let a = Atom::var(symbol!("small_proj_a"));
        let b = Atom::var(symbol!("small_proj_b"));
        let square = a.pow(Atom::num(2));
        let product = &square * &b;
        let scalar = PartialStructure::from_logical_slots([]);
        let alt = PartialStructure::from_logical_slots([ExtendibleReps::MINKOWSKI
            .new_rep(4)
            .cast()
            .slot(PartialIndex::Explicit(AbstractIndex::Normal(71809)))]);
        let mut first = AdmittedInterfaces::from_region(square.as_view(), scalar.clone());
        first.insert(Atom::num(2).as_view(), scalar.clone());
        let mut second = AdmittedInterfaces::from_region(b.as_view(), scalar.clone());
        second.insert(square.as_view(), alt.clone());
        second.insert(Atom::num(2).as_view(), alt);
        let mut projected = AdmittedInterfaces::from_region(product.as_view(), scalar.clone());
        projected.project(&[Arc::new(first), Arc::new(second)], &[]);
        assert_eq!(projected.get(square.as_view()), Some(scalar.clone()));
        assert_eq!(projected.get(b.as_view()), Some(scalar.clone()));
        assert_eq!(projected.get(Atom::num(2).as_view()), Some(scalar));
    }
}
