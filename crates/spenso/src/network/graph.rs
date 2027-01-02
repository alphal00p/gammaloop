use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::{Debug, Display};
use std::iter;
use std::marker::PhantomData;
use std::ops::{Add, AddAssign, Mul, MulAssign, Neg, Sub, SubAssign};
use std::time::Instant;

use bincode::{Decode, Encode};
use linnet::half_edge::builder::HedgeGraphBuilder;
use linnet::half_edge::involution::{EdgeData, Flow, Hedge, HedgeVec};
use linnet::half_edge::remap::{NodeRemap, Renumbering};
use linnet::half_edge::subgraph::{
    Inclusion, ModifySubSet, SuBitGraph, SubGraphLike, SubSetLike, SubSetOps,
};
use linnet::half_edge::swap::partition_with;
use linnet::half_edge::tree::SimpleTraversalTree;
use linnet::half_edge::{HedgeGraph, HedgeGraphError, NodeIndex};
use linnet::permutation::Permutation;
use linnet::tree::child_pointer::ParentChildStore;
use linnet::tree::child_vec::ChildVecStore;
use serde::{Deserialize, Serialize};
use thiserror::Error;

use crate::network::NetworkState;
use crate::structure::abstract_index::AbstractIndex;
use crate::structure::representation::{LibrarySlot, RepName};
use crate::structure::slot::{AbsInd, DualSlotTo, IsAbstractSlot};
use crate::structure::{
    ApplyPendingIndexPermutation, CanonicalLayout, Canonicalized, HasStructure, StructureError,
    TensorStructure,
};

use super::library::{Library, LibraryTensor};
use super::profile::{Counter, Timer};
use super::store::NetworkStoreAccess;
use super::{TensorNetworkError, profile};

/// Network graphs compact identifications before deleting or extracting
/// half-edges and never open topology checkpoints.
const SETTLED: &str = "network graphs renumber only without pending identifications";

#[derive(
    Debug,
    Clone,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
    PartialEq,
    Eq, // bincode_trait_derive::BorrowDecodeFromDecode,
)]
#[cfg_attr(
    feature = "symbolica",
    trait_decode(trait = symbolica::state::HasStateMap),
)]
pub struct NetworkGraph<K, FK = i8, Aind = AbstractIndex> {
    pub graph: NetworkHedgeGraph<K, FK, Aind>,
    /// Axes of the stored component payload; never changed by logical relabeling.
    pub slot_order: Vec<u8>,
    /// Source logical positions, independent of storage axes. Newly computed
    /// component results have no witness until their result owner installs one.
    pub logical_slot_order: Vec<Option<u8>>,
    // #[bincode(with_serde)]
    // uncontracted: SuBitGraph,
}

pub(super) type NetworkGraphBuilder<K, FK, Aind> =
    HedgeGraphBuilder<NetworkEdge<Aind>, NetworkNode<K, FK, Aind>>;

pub type NetworkHedgeGraph<K, FK, Aind> = HedgeGraph<NetworkEdge<Aind>, NetworkNode<K, FK, Aind>>;

pub type ReadyNetworkOp<K, FK = i8, Aind = AbstractIndex> = (
    NetworkGraph<K, FK, Aind>,
    NetworkOp<FK>,
    Vec<NetworkLeaf<K, Aind>>,
);

#[derive(Debug, Clone)]
pub struct NetworkOperationRef<'a, K, FK = i8, Aind = AbstractIndex> {
    graph: &'a NetworkGraph<K, FK, Aind>,
    op_node: NodeIndex,
    op: &'a NetworkOp<FK>,
    children: Vec<NodeIndex>,
    hedges: Vec<Hedge>,
}

impl<'a, K, FK, Aind> NetworkOperationRef<'a, K, FK, Aind> {
    pub fn graph(&self) -> &'a NetworkGraph<K, FK, Aind> {
        self.graph
    }

    pub fn op_node(&self) -> NodeIndex {
        self.op_node
    }

    pub fn op(&self) -> &'a NetworkOp<FK> {
        self.op
    }

    pub fn children(&self) -> &[NodeIndex] {
        &self.children
    }

    pub fn hedges(&self) -> &[Hedge] {
        &self.hedges
    }

    pub fn leaf_count(&self) -> usize {
        self.children.len()
    }
}
#[derive(Debug, Clone)]
pub struct NetworkOperation<FK = i8> {
    op_node: NodeIndex,
    op: NetworkOp<FK>,
    children: Vec<NodeIndex>,
    hedges: Vec<Hedge>,
}

impl<FK> NetworkOperation<FK> {
    pub fn op_node(&self) -> NodeIndex {
        self.op_node
    }

    pub fn op(&self) -> &NetworkOp<FK> {
        &self.op
    }

    pub fn children(&self) -> &[NodeIndex] {
        &self.children
    }

    pub fn hedges(&self) -> &[Hedge] {
        &self.hedges
    }

    pub fn leaf_count(&self) -> usize {
        self.children.len()
    }
}

impl<K, FK: Clone, Aind> From<&NetworkOperationRef<'_, K, FK, Aind>> for NetworkOperation<FK> {
    fn from(op_ref: &NetworkOperationRef<'_, K, FK, Aind>) -> Self {
        Self {
            op_node: op_ref.op_node(),
            op: op_ref.op().clone(),
            children: op_ref.children().to_vec(),
            hedges: op_ref.hedges().to_vec(),
        }
    }
}

#[derive(Debug, Clone)]
pub struct NetworkOperationBatchRef<'a, K, FK = i8, Aind = AbstractIndex> {
    operations: Vec<NetworkOperationRef<'a, K, FK, Aind>>,
    subgraph: SuBitGraph,
}

impl<'a, K, FK, Aind> NetworkOperationBatchRef<'a, K, FK, Aind> {
    pub fn operations(&self) -> &[NetworkOperationRef<'a, K, FK, Aind>] {
        &self.operations
    }

    pub fn iter(&self) -> impl Iterator<Item = &NetworkOperationRef<'a, K, FK, Aind>> {
        self.operations.iter()
    }

    pub fn subgraph(&self) -> &SuBitGraph {
        &self.subgraph
    }

    pub fn len(&self) -> usize {
        self.operations.len()
    }

    pub fn is_empty(&self) -> bool {
        self.operations.is_empty()
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NetworkOperationReadiness {
    pub node_count: usize,
    pub hedge_count: usize,
    pub hidden_hedge_count: usize,
    pub cached_expression_node_count: usize,
    pub ready_operation_count: usize,
    pub batched_operation_count: usize,
    pub batched_subgraph_hedge_count: usize,
}

#[derive(
    Debug,
    Clone,
    Copy,
    PartialEq,
    Eq,
    PartialOrd,
    Ord,
    Serialize,
    Deserialize,
    Encode,
    bincode_trait_derive::Decode,
    // bincode_trait_derive::BorrowDecodeFromDecode,
)]
#[cfg_attr(
    feature = "symbolica",
    trait_decode(trait = symbolica::state::HasStateMap),
)]
pub enum NetworkEdge<Aind> {
    // Port,
    Head,
    Slot(LibrarySlot<Aind>),
    /// An occurrence-local filled tensor port. Its payload lives in the existing
    /// scalar store; this half-edge no longer participates in slot contraction.
    BoundPort {
        slot: LibrarySlot<Aind>,
        value: ScalarRef,
    },
}

impl<Aind: AbsInd> Display for NetworkEdge<Aind> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            NetworkEdge::Head => write!(f, "Head"),
            NetworkEdge::Slot(slot) => write!(f, "Slot({})", slot),
            NetworkEdge::BoundPort { slot, value } => write!(f, "Bound({slot}, {value:?})"),
        }
    }
}

impl<Aind> NetworkEdge<Aind> {
    pub fn is_head(&self) -> bool {
        matches!(self, NetworkEdge::Head)
    }

    pub fn is_slot(&self) -> bool {
        matches!(self, NetworkEdge::Slot(_))
    }
}

#[derive(
    Debug, Clone, PartialEq, Eq, Encode, bincode_trait_derive::Decode, Serialize, Deserialize,
)]
pub enum NetworkNode<LibKey, FunKey, Aind = AbstractIndex> {
    Leaf(NetworkLeaf<LibKey, Aind>),
    Op(NetworkOp<FunKey>),
    // Port,
}

impl<K, FK, Aind> NetworkNode<K, FK, Aind> {
    pub fn is_leaf(&self) -> bool {
        matches!(self, NetworkNode::Leaf(_))
    }

    pub fn is_op(&self) -> bool {
        matches!(self, NetworkNode::Op(_))
    }

    pub fn is_scalar(&self) -> bool {
        matches!(self, NetworkNode::Leaf(NetworkLeaf::Scalar(_)))
    }

    pub fn is_tensor(&self) -> bool {
        self.is_leaf() && !self.is_scalar()
    }
}

impl<K: Display, FK: Display, Aind> Display for NetworkNode<K, FK, Aind> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            NetworkNode::Leaf(l) => write!(f, "{}", l),
            NetworkNode::Op(o) => write!(f, "{o}"),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Encode, Decode, Serialize, Deserialize)]
pub enum NetworkOp<FunKey> {
    Sum,
    Neg,
    Product,
    Power(i8),
    Function(FunKey),
}
impl<FK> NetworkOp<FK> {
    pub fn display_with(&self, function_map: impl Fn(&FK) -> String) -> String {
        match self {
            NetworkOp::Neg => "⊖".into(),
            NetworkOp::Product => "∏".into(),
            NetworkOp::Sum => "∑".into(),
            NetworkOp::Power(p) => format!("^( {p} )"),
            NetworkOp::Function(fun) => format!("Func({})", function_map(fun)),
        }
    }
}

impl<FunKey: Display> Display for NetworkOp<FunKey> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            NetworkOp::Neg => write!(f, "⊖"),
            NetworkOp::Product => write!(f, "∏"),
            NetworkOp::Sum => write!(f, "∑"),
            NetworkOp::Power(p) => write!(f, "^( {p} )"),
            NetworkOp::Function(fun) => write!(f, "Func({})", fun),
        }
    }
}

#[derive(
    Debug,
    Clone,
    Copy,
    PartialEq,
    Eq,
    PartialOrd,
    Ord,
    Encode,
    bincode_trait_derive::Decode,
    Serialize,
    Deserialize,
)]
pub enum ScalarRef {
    Store(usize),
    Alias(usize),
}

impl ScalarRef {
    pub fn index(self) -> usize {
        match self {
            ScalarRef::Store(index) | ScalarRef::Alias(index) => index,
        }
    }

    pub fn map_index(self, f: impl FnOnce(usize) -> usize) -> Self {
        match self {
            ScalarRef::Store(index) => ScalarRef::Store(f(index)),
            ScalarRef::Alias(index) => ScalarRef::Alias(f(index)),
        }
    }

    pub fn rebase_from(self, base: usize, offset: usize) -> Self {
        self.map_index(|index| {
            if index >= base {
                offset + (index - base)
            } else {
                index
            }
        })
    }

    pub fn with_alias_state(self, should_alias: impl FnOnce(usize) -> bool) -> Self {
        let index = self.index();
        if should_alias(index) {
            ScalarRef::Alias(index)
        } else {
            ScalarRef::Store(index)
        }
    }

    pub fn display_label(self) -> String {
        match self {
            ScalarRef::Store(index) => index.to_string(),
            ScalarRef::Alias(index) => format!("scalar({index})"),
        }
    }

    pub fn display_with(self, scalar_disp: impl FnOnce(usize) -> String) -> String {
        match self {
            ScalarRef::Store(index) => scalar_disp(index),
            ScalarRef::Alias(index) => format!("scalar({index})"),
        }
    }
}

impl Display for ScalarRef {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.display_label())
    }
}

impl From<usize> for ScalarRef {
    fn from(value: usize) -> Self {
        ScalarRef::Store(value)
    }
}

#[derive(
    Debug, Clone, PartialEq, Eq, Encode, bincode_trait_derive::Decode, Serialize, Deserialize,
)]
pub struct ScaledTensorRef {
    pub tensor: usize,
    pub scale: Option<ScalarRef>,
}

impl ScaledTensorRef {
    pub fn tensor(tensor: usize) -> Self {
        Self {
            tensor,
            scale: None,
        }
    }

    pub fn scaled(tensor: usize, scale: usize) -> Self {
        Self::scaled_ref(tensor, scale.into())
    }

    pub fn scaled_ref(tensor: usize, scale: ScalarRef) -> Self {
        Self {
            tensor,
            scale: Some(scale),
        }
    }

    pub fn map_scalar_ref(&mut self, mut f: impl FnMut(ScalarRef) -> ScalarRef) {
        if let Some(scale) = &mut self.scale {
            *scale = f(*scale);
        }
    }
}

#[derive(
    Debug, Clone, PartialEq, Eq, Encode, bincode_trait_derive::Decode, Serialize, Deserialize,
)]
pub enum NetworkLeaf<K, Aind = AbstractIndex> {
    LocalTensor(usize),
    TensorSum(Vec<usize>),
    ScaledTensor(ScaledTensorRef),
    ScaledTensorSum(Vec<ScaledTensorRef>),
    LibraryKey {
        key: Canonicalized<K>,
        /// Index values live on graph edges; this retains only the leaf's index type.
        _aind: PhantomData<Aind>,
    },
    Scalar(ScalarRef),
}

impl<K, Aind> NetworkLeaf<K, Aind> {
    pub(crate) fn library_key(key: Canonicalized<K>) -> Self {
        Self::LibraryKey {
            key,
            _aind: PhantomData,
        }
    }

    pub fn is_scalar(&self) -> bool {
        matches!(self, NetworkLeaf::Scalar(_))
    }

    pub fn map_scalar_refs(&mut self, mut f: impl FnMut(ScalarRef) -> ScalarRef) {
        match self {
            NetworkLeaf::ScaledTensor(term) => term.map_scalar_ref(&mut f),
            NetworkLeaf::ScaledTensorSum(terms) => {
                for term in terms {
                    term.map_scalar_ref(&mut f);
                }
            }
            NetworkLeaf::Scalar(scalar) => {
                *scalar = f(*scalar);
            }
            NetworkLeaf::LocalTensor(_)
            | NetworkLeaf::TensorSum(_)
            | NetworkLeaf::LibraryKey { .. } => {}
        }
    }

    pub fn map_tensor_refs(&mut self, mut f: impl FnMut(usize) -> usize) {
        match self {
            NetworkLeaf::LocalTensor(index) => *index = f(*index),
            NetworkLeaf::TensorSum(indices) => {
                for index in indices {
                    *index = f(*index);
                }
            }
            NetworkLeaf::ScaledTensor(term) => term.tensor = f(term.tensor),
            NetworkLeaf::ScaledTensorSum(terms) => {
                for term in terms {
                    term.tensor = f(term.tensor);
                }
            }
            NetworkLeaf::Scalar(_) | NetworkLeaf::LibraryKey { .. } => {}
        }
    }
}

impl<K: Display, Aind> Display for NetworkLeaf<K, Aind> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            NetworkLeaf::LibraryKey { key, .. } => write!(f, "Key:{key}"),
            NetworkLeaf::LocalTensor(l) => write!(f, "Tensor:{l}"),
            NetworkLeaf::TensorSum(terms) => write!(f, "TensorSum:{}", terms.len()),
            NetworkLeaf::ScaledTensor(term) => match term.scale {
                Some(scale) => write!(f, "ScaledTensor:{scale}*{}", term.tensor),
                None => write!(f, "Tensor:{}", term.tensor),
            },
            NetworkLeaf::ScaledTensorSum(terms) => write!(f, "ScaledTensorSum:{}", terms.len()),
            NetworkLeaf::Scalar(s) => write!(f, "Scalar:{}", s.display_label()),
        }
    }
}

#[derive(Debug, Clone)]
pub enum NetworkLeafWithInds<K> {
    LocalTensor(usize),
    LibraryKey { key: K, inds: Vec<AbstractIndex> },
    Scalar(usize),
}

impl<K: Debug, FK: Debug, Aind: AbsInd>
    From<HedgeGraphBuilder<NetworkEdge<Aind>, NetworkNode<K, FK, Aind>>>
    for NetworkGraph<K, FK, Aind>
{
    fn from(builder: HedgeGraphBuilder<NetworkEdge<Aind>, NetworkNode<K, FK, Aind>>) -> Self {
        let _span = profile::span(Timer::BuildGraph);
        let graph: NetworkHedgeGraph<K, FK, Aind> = builder.build();
        let slot_order = vec![0; graph.n_hedges()];
        let mut g = Self {
            logical_slot_order: slot_order.iter().copied().map(Some).collect(),
            slot_order,
            graph,
            // uncontracted,
        };
        g.sync_order();
        g.logical_slot_order = g.slot_order.iter().copied().map(Some).collect();
        g
    }
}
#[derive(Clone, Debug, Error)]
pub enum NetworkGraphError {
    #[error("Not head node")]
    NotHeadNode,
    /// Two ports below the same power or function would be contracted with
    /// each other inside it. Its ports are the ports of its argument, so the
    /// contraction would act on the argument instead of on the result.
    #[error(
        "cannot contract two ports below the same power or function with each other: \
         the contraction would apply to its argument, not to its result"
    )]
    PortsBelowNonlinearOp,
}

impl<K: Debug, FK: Debug, Aind: AbsInd> NetworkGraph<K, FK, Aind> {
    fn match_slots(
        _self_flow: Flow,
        self_data: EdgeData<&NetworkEdge<Aind>>,
        _other_flow: Flow,
        other_data: EdgeData<&NetworkEdge<Aind>>,
    ) -> bool {
        match (self_data.data, other_data.data) {
            (NetworkEdge::Slot(s), NetworkEdge::Slot(o)) => s.matches(o),
            _ => false,
        }
    }

    fn keep_first_edge(
        self_flow: Flow,
        self_data: EdgeData<NetworkEdge<Aind>>,
        _other_flow: Flow,
        _other_data: EdgeData<NetworkEdge<Aind>>,
    ) -> (Flow, EdgeData<NetworkEdge<Aind>>) {
        (self_flow, self_data)
    }

    fn sew_internal_tensor_slots(&mut self) {
        self.graph
            .sew(Self::match_slots, Self::keep_first_edge)
            .expect("sewing internal tensor slots should only connect dangling slot edges");
    }

    pub(crate) fn replace_node_deleting_self_loop_slots(
        &mut self,
        node: NodeIndex,
        node_data: NetworkNode<K, FK, Aind>,
    ) {
        let mut traced_slots: SuBitGraph = self.graph.empty_subgraph();
        for hedge in self.graph.iter_crown(node) {
            if self.graph[[&hedge]].is_slot() && self.graph.is_self_loop(hedge) {
                traced_slots.add(hedge);
            }
        }

        self.graph[node] = node_data;
        self.invalidate_logical_layout(node);
        self.delete(&traced_slots);
    }

    pub(crate) fn replace_node_ignoring_self_loop_slots(
        &mut self,
        node: NodeIndex,
        node_data: NetworkNode<K, FK, Aind>,
        ignored: &mut SuBitGraph,
    ) {
        for hedge in self.graph.iter_crown(node) {
            if self.graph[[&hedge]].is_slot() && self.graph.is_self_loop(hedge) {
                ignored.add(hedge);
            }
        }

        self.graph[node] = node_data;
        self.invalidate_logical_layout(node);
    }

    /// Reconcile component axes using their established source storage order.
    /// Internal edges share one payload for dual endpoints, so labels on the
    /// sewn edge cannot identify each original component axis independently.
    pub(crate) fn set_tensor_slot_order(
        &mut self,
        node: NodeIndex,
        source: &[LibrarySlot<Aind>],
        target: &[LibrarySlot<Aind>],
    ) -> Result<(), StructureError> {
        let mut hedges = self
            .graph
            .iter_crown(node)
            .filter(|hedge| matches!(self.graph[[hedge]], NetworkEdge::Slot(_)))
            .collect::<Vec<_>>();
        hedges.sort_by_key(|hedge| self.slot_order[hedge.0]);
        if hedges.len() != source.len()
            || source.len() != target.len()
            || target.len() > usize::from(u8::MAX) + 1
        {
            return Err(StructureError::InvalidIndexPermutation(
                "mapped occurrence has a different rank".into(),
            ));
        }
        let mut available = source.iter().copied().zip(hedges).collect::<Vec<_>>();
        let mut order = Vec::with_capacity(target.len());
        for slot in target {
            let Some(position) = available.iter().position(|(source, _)| source == slot) else {
                return Err(StructureError::InvalidIndexPermutation(
                    "mapped occurrence changed its ports".into(),
                ));
            };
            order.push(available.remove(position).1);
        }
        for (position, hedge) in order.into_iter().enumerate() {
            self.slot_order[hedge.0] = position as u8;
        }
        Ok(())
    }

    /// Point a store-backed leaf's ports at the axes of its stored payload.
    ///
    /// A merged result leaf keeps the surviving hedges of its sources, whose
    /// ordinals still index the consumed tensors. Contracted self-loop hedges
    /// awaiting deletion have no stored axis. Library keys and scalars keep
    /// their ordinals.
    pub(crate) fn set_stored_leaf_order<Store>(
        &mut self,
        node: NodeIndex,
        store: &Store,
        ignored: Option<&SuBitGraph>,
    ) -> Result<(), StructureError>
    where
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure,
        <<Store::Tensor as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        let tensor = match &self.graph[node] {
            NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)) => *index,
            NetworkNode::Leaf(NetworkLeaf::ScaledTensor(term)) => term.tensor,
            NetworkNode::Leaf(NetworkLeaf::TensorSum(indices)) => match indices.first() {
                Some(index) => *index,
                None => return Ok(()),
            },
            NetworkNode::Leaf(NetworkLeaf::ScaledTensorSum(terms)) => match terms.first() {
                Some(term) => term.tensor,
                None => return Ok(()),
            },
            _ => return Ok(()),
        };
        let mut ports = self
            .graph
            .iter_crown(node)
            .filter(|hedge| {
                ignored.is_none_or(|ignored| !ignored.includes(hedge))
                    && matches!(self.graph[[hedge]], NetworkEdge::Slot(_))
            })
            .collect::<Vec<_>>();
        let storage = store.tensor(tensor).structure().external_structure_iter();
        let mut assignments = Vec::new();
        for (position, stored) in storage.map(|slot| slot.to_lib()).enumerate() {
            // A sewn edge may carry its opposite endpoint's dual descriptor.
            let port = ports
                .iter()
                .position(|hedge| {
                    matches!(self.graph[[hedge]], NetworkEdge::Slot(slot)
                        if slot == stored || slot.matches(&stored))
                })
                .ok_or_else(|| {
                    StructureError::InvalidIndexPermutation(
                        "stored tensor axis has no graph port".into(),
                    )
                })?;
            let position = u8::try_from(position).map_err(|_| {
                StructureError::InvalidIndexPermutation("tensor rank exceeds u8 storage".into())
            })?;
            assignments.push((ports.swap_remove(port), position));
        }
        if !ports.is_empty() {
            return Err(StructureError::InvalidIndexPermutation(
                "surviving graph port has no stored tensor axis".into(),
            ));
        }
        for (hedge, position) in assignments {
            self.slot_order[hedge.0] = position;
        }
        Ok(())
    }

    /// Carry the inference owner's source layout through stored hedge positions.
    /// Self-loop sewing can replace dual endpoint labels with one edge payload;
    /// the per-hedge storage ordinal still identifies each original occurrence.
    pub fn set_logical_layout(
        &mut self,
        node: NodeIndex,
        layout: &CanonicalLayout,
    ) -> Result<(), StructureError> {
        let mut hedges = self
            .graph
            .iter_crown(node)
            .filter(|hedge| matches!(self.graph[[hedge]], NetworkEdge::Slot(_)))
            .collect::<Vec<_>>();
        hedges.sort_by_key(|hedge| self.slot_order[hedge.0]);
        if layout.order() != hedges.len() {
            return Err(StructureError::WrongNumberOfArguments(
                layout.order(),
                hedges.len(),
            ));
        }
        if hedges
            .iter()
            .enumerate()
            .any(|(position, hedge)| usize::from(self.slot_order[hedge.0]) != position)
        {
            return Err(StructureError::InvalidIndexPermutation(
                "storage positions are not a complete tensor interface".into(),
            ));
        }
        if hedges.len() > usize::from(u8::MAX) + 1 {
            return Err(StructureError::InvalidIndexPermutation(
                "logical port order exceeds u8 storage".into(),
            ));
        }
        for (position, hedge) in layout.canonical_to_logical(&hedges).into_iter().enumerate() {
            self.logical_slot_order[hedge.0] = Some(position as u8);
        }
        Ok(())
    }

    /// Read a structural leaf's established logical interface. Bound ports are
    /// omitted because they no longer contribute an external slot.
    pub fn logical_slots(&self, node: NodeIndex) -> Result<Vec<LibrarySlot<Aind>>, StructureError> {
        Ok(self
            .logical_port_hedges(node)?
            .into_iter()
            .filter_map(|hedge| match self.graph[[&hedge]] {
                NetworkEdge::Slot(slot) => Some(slot),
                _ => None,
            })
            .collect())
    }

    /// Storage positions in source logical order, including filled ports. This
    /// witness lets symbolic occurrence mappers reuse inference instead of
    /// rediscovering argument order in the expression.
    pub fn logical_port_order(&self, node: NodeIndex) -> Result<Vec<usize>, StructureError> {
        Ok(self
            .logical_port_hedges(node)?
            .into_iter()
            .map(|hedge| usize::from(self.slot_order[hedge.0]))
            .collect())
    }

    fn logical_port_hedges(&self, node: NodeIndex) -> Result<Vec<Hedge>, StructureError> {
        if !matches!(self.graph[node], NetworkNode::Leaf(_)) {
            return Err(StructureError::InvalidIndexPermutation(
                "logical layout requires a tensor leaf".into(),
            ));
        }
        let mut ports = Vec::new();
        for hedge in self.graph.iter_crown(node) {
            if !self.graph[[&hedge]].is_head() {
                let position = self.logical_slot_order[hedge.0].ok_or_else(|| {
                    StructureError::InvalidIndexPermutation(
                        "component result has no established logical layout".into(),
                    )
                })?;
                ports.push((position, hedge));
            }
        }
        ports.sort_by_key(|(position, _)| *position);
        if ports.windows(2).any(|pair| pair[0].0 == pair[1].0) {
            return Err(StructureError::InvalidIndexPermutation(
                "logical positions do not identify distinct tensor ports".into(),
            ));
        }
        Ok(ports.into_iter().map(|(_, hedge)| hedge).collect())
    }

    /// Partition the supplied occurrences by existing slot edges. Expression
    /// heads and compact port bindings are not contractions; scalar and foreign
    /// disconnected leaves therefore remain independent components.
    pub fn slot_components(
        &self,
        tree: &SimpleTraversalTree<linnet::tree::child_vec::ChildVecStore<()>>,
        roots: &[NodeIndex],
    ) -> Vec<Vec<NodeIndex>> {
        let mut owner = BTreeMap::new();
        let mut members = BTreeMap::new();
        for &root in roots {
            let nodes = tree
                .iter_preorder_tree_nodes(&self.graph, root)
                .collect::<Vec<_>>();
            for &node in &nodes {
                assert!(
                    owner.insert(node, root).is_none(),
                    "factor subtrees must be disjoint"
                );
            }
            members.insert(root, nodes);
        }
        let mut seen = BTreeSet::new();
        let mut components = Vec::new();
        for &start in roots {
            if !seen.insert(start) {
                continue;
            }
            let mut component = vec![start];
            let mut position = 0;
            while position < component.len() {
                for &node in &members[&component[position]] {
                    for hedge in self.graph.iter_crown(node) {
                        if self.graph[[&hedge]].is_slot() {
                            let neighbor = self.graph.node_id(self.graph.inv(hedge));
                            if let Some(&root) = owner.get(&neighbor)
                                && seen.insert(root)
                            {
                                component.push(root);
                            }
                        }
                    }
                }
                position += 1;
            }
            components.push(component);
        }
        components
    }

    /// Generic component execution knows the replacement's storage value, not
    /// its source logical layout. Never inherit unrelated leaf-local ordinals.
    pub(crate) fn invalidate_logical_layout(&mut self, node: NodeIndex) {
        for hedge in self.graph.iter_crown(node) {
            self.logical_slot_order[hedge.0] = None;
        }
    }

    pub fn slots(&self, nodeid: NodeIndex) -> Vec<LibrarySlot<Aind>> {
        self.slots_in_order(nodeid, &self.slot_order)
    }

    fn slots_in_order(&self, nodeid: NodeIndex, order: &[u8]) -> Vec<LibrarySlot<Aind>> {
        let mut slots = Vec::new();
        let mut ord = Vec::new();
        if let NetworkNode::Leaf(_) = &self.graph[nodeid] {
            for n in self.graph.iter_crown(nodeid) {
                if let NetworkEdge::Slot(s) = self.graph[[&n]] {
                    slots.push(s);
                    ord.push(order[n.0]);
                }
            }
        }

        let perm = Permutation::sort(&ord);
        perm.apply_slice_in_place(&mut slots);
        slots
    }

    pub fn state(&self) -> NetworkState {
        let dang = self.dangling_indices();
        if dang.is_empty() {
            NetworkState::Scalar
        } else if dang.iter().all(|a| a.rep.rep.is_self_dual()) {
            NetworkState::SelfDualTensor
        } else {
            NetworkState::Tensor
        }
    }

    pub fn sync_order(&mut self) {
        let _span = profile::span(Timer::SyncOrder);
        for (_, n, _) in self.graph.iter_nodes() {
            let slot_hedges = n
                .clone()
                .filter(|c| matches!(self.graph[[c]], NetworkEdge::Slot(_)))
                .collect::<Vec<_>>();
            if slot_hedges.iter().any(|h| self.slot_order[h.0] != 0) {
                continue;
            }

            let mut slots: BTreeMap<NetworkEdge<Aind>, Vec<Hedge>> = BTreeMap::new();
            for c in slot_hedges {
                slots
                    .entry(self.graph[self.graph[&c]])
                    .and_modify(|curr| curr.push(c))
                    .or_insert(vec![c]);
            }

            for (i, v) in slots.into_values().enumerate() {
                for h in v {
                    self.slot_order[h.0] = i as u8;
                }
            }
        }
    }

    pub fn inds(&self, nodeid: NodeIndex) -> Vec<Aind> {
        self.slots(nodeid)
            .into_iter()
            .map(|slot| slot.aind)
            .collect()
    }

    pub fn get_lib_data<
        S,
        LT: LibraryTensor + Clone,
        L: Library<S, Key = K, Value = Canonicalized<LT>>,
    >(
        &self,
        lib: &L,
        nodeid: NodeIndex,
    ) -> Result<LT::WithIndices, TensorNetworkError<K, FK>>
    where
        K: Display + Debug,
        FK: Display,
        LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        if let NetworkNode::Leaf(NetworkLeaf::LibraryKey { key, .. }) = &self.graph[nodeid] {
            let indices = self.inds(nodeid);
            let expected = key.layout().order();
            if indices.len() != expected {
                return Err(TensorNetworkError::LibraryIndexRankMismatch {
                    expected,
                    actual: indices.len(),
                });
            }
            // Slot order keeps each live label attached to the same canonical leaf axis. Map
            // those labels back to representation-grouped storage order before attaching them
            // to the library tensor; applying the pending transition recanonicalizes its data.
            let storage_indices = key.layout().canonical_to_representation(&indices);
            let libt = lib.get(key.canonical())?;
            let libt_with_indices = libt.canonical().with_indices(&storage_indices)?;
            Ok(libt_with_indices.apply())
        } else {
            Err(TensorNetworkError::Other(eyre::eyre!(
                "expected library key node while materializing library data, found {}",
                self.graph[nodeid]
            )))
        }
    }

    pub fn splice_descendents_of(&mut self, replacement: Self)
    where
        K: Clone + Debug,
    {
        let _span = profile::span(Timer::Splice);
        profile::bump(Counter::Splice, 1);
        // println!(
        //     "Joining \n{} with\n {}",
        //     self.dot_simple(),
        //     replacement.dot_simple()
        // );
        //
        self.logical_slot_order
            .extend(replacement.logical_slot_order);
        self.slot_order.extend(replacement.slot_order);
        self.graph
            .join_mut(
                replacement.graph,
                |sf, sd, of, od| {
                    let flow_match = sf == -of;
                    let desc_match = sd == od;
                    // if desc_match{

                    // println!("looking at {sd} vs {od}, flow_match: {flow_match},sf  {sf:?},of {of:?}, desc_match: {desc_match}");
                    // }
                    // if flow_match && desc_match {
                    // sd.data
                    // println!("Splicing");
                    // }
                    flow_match && desc_match
                },
                |sf, sd, _, _| (sf, sd),
            )
            .unwrap();
    }

    /// Moves the slot orders of `subgraph`'s half-edges to the end with the same
    /// swaps as [`HedgeGraph::delete_hedges`] and [`HedgeGraph::extract`] move the
    /// half-edges, and returns the first moved position.
    fn partition_slot_orders<S: SubSetLike>(&mut self, subgraph: &S) -> Hedge {
        let n_hedges = Hedge(self.slot_order.len());
        partition_with(
            self,
            Hedge(0),
            n_hedges,
            |_, h| !subgraph.includes(&h),
            |s, kept, moved| {
                s.slot_order.swap(kept.0, moved.0);
                s.logical_slot_order.swap(kept.0, moved.0);
            },
        )
    }

    pub fn extract<S: SubSetLike<Base = SuBitGraph>>(&mut self, subgraph: &S) -> Self
    where
        K: Clone + Display,
        FK: Clone + Display,
    {
        let _span = profile::span(Timer::GraphExtract);
        let left = self.partition_slot_orders(subgraph);
        let (extracted, _) = self
            .graph
            .extract(
                subgraph,
                |a| a.map(Clone::clone),
                |a| a,
                |a| a.clone(),
                |a| a,
            )
            .expect(SETTLED);

        let slot_order = self.slot_order.split_off(left.0);
        let logical_slot_order = self.logical_slot_order.split_off(left.0);

        Self {
            slot_order,
            logical_slot_order,
            graph: extracted,
        }
    }

    /// Close tensor boundaries before materializing the arms of a tensor sum.
    ///
    /// This is finite tensor execution preparation, not symbolic parsing: callers
    /// returning a factorized graph numerator must not apply this transformation.
    /// Only ready tensor leaves and sum boundaries with self-dual slots qualify.
    /// Each move consumes all of that leaf's free slots and strictly reduces the
    /// existing sum's rank; it never copies a sum, scalar spectator, power, or
    /// function. Compatible leaves of disjoint outermost Sums move in one wave,
    /// sharing tensor storage through the original references. Return the number
    /// of moved leaves.
    pub fn contract_ready_sum_boundaries(&mut self) -> usize
    where
        K: Clone + Display,
        FK: Clone + Display,
    {
        self.merge_ops();
        let mut contractions = 0;
        loop {
            let tree: SimpleTraversalTree<ChildVecStore<()>> = self.expr_tree().cast();
            let root = self.graph.node_id(self.head());
            let mut selected_sums = BTreeSet::new();
            let mut targets = Vec::new();
            for node in tree.iter_preorder_tree_nodes(&self.graph, root) {
                if !matches!(self.graph[node], NetworkNode::Op(NetworkOp::Product))
                    || tree
                        .ancestor_iter_node(node, self.graph.as_ref())
                        .any(|ancestor| selected_sums.contains(&ancestor))
                {
                    continue;
                }
                for (tensors, sum) in self.ready_sum_boundaries(node, &tree) {
                    selected_sums.insert(sum);
                    targets.push((tensors, sum));
                }
            }
            if targets.is_empty() {
                return contractions;
            }

            let mut additions = Vec::new();
            let mut head_connections = Vec::new();
            let mut slot_connections = Vec::new();
            let mut removed = Vec::new();
            for (tensors, sum) in targets {
                contractions += tensors.len();
                let mut builder = NetworkGraphBuilder::new();
                let product = builder.add_node(NetworkNode::Op(NetworkOp::Product));
                let mut slot_order = Vec::new();
                let mut logical_slot_order = Vec::new();
                let output = Hedge(slot_order.len());
                builder.add_external_edge(product, NetworkEdge::Head, true, Flow::Source);
                slot_order.push(0);
                logical_slot_order.push(Some(0));
                let input = Hedge(slot_order.len());
                builder.add_external_edge(product, NetworkEdge::Head, true, Flow::Sink);
                slot_order.push(0);
                logical_slot_order.push(Some(0));
                let mut closing_slots = BTreeMap::new();

                // The leaves all meet this Sum exclusively. Copy only their
                // crowns and expression heads into a small Product wrapper,
                // retaining traced loops and references to their stored data.
                for tensor in tensors {
                    let copy = builder.add_node(self.graph[tensor].clone());
                    for hedge in self.graph.iter_crown(tensor) {
                        let other = self.graph.inv(hedge);
                        removed.extend([hedge, other]);
                        let data = self.graph.get_edge_data_full(hedge);
                        if data.data.is_head() {
                            let (source, sink, source_hedge, sink_hedge) =
                                if self.graph.flow(hedge) == Flow::Source {
                                    (copy, product, hedge, other)
                                } else {
                                    (product, copy, other, hedge)
                                };
                            builder.add_edge(source, sink, *data.data, data.orientation);
                            slot_order.extend([
                                self.slot_order[source_hedge.0],
                                self.slot_order[sink_hedge.0],
                            ]);
                            logical_slot_order.extend([
                                self.logical_slot_order[source_hedge.0],
                                self.logical_slot_order[sink_hedge.0],
                            ]);
                        } else if self.graph.node_id(other) == tensor {
                            if self.graph.flow(hedge) == Flow::Source {
                                builder.add_edge(copy, copy, *data.data, data.orientation);
                                slot_order
                                    .extend([self.slot_order[hedge.0], self.slot_order[other.0]]);
                                logical_slot_order.extend([
                                    self.logical_slot_order[hedge.0],
                                    self.logical_slot_order[other.0],
                                ]);
                            }
                        } else {
                            let NetworkEdge::Slot(slot) = *data.data else {
                                unreachable!("a tensor crown contains only heads and slots");
                            };
                            assert!(
                                closing_slots
                                    .insert(slot, Hedge(slot_order.len()))
                                    .is_none(),
                                "each consumed Sum boundary slot has one closing leaf",
                            );
                            builder.add_external_edge(
                                copy,
                                *data.data,
                                data.orientation,
                                self.graph.flow(hedge),
                            );
                            slot_order.push(self.slot_order[hedge.0]);
                            logical_slot_order.push(self.logical_slot_order[hedge.0]);
                        }
                    }
                }
                assert!(
                    !closing_slots.is_empty(),
                    "closing a Sum strictly lowers its rank"
                );
                let closing = Self {
                    graph: builder.build(),
                    slot_order,
                    logical_slot_order,
                };
                let arms: BTreeMap<_, _> = tree
                    .iter_children(sum, &self.graph)
                    .enumerate()
                    .map(|(index, arm)| (arm, index))
                    .collect();
                assert!(!arms.is_empty(), "sum has an arm");
                let mut inputs = vec![BTreeMap::new(); arms.len()];
                for hedge in self.graph.iter_crown(sum) {
                    let NetworkEdge::Slot(slot) = self.graph[[&hedge]] else {
                        continue;
                    };
                    if !closing_slots.contains_key(&slot) {
                        continue;
                    }
                    let other = self.graph.inv(hedge);
                    if let Some(arm) = tree
                        .ancestor_iter_node(self.graph.node_id(other), self.graph.as_ref())
                        .take_while(|ancestor| *ancestor != sum)
                        .find_map(|ancestor| arms.get(&ancestor))
                    {
                        assert!(inputs[*arm].insert(slot, (hedge, other)).is_none());
                        removed.push(hedge);
                    }
                }
                for (arm, index) in arms {
                    // Splitting an input leaves both original head endpoints
                    // available: the Sum keeps its shell and the arm keeps its
                    // expression root. Neither native arm is extracted or copied.
                    let arm_head = tree.root_hedge(arm);
                    head_connections.push((self.graph.inv(arm_head), arm_head, output, input));
                    assert_eq!(
                        inputs[index].len(),
                        closing_slots.len(),
                        "every arm has exactly the complete consumed Sum boundary",
                    );
                    slot_connections.push(
                        closing_slots
                            .iter()
                            .map(|(slot, copied)| {
                                let (sum_slot, arm_slot) = inputs[index][slot];
                                (sum_slot, arm_slot, *copied)
                            })
                            .collect::<Vec<_>>(),
                    );
                    additions.push(closing.clone());
                }
            }

            // Rewire only certified Sum inputs and closing leaves. In particular,
            // spinor and other non-self-dual spectator contractions keep their
            // incidence. Original Sum outputs can be sinks when an outside factor
            // was joined first; keeping their exact residual seam also preserves
            // their flow and slot order, independently of operand ordering.
            let shifts = self.append_disconnected_many_mut(additions).unwrap();
            for (((sum_head, arm_head, output, input), slots), shift) in head_connections
                .into_iter()
                .zip(slot_connections)
                .zip(shifts)
            {
                let data = self.graph.get_edge_data_full(sum_head).map(|data| *data);
                self.graph.split_edge(sum_head, data).unwrap();
                self.connect_identities(sum_head, output + shift);
                self.connect_identities(arm_head, input + shift);
                for (sum_slot, arm_slot, copied) in slots {
                    let data = self.graph.get_edge_data_full(sum_slot).map(|data| *data);
                    self.graph.split_edge(sum_slot, data).unwrap();
                    // Match product assembly's first-operand convention: the
                    // closing leaf supplies its descriptor, flow and orientation.
                    self.connect_identities(copied + shift, arm_slot);
                }
            }
            // The original Sum head remains the single Product input replacing
            // it and its closing leaves. Delete both old leaf/parent head halves
            // and the consumed Sum slot halves together, after every stable-id
            // connection is complete. The rest of the Sum boundary is untouched.
            let mut redundant: SuBitGraph = self.graph.empty_subgraph();
            for hedge in removed {
                redundant.add(hedge);
            }
            self.delete(&redundant);
            // Make closing leaves available alongside each intact arm's factors
            // before it could become a large open tensor, with one global merge
            // and traversal per wave rather than one extraction per arm or Sum.
            self.merge_ops();
        }
    }

    fn ready_sum_boundaries(
        &self,
        product: NodeIndex,
        tree: &SimpleTraversalTree<ChildVecStore<()>>,
    ) -> Vec<(Vec<NodeIndex>, NodeIndex)> {
        if !matches!(self.graph[product], NetworkNode::Op(NetworkOp::Product)) {
            return Vec::new();
        }
        let children: BTreeSet<_> = tree.iter_children(product, &self.graph).collect();
        let candidates: Vec<_> = children
            .iter()
            .filter_map(|tensor| {
                if !matches!(
                    self.graph[*tensor],
                    NetworkNode::Leaf(NetworkLeaf::LocalTensor(_) | NetworkLeaf::LibraryKey { .. })
                ) {
                    return None;
                }
                let boundary: Vec<_> = self
                    .graph
                    .iter_crown(*tensor)
                    .filter(|h| {
                        matches!(self.graph[[h]], NetworkEdge::Slot(_))
                            && (self.graph.inv(*h) == *h
                                || self.graph.node_id(self.graph.inv(*h)) != *tensor)
                    })
                    .collect();
                let first = boundary.first()?;
                let sum = self.graph.node_id(self.graph.inv(*first));
                (children.contains(&sum)
                    && matches!(self.graph[sum], NetworkNode::Op(NetworkOp::Sum))
                    && boundary.iter().all(|h| {
                        // Edge descriptors are shared by both endpoints. Splitting a
                        // dualizable edge would need endpoint variance restoration;
                        // self-dual slots can be rejoined without that extra data.
                        matches!(self.graph[[h]], NetworkEdge::Slot(slot) if slot.matches(&slot))
                            && self.graph.inv(*h) != *h
                            && self.graph.node_id(self.graph.inv(*h)) == sum
                    }))
                .then_some((*tensor, sum))
            })
            .collect();
        let mut by_sum: BTreeMap<_, Vec<_>> = BTreeMap::new();
        for (tensor, sum) in candidates {
            by_sum.entry(sum).or_default().push(tensor);
        }
        by_sum
            .into_iter()
            .filter_map(|(sum, tensors)| {
                let mut exposed_slots = BTreeSet::new();
                self.graph
                    .iter_crown(sum)
                    .all(|h| {
                        let NetworkEdge::Slot(slot) = self.graph[[&h]] else {
                            return true;
                        };
                        // A unique descriptor identifies each exposed endpoint; consumed
                        // inputs are routed by arm and residual flow/order stay in place.
                        slot.matches(&slot)
                            && ((self.graph.inv(h) != h
                                && tree
                                    .ancestor_iter_node(
                                        self.graph.node_id(self.graph.inv(h)),
                                        self.graph.as_ref(),
                                    )
                                    .any(|node| node == sum))
                                || exposed_slots.insert(slot))
                    })
                    .then_some((tensors, sum))
            })
            .collect()
    }

    pub fn find_all_ready_ops(&mut self) -> Vec<ReadyNetworkOp<K, FK, Aind>>
    where
        K: Clone + Display,
        FK: Clone + Display,
    {
        let tt: SimpleTraversalTree<ParentChildStore<()>> = self.expr_tree().cast();
        let head = self.head();
        let mut out = vec![];
        let root_node = self.graph.node_id(head);
        let involution = self.graph.as_ref().clone();

        for nid in tt.iter_preorder_tree_nodes(&involution, root_node) {
            if let NetworkNode::Op(op) = &self.graph[nid] {
                let mut leaves = Vec::new();
                let mut subgraph: SuBitGraph = self.graph.empty_subgraph();
                let ok = tt.iter_children(nid, &self.graph).all(|child| {
                    for h in self.graph.iter_crown(child) {
                        subgraph.add(h);
                    }
                    if let NetworkNode::Leaf(l) = &self.graph[child] {
                        leaves.push(l.clone());
                        true
                    } else {
                        false
                    }
                });
                if ok {
                    let op = op.clone();
                    let extracted = self.extract(&subgraph);

                    out.push((extracted, op, leaves))
                }
            }
        }
        out
    }
    pub fn extract_next_ready_op(&mut self) -> Option<(Self, NetworkOp<FK>)>
    where
        K: Clone + Display,
        FK: Clone + Display,
    {
        // build a traversal over *all* internal edges
        let tt: SimpleTraversalTree<ChildVecStore<()>> = self.expr_tree().cast();
        let head = self.head();
        let root_node = self.graph.node_id(head);

        // println!("//tree:\n{}", self.graph.dot(&tt.tree_subgraph));
        // println!(
        //     "//tree:\n{}",
        //     self.graph.dot(&tt.tree_subgraph(self.graph.as_ref()))
        // );
        // println!("tree{:#?}", tt);
        // println!(
        //     "tree{}",
        //     tt.debug_draw(|a| match a {
        //         TTRoot::Child(a) => a.to_string(),
        //         TTRoot::Root => "Root".into(),
        //         _ => "".into(),
        //     })
        // );
        // look for the first op node whose children are all leaves
        for nid in tt.iter_preorder_tree_nodes(&self.graph, root_node) {
            if let NetworkNode::Op(op) = &self.graph[nid] {
                let mut subgraph: SuBitGraph = self.graph.empty_subgraph();

                let mut all_leaves = true;
                let mut has_children = false;

                for h in self.graph.iter_crown(nid) {
                    subgraph.add(h);
                }
                // println!("{nid}");

                for child in tt.iter_children(nid, &self.graph) {
                    // println!("{child}");
                    has_children = true;
                    match &self.graph[child] {
                        NetworkNode::Leaf(_) => {}
                        _ => {
                            all_leaves = false;
                            break;
                        }
                    }
                    for h in self.graph.iter_crown(child) {
                        subgraph.add(h);
                    }
                }
                if all_leaves && has_children {
                    let op = op.clone();

                    // println!(
                    //     "Extracting the: {}",
                    //     self.dot_impl(|a| a.to_string(), |_| "None".to_string(), |a| a.to_string())
                    // );

                    // println!(
                    //     "Extracting the: {}",
                    //     self.dot_impl_of(
                    //         &subgraph,
                    //         |a| a.to_string(),
                    //         |_| "None".to_string(),
                    //         |a| a.to_string()
                    //     )
                    // );

                    self.graph.check().unwrap();

                    let extracted = self.extract(&subgraph);

                    extracted.graph.check().unwrap();

                    return Some((extracted, op));
                }
            }
        }
        None
    }

    pub fn extract_next_ready_ref_op(&mut self) -> Option<(Self, NetworkOp<FK>)>
    where
        K: Clone + Display,
        FK: Clone + Display,
    {
        let (subgraph, op) = {
            let ready = self.ready_operation_ref_in_expr_tree_order()?;
            let mut subgraph: SuBitGraph = self.graph.empty_subgraph();
            for &hedge in ready.hedges() {
                subgraph.add(hedge);
            }
            (subgraph, ready.op().clone())
        };

        self.graph.check().unwrap();
        let extracted = self.extract(&subgraph);
        extracted.graph.check().unwrap();

        Some((extracted, op))
    }

    pub fn ready_operation_ref_in_expr_tree_order(
        &self,
    ) -> Option<NetworkOperationRef<'_, K, FK, Aind>> {
        let tt: SimpleTraversalTree<ChildVecStore<()>> = self.expr_tree().cast();
        let root_node = self.graph.node_id(self.head());

        for nid in tt.iter_preorder_tree_nodes(&self.graph, root_node) {
            let NetworkNode::Op(op) = &self.graph[nid] else {
                continue;
            };

            let mut children = Vec::new();
            let mut all_leaves = true;
            for child in tt.iter_children(nid, &self.graph) {
                if matches!(&self.graph[child], NetworkNode::Leaf(_)) {
                    children.push(child);
                } else {
                    all_leaves = false;
                    break;
                }
            }

            if all_leaves && !children.is_empty() {
                let hedges = self.operation_hedges(nid, &children);
                return Some(NetworkOperationRef {
                    graph: self,
                    op_node: nid,
                    op,
                    children,
                    hedges,
                });
            }
        }

        None
    }

    pub fn cache_expr_tree_roots(&mut self) -> usize {
        let hidden: SuBitGraph = self.graph.empty_subgraph();
        self.cache_expr_tree_roots_ignoring(&hidden)
    }

    /// Caches the expression tree in the node anchors and returns how many
    /// changed: each node the tree visits is anchored at the half-edge leading to
    /// its parent, and the head node at the head.
    pub fn cache_expr_tree_roots_ignoring<S>(&mut self, hidden: &S) -> usize
    where
        S: SubSetLike<Base = SuBitGraph>,
    {
        let tt = self.expr_tree_ignoring(hidden);
        let head = self.head();
        let head_node = self.graph.node_id(head);
        let mut changed = 0;
        // Each visited node has one independent anchor, so any order will do.
        for node in tt.node_order() {
            let anchor = if node == head_node {
                head
            } else {
                tt.root_hedge(node)
            };
            if self.graph.node_store.anchor(node) != Some(anchor) {
                self.graph.node_store.set_anchor(node, Some(anchor));
                changed += 1;
            }
        }
        changed
    }

    pub fn cached_expr_children(&self, node: NodeIndex) -> Vec<NodeIndex> {
        let hidden: SuBitGraph = self.graph.empty_subgraph();
        self.cached_expr_children_ignoring(node, &hidden)
    }

    pub fn cached_expr_children_ignoring<S>(&self, node: NodeIndex, hidden: &S) -> Vec<NodeIndex>
    where
        S: SubSetLike<Base = SuBitGraph>,
    {
        let mut children = self
            .graph
            .iter_crown(node)
            .filter_map(|hedge| {
                if hidden.includes(&hedge) {
                    return None;
                }

                if self.graph[[&hedge]].is_slot() {
                    return None;
                }

                let other = self.graph.inv(hedge);
                if hidden.includes(&other) {
                    return None;
                }

                if other == hedge {
                    return None;
                }

                let other_node = self.graph.node_id(other);
                if other_node == node {
                    return None;
                }

                (self.graph.node_store.anchor(other_node) == Some(other)).then_some(other_node)
            })
            .collect::<Vec<_>>();

        children.sort();
        children.dedup();
        children
    }

    pub fn cached_expr_preorder_nodes(&self) -> Vec<NodeIndex> {
        let hidden: SuBitGraph = self.graph.empty_subgraph();
        self.cached_expr_preorder_nodes_ignoring(&hidden)
    }

    pub fn cached_expr_preorder_nodes_ignoring<S>(&self, hidden: &S) -> Vec<NodeIndex>
    where
        S: SubSetLike<Base = SuBitGraph>,
    {
        let root_node = self.graph.node_id(self.head());
        let mut stack = vec![root_node];
        let mut seen = BTreeSet::new();
        let mut nodes = Vec::new();

        while let Some(node) = stack.pop() {
            if !seen.insert(node) {
                continue;
            }

            nodes.push(node);
            let mut children = self.cached_expr_children_ignoring(node, hidden);
            children.reverse();
            stack.extend(children);
        }

        nodes
    }

    pub fn ready_operation_ref(&self) -> Option<NetworkOperationRef<'_, K, FK, Aind>> {
        let hidden: SuBitGraph = self.graph.empty_subgraph();
        self.ready_operation_ref_ignoring(&hidden)
    }

    pub fn ready_operation_ref_ignoring<S>(
        &self,
        hidden: &S,
    ) -> Option<NetworkOperationRef<'_, K, FK, Aind>>
    where
        S: SubSetLike<Base = SuBitGraph>,
    {
        for nid in self.cached_expr_preorder_nodes_ignoring(hidden) {
            let Some((op, children)) = self.ready_operation_parts_ignoring(nid, hidden) else {
                continue;
            };

            let hedges = self.operation_hedges_ignoring(nid, &children, hidden);
            return Some(NetworkOperationRef {
                graph: self,
                op_node: nid,
                op,
                children,
                hedges,
            });
        }

        None
    }

    pub fn ready_operation_refs(&self) -> Vec<NetworkOperationRef<'_, K, FK, Aind>> {
        let hidden: SuBitGraph = self.graph.empty_subgraph();
        self.ready_operation_refs_ignoring(&hidden)
    }

    /// Return owned ready operations from the cached expression tree.
    ///
    /// This is the execution fast path: it avoids building borrowed
    /// `NetworkOperationRef`s and then cloning their child and half-edge lists
    /// into owned operations before mutating the graph.
    pub fn ready_operations_from_tree_ignoring<S>(&self, hidden: &S) -> Vec<NetworkOperation<FK>>
    where
        S: SubSetLike<Base = SuBitGraph>,
        FK: Clone,
    {
        let mut ready = Vec::new();

        #[cfg(debug_assertions)]
        let mut used: SuBitGraph = self.graph.empty_subgraph();

        let cached_nodes = {
            let _span = profile::span(Timer::ExecuteReadyPreorder);
            self.cached_expr_preorder_nodes_ignoring(hidden)
        };

        for nid in cached_nodes {
            let parts = {
                let _span = profile::span(Timer::ExecuteReadyParts);
                self.ready_operation_parts_ignoring(nid, hidden)
            };
            let Some((op, children)) = parts else {
                continue;
            };

            let hedges = {
                let _span = profile::span(Timer::ExecuteReadySubgraph);
                self.operation_hedges_ignoring(nid, &children, hidden)
            };

            #[cfg(debug_assertions)]
            {
                for &hedge in &hedges {
                    debug_assert!(!used.includes(&hedge));
                    used.add(hedge);
                }
            }

            ready.push(NetworkOperation {
                op_node: nid,
                op: op.clone(),
                children,
                hedges,
            });
        }

        ready
    }

    /// Return ready operations from the cached expression tree without building a
    /// second disjointness filter. Each selected operation is an expression-tree
    /// node plus its cached tree children, so one traversal cannot select
    /// overlapping operation subgraphs. Debug builds assert that invariant.
    pub fn ready_operation_tree_refs_ignoring<S>(
        &self,
        hidden: &S,
    ) -> Vec<NetworkOperationRef<'_, K, FK, Aind>>
    where
        S: SubSetLike<Base = SuBitGraph>,
    {
        let mut ready = Vec::new();

        #[cfg(debug_assertions)]
        let mut used: SuBitGraph = self.graph.empty_subgraph();

        let cached_nodes = {
            let _span = profile::span(Timer::ExecuteReadyPreorder);
            self.cached_expr_preorder_nodes_ignoring(hidden)
        };

        for nid in cached_nodes {
            let parts = {
                let _span = profile::span(Timer::ExecuteReadyParts);
                self.ready_operation_parts_ignoring(nid, hidden)
            };
            let Some((op, children)) = parts else {
                continue;
            };

            let hedges = {
                let _span = profile::span(Timer::ExecuteReadySubgraph);
                self.operation_hedges_ignoring(nid, &children, hidden)
            };

            #[cfg(debug_assertions)]
            {
                for &hedge in &hedges {
                    debug_assert!(!used.includes(&hedge));
                    used.add(hedge);
                }
            }

            ready.push(NetworkOperationRef {
                graph: self,
                op_node: nid,
                op,
                children,
                hedges,
            });
        }

        ready
    }

    pub fn ready_operation_refs_ignoring<S>(
        &self,
        hidden: &S,
    ) -> Vec<NetworkOperationRef<'_, K, FK, Aind>>
    where
        S: SubSetLike<Base = SuBitGraph>,
    {
        let mut used: SuBitGraph = self.graph.empty_subgraph();
        let mut ready = Vec::new();

        let cached_nodes = {
            let _span = profile::span(Timer::ExecuteReadyPreorder);
            self.cached_expr_preorder_nodes_ignoring(hidden)
        };

        for nid in cached_nodes {
            let parts = {
                let _span = profile::span(Timer::ExecuteReadyParts);
                self.ready_operation_parts_ignoring(nid, hidden)
            };
            let Some((op, children)) = parts else {
                continue;
            };

            let hedges = {
                let _span = profile::span(Timer::ExecuteReadySubgraph);
                self.operation_hedges_ignoring(nid, &children, hidden)
            };
            let overlaps_used = {
                let _span = profile::span(Timer::ExecuteReadyIntersection);
                hedges.iter().any(|hedge| used.includes(hedge))
            };
            if overlaps_used {
                continue;
            }

            {
                let _span = profile::span(Timer::ExecuteReadyUnion);
                for &hedge in &hedges {
                    used.add(hedge);
                }
            }
            ready.push(NetworkOperationRef {
                graph: self,
                op_node: nid,
                op,
                children,
                hedges,
            });
        }

        ready
    }

    pub fn ready_operation_batch(&self) -> NetworkOperationBatchRef<'_, K, FK, Aind> {
        let hidden: SuBitGraph = self.graph.empty_subgraph();
        self.ready_operation_batch_ignoring(&hidden)
    }

    pub fn ready_operation_batch_ignoring<S>(
        &self,
        hidden: &S,
    ) -> NetworkOperationBatchRef<'_, K, FK, Aind>
    where
        S: SubSetLike<Base = SuBitGraph>,
    {
        let operations = self.ready_operation_refs_ignoring(hidden);
        let mut subgraph: SuBitGraph = self.graph.empty_subgraph();
        for op_ref in &operations {
            let _span = profile::span(Timer::ExecuteReadyUnion);
            for &hedge in op_ref.hedges() {
                subgraph.add(hedge);
            }
        }

        NetworkOperationBatchRef {
            operations,
            subgraph,
        }
    }

    fn ready_operation_parts_ignoring<'a, S>(
        &'a self,
        node: NodeIndex,
        hidden: &S,
    ) -> Option<(&'a NetworkOp<FK>, Vec<NodeIndex>)>
    where
        S: SubSetLike<Base = SuBitGraph>,
    {
        let NetworkNode::Op(op) = &self.graph[node] else {
            return None;
        };

        let children = self.cached_expr_children_ignoring(node, hidden);
        if children.is_empty()
            || children
                .iter()
                .any(|child| !matches!(&self.graph[*child], NetworkNode::Leaf(_)))
        {
            return None;
        }

        Some((op, children))
    }

    pub fn operation_readiness_diagnostics(&self) -> NetworkOperationReadiness {
        let hidden: SuBitGraph = self.graph.empty_subgraph();
        self.operation_readiness_diagnostics_ignoring(&hidden)
    }

    pub fn operation_readiness_diagnostics_ignoring<S>(
        &self,
        hidden: &S,
    ) -> NetworkOperationReadiness
    where
        S: SubSetLike<Base = SuBitGraph>,
    {
        let cached_expression_nodes = self.cached_expr_preorder_nodes_ignoring(hidden);
        let ready_operation_count = cached_expression_nodes
            .iter()
            .filter(|node| {
                self.ready_operation_parts_ignoring(**node, hidden)
                    .is_some()
            })
            .count();
        let ready_batch = self.ready_operation_batch_ignoring(hidden);

        NetworkOperationReadiness {
            node_count: self.graph.n_live(),
            hedge_count: self.graph.n_hedges(),
            hidden_hedge_count: hidden.n_included(),
            cached_expression_node_count: cached_expression_nodes.len(),
            ready_operation_count,
            batched_operation_count: ready_batch.len(),
            batched_subgraph_hedge_count: ready_batch.subgraph().n_included(),
        }
    }

    /// Sorted visible half-edges preserve the dense subset's traversal order
    /// while retaining only the operation's incidence, not a graph-sized mask.
    pub fn operation_hedges(&self, op_node: NodeIndex, children: &[NodeIndex]) -> Vec<Hedge> {
        let hidden: SuBitGraph = self.graph.empty_subgraph();
        self.operation_hedges_ignoring(op_node, children, &hidden)
    }

    pub fn operation_hedges_ignoring<S>(
        &self,
        op_node: NodeIndex,
        children: &[NodeIndex],
        hidden: &S,
    ) -> Vec<Hedge>
    where
        S: SubSetLike<Base = SuBitGraph>,
    {
        let mut hedges = std::iter::once(op_node)
            .chain(children.iter().copied())
            .flat_map(|node| self.graph.iter_crown(node))
            .filter(|hedge| !hidden.includes(hedge) && !hidden.includes(&self.graph.inv(*hedge)))
            .collect::<Vec<_>>();
        hedges.sort_unstable();
        hedges.dedup();
        hedges
    }

    pub fn sub_expression(&self, nid: NodeIndex) -> Result<SimpleTraversalTree, NetworkGraphError> {
        let include_hedge = self
            .graph
            .iter_crown(nid)
            .find(|i| matches!(self.graph[[i]], NetworkEdge::Head));

        let headgraph: SuBitGraph = self.graph.from_filter(|a| matches!(a, NetworkEdge::Head));

        if include_hedge.is_some() {
            Ok(SimpleTraversalTree::depth_first_traverse(
                &self.graph,
                &headgraph,
                &nid,
                include_hedge,
            )
            .unwrap())
        } else {
            Err(NetworkGraphError::NotHeadNode)
        }
    }
    pub fn one() -> Self {
        Self::mul_graph(0)
    }

    pub fn shift_scalars(&mut self, shift: usize) {
        let _span = profile::span(Timer::ShiftScalars);
        profile::bump(Counter::ShiftScalars, 1);
        self.map_scalar_refs(|scalar| scalar.map_index(|index| index + shift));
    }

    pub fn map_scalar_refs(&mut self, mut f: impl FnMut(ScalarRef) -> ScalarRef) {
        self.graph.iter_nodes_mut().for_each(|(_, _, d)| {
            if let NetworkNode::Leaf(leaf) = d {
                leaf.map_scalar_refs(&mut f);
            }
        });
        let bound = self
            .graph
            .iter_edges()
            .filter_map(|(_, edge, data)| {
                matches!(data.data, NetworkEdge::BoundPort { .. }).then_some(edge)
            })
            .collect::<Vec<_>>();
        for edge in bound {
            if let NetworkEdge::BoundPort { value, .. } = &mut self.graph[edge] {
                *value = f(*value);
            }
        }
    }

    pub fn shift_tensors(&mut self, shift: usize) {
        let _span = profile::span(Timer::ShiftTensors);
        profile::bump(Counter::ShiftTensors, 1);
        self.map_tensor_refs(|index| index + shift);
    }

    pub fn map_tensor_refs(&mut self, mut f: impl FnMut(usize) -> usize) {
        self.graph.iter_nodes_mut().for_each(|(_, _, d)| {
            if let NetworkNode::Leaf(leaf) = d {
                leaf.map_tensor_refs(&mut f);
            }
        });
    }

    /// Deletes `subgraph` and returns where the remaining half-edges and nodes
    /// went.
    pub fn delete<S: SubSetLike<Base = SuBitGraph>>(&mut self, subgraph: &S) -> Renumbering {
        let left = self.partition_slot_orders(subgraph);
        let renumbering = self.graph.delete_hedges(subgraph).expect(SETTLED);
        self.slot_order.truncate(left.0);
        self.logical_slot_order.truncate(left.0);
        debug_assert_eq!(self.slot_order.len(), self.graph.n_hedges());
        renumbering
    }

    /// Compacts identifications, deletes `sub` and returns the index `node`
    /// has afterwards; every network node keeps its head port.
    fn compact_identified(&mut self, node: NodeIndex, sub: &SuBitGraph) -> NodeIndex {
        let compacted = self.graph.compact();
        let deleted = self.delete(sub);
        (compacted.get(node))
            .and_then(|node| deleted.nodes.get(node))
            .expect("an identified network node keeps its head port")
    }

    /// Identifies `nodes`, deletes the self-edges this creates and compacts
    /// the graph. Pre-existing self-edges are kept.
    ///
    /// The returned index is valid after compaction; any other `NodeIndex`
    /// taken before this call is not.
    pub fn identify_nodes_without_self_edges(
        &mut self,
        nodes: &[NodeIndex],
        node_data: NetworkNode<K, FK, Aind>,
    ) -> NodeIndex {
        let _span = profile::span(Timer::IdentifyNodes);
        let (n, sub) = self
            .graph
            .identify_nodes_without_self_edges::<SuBitGraph>(nodes, node_data);
        self.invalidate_logical_layout(n);
        self.compact_identified(n, &sub)
    }

    pub fn identify_subgraph_nodes_without_deleting_self_edges(
        &mut self,
        hedges: &[Hedge],
        node_data: NetworkNode<K, FK, Aind>,
        ignored: &mut SuBitGraph,
    ) -> Option<NodeIndex> {
        let _span = profile::span(Timer::IdentifyNodes);
        debug_assert!(hedges.windows(2).all(|pair| pair[0] < pair[1]));
        let node = self.graph.identify_nodes_of_subgraph_marking_self_edges(
            hedges.iter().copied(),
            |hedge| hedges.binary_search(&hedge).is_ok(),
            node_data,
            ignored,
        )?;
        self.invalidate_logical_layout(node);
        Some(node)
    }

    /// Identifies `nodes` and marks the created self-edges and duplicate head
    /// edges in `ignored` without deleting them.
    ///
    /// Callers finish with [`Self::finish_deferred_node_identifications`].
    pub fn identify_nodes_marking_self_edges_and_duplicate_heads(
        &mut self,
        nodes: &[NodeIndex],
        node_data: NetworkNode<K, FK, Aind>,
        ignored: &mut SuBitGraph,
    ) {
        let _span = profile::span(Timer::IdentifyNodes);
        let (node, self_edges) = self
            .graph
            .identify_nodes_without_self_edges::<SuBitGraph>(nodes, node_data);
        self.invalidate_logical_layout(node);
        ignored.union_with(&self_edges);

        let mut seen_head_neighbors = BTreeSet::new();
        for hedge in self.graph.iter_crown(node) {
            if !self.graph[[&hedge]].is_head() {
                continue;
            }

            let other = self.graph.inv(hedge);
            if other == hedge {
                continue;
            }

            let other_node = self.graph.node_id(other);
            if !seen_head_neighbors.insert(other_node) {
                ignored.add(hedge);
                ignored.add(other);
            }
        }
    }

    /// Drops the nodes absorbed by deferred identifications and returns where
    /// every node went.
    ///
    /// This renumbers nodes: map a `NodeIndex` taken before through the
    /// returned remap. Half-edges keep their positions.
    pub fn finish_deferred_node_identifications(&mut self) -> NodeRemap {
        self.graph.compact()
    }

    pub fn dot(&self) -> String
    where
        K: Display,
        FK: Display,
    {
        self.graph.dot_impl(
            &self.graph.full_filter(),
            "",
            &|_| None,
            &|e| {
                if let NetworkEdge::Slot(s) = e {
                    Some(format!("label=\"{s}\""))
                } else {
                    None
                }
            },
            &|n| match n {
                NetworkNode::Leaf(l) => match l {
                    NetworkLeaf::LibraryKey { key, .. } => Some(format!("label= \"L{key}\"")),
                    NetworkLeaf::LocalTensor(l) => Some(format!("label = \"T{l}\"")),
                    NetworkLeaf::TensorSum(terms) => Some(format!("label = \"TS{}\"", terms.len())),
                    NetworkLeaf::ScaledTensor(term) => Some(match term.scale {
                        Some(scalar) => {
                            format!("label = \"TT{}*S{}\"", term.tensor, scalar.display_label())
                        }
                        None => format!("label = \"TT{}\"", term.tensor),
                    }),
                    NetworkLeaf::ScaledTensorSum(terms) => {
                        Some(format!("label = \"TTS{}\"", terms.len()))
                    }
                    NetworkLeaf::Scalar(s) => Some(format!("label = \"S{}\"", s.display_label())),
                },
                NetworkNode::Op(o) => Some(format!("label = \"{o}\"")),
            },
        )
    }

    pub fn dot_impl(
        &self,
        scalar_disp: impl Fn(usize) -> String,
        library_disp: impl Fn(&K) -> String,
        tensor_disp: impl Fn(usize) -> String,
        function_disp: impl Fn(&FK) -> String,
    ) -> String
// where
        // K: Display,
    {
        self.graph.dot_impl(
            &self.graph.full_filter(),
            // Base62 labels may start with a digit; DOT otherwise splits `1H`
            // into a numeric value and a spurious node named `H`.
            format!("tree = \"{}\"", self.expression_subgraph().string_label()),
            &|_| None,
            &|e| {
                if let NetworkEdge::Slot(s) = e {
                    // #[cfg(feature = "symbolica")]
                    // {
                    //     use symbolica::atom::AtomCore;

                    //     use crate::shadowing::symbolica_utils::SpensoPrintSettings;

                    //     Some(format!(
                    //         "label=\"{s}={}\"",
                    //         s.to_atom()
                    //             .render().with(&SpensoPrintSettings::compact().nice_symbolica())
                    //     ))
                    // }
                    // #[cfg(not(feature = "symbolica"))]
                    Some(format!("label=\"{s}\""))
                } else {
                    None
                }
            },
            &|n| match n {
                NetworkNode::Leaf(l) => match l {
                    NetworkLeaf::LibraryKey { key, .. } => {
                        Some(format!("label= \"L:{}\"", library_disp(key.canonical())))
                    }
                    NetworkLeaf::LocalTensor(l) => {
                        Some(format!("label = \"T:{}\"", tensor_disp(*l)))
                    }
                    NetworkLeaf::TensorSum(terms) => {
                        Some(format!("label = \"TS:{}\"", terms.len()))
                    }
                    NetworkLeaf::ScaledTensor(term) => Some(match term.scale {
                        Some(scalar) => {
                            let scalar = scalar.display_with(&scalar_disp);
                            format!("label = \"TT:{}*{}\"", tensor_disp(term.tensor), scalar)
                        }
                        None => format!("label = \"TT:{}\"", tensor_disp(term.tensor)),
                    }),
                    NetworkLeaf::ScaledTensorSum(terms) => {
                        Some(format!("label = \"TTS:{}\"", terms.len()))
                    }
                    NetworkLeaf::Scalar(s) => {
                        let scalar = s.display_with(&scalar_disp);
                        Some(format!("label = \"S:{}\"", scalar))
                    }
                },
                NetworkNode::Op(o) => {
                    Some(format!("label = \"{}\"", o.display_with(&function_disp)))
                }
            },
        )
    }
    pub fn dot_impl_of<S: SubGraphLike>(
        &self,
        subgraph: &S,
        scalar_disp: impl Fn(usize) -> String,
        library_disp: impl Fn(&K) -> String,
        tensor_disp: impl Fn(usize) -> String,
        function_disp: impl Fn(&FK) -> String,
    ) -> String
// where
        // K: Display,
    {
        self.graph.dot_impl(
            subgraph,
            "",
            &|_| None,
            &|e| {
                if let NetworkEdge::Slot(s) = e {
                    Some(format!("label=\"{s}\""))
                } else {
                    None
                }
            },
            &|n| match n {
                NetworkNode::Leaf(l) => match l {
                    NetworkLeaf::LibraryKey { key, .. } => {
                        Some(format!("label= \"L:{}\"", library_disp(key.canonical())))
                    }
                    NetworkLeaf::LocalTensor(l) => {
                        Some(format!("label = \"T:{}\"", tensor_disp(*l)))
                    }
                    NetworkLeaf::TensorSum(terms) => {
                        Some(format!("label = \"TS:{}\"", terms.len()))
                    }
                    NetworkLeaf::ScaledTensor(term) => Some(match term.scale {
                        Some(scalar) => {
                            let scalar = scalar.display_with(&scalar_disp);
                            format!("label = \"TT:{}*{}\"", tensor_disp(term.tensor), scalar)
                        }
                        None => format!("label = \"TT:{}\"", tensor_disp(term.tensor)),
                    }),
                    NetworkLeaf::ScaledTensorSum(terms) => {
                        Some(format!("label = \"TTS:{}\"", terms.len()))
                    }
                    NetworkLeaf::Scalar(s) => {
                        let scalar = s.display_with(&scalar_disp);
                        Some(format!("label = \"S:{}\"", scalar))
                    }
                },
                NetworkNode::Op(o) => {
                    Some(format!("label = \"{}\"", o.display_with(&function_disp)))
                }
            },
        )
    }

    pub fn dot_simple(&self) -> String
// where
        // K: Display,
    {
        self.dot_impl(
            |i| i.to_string(),
            |_| "".into(),
            |i| i.to_string(),
            |_| "".into(),
        )
    }

    pub fn zero() -> Self {
        Self::add_graph(0, &[])
    }

    fn head_builder(
        node: NetworkNode<K, FK, Aind>,
    ) -> (NetworkGraphBuilder<K, FK, Aind>, NodeIndex) {
        let mut graph = HedgeGraphBuilder::new();
        let head = graph.add_node(node);
        graph.add_external_edge(head, NetworkEdge::Head, true, Flow::Source);
        (graph, head)
    }

    pub fn neg_graph() -> Self {
        let (mut graph, head) = Self::head_builder(NetworkNode::Op(NetworkOp::Neg));
        graph.add_external_edge(head, NetworkEdge::Head, true, Flow::Sink);
        graph.into()
    }

    pub fn pow_graph(pow: i8, slots: &[LibrarySlot<Aind>]) -> Self {
        let (mut graph, head) = Self::head_builder(NetworkNode::Op(NetworkOp::Power(pow)));
        graph.add_external_edge(head, NetworkEdge::Head, true, Flow::Sink);
        if pow % 2 == 0 {
            for s in slots {
                let orientation = s.rep_name().orientation();
                graph.add_external_edge(head, NetworkEdge::Slot(*s), orientation, Flow::Sink);
            }
        }
        graph.into()
    }

    pub fn fun_graph(key: FK) -> Self {
        let (mut graph, head) = Self::head_builder(NetworkNode::Op(NetworkOp::Function(key)));
        graph.add_external_edge(head, NetworkEdge::Head, true, Flow::Sink);
        graph.into()
    }

    pub fn mul_graph(n: usize) -> Self {
        let (mut graph, head) = Self::head_builder(NetworkNode::Op(NetworkOp::Product));
        for _ in 0..n {
            graph.add_external_edge(head, NetworkEdge::Head, true, Flow::Sink);
        }

        graph.into()
    }

    pub fn add_graph(n: usize, slots: &[LibrarySlot<Aind>]) -> Self {
        let (mut graph, head) = Self::head_builder(NetworkNode::Op(NetworkOp::Sum));
        for _ in 0..n {
            graph.add_external_edge(head, NetworkEdge::Head, true, Flow::Sink);
        }

        for s in slots {
            let orientation = s.rep_name().orientation();
            graph.add_external_edge(head, NetworkEdge::Slot(*s), orientation, Flow::Source);
            for _ in 0..n {
                graph.add_external_edge(head, NetworkEdge::Slot(*s), orientation, Flow::Sink);
            }
        }

        graph.into()
    }

    pub fn scalar(pos: usize) -> Self {
        let mut graph = HedgeGraphBuilder::new();

        let head = graph.add_node(NetworkNode::Leaf(NetworkLeaf::Scalar(pos.into())));
        graph.add_external_edge(head, NetworkEdge::Head, true, Flow::Source);

        graph.into()
    }

    pub fn key(key: Canonicalized<K>) -> Self
    where
        K: TensorStructure,
        K::Slot: IsAbstractSlot<Aind = Aind>,
    {
        let slots = key
            .canonical()
            .external_structure_iter()
            .map(|a| a.to_lib())
            .collect::<Vec<_>>();

        let layout = key.layout().clone();
        let (mut graph, head) =
            Self::head_builder(NetworkNode::Leaf(NetworkLeaf::library_key(key)));

        for lib in &slots {
            let orientation = lib.rep_name().orientation();
            graph.add_external_edge(head, NetworkEdge::Slot(*lib), orientation, Flow::Source);
        }
        let mut graph = Self::from(graph);
        graph
            .set_tensor_slot_order(head, &slots, &slots)
            .expect("tensor slots must match their new graph crown");
        graph
            .set_logical_layout(head, &layout)
            .expect("key layout matches its slots");
        graph.sew_internal_tensor_slots();
        graph
    }

    pub fn tensor<T: TensorStructure>(
        tensor: &T,
        node: NetworkLeaf<K, Aind>,
    ) -> NetworkGraph<K, FK, Aind>
    where
        T::Slot: IsAbstractSlot<Aind = Aind>,
    {
        let layout = match &node {
            NetworkLeaf::LibraryKey { key, .. } => Some(key.layout().clone()),
            _ => None,
        };
        let (mut graph, head) = Self::head_builder(NetworkNode::Leaf(node));
        let mut slots = Vec::new();

        for s in tensor.external_structure_iter() {
            let lib = s.to_lib();
            slots.push(lib);

            let orientation = lib.rep_name().orientation();
            graph.add_external_edge(head, NetworkEdge::Slot(lib), orientation, Flow::Source);
        }
        let mut graph = Self::from(graph);
        graph
            .set_tensor_slot_order(head, &slots, &slots)
            .expect("tensor slots must match their new graph crown");
        // A mismatched library key remains the materialization owner's error.
        // Its layout cannot describe this tensor's axes before that check.
        if let Some(layout) = layout.filter(|layout| layout.order() == slots.len()) {
            graph
                .set_logical_layout(head, &layout)
                .expect("tensor layout matches its slots");
        }
        graph.sew_internal_tensor_slots();
        graph
    }

    fn match_heads(
        self_flow: Flow,
        self_data: EdgeData<&NetworkEdge<Aind>>,
        other_flow: Flow,
        other_data: EdgeData<&NetworkEdge<Aind>>,
    ) -> bool {
        if let (NetworkEdge::Head, NetworkEdge::Head) = (self_data.data, other_data.data) {
            self_flow == -other_flow
        } else {
            false
        }
    }

    // fn match_indices(
    //     _sf: Flow,
    //     self_data: EdgeData<&NetworkEdge>,
    //     _of: Flow,
    //     other_data: EdgeData<&NetworkEdge>,
    // ) -> bool {
    //     if let (NetworkEdge::Slot(s), NetworkEdge::Slot(o)) = (self_data.data, other_data.data) {
    //         s.matches(o)
    //     } else {
    //         false
    //     }
    // }

    fn prod_match(
        self_flow: Flow,
        self_data: EdgeData<&NetworkEdge<Aind>>,
        other_flow: Flow,
        other_data: EdgeData<&NetworkEdge<Aind>>,
    ) -> bool {
        match (self_data.data, other_data.data) {
            (NetworkEdge::Head, NetworkEdge::Head) => self_flow == -other_flow,
            (NetworkEdge::Slot(s), NetworkEdge::Slot(o)) => s.matches(o),
            _ => false,
        }
    }

    fn add_match(
        sf: Flow,
        sd: EdgeData<&NetworkEdge<Aind>>,
        of: Flow,
        od: EdgeData<&NetworkEdge<Aind>>,
    ) -> bool {
        match (sd.data, od.data) {
            (NetworkEdge::Head, NetworkEdge::Head) => sf == -of,
            (NetworkEdge::Slot(s), NetworkEdge::Slot(o)) => s == o && sf == -of,
            _ => false,
        }
    }

    /// The slot half-edges through which a sum or an even power reads the ports
    /// of its operands.
    ///
    /// Such an input repeats the slot of the port it is joined to, unlike the
    /// two ends of a contraction, which carry dual slots. An output of a sum is
    /// not an input, also where a contraction made it the sink of its edge. The
    /// unpaired inputs of an operator without operands are not included.
    ///
    /// # Examples
    ///
    /// ```
    /// use linnet::half_edge::subgraph::{Inclusion, SubSetLike};
    /// use spenso::network::graph::{NetworkGraph, NetworkLeaf};
    /// use spenso::structure::representation::{Minkowski, RepName};
    /// use spenso::structure::{Canonicalized, OrderedStructure};
    ///
    /// let tensor = |id| {
    ///     let slots = [Minkowski {}.new_slot(4, 1)];
    ///     NetworkGraph::<i8>::tensor(
    ///         &Canonicalized::<OrderedStructure>::from_iter(slots).into_canonical(),
    ///         NetworkLeaf::LocalTensor(id),
    ///     )
    /// };
    /// let sum = tensor(0) + tensor(1);
    /// let inputs = sum.slot_inputs();
    /// // One input per operand; the free slot of the sum is its output.
    /// assert_eq!(inputs.n_included(), 2);
    /// let root = sum.graph.node_id(sum.head());
    /// assert!(inputs.included_iter().all(|input| sum.graph.node_id(input) == root));
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if the graph has no head.
    pub fn slot_inputs(&self) -> SuBitGraph {
        let parents = self.expression_parents();
        let mut inputs: SuBitGraph = self.graph.empty_subgraph();
        for (node, crown, data) in self.graph.iter_nodes() {
            if !data.is_op() {
                continue;
            }
            for hedge in crown {
                let port = self.graph.node_id(self.graph.inv(hedge));
                if self.graph[[&hedge]].is_slot()
                    && self.graph.flow(hedge) == Flow::Sink
                    && Self::ancestors(port, &parents).any(|above| above == node)
                {
                    inputs.add(hedge);
                }
            }
        }
        inputs
    }

    /// The slot every half-edge itself owns, or `None` for a head.
    ///
    /// An edge stores one slot for both of its half-edges:
    ///
    /// - A contraction stores the slot of its source half-edge. Its sink owns
    ///   the dual slot, which is the same for a self-dual representation.
    /// - An operand port joined to an input of a sum or of an even power (see
    ///   [`Self::slot_inputs`]) stores the slot both ends share.
    /// - An unpaired half-edge, free or bound to a value, owns the stored slot.
    ///   [`Self::extract`] copies the slot of an edge it cuts to both halves, so
    ///   read the slots of the whole graph instead.
    ///
    /// # Examples
    ///
    /// ```
    /// use spenso::network::graph::{NetworkGraph, NetworkLeaf};
    /// use spenso::structure::representation::{Lorentz, RepName};
    /// use spenso::structure::slot::{DualSlotTo, IsAbstractSlot};
    /// use spenso::structure::{Canonicalized, OrderedStructure};
    ///
    /// let upper = Lorentz {}.new_slot(4, 1).to_lib();
    /// let vector = |id, slot| {
    ///     NetworkGraph::<i8>::tensor(
    ///         &Canonicalized::<OrderedStructure>::from_iter([slot]).into_canonical(),
    ///         NetworkLeaf::LocalTensor(id),
    ///     )
    /// };
    /// let contraction = vector(0, upper) * vector(1, upper.dual());
    /// let slots: Vec<_> = contraction
    ///     .hedge_slots()
    ///     .into_iter()
    ///     .filter_map(|(_, slot)| slot)
    ///     .collect();
    /// assert_eq!(slots, [upper, upper.dual()]);
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if the graph has no head.
    pub fn hedge_slots(&self) -> HedgeVec<Option<LibrarySlot<Aind>>> {
        let inputs = self.slot_inputs();
        self.graph
            .new_hedgevec(|hedge, _| match self.graph[[&hedge]] {
                NetworkEdge::Head => None,
                NetworkEdge::Slot(slot)
                    if self.graph.inv(hedge) != hedge
                        && self.graph.flow(hedge) == Flow::Sink
                        && !inputs.includes(&hedge) =>
                {
                    Some(slot.dual())
                }
                NetworkEdge::Slot(slot) | NetworkEdge::BoundPort { slot, .. } => Some(slot),
            })
    }

    pub fn head(&self) -> Hedge {
        let exts: SuBitGraph = self.graph.external_filter();
        let head = exts
            .included_iter()
            .find(|i| self.graph[[i]] == NetworkEdge::Head);
        head.unwrap()
    }

    pub fn dangling_indices(&self) -> Vec<LibrarySlot<Aind>> {
        let _span = profile::span(Timer::DanglingScan);
        profile::bump(Counter::DanglingScan, 1);
        let exts: SuBitGraph = self.graph.external_filter();
        exts.included_iter()
            .filter_map(|i| {
                if let NetworkEdge::Slot(s) = self.graph[[&i]] {
                    Some(s)
                } else {
                    None
                }
            })
            .collect()
    }

    /// Relabel external slots simultaneously, including their incidence through sums.
    ///
    /// Resolve every source in the original graph before changing an edge. Equal
    /// labels on unrelated internal contractions are not part of that incidence.
    pub fn relabel_dangling_slots(
        &mut self,
        replacements: &[(LibrarySlot<Aind>, LibrarySlot<Aind>)],
    ) -> Result<(), StructureError> {
        let external: SuBitGraph = self.graph.external_filter();
        let mut starts = Vec::new();
        for &(from, to) in replacements {
            if from == to {
                continue;
            }
            if from.rep() != to.rep() {
                return Err(StructureError::InvalidIndexPermutation(
                    "relabeling changed a port representation".into(),
                ));
            }
            let mut matches = external
                .included_iter()
                .filter(|hedge| self.graph[[hedge]] == NetworkEdge::Slot(from));
            let Some(start) = matches.next() else {
                return Err(StructureError::InvalidIndexPermutation(
                    "source port is not external".into(),
                ));
            };
            if matches.next().is_some() {
                return Err(StructureError::InvalidIndexPermutation(
                    "source port is not unique".into(),
                ));
            }
            starts.push((start, to));
        }
        self.relabel_slot_components(&starts).map(|_| ())
    }

    /// Relabel selected slot incidences, following sewn edges and sum seams.
    /// Each starting hedge identifies one scope; unrelated equal labels remain
    /// untouched. All requests are resolved before mutation. The returned hedges
    /// include identity requests, allowing a caller to protect boundary incidences
    /// while freshening the remaining internal components.
    pub fn relabel_slot_components(
        &mut self,
        replacements: &[(Hedge, LibrarySlot<Aind>)],
    ) -> Result<BTreeSet<Hedge>, StructureError> {
        let mut updates = BTreeMap::new();
        for &(start, to) in replacements {
            if start.0 >= self.graph.n_hedges() {
                return Err(StructureError::InvalidIndexPermutation(
                    "source hedge is outside the graph".into(),
                ));
            }
            let NetworkEdge::Slot(from) = self.graph[[&start]] else {
                return Err(StructureError::InvalidIndexPermutation(
                    "source hedge is not a slot".into(),
                ));
            };
            if from.rep() != to.rep() {
                return Err(StructureError::InvalidIndexPermutation(
                    "relabeling changed a port representation".into(),
                ));
            }
            let mut pending = vec![start];
            let mut visited = BTreeSet::new();
            while let Some(hedge) = pending.pop() {
                if !visited.insert(hedge) {
                    continue;
                }
                let NetworkEdge::Slot(current) = self.graph[[&hedge]] else {
                    unreachable!("slot components only follow slot incidences")
                };
                // A sewn Sum boundary can retain its opposite endpoint's
                // descriptor. Preserve each edge's variance while relabelling
                // the common index through every branch of that boundary.
                let target = current.rep().slot(to.aind());
                if let Some(previous) = updates.insert(hedge, target)
                    && previous != target
                {
                    return Err(StructureError::InvalidIndexPermutation(
                        "conflicting port replacements".into(),
                    ));
                }
                let opposite = self.graph.inv(hedge);
                if opposite != hedge {
                    pending.push(opposite);
                }
                let node = self.graph.node_id(hedge);
                if matches!(self.graph[node], NetworkNode::Op(NetworkOp::Sum)) {
                    pending.extend(self.graph.iter_crown(node).filter(|candidate| {
                        matches!(self.graph[[candidate]], NetworkEdge::Slot(slot)
                                    if slot == from || slot.matches(&from))
                    }));
                }
            }
        }
        let affected = updates.keys().copied().collect();
        for (hedge, slot) in updates {
            self.graph[[&hedge]] = NetworkEdge::Slot(slot);
        }
        Ok(affected)
    }

    /// Fill one external port of one leaf occurrence without rebuilding its payload.
    ///
    /// The port is identified by its established structural position. Internal edges,
    /// including both endpoints of self-loops, are left for the contraction owner.
    pub fn bind_dangling_port(&mut self, node: NodeIndex, port: usize, value: ScalarRef) -> bool {
        if !matches!(
            self.graph[node],
            NetworkNode::Leaf(NetworkLeaf::LocalTensor(_))
        ) {
            return false;
        }
        let external: SuBitGraph = self.graph.external_filter();
        let matching = self
            .graph
            .iter_crown(node)
            .filter(|hedge| {
                self.slot_order[hedge.0] as usize == port
                    && external.includes(hedge)
                    && matches!(self.graph[[hedge]], NetworkEdge::Slot(_))
            })
            .collect::<Vec<_>>();
        let [hedge] = matching.as_slice() else {
            return false;
        };
        let NetworkEdge::Slot(slot) = self.graph[[hedge]] else {
            unreachable!()
        };
        self.graph[[hedge]] = NetworkEdge::BoundPort { slot, value };
        true
    }

    /// Read all occurrence ports in their established structural order.
    /// Bound values belong to this occurrence, not its shared tensor-store entry.
    pub fn port_bindings(
        &self,
        node: NodeIndex,
    ) -> Vec<(usize, LibrarySlot<Aind>, Option<ScalarRef>)> {
        let mut ports = self
            .graph
            .iter_crown(node)
            .filter_map(|hedge| {
                let (slot, value) = match self.graph[[&hedge]] {
                    NetworkEdge::Slot(slot) => (slot, None),
                    NetworkEdge::BoundPort { slot, value } => (slot, Some(value)),
                    NetworkEdge::Head => return None,
                };
                Some((self.slot_order[hedge.0] as usize, slot, value))
            })
            .collect::<Vec<_>>();
        ports.sort_unstable_by_key(|(position, _, _)| *position);
        ports
    }

    /// Read filled ports for diagnostics without exposing an additional graph.
    pub fn bound_ports(&self, node: NodeIndex) -> Vec<(usize, LibrarySlot<Aind>, ScalarRef)> {
        self.port_bindings(node)
            .into_iter()
            .filter_map(|(position, slot, value)| value.map(|value| (position, slot, value)))
            .collect()
    }

    pub fn has_bound_ports(&self) -> bool {
        self.graph
            .iter_edges()
            .any(|(_, _, edge)| matches!(edge.data, NetworkEdge::BoundPort { .. }))
    }

    /// Remove consumed bindings after occurrence-aware leaf materialization.
    pub(crate) fn clear_bound_ports(&mut self) {
        let bound: SuBitGraph = self
            .graph
            .from_filter(|edge| matches!(edge, NetworkEdge::BoundPort { .. }));
        for (_, crown, _) in self.graph.iter_nodes() {
            if !crown.clone().any(|hedge| bound.includes(&hedge)) {
                continue;
            }
            let mut ports = crown
                .clone()
                .filter(|hedge| matches!(self.graph[[hedge]], NetworkEdge::Slot(_)))
                .collect::<Vec<_>>();
            ports.sort_unstable_by_key(|hedge| self.slot_order[hedge.0]);
            for (position, hedge) in ports.iter().enumerate() {
                self.slot_order[hedge.0] = position
                    .try_into()
                    .expect("materialization cannot increase the leaf rank");
            }
            if ports
                .iter()
                .all(|hedge| self.logical_slot_order[hedge.0].is_some())
            {
                ports.sort_unstable_by_key(|hedge| self.logical_slot_order[hedge.0]);
                for (position, hedge) in ports.into_iter().enumerate() {
                    self.logical_slot_order[hedge.0] = Some(
                        position
                            .try_into()
                            .expect("materialization cannot increase the leaf rank"),
                    );
                }
            }
        }
        self.delete(&bound);
    }

    /// Sew any newly equal dangling slots after an intentional relabeling.
    ///
    /// Sewing two external ports of a sum contracts the same pair in every
    /// summand. That contraction is moved into the summands, so each summand
    /// owns a graph edge for every label pair its payload contracts.
    ///
    /// # Errors
    ///
    /// Returns [`NetworkGraphError::PortsBelowNonlinearOp`], leaving the graph
    /// unchanged, when sewing would contract two ports below the same power or
    /// function with each other, directly or in a summand of a traced sum. An
    /// odd power `(T.T)^k T` or a function keeps the ports of its argument, so
    /// such a contraction would trace or contract the argument instead of the
    /// result. A port below a power or function whose partner lies outside it
    /// contracts the result and is sewn.
    pub fn sew_dangling_slots(&mut self) -> Result<(), NetworkGraphError> {
        if self.sewing_contracts_inside_nonlinear_op() {
            return Err(NetworkGraphError::PortsBelowNonlinearOp);
        }
        self.sew_internal_tensor_slots();
        self.distribute_sum_self_loops();
        Ok(())
    }

    /// Whether sewing the matching dangling slots would contract two ports
    /// below the same power or function with each other.
    fn sewing_contracts_inside_nonlinear_op(&self) -> bool {
        let dangling = self
            .graph
            .external_filter::<SuBitGraph>()
            .included_iter()
            .filter_map(|hedge| match self.graph[[&hedge]] {
                NetworkEdge::Slot(slot) => Some((hedge, slot)),
                NetworkEdge::Head | NetworkEdge::BoundPort { .. } => None,
            })
            .collect::<Vec<_>>();
        let parents = self.expression_parents();
        let mut visited = BTreeSet::new();
        dangling
            .iter()
            .enumerate()
            .any(|(position, (hedge, slot))| {
                dangling[position + 1..].iter().any(|(other, partner)| {
                    slot.matches(partner)
                        && self.pair_contracts_inside_nonlinear_op(
                            [*hedge, *other],
                            &parents,
                            &mut visited,
                        )
                })
            })
    }

    /// Whether contracting the ports `pair` contracts two ports below the same
    /// power or function with each other.
    ///
    /// A pair on one sum is contracted in every summand, between the two
    /// summand ports feeding it, as [`Self::distribute_sum_self_loops`] does;
    /// any other pair is contracted between its own two ports. Each pair is
    /// examined once across calls sharing `visited`, so nested sums are walked
    /// once per summand rather than once per path through the nesting.
    fn pair_contracts_inside_nonlinear_op(
        &self,
        pair: [Hedge; 2],
        parents: &BTreeMap<NodeIndex, NodeIndex>,
        visited: &mut BTreeSet<[Hedge; 2]>,
    ) -> bool {
        let mut pending = vec![pair];
        while let Some(mut pair) = pending.pop() {
            pair.sort();
            if !visited.insert(pair) {
                continue;
            }
            let [first, second] = pair.map(|hedge| self.graph.node_id(hedge));
            if first != second || !matches!(self.graph[first], NetworkNode::Op(NetworkOp::Sum)) {
                let above_first = self.nonlinear_ancestors(first, parents).collect::<Vec<_>>();
                if self
                    .nonlinear_ancestors(second, parents)
                    .any(|above| above_first.contains(&above))
                {
                    return true;
                }
                continue;
            }
            let NetworkEdge::Slot(label) = self.graph[[&pair[0]]] else {
                continue;
            };
            let mut summands: BTreeMap<NodeIndex, Vec<Hedge>> = BTreeMap::new();
            for inner in self.graph.iter_crown(first) {
                let port = self.graph.inv(inner);
                let feeds_pair = !pair.contains(&inner)
                    && port != inner
                    && matches!(self.graph[[&inner]], NetworkEdge::Slot(slot)
                        if slot == label || slot.matches(&label));
                if let Some(summand) = feeds_pair
                    .then(|| Self::child_towards(first, self.graph.node_id(port), parents))
                    .flatten()
                {
                    summands.entry(summand).or_default().push(port);
                }
            }
            for ports in summands.into_values() {
                match ports.as_slice() {
                    [left, right] => pending.push([*left, *right]),
                    // The sum is not distributed and keeps its loop; refuse if
                    // any of its contracted ports is below a power or function.
                    _ => {
                        if ports.iter().any(|port| {
                            self.nonlinear_ancestors(self.graph.node_id(*port), parents)
                                .next()
                                .is_some()
                        }) {
                            return true;
                        }
                    }
                }
            }
        }
        false
    }

    /// The strict ancestors of `node` that are powers or functions, nearest
    /// first.
    fn nonlinear_ancestors<'a>(
        &'a self,
        node: NodeIndex,
        parents: &'a BTreeMap<NodeIndex, NodeIndex>,
    ) -> impl Iterator<Item = NodeIndex> + 'a {
        Self::ancestors(node, parents).filter(|above| {
            matches!(
                self.graph[*above],
                NetworkNode::Op(NetworkOp::Power(_) | NetworkOp::Function(_))
            )
        })
    }

    /// The child of `ancestor` on the expression path to its descendant
    /// `node`, or `None` when `node` does not lie below `ancestor`.
    fn child_towards(
        ancestor: NodeIndex,
        node: NodeIndex,
        parents: &BTreeMap<NodeIndex, NodeIndex>,
    ) -> Option<NodeIndex> {
        iter::once(node)
            .chain(Self::ancestors(node, parents))
            .find(|current| *current != ancestor && parents.get(current) == Some(&ancestor))
    }

    /// The parent of every node in the expression tree; the root is its own
    /// parent.
    fn expression_parents(&self) -> BTreeMap<NodeIndex, NodeIndex> {
        let root = self.graph.node_id(self.head());
        let mut parents = BTreeMap::from([(root, root)]);
        let mut stack = vec![root];
        while let Some(current) = stack.pop() {
            for hedge in self.graph.iter_crown(current) {
                let other = self.graph.inv(hedge);
                if other == hedge || !self.graph[[&hedge]].is_head() {
                    continue;
                }
                let next = self.graph.node_id(other);
                if let Entry::Vacant(entry) = parents.entry(next) {
                    entry.insert(current);
                    stack.push(next);
                }
            }
        }
        parents
    }

    /// The strict ancestors of `node` in `parents`, nearest first.
    fn ancestors(
        node: NodeIndex,
        parents: &BTreeMap<NodeIndex, NodeIndex>,
    ) -> impl Iterator<Item = NodeIndex> + '_ {
        iter::successors(Some(node), |current| {
            parents
                .get(current)
                .copied()
                .filter(|parent| parent != current)
        })
        .skip(1)
    }

    /// Replace each slot self-loop of a sum node by one edge per summand
    /// between the summand ports that feed the two looped sum ports. A nested
    /// sum receives a self-loop of its own and is distributed in turn. A sum
    /// whose summands do not each feed exactly two matching ports is left
    /// unchanged. [`Self::sew_dangling_slots`] has already refused summand
    /// pairs below the same power or function.
    fn distribute_sum_self_loops(&mut self) {
        let mut removed: SuBitGraph = self.graph.empty_subgraph();
        let mut visited: SuBitGraph = self.graph.empty_subgraph();
        loop {
            let next = self.graph.iter_nodes().find_map(|(node, crown, data)| {
                if !matches!(data, NetworkNode::Op(NetworkOp::Sum)) {
                    return None;
                }
                crown.into_iter().find(|hedge| {
                    !visited.includes(hedge)
                        && self.graph[[hedge]].is_slot()
                        && self.graph.is_self_loop(*hedge)
                        && self.graph.node_id(*hedge) == node
                })
            });
            let Some(outer) = next else {
                break;
            };
            let partner = self.graph.inv(outer);
            visited.add(outer);
            visited.add(partner);
            let sum = self.graph.node_id(outer);
            let NetworkEdge::Slot(label) = self.graph[[&outer]] else {
                unreachable!("the selected self-loop is a slot edge")
            };

            let mut summands: BTreeMap<NodeIndex, Vec<Hedge>> = BTreeMap::new();
            for inner in self.graph.iter_crown(sum) {
                let NetworkEdge::Slot(slot) = self.graph[[&inner]] else {
                    continue;
                };
                let port = self.graph.inv(inner);
                if inner == outer
                    || inner == partner
                    || port == inner
                    || removed.includes(&inner)
                    || self.graph.node_id(port) == sum
                    || !(slot == label || slot.matches(&label))
                {
                    continue;
                }
                summands
                    .entry(self.summand_of(sum, self.graph.node_id(port)))
                    .or_default()
                    .push(inner);
            }
            if summands.is_empty() || summands.values().any(|inner| inner.len() != 2) {
                continue;
            }

            for inner in summands.into_values() {
                let ports = [self.graph.inv(inner[0]), self.graph.inv(inner[1])];
                for hedge in inner {
                    let data = self.graph.get_edge_data_full(hedge);
                    let data = EdgeData {
                        orientation: data.orientation,
                        data: *data.data,
                    };
                    self.graph
                        .split_edge(hedge, data)
                        .expect("a summand port is paired with its sum");
                    removed.add(hedge);
                }
                self.graph
                    .connect_identities(ports[0], ports[1], Self::keep_first_edge);
            }
            removed.add(outer);
            removed.add(partner);
        }

        if !removed.is_empty() {
            self.delete(&removed);
            self.graph
                .node_store
                .check_nodes()
                .expect("distributing a sum self-loop keeps every node crown consistent");
        }
    }

    /// The summand of `sum` whose expression subtree contains `node`, keyed by
    /// the smallest node index of that subtree.
    fn summand_of(&self, sum: NodeIndex, node: NodeIndex) -> NodeIndex {
        let mut seen = BTreeSet::from([node]);
        let mut stack = vec![node];
        while let Some(current) = stack.pop() {
            for hedge in self.graph.iter_crown(current) {
                let other = self.graph.inv(hedge);
                if !self.graph[[&hedge]].is_head() || other == hedge {
                    continue;
                }
                let next = self.graph.node_id(other);
                if next != sum && seen.insert(next) {
                    stack.push(next);
                }
            }
        }
        *seen.first().expect("the start node belongs to its summand")
    }

    pub fn n_dangling(&self) -> usize {
        let _span = profile::span(Timer::DanglingScan);
        profile::bump(Counter::DanglingScan, 1);
        self.graph
            .external_filter::<SuBitGraph>()
            .included_iter()
            .filter(|i| matches!(self.graph[[i]], NetworkEdge::Slot(_)))
            .count()
    }

    pub fn n_live(&self) -> usize {
        self.graph.n_live()
    }

    #[allow(clippy::result_large_err, clippy::type_complexity)]
    pub fn result(
        &self,
    ) -> Result<
        (&NetworkNode<K, FK, Aind>, NodeIndex, Vec<LibrarySlot<Aind>>),
        TensorNetworkError<K, FK>,
    >
    where
        K: Display,
        FK: Display,
    {
        let mut n_heads = 0;
        let _headgraph: SuBitGraph = self.graph.from_filter(|a| match a {
            NetworkEdge::Head => {
                n_heads += 1;
                true
            }
            // NetworkEdge::Port => true,
            _ => false,
        });

        match n_heads {
            0 => Err(TensorNetworkError::NoNodes),
            1 => {
                let head = self.head();
                let root_node = self.graph.node_id(head);

                let mut slots = vec![];
                for h in self.graph.iter_crown(root_node) {
                    if let NetworkEdge::Slot(s) = self.graph[[&h]] {
                        slots.push(s);
                    }
                }

                Ok((&self.graph[root_node], root_node, slots))
            }
            _ => Err(TensorNetworkError::MoreThanOneNode),
        }
    }

    pub(super) fn join_heads(
        self_flow: Flow,
        self_data: EdgeData<NetworkEdge<Aind>>,
        _other_flow: Flow,
        _other_data: EdgeData<NetworkEdge<Aind>>,
    ) -> (Flow, EdgeData<NetworkEdge<Aind>>) {
        (self_flow, self_data)
    }

    pub fn expr_tree(&self) -> SimpleTraversalTree {
        let _span = profile::span(Timer::ExprTree);
        let headgraph = self.expression_subgraph();

        let head = self.head();
        let root_node = self.graph.node_id(head);
        SimpleTraversalTree::depth_first_traverse(&self.graph, &headgraph, &root_node, None)
            .unwrap()
    }

    pub fn expression_subgraph(&self) -> SuBitGraph {
        self.graph.from_filter(|a| matches!(a, NetworkEdge::Head))
    }

    pub fn expression_subgraph_ignoring<S>(&self, hidden: &S) -> SuBitGraph
    where
        S: SubSetLike<Base = SuBitGraph>,
    {
        let mut expression = self.expression_subgraph();
        for hedge in hidden.included_iter() {
            expression.sub(hedge);
        }
        expression
    }

    pub fn expr_tree_ignoring<S>(&self, hidden: &S) -> SimpleTraversalTree
    where
        S: SubSetLike<Base = SuBitGraph>,
    {
        let _span = profile::span(Timer::ExprTree);
        let headgraph = self.expression_subgraph_ignoring(hidden);

        let head = self.head();
        let root_node = self.graph.node_id(head);
        SimpleTraversalTree::depth_first_traverse(&self.graph, &headgraph, &root_node, None)
            .unwrap()
    }

    pub fn merge_ops(&mut self)
    where
        K: Clone + Debug,
    {
        #[derive(Clone, Copy, Debug, PartialEq, Eq)]
        enum MergeOp {
            Sum,
            Product,
        }

        fn find(parents: &mut [usize], index: usize) -> usize {
            let parent = parents[index];
            if parent == index {
                index
            } else {
                let root = find(parents, parent);
                parents[index] = root;
                root
            }
        }

        fn union(parents: &mut [usize], left: usize, right: usize) {
            let left_root = find(parents, left);
            let right_root = find(parents, right);
            if left_root != right_root {
                parents[right_root] = left_root;
            }
        }

        if profile::enabled() && profile::verbose() {
            eprintln!(
                "spenso_profile merge_ops.start nodes={} hedges={}",
                self.graph.n_live(),
                self.graph.n_hedges()
            );
        }
        // build a traversal over *all* internal edges
        let tt: SimpleTraversalTree<ParentChildStore<()>> = self.expr_tree().cast();
        if profile::enabled() && profile::verbose() {
            eprintln!("spenso_profile merge_ops.after_expr_tree");
        }
        let head = self.head();
        let root_node = self.graph.node_id(head);

        let mut op_nodes = Vec::new();
        let mut op_index = BTreeMap::new();

        // look for repeated ops nodes along a chain
        for nid in tt.iter_preorder_tree_nodes(&self.graph, root_node) {
            if let NetworkNode::Op(op) = &self.graph[nid] {
                let merge_op = match op {
                    NetworkOp::Sum => Some(MergeOp::Sum),
                    NetworkOp::Product => Some(MergeOp::Product),
                    _ => None,
                };

                if let Some(merge_op) = merge_op {
                    op_index.insert(nid, op_nodes.len());
                    op_nodes.push((nid, merge_op));
                }
            }
        }
        let mut parents = (0..op_nodes.len()).collect::<Vec<_>>();

        for index in 0..op_nodes.len() {
            let (node, merge_op) = op_nodes[index];
            for child in tt.iter_children(node, &self.graph) {
                if let Some(child_index) = op_index.get(&child)
                    && op_nodes[*child_index].1 == merge_op
                {
                    union(&mut parents, index, *child_index);
                }
            }
        }

        if profile::enabled() && profile::verbose() {
            let sums = op_nodes
                .iter()
                .filter(|(_, op)| *op == MergeOp::Sum)
                .count();
            let prods = op_nodes
                .iter()
                .filter(|(_, op)| *op == MergeOp::Product)
                .count();
            eprintln!("spenso_profile merge_ops.after_scan sums={sums} prods={prods}");
        }

        let mut to_del: SuBitGraph = self.graph.empty_subgraph();
        let mut groups: BTreeMap<usize, Vec<NodeIndex>> = BTreeMap::new();
        for (index, (node, _)) in op_nodes.iter().enumerate() {
            let root = find(&mut parents, index);
            groups.entry(root).or_default().push(*node);
        }

        for (root, nodes) in groups {
            if nodes.len() > 1 {
                let op = match op_nodes[root].1 {
                    MergeOp::Sum => NetworkOp::Sum,
                    MergeOp::Product => NetworkOp::Product,
                };
                // The union roots already identify every endpoint which this
                // group will merge. Mark only its new self-edges, preserving
                // existing loops without allocating or unioning graph-sized
                // masks for each group.
                for node in &nodes {
                    for hedge in self.graph.iter_crown(*node) {
                        let other = self.graph.node_id(self.graph.inv(hedge));
                        if other != *node
                            && op_index
                                .get(&other)
                                .is_some_and(|index| parents[*index] == root)
                        {
                            to_del.add(hedge);
                        }
                    }
                }
                self.graph.identify_nodes(&nodes, NetworkNode::Op(op));
            }
        }
        if profile::enabled() && profile::verbose() {
            eprintln!(
                "spenso_profile merge_ops.after_components to_del={}",
                to_del.n_included()
            );
        }

        // println!("{}", self.graph.dot(&to_del));

        self.graph.compact();
        if profile::enabled() && profile::verbose() {
            eprintln!("spenso_profile merge_ops.after_compact");
        }
        self.delete(&to_del);
        if profile::enabled() && profile::verbose() {
            eprintln!(
                "spenso_profile merge_ops.end nodes={} hedges={}",
                self.graph.n_live(),
                self.graph.n_hedges()
            );
        }
    }
    pub fn simplify_identity_ops(&mut self) {}

    fn join_mut(
        &mut self,
        other: Self,
        matching_fn: impl Fn(
            Flow,
            EdgeData<&NetworkEdge<Aind>>,
            Flow,
            EdgeData<&NetworkEdge<Aind>>,
        ) -> bool,
        merge_fn: impl Fn(
            Flow,
            EdgeData<NetworkEdge<Aind>>,
            Flow,
            EdgeData<NetworkEdge<Aind>>,
        ) -> (Flow, EdgeData<NetworkEdge<Aind>>),
    ) -> Result<(), HedgeGraphError> {
        let _span = profile::span(Timer::GraphJoin);
        profile::bump(Counter::GraphJoin, 1);
        let join_profile = profile::enabled().then(|| {
            (
                Instant::now(),
                self.graph.n_live(),
                self.graph.n_hedges(),
                other.graph.n_live(),
                other.graph.n_hedges(),
            )
        });
        self.graph.join_mut(other.graph, matching_fn, merge_fn)?;
        if let Some((start, self_nodes, self_hedges, other_nodes, other_hedges)) = join_profile {
            let elapsed = start.elapsed();
            if elapsed.as_millis() >= 50 {
                eprintln!(
                    "spenso_profile slow graph.join elapsed={elapsed:.3?} self_nodes={self_nodes} self_hedges={self_hedges} other_nodes={other_nodes} other_hedges={other_hedges} out_nodes={} out_hedges={}",
                    self.graph.n_live(),
                    self.graph.n_hedges(),
                );
            }
        }
        self.logical_slot_order.extend(other.logical_slot_order);
        self.slot_order.extend(other.slot_order);
        // self.uncontracted.join_mut(other.uncontracted);
        Ok(())
    }

    fn append_disconnected_many_mut<I>(&mut self, others: I) -> Result<Vec<Hedge>, HedgeGraphError>
    where
        I: IntoIterator<Item = Self>,
    {
        let mut graphs = Vec::new();
        for other in others {
            self.logical_slot_order.extend(other.logical_slot_order);
            self.slot_order.extend(other.slot_order);
            graphs.push(other.graph);
        }

        self.graph.append_disconnected_many_mut(graphs)
    }

    pub(super) fn connect_identities(&mut self, source: Hedge, sink: Hedge) {
        self.graph
            .connect_identities(source, sink, NetworkGraph::<K, FK, Aind>::join_heads);
    }

    fn dangling_slot_hedges(&self) -> Vec<(LibrarySlot<Aind>, Hedge)> {
        let exts: SuBitGraph = self.graph.external_filter();
        exts.included_iter()
            .filter_map(|hedge| match self.graph[[&hedge]] {
                NetworkEdge::Slot(slot) => Some((slot, hedge)),
                NetworkEdge::Head | NetworkEdge::BoundPort { .. } => None,
            })
            .collect()
    }

    fn operator_input_hedges(
        &self,
        n_operands: usize,
    ) -> (Vec<Hedge>, BTreeMap<LibrarySlot<Aind>, Vec<Hedge>>) {
        let mut head_inputs = Vec::with_capacity(n_operands);
        let mut slot_inputs: BTreeMap<LibrarySlot<Aind>, Vec<Hedge>> = BTreeMap::new();
        let op_node = self.graph.node_id(self.head());

        for hedge in self.graph.iter_crown(op_node) {
            if self.graph.flow(hedge) != Flow::Sink {
                continue;
            }

            match self.graph[[&hedge]] {
                NetworkEdge::Head => head_inputs.push(hedge),
                NetworkEdge::Slot(slot) => slot_inputs.entry(slot).or_default().push(hedge),
                NetworkEdge::BoundPort { .. } => {}
            }
        }

        debug_assert_eq!(head_inputs.len(), n_operands);
        (head_inputs, slot_inputs)
    }

    pub fn pow(self, pow: i8) -> Self {
        let dangling = self.dangling_indices();
        let mut pow = NetworkGraph::pow_graph(pow, &dangling);

        pow.join_mut(
            self,
            NetworkGraph::<K, FK, Aind>::add_match,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();

        pow
    }

    pub fn function(self, name: FK) -> Self {
        let mut fun = NetworkGraph::fun_graph(name);

        fun.join_mut(
            self,
            NetworkGraph::<K, FK, Aind>::match_heads,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();

        fun
    }
}

pub trait NMul<Rhs = Self> {
    type Output;

    fn n_mul<I: IntoIterator<Item = Rhs>>(self, iter: I) -> Self::Output;
}

impl<K: Debug, FK: Debug, Aind: AbsInd> NMul for NetworkGraph<K, FK, Aind> {
    type Output = NetworkGraph<K, FK, Aind>;
    fn n_mul<I: IntoIterator<Item = Self>>(self, iter: I) -> Self::Output {
        let _span = profile::span(Timer::GraphNMul);
        profile::bump(Counter::GraphNMul, 1);
        let all = iter.into_iter().collect::<Vec<_>>();
        if profile::enabled() && (all.len() > 100 || self.graph.n_live() > 100) {
            eprintln!(
                "spenso_profile graph.n_mul.start inputs={} self_nodes={} self_hedges={}",
                all.len() + 1,
                self.graph.n_live(),
                self.graph.n_hedges(),
            );
        }
        let mut mul = Self::mul_graph(all.len() + 1);

        let (mut head_inputs, _) = mul.operator_input_hedges(all.len() + 1);
        let operands = std::iter::once(self).chain(all).collect::<Vec<_>>();
        let seams = operands
            .iter()
            .map(|operand| (operand.head(), operand.dangling_slot_hedges()))
            .collect::<Vec<_>>();
        let shifts = mul.append_disconnected_many_mut(operands).unwrap();
        let mut pending: Vec<(LibrarySlot<Aind>, Hedge)> = Vec::new();
        for ((head, slots), shift) in seams.into_iter().zip(shifts) {
            let mut slots = slots
                .into_iter()
                .map(|(slot, hedge)| Some((slot, hedge + shift)))
                .collect::<Vec<_>>();
            // Match the sequential join's last old endpoint and first new
            // endpoint. Only different operands can contract here; internal
            // contractions already belong to each operand's graph.
            for index in (0..pending.len()).rev() {
                let (left, source) = pending[index];
                if let Some(right) = slots
                    .iter_mut()
                    .find(|right| right.as_ref().is_some_and(|(right, _)| left.matches(right)))
                {
                    let (_, sink) = right.take().unwrap();
                    mul.connect_identities(source, sink);
                    pending.remove(index);
                }
            }
            pending.extend(slots.into_iter().flatten());
            // join_mut chooses the last remaining product head input too.
            mul.connect_identities(head_inputs.pop().unwrap(), head + shift);
        }

        mul
    }
}

// impl<S: NMul<R>, R> Mul<R> for S {grrr
//     type Output = S::Output;
//     fn mul(self, rhs: R) -> Self::Output {
//         self.n_mul([rhs])
//     }
// }

pub trait NAdd<Rhs = Self> {
    type Output;

    fn n_add<I: IntoIterator<Item = Rhs>>(self, iter: I) -> Self::Output;
}

impl<K: Debug, FK: Debug, Aind: AbsInd> NAdd for NetworkGraph<K, FK, Aind> {
    type Output = NetworkGraph<K, FK, Aind>;

    fn n_add<I: IntoIterator<Item = Self>>(self, iter: I) -> Self::Output {
        let _span = profile::span(Timer::GraphNAdd);
        profile::bump(Counter::GraphNAdd, 1);
        let all = iter.into_iter().collect::<Vec<_>>();
        let slots = self.dangling_indices();
        if profile::enabled() && (all.len() > 100 || self.graph.n_live() > 100) {
            eprintln!(
                "spenso_profile graph.n_add.start inputs={} slots={} self_nodes={} self_hedges={}",
                all.len() + 1,
                slots.len(),
                self.graph.n_live(),
                self.graph.n_hedges(),
            );
        }

        let n_operands = all.len() + 1;
        let mut add = Self::add_graph(n_operands, &slots);
        let (head_inputs, mut slot_inputs) = add.operator_input_hedges(n_operands);
        let mut operand_heads = Vec::with_capacity(n_operands);
        let mut operand_slots = Vec::with_capacity(n_operands);
        let mut operands = Vec::with_capacity(n_operands);

        for rhs in std::iter::once(self).chain(all) {
            debug_assert!(
                slots.len() == rhs.n_dangling(),
                "Mismatched dangling edges in sum, Trying to add {} to {}",
                add.dot_simple(),
                rhs.dot_simple()
            );

            operand_heads.push(rhs.head());
            operand_slots.push(rhs.dangling_slot_hedges());
            operands.push(rhs);
        }

        let hedge_shifts = add.append_disconnected_many_mut(operands).unwrap();

        for (operand_index, (head, (dangling_slots, hedge_shift))) in operand_heads
            .into_iter()
            .zip(operand_slots.into_iter().zip(hedge_shifts))
            .enumerate()
        {
            add.connect_identities(head_inputs[operand_index], head + hedge_shift);

            for (slot, hedge) in dangling_slots {
                let input = slot_inputs
                    .get_mut(&slot)
                    .and_then(Vec::pop)
                    .expect("sum input slot must exist for every operand slot");
                add.connect_identities(input, hedge + hedge_shift);
            }
        }
        debug_assert!(
            slots.len() == add.n_dangling(),
            "addition with non matching dangling: \n{}",
            add.dot_impl(
                |_| "".to_string(),
                |_| "".to_string(),
                |_| "".to_string(),
                |_| "".to_string()
            )
        );

        add
    }
}

impl<K: Debug, FK: Debug, Aind: AbsInd> MulAssign for NetworkGraph<K, FK, Aind> {
    fn mul_assign(&mut self, rhs: Self) {
        let mul = Self::mul_graph(2);

        self.join_mut(
            mul,
            NetworkGraph::<K, FK, Aind>::match_heads,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();

        self.join_mut(
            rhs,
            NetworkGraph::<K, FK, Aind>::prod_match,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();
    }
}

impl<K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> MulAssign<&NetworkGraph<K, FK, Aind>>
    for NetworkGraph<K, FK, Aind>
{
    fn mul_assign(&mut self, rhs: &Self) {
        let mul = NetworkGraph::mul_graph(2);

        self.join_mut(
            mul,
            NetworkGraph::<K, FK, Aind>::match_heads,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();

        self.join_mut(
            rhs.clone(),
            NetworkGraph::<K, FK, Aind>::prod_match,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();
    }
}

impl<K: Debug, FK: Debug, Aind: AbsInd> Mul for NetworkGraph<K, FK, Aind> {
    type Output = NetworkGraph<K, FK, Aind>;
    fn mul(self, rhs: Self) -> Self::Output {
        let mut mul = Self::mul_graph(2);

        mul.join_mut(
            self,
            NetworkGraph::<K, FK, Aind>::match_heads,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();

        mul.join_mut(
            rhs,
            NetworkGraph::<K, FK, Aind>::prod_match,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();

        mul
    }
}
impl<K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Mul<&NetworkGraph<K, FK, Aind>>
    for NetworkGraph<K, FK, Aind>
{
    type Output = NetworkGraph<K, FK, Aind>;
    fn mul(self, rhs: &Self) -> Self::Output {
        self * rhs.clone()
    }
}

impl<'b, K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Mul<&'b NetworkGraph<K, FK, Aind>>
    for &NetworkGraph<K, FK, Aind>
{
    type Output = NetworkGraph<K, FK, Aind>;
    fn mul(self, rhs: &'b NetworkGraph<K, FK, Aind>) -> Self::Output {
        self.clone() * rhs
    }
}

impl<K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Mul<NetworkGraph<K, FK, Aind>>
    for &NetworkGraph<K, FK, Aind>
{
    type Output = NetworkGraph<K, FK, Aind>;
    fn mul(self, rhs: NetworkGraph<K, FK, Aind>) -> Self::Output {
        rhs * self
    }
}

impl<K: Debug, FK: Debug, Aind: AbsInd> AddAssign for NetworkGraph<K, FK, Aind> {
    fn add_assign(&mut self, rhs: Self) {
        let slots = self.dangling_indices();
        debug_assert!(slots.len() == rhs.n_dangling());

        let add = Self::add_graph(2, &slots);

        self.join_mut(
            add,
            NetworkGraph::<K, FK, Aind>::add_match,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();

        self.join_mut(
            rhs,
            NetworkGraph::<K, FK, Aind>::add_match,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();
    }
}

impl<K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> AddAssign<&NetworkGraph<K, FK, Aind>>
    for NetworkGraph<K, FK, Aind>
{
    fn add_assign(&mut self, rhs: &Self) {
        let slots = self.dangling_indices();
        debug_assert!(slots.len() == rhs.n_dangling());

        let add = Self::add_graph(2, &slots);

        self.join_mut(
            add,
            NetworkGraph::<K, FK, Aind>::add_match,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();

        self.join_mut(
            rhs.clone(),
            NetworkGraph::<K, FK, Aind>::add_match,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();
    }
}

impl<K: Debug, FK: Debug, Aind: AbsInd> Add for NetworkGraph<K, FK, Aind> {
    type Output = NetworkGraph<K, FK, Aind>;
    fn add(self, rhs: Self) -> Self::Output {
        let slots = self.dangling_indices();
        debug_assert!(slots.len() == rhs.n_dangling());

        let mut add = Self::add_graph(2, &slots);

        add.join_mut(
            self,
            NetworkGraph::<K, FK, Aind>::add_match,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();

        add.join_mut(
            rhs,
            NetworkGraph::<K, FK, Aind>::add_match,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();

        debug_assert!(slots.len() == add.n_dangling());

        add
    }
}

impl<K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Add<&NetworkGraph<K, FK, Aind>>
    for NetworkGraph<K, FK, Aind>
{
    type Output = NetworkGraph<K, FK, Aind>;
    fn add(self, rhs: &Self) -> Self::Output {
        self + rhs.clone()
    }
}

impl<'b, K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Add<&'b NetworkGraph<K, FK, Aind>>
    for &NetworkGraph<K, FK, Aind>
{
    type Output = NetworkGraph<K, FK, Aind>;
    fn add(self, rhs: &'b NetworkGraph<K, FK, Aind>) -> Self::Output {
        self.clone() + rhs
    }
}

impl<K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Add<NetworkGraph<K, FK, Aind>>
    for &NetworkGraph<K, FK, Aind>
{
    type Output = NetworkGraph<K, FK, Aind>;
    fn add(self, rhs: NetworkGraph<K, FK, Aind>) -> Self::Output {
        rhs + self
    }
}

impl<K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Neg for NetworkGraph<K, FK, Aind> {
    type Output = NetworkGraph<K, FK, Aind>;
    fn neg(self) -> Self::Output {
        let mut neg = Self::neg_graph();

        neg.join_mut(
            self,
            NetworkGraph::<K, FK, Aind>::match_heads,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();

        neg
    }
}

impl<K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Neg for &NetworkGraph<K, FK, Aind> {
    type Output = NetworkGraph<K, FK, Aind>;
    fn neg(self) -> Self::Output {
        let mut neg = NetworkGraph::neg_graph();

        neg.join_mut(
            self.clone(),
            NetworkGraph::<K, FK, Aind>::match_heads,
            NetworkGraph::<K, FK, Aind>::join_heads,
        )
        .unwrap();

        neg
    }
}

impl<K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> SubAssign for NetworkGraph<K, FK, Aind> {
    fn sub_assign(&mut self, rhs: NetworkGraph<K, FK, Aind>) {
        *self += -rhs;
    }
}

impl<K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> SubAssign<&NetworkGraph<K, FK, Aind>>
    for NetworkGraph<K, FK, Aind>
{
    fn sub_assign(&mut self, rhs: &NetworkGraph<K, FK, Aind>) {
        *self += -rhs;
    }
}

impl<K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Sub for NetworkGraph<K, FK, Aind> {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self::Output {
        self + -rhs
    }
}
impl<K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Sub<&NetworkGraph<K, FK, Aind>>
    for NetworkGraph<K, FK, Aind>
{
    type Output = Self;

    fn sub(self, rhs: &Self) -> Self::Output {
        self + -rhs
    }
}
impl<'b, K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Sub<&'b NetworkGraph<K, FK, Aind>>
    for &NetworkGraph<K, FK, Aind>
{
    type Output = NetworkGraph<K, FK, Aind>;

    fn sub(self, rhs: &'b NetworkGraph<K, FK, Aind>) -> Self::Output {
        -rhs + self
    }
}
impl<K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Sub<NetworkGraph<K, FK, Aind>>
    for &NetworkGraph<K, FK, Aind>
{
    type Output = NetworkGraph<K, FK, Aind>;

    fn sub(self, rhs: NetworkGraph<K, FK, Aind>) -> Self::Output {
        -rhs + self
    }
}

// pub trait TestContext {
//     fn get_statemap(&mut self) -> &mut StateMap;

//     fn get_model(&mut self) -> &mut Model;
// }

// pub struct Model {}

// pub struct Expr {}

// impl<T: TestContext> Decode<T> for Expr {
//     fn decode<D: bincode::de::Decoder<Context = T>>(
//         decoder: &mut D,
//     ) -> Result<Self, bincode::error::DecodeError> {
//         let context = decoder.context().get_statemap();
//         Ok(Expr {})
//     }
// }

// pub struct Test {
//     atom: Expr,
// }

// impl<T: TestContext> Decode<T> for Test {
//     fn decode<D: bincode::de::Decoder<Context = T>>(
//         decoder: &mut D,
//     ) -> Result<Self, bincode::error::DecodeError> {
//         let atom = Expr::decode(decoder)?;
//         Ok(Test { atom })
//     }
// }

#[cfg(test)]
pub mod test {
    use std::collections::{BTreeMap, BTreeSet};

    use linnet::half_edge::subgraph::{Inclusion, ModifySubSet, SuBitGraph, SubSetLike, SubSetOps};
    use linnet::tree::child_vec::ChildVecStore;

    #[cfg(feature = "symbolica")]
    use crate::network::TensorNetworkError;
    use crate::network::graph::NetworkLeaf;
    use crate::structure::abstract_index::AbstractIndex;
    use crate::structure::representation::{Euclidean, LibrarySlot, Lorentz, Minkowski, RepName};
    use crate::structure::slot::{DualSlotTo, IsAbstractSlot};
    use crate::structure::{Canonicalized, OrderedStructure};

    use super::{NetworkGraph, NetworkNode, NetworkOp, ScalarRef};

    impl NetworkGraph<i8> {
        /// The oracle for the cached expression tree: anchors the nodes in
        /// preorder of the traversal, the head node at the head.
        fn anchor_in_preorder(&mut self, hidden: &SuBitGraph) {
            let tree = self.expr_tree_ignoring(hidden).cast::<ChildVecStore<()>>();
            let head = self.head();
            let root = self.graph.node_id(head);
            let anchors: Vec<_> = (tree.iter_preorder_tree_nodes(&self.graph, root))
                .map(|node| {
                    (
                        node,
                        if node == root {
                            head
                        } else {
                            tree.root_hedge(node)
                        },
                    )
                })
                .collect();
            for (node, anchor) in anchors {
                self.graph.node_store.set_anchor(node, Some(anchor));
            }
        }
    }

    /// A stored tensor leaf with the given ports.
    fn stored_tensor(id: usize, slots: &[LibrarySlot<AbstractIndex>]) -> NetworkGraph<i8> {
        NetworkGraph::tensor(
            &Canonicalized::<OrderedStructure>::from_iter(slots.iter().copied()).into_canonical(),
            NetworkLeaf::LocalTensor(id),
        )
    }

    /// The own slots of the ports of `node`, sorted.
    fn owned_slots(
        graph: &NetworkGraph<i8>,
        is_node: impl Fn(&NetworkNode<i8, i8>) -> bool,
    ) -> Vec<LibrarySlot<AbstractIndex>> {
        let slots = graph.hedge_slots();
        let (_, crown, _) = graph
            .graph
            .iter_nodes()
            .find(|(_, _, node)| is_node(node))
            .unwrap();
        let mut owned: Vec<_> = crown.filter_map(|hedge| slots[hedge]).collect();
        owned.sort();
        owned
    }

    fn is_tensor(id: usize) -> impl Fn(&NetworkNode<i8, i8>) -> bool {
        move |node| *node == NetworkNode::Leaf(NetworkLeaf::LocalTensor(id))
    }

    #[test]
    fn contracted_tensors_own_the_slots_they_were_built_with() {
        let upper = Lorentz {}.new_slot(4, 31).to_lib();
        let lower = upper.dual();
        let free = Lorentz {}.new_slot(4, 7).to_lib();
        assert_ne!(upper, lower);
        for (first, second) in [(upper, lower), (lower, upper)] {
            // Either operand order, and either duality first.
            let graph = stored_tensor(0, &[first, free]) * stored_tensor(1, &[second]);
            let mut expected = vec![first, free];
            expected.sort();
            assert_eq!(owned_slots(&graph, is_tensor(0)), expected);
            assert_eq!(owned_slots(&graph, is_tensor(1)), [second]);
            assert!(graph.slot_inputs().is_empty());
        }

        // Both ends of a trace belong to one tensor and stay dual.
        let traced = stored_tensor(0, &[upper, lower]);
        let mut expected = vec![upper, lower];
        expected.sort();
        assert_eq!(owned_slots(&traced, is_tensor(0)), expected);

        // A self-dual contraction has the same slot on both ends.
        let slot = Minkowski {}.new_slot(4, 3).to_lib();
        let graph = stored_tensor(0, &[slot]) * stored_tensor(1, &[slot]);
        assert_eq!(owned_slots(&graph, is_tensor(0)), [slot]);
        assert_eq!(owned_slots(&graph, is_tensor(1)), [slot]);
    }

    #[test]
    fn operator_inputs_share_the_slot_of_their_operand() {
        let upper = Lorentz {}.new_slot(4, 31).to_lib();
        let is_sum = |node: &NetworkNode<i8, i8>| *node == NetworkNode::Op(NetworkOp::Sum);
        for slot in [upper, upper.dual()] {
            let sum = || stored_tensor(0, &[slot]) + stored_tensor(1, &[slot]);
            let partner = || stored_tensor(2, &[slot.dual()]);
            // The output of a sum is a source when the sum is joined first and
            // the sink of its contraction when it is joined second.
            for graph in [sum(), sum() * partner(), partner() * sum()] {
                assert_eq!(graph.slot_inputs().n_included(), 2);
                assert_eq!(owned_slots(&graph, is_sum), [slot; 3]);
                assert_eq!(owned_slots(&graph, is_tensor(0)), [slot]);
                assert_eq!(owned_slots(&graph, is_tensor(1)), [slot]);
            }
            for graph in [sum() * partner(), partner() * sum()] {
                assert_eq!(owned_slots(&graph, is_tensor(2)), [slot.dual()]);
            }

            let square = stored_tensor(0, &[slot]).pow(2);
            assert_eq!(square.slot_inputs().n_included(), 1);
            assert_eq!(
                owned_slots(&square, |node| *node
                    == NetworkNode::Op(NetworkOp::Power(2))),
                [slot]
            );
            assert_eq!(owned_slots(&square, is_tensor(0)), [slot]);
        }

        // An operator without operands has no paired input yet.
        let bare = NetworkGraph::<i8>::add_graph(2, &[upper]);
        assert!(bare.slot_inputs().is_empty());
        assert_eq!(owned_slots(&bare, is_sum), [upper; 3]);
    }

    #[test]
    fn executed_sums_and_bound_ports_keep_their_own_slots() {
        let upper = Lorentz {}.new_slot(4, 31).to_lib();
        let lower = upper.dual();
        for sum_first in [false, true] {
            let sum = stored_tensor(0, &[upper]) + stored_tensor(1, &[upper]);
            let partner = stored_tensor(2, &[lower]);
            let mut graph = if sum_first {
                sum * partner
            } else {
                partner * sum
            };
            // Replace the sum by its result, as network execution does.
            let mut members: SuBitGraph = graph.graph.empty_subgraph();
            for (_, crown, node) in graph.graph.iter_nodes() {
                if *node == NetworkNode::Op(NetworkOp::Sum)
                    || is_tensor(0)(node)
                    || is_tensor(1)(node)
                {
                    crown.for_each(|hedge| members.add(hedge));
                }
            }
            graph.identify_nodes_without_self_edges(
                &graph
                    .graph
                    .iter_nodes_of(&members)
                    .map(|(node, _, _)| node)
                    .collect::<Vec<_>>(),
                NetworkNode::Leaf(NetworkLeaf::LocalTensor(3)),
            );
            assert_eq!(owned_slots(&graph, is_tensor(3)), [upper]);
            assert_eq!(owned_slots(&graph, is_tensor(2)), [lower]);
        }

        let mut bound = stored_tensor(0, &[lower]);
        let node = bound.graph.node_id(bound.head());
        assert!(bound.bind_dangling_port(node, 0, ScalarRef::Store(0)));
        assert_eq!(owned_slots(&bound, is_tensor(0)), [lower]);
        let slots = bound.hedge_slots();
        assert_eq!(slots[bound.head()], None);
        assert_eq!(slots.into_iter().count(), bound.graph.n_hedges());
    }

    #[test]
    fn batch_product_preserves_sequential_join_endpoints_and_layouts() {
        use super::{NMul, NetworkEdge};
        use crate::structure::slot::DualSlotTo;

        type Graph = NetworkGraph<i8>;
        let tensor = |id, labels: &[usize]| {
            let structure = Canonicalized::<OrderedStructure>::from_iter(
                labels.iter().map(|&index| Minkowski {}.new_slot(4, index)),
            )
            .into_canonical();
            Graph::tensor(&structure, NetworkLeaf::LocalTensor(id))
        };
        let self_loop = tensor(7, &[3, 3]);
        let bound = {
            let mut graph = tensor(8, &[4, 5]);
            let node = graph.graph.node_id(graph.head());
            assert!(graph.bind_dangling_port(node, 0, 2.into()));
            graph
        };
        let upper = Lorentz {}.new_slot(4, 31).to_lib();
        let lower = upper.dual();
        let dual = |id, slot| {
            Graph::tensor(
                &Canonicalized::<OrderedStructure>::from_iter([slot]).into_canonical(),
                NetworkLeaf::LocalTensor(id),
            )
        };
        let mut fixtures = vec![
            vec![Graph::scalar(0)],
            vec![Graph::scalar(0), tensor(1, &[]), Graph::scalar(1)],
            vec![tensor(0, &[1, 2]), tensor(1, &[2, 3]), tensor(2, &[3, 1])],
            vec![tensor(0, &[1]), tensor(1, &[1]), tensor(2, &[1])],
            vec![self_loop, bound, tensor(9, &[5])],
            vec![dual(0, upper), dual(1, lower)],
            vec![tensor(0, &[1]) + tensor(1, &[1]), tensor(2, &[1])],
        ];
        fixtures.push((0..32).map(Graph::scalar).collect());
        for operands in fixtures {
            let mut expected = Graph::mul_graph(operands.len());
            for (index, operand) in operands.iter().cloned().enumerate() {
                expected
                    .join_mut(
                        operand,
                        if index == 0 {
                            Graph::match_heads
                        } else {
                            Graph::prod_match
                        },
                        Graph::join_heads,
                    )
                    .unwrap();
            }
            let mut iter = operands.into_iter();
            let actual = iter.next().unwrap().n_mul(iter);
            assert_eq!(actual.graph.n_live(), expected.graph.n_live());
            assert_eq!(actual.graph.n_hedges(), expected.graph.n_hedges());
            assert_eq!(actual.slot_order, expected.slot_order);
            assert_eq!(actual.logical_slot_order, expected.logical_slot_order);
            for index in 0..actual.graph.n_hedges() {
                let hedge = super::Hedge(index);
                assert_eq!(actual.graph.inv(hedge), expected.graph.inv(hedge));
                assert_eq!(actual.graph.flow(hedge), expected.graph.flow(hedge));
                let actual_edge: &NetworkEdge<_> = &actual.graph[[&hedge]];
                assert_eq!(actual_edge, &expected.graph[[&hedge]]);
                assert_eq!(actual.graph.node_id(hedge), expected.graph.node_id(hedge));
            }
        }
    }

    #[test]
    fn bound_ports_keep_occurrence_order_and_follow_scalar_remapping() {
        use super::{NetworkEdge, ScalarRef};
        let slots = [
            Minkowski {}.new_slot(4, 17).to_lib(),
            Minkowski {}.new_slot(4, 29).to_lib(),
            Minkowski {}.new_slot(4, 83).to_lib(),
        ];
        let structure = Canonicalized::<OrderedStructure>::from_iter(slots).into_canonical();
        let mut graph = NetworkGraph::<i8>::tensor(&structure, NetworkLeaf::LocalTensor(0));
        let node = graph.graph.node_id(graph.head());
        graph
            .set_logical_layout(
                node,
                Canonicalized::<OrderedStructure>::from_iter([slots[2], slots[0], slots[1]])
                    .layout(),
            )
            .unwrap();
        assert!(graph.bind_dangling_port(node, 1, ScalarRef::Store(2)));
        assert!(!graph.bind_dangling_port(node, 1, ScalarRef::Store(9)));
        assert_eq!(graph.slots(node), vec![slots[0], slots[2]]);
        assert_eq!(
            graph.bound_ports(node),
            vec![(1, slots[1], ScalarRef::Store(2))]
        );
        assert!(
            graph
                .expression_subgraph()
                .included_iter()
                .all(|hedge| matches!(graph.graph[[&hedge]], NetworkEdge::Head))
        );
        let mut other = graph.clone();
        other.shift_scalars(5);
        assert_eq!(
            other.bound_ports(node),
            vec![(1, slots[1], ScalarRef::Store(7))]
        );
        assert_eq!(
            graph.bound_ports(node),
            vec![(1, slots[1], ScalarRef::Store(2))]
        );
        let mut consumed = graph.clone();
        consumed.clear_bound_ports();
        let root = consumed.graph.node_id(consumed.head());
        assert_eq!(consumed.slots(root), vec![slots[0], slots[2]]);
        assert_eq!(
            consumed.logical_slots(root).unwrap(),
            vec![slots[2], slots[0]]
        );
        assert_eq!(consumed.logical_slot_order.len(), consumed.graph.n_hedges());
        consumed.graph.check().unwrap();
        let mut unavailable = graph.clone();
        unavailable.invalidate_logical_layout(node);
        unavailable.clear_bound_ports();
        let root = unavailable.graph.node_id(unavailable.head());
        assert!(unavailable.logical_slots(root).is_err());
        assert_eq!(unavailable.slots(root), vec![slots[0], slots[2]]);
        let remaining = graph.graph.external_filter::<SuBitGraph>();
        let extracted = graph.extract(&remaining);
        let bound = extracted
            .graph
            .iter_edges()
            .filter_map(|(_, _, edge)| {
                if let NetworkEdge::BoundPort { slot, value } = edge.data {
                    Some((*slot, *value))
                } else {
                    None
                }
            })
            .collect::<Vec<_>>();
        assert_eq!(bound, vec![(slots[1], ScalarRef::Store(2))]);
        extracted.graph.check().unwrap();
    }

    #[test]
    fn binding_does_not_erase_either_self_loop_port() {
        use super::ScalarRef;
        let slot = Minkowski {}.new_slot(4, 91).to_lib();
        let structure = Canonicalized::<OrderedStructure>::from_iter([slot, slot]).into_canonical();
        let mut graph = NetworkGraph::<i8>::tensor(&structure, NetworkLeaf::LocalTensor(0));
        let node = graph.graph.node_id(graph.head());
        let before = graph.clone();
        assert!(!graph.bind_dangling_port(node, 0, ScalarRef::Store(0)));
        assert!(!graph.bind_dangling_port(node, 1, ScalarRef::Store(0)));
        assert_eq!(graph, before);
        assert_eq!(graph.slots(node), vec![slot, slot]);
        assert!(graph.bound_ports(node).is_empty());
    }

    #[test]
    fn identified_node_index_survives_compaction() {
        use super::NMul;

        type Graph = NetworkGraph<i8>;
        let tensor = |id, labels: &[usize]| {
            let structure = Canonicalized::<OrderedStructure>::from_iter(
                labels.iter().map(|&index| Minkowski {}.new_slot(4, index)),
            )
            .into_canonical();
            Graph::tensor(&structure, NetworkLeaf::LocalTensor(id))
        };
        let leaf = |graph: &Graph, id| {
            graph
                .graph
                .iter_nodes()
                .find_map(|(node, _, data)| {
                    matches!(data, NetworkNode::Leaf(NetworkLeaf::LocalTensor(found)) if *found == id)
                        .then_some(node)
                })
                .unwrap()
        };
        let mut moved = false;
        for (survivor, absorbed) in [(0, 1), (1, 0), (1, 2), (2, 1)] {
            let mut graph = tensor(0, &[1, 2]).n_mul([tensor(1, &[2, 3]), tensor(2, &[3, 4])]);
            let nodes = [leaf(&graph, survivor), leaf(&graph, absorbed)];
            let node = graph.identify_nodes_without_self_edges(
                &nodes,
                NetworkNode::Leaf(NetworkLeaf::LocalTensor(3)),
            );
            graph.graph.check().unwrap();
            assert_eq!(graph.graph.n_live(), 3);
            assert_eq!(node, leaf(&graph, 3), "merging {nodes:?}");
            // Two open ports and both product heads; the shared index is gone.
            assert_eq!(graph.graph.iter_crown(node).count(), 4);
            moved |= node != nodes[0];
        }
        assert!(moved, "compaction must move some survivor for this test");
    }

    #[cfg(feature = "symbolica")]
    #[test]
    fn library_materialization_preserves_repeated_representation_axis_order() {
        use crate::network::library::symbolic::{ExplicitKey, TensorLibrary};
        use crate::structure::abstract_index::AbstractIndex;
        use crate::structure::representation::LibraryRep;
        use crate::structure::{NamedStructure, TensorStructure};
        use crate::tensors::data::{DataTensor, DenseTensor};
        use symbolica::atom::Symbol;
        use symbolica::symbol;

        let name = symbol!("library_materialization_axis_order_test");
        let stored_key = ExplicitKey::from_iter(
            [
                Euclidean {}.new_rep(2).to_lib(),
                Euclidean {}.new_rep(2).to_lib(),
                Minkowski {}.new_rep(1).to_lib(),
            ],
            name,
            None,
        );
        let stored = stored_key.map_canonical(|key| {
            DataTensor::Dense(DenseTensor::from_storage_data(vec![0, 1, 2, 3], key).unwrap())
        });
        let mut library = TensorLibrary::new();
        library.insert_explicit(stored);

        let parsed = NamedStructure::<Symbol, (), LibraryRep, AbstractIndex>::from_iter(
            [
                Euclidean {}.new_slot(2, 2).to_lib(),
                Euclidean {}.new_slot(2, 1).to_lib(),
                Minkowski {}.new_slot(1, 0).to_lib(),
            ],
            name,
            None,
        );
        let key = ExplicitKey::from_structure(&parsed).unwrap();
        let library_key = parsed.clone().map_canonical(|_| key);
        let graph = NetworkGraph::<_, Symbol, AbstractIndex>::tensor(
            parsed.canonical(),
            NetworkLeaf::library_key(library_key.clone()),
        );
        let node = graph.graph.node_id(graph.head());
        let materialized = graph
            .get_lib_data::<NamedStructure<Symbol, (), LibraryRep, AbstractIndex>, _, _>(
                &library, node,
            )
            .unwrap();
        let DataTensor::Dense(materialized) = materialized else {
            panic!("inserted dense library data materialized as sparse");
        };

        assert_eq!(materialized.data, vec![0, 2, 1, 3]);
        assert_eq!(
            materialized.external_indices_iter().collect::<Vec<_>>(),
            graph.inds(node)
        );

        let lower_rank = NamedStructure::<Symbol, (), LibraryRep, AbstractIndex>::from_iter(
            [
                Euclidean {}.new_slot(2, 3).to_lib(),
                Euclidean {}.new_slot(2, 4).to_lib(),
            ],
            name,
            None,
        );
        let mismatched = NetworkGraph::<_, Symbol, AbstractIndex>::tensor(
            lower_rank.canonical(),
            NetworkLeaf::library_key(library_key),
        );
        let node = mismatched.graph.node_id(mismatched.head());
        let error = mismatched
            .get_lib_data::<NamedStructure<Symbol, (), LibraryRep, AbstractIndex>, _, _>(
                &library, node,
            )
            .unwrap_err();
        assert!(matches!(
            error,
            TensorNetworkError::LibraryIndexRankMismatch {
                expected: 3,
                actual: 2
            }
        ));
    }

    #[test]
    fn deleting_hedges_keeps_tensor_slot_order_aligned() {
        let structure = Canonicalized::<OrderedStructure>::from_iter([
            Euclidean {}.new_slot(2, 1),
            Euclidean {}.new_slot(3, 2),
            Euclidean {}.new_slot(4, 3),
        ])
        .into_canonical();
        let mut graph = NetworkGraph::<i8>::tensor(&structure, NetworkLeaf::LocalTensor(0));
        let root = graph.graph.node_id(graph.head());
        let original_slots = graph.slots(root);
        let logical = original_slots.iter().copied().rev().collect::<Vec<_>>();
        graph
            .set_logical_layout(
                root,
                Canonicalized::<OrderedStructure>::from_iter(logical.clone()).layout(),
            )
            .unwrap();
        let removed_slot = original_slots[1];
        let removed_hedge = graph.graph.iter_crown(root).find(|hedge| {
            matches!(graph.graph[[hedge]], super::NetworkEdge::Slot(slot) if slot == removed_slot)
        }).unwrap();
        let mut removed = SuBitGraph::empty(graph.graph.n_hedges());
        removed.add(removed_hedge);
        graph.delete(&removed);
        let root = graph.graph.node_id(graph.head());
        assert_eq!(
            graph.slots(root),
            original_slots
                .into_iter()
                .filter(|slot| *slot != removed_slot)
                .collect::<Vec<_>>()
        );
        assert_eq!(
            graph.logical_slots(root).unwrap(),
            logical
                .into_iter()
                .filter(|slot| *slot != removed_slot)
                .collect::<Vec<_>>()
        );
        assert_eq!(graph.logical_slot_order.len(), graph.graph.n_hedges());
        graph.graph.check().unwrap();
    }

    #[test]
    fn extracted_sum_relabelling_preserves_dual_seams_and_other_ports() {
        use super::NetworkEdge;
        use crate::structure::abstract_index::AbstractIndex;
        use crate::structure::slot::DualSlotTo;

        type Graph = NetworkGraph<i8>;
        let upper = Lorentz {}.new_slot(4, 31).to_lib();
        let spectator = Minkowski {}.new_slot(4, 31).to_lib();
        let target = AbstractIndex::Normal(47);
        let tensor = |id, slots: Vec<_>| {
            Graph::tensor(
                &Canonicalized::<OrderedStructure>::from_iter(slots).into_canonical(),
                NetworkLeaf::LocalTensor(id),
            )
        };
        let mut mixed_seams = 0;
        for slot in [upper, upper.dual()] {
            for sum_first in [false, true] {
                let sum = tensor(0, vec![slot, spectator]) + tensor(1, vec![slot, spectator]);
                let partner = tensor(2, vec![slot.dual()]);
                let mut whole = if sum_first {
                    sum * partner
                } else {
                    partner * sum
                };
                let tree = whole.expr_tree().cast::<ChildVecStore<()>>();
                let sum = whole
                    .graph
                    .iter_nodes()
                    .find_map(|(node, _, data)| {
                        matches!(data, NetworkNode::Op(NetworkOp::Sum)).then_some(node)
                    })
                    .unwrap();
                let mut subset: SuBitGraph = whole.graph.empty_subgraph();
                for node in tree.iter_preorder_tree_nodes(&whole.graph, sum) {
                    for hedge in whole.graph.iter_crown(node) {
                        subset.add(hedge);
                    }
                }
                let mut graph = whole.extract(&subset);
                let original = (0..graph.graph.n_hedges())
                    .filter_map(|index| {
                        let hedge = super::Hedge(index);
                        if let NetworkEdge::Slot(value) = graph.graph[[&hedge]] {
                            Some((hedge, value))
                        } else {
                            None
                        }
                    })
                    .collect::<Vec<_>>();
                let (start, boundary) = original
                    .iter()
                    .copied()
                    .find(|(hedge, value)| {
                        graph.graph.inv(*hedge) == *hedge
                            && (*value == slot || value.matches(&slot))
                    })
                    .unwrap();
                mixed_seams +=
                    usize::from(original.iter().any(|(_, value)| {
                        value.aind() == boundary.aind() && value.matches(&boundary)
                    }));
                let unchanged = format!("{graph:?}");
                assert!(
                    graph
                        .relabel_slot_components(&[(start, boundary.dual())])
                        .is_err()
                );
                assert_eq!(format!("{graph:?}"), unchanged);
                let visited = graph
                    .relabel_slot_components(&[(start, boundary.rep().slot(target))])
                    .unwrap();
                let mut branch_nodes = BTreeSet::new();
                for (hedge, original) in original {
                    let NetworkEdge::Slot(actual) = graph.graph[[&hedge]] else {
                        unreachable!()
                    };
                    assert_eq!(actual.rep(), original.rep());
                    if original == slot || original.matches(&slot) {
                        assert!(
                            visited.contains(&hedge),
                            "every Sum branch must share its boundary index"
                        );
                        assert_eq!(actual.aind(), target);
                        let node = graph.graph.node_id(hedge);
                        if matches!(graph.graph[node], NetworkNode::Leaf(_)) {
                            branch_nodes.insert(node);
                        }
                    } else {
                        assert_eq!(
                            actual, spectator,
                            "another representation with the same index is unrelated"
                        );
                        assert!(!visited.contains(&hedge));
                    }
                }
                assert_eq!(branch_nodes.len(), 2);
                graph.graph.check().unwrap();
            }
        }
        assert!(
            mixed_seams > 0,
            "exercise an actual cut with opposite Sum descriptors"
        );
    }

    #[test]
    fn extracting_and_splicing_preserve_logical_port_witnesses() {
        let structure = Canonicalized::<OrderedStructure>::from_iter([
            Minkowski {}.new_slot(4, 31),
            Minkowski {}.new_slot(4, 7),
        ])
        .into_canonical();
        let mut graph = NetworkGraph::<i8>::tensor(&structure, NetworkLeaf::LocalTensor(0));
        let root = graph.graph.node_id(graph.head());
        let storage = graph.slots(root);
        let logical = storage.iter().copied().rev().collect::<Vec<_>>();
        graph
            .set_logical_layout(
                root,
                Canonicalized::<OrderedStructure>::from_iter(logical.clone()).layout(),
            )
            .unwrap();
        let entire = SuBitGraph::full(graph.graph.n_hedges());
        let extracted = graph.extract(&entire);
        let node = extracted.graph.node_id(extracted.head());
        assert_eq!(extracted.slots(node), storage);
        assert_eq!(extracted.logical_slots(node).unwrap(), logical);
        let mut outer = NetworkGraph::<i8>::mul_graph(1);
        outer.splice_descendents_of(extracted);
        let leaf = outer
            .graph
            .iter_nodes()
            .find_map(|(node, _, data)| {
                matches!(data, NetworkNode::Leaf(NetworkLeaf::LocalTensor(0))).then_some(node)
            })
            .unwrap();
        assert_eq!(outer.logical_slots(leaf).unwrap(), logical);
        assert_eq!(outer.slots(leaf), storage);
        assert_eq!(outer.logical_slot_order.len(), outer.graph.n_hedges());
    }

    #[test]
    fn component_execution_does_not_expose_inherited_logical_positions() {
        use crate::network::graph::NMul;
        use crate::network::library::panicing::ErroringLibrary;
        use crate::network::library::{DummyKey, DummyLibrary, DummyLibraryTensor};
        use crate::network::store::NetworkStore;
        use crate::network::{
            ExecutionResult, Network, Sequential, SequentialExtract, SequentialRef, SmallestDegree,
        };
        use crate::structure::{HasStructure, TensorStructure};
        use crate::tensors::data::DenseTensor;

        type Tensor = DenseTensor<f64, OrderedStructure>;
        type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
        type LibTensor = DummyLibraryTensor<Tensor>;
        type Lib = DummyLibrary<Tensor, DummyKey>;
        type FnLib = ErroringLibrary<DummyKey>;
        let lib = Lib::new();
        let fn_lib = FnLib::new();
        let left_slot = Euclidean {}.new_slot(2, 31).to_lib();
        let right_slot = Euclidean {}.new_slot(2, 7).to_lib();
        let vector = |slot, data| {
            Net::from_tensor(
                DenseTensor::from_storage_data(
                    data,
                    OrderedStructure::new(vec![slot]).into_canonical(),
                )
                .unwrap(),
            )
        };
        let left = vector(left_slot, vec![1.0, 2.0]);
        let right = vector(right_slot, vec![3.0, 4.0]);
        for net in [&left, &right] {
            let node = net.graph.graph.node_id(net.graph.head());
            assert_eq!(
                net.graph.logical_slots(node).unwrap(),
                net.graph.slots(node)
            );
        }
        let product = left.n_mul([right]);
        let trace_structure = OrderedStructure::new(vec![right_slot, right_slot, left_slot]);
        let mut trace_data = vec![0.0; 8];
        for linear in 0..8 {
            let logical = vec![(linear >> 2) & 1, (linear >> 1) & 1, linear & 1];
            let canonical = trace_structure.layout().logical_to_canonical(&logical);
            let flat: usize = trace_structure
                .canonical()
                .flat_index(canonical)
                .unwrap()
                .into();
            trace_data[flat] = (linear + 1) as f64;
        }
        let trace = Net::from_tensor(
            DenseTensor::from_storage_data(trace_data, trace_structure.into_canonical()).unwrap(),
        );

        macro_rules! check {
            ($strategy:ty) => {{
                for (mut net, self_loop) in [(product.clone(), false), (trace.clone(), true)] {
                    net.execute::<$strategy, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                        .unwrap();
                    let ExecutionResult::Val(result) =
                        net.result_tensor::<LibTensor, Lib>(&lib).unwrap()
                    else {
                        panic!("component operation must return a tensor");
                    };
                    if self_loop {
                        assert_eq!(result.data, vec![8.0, 10.0]);
                    } else {
                        let slots = result.structure().external_structure();
                        let expected = (0..4)
                            .map(|linear| {
                                slots.iter().enumerate().fold(1.0, |value, (axis, slot)| {
                                    let component = (linear >> (1 - axis)) & 1;
                                    value
                                        * if *slot == left_slot {
                                            [1.0, 2.0][component]
                                        } else {
                                            assert_eq!(*slot, right_slot);
                                            [3.0, 4.0][component]
                                        }
                                })
                            })
                            .collect::<Vec<_>>();
                        assert_eq!(result.data, expected);
                    }
                    let (_, node, _) = net.graph.result().unwrap();
                    assert!(net.graph.logical_slots(node).is_err());
                }
            }};
        }
        check!(Sequential);
        check!(SequentialRef);
        check!(SequentialExtract);
    }

    #[test]
    fn merge_ops_preserves_existing_loops_and_cross_group_slots() {
        use super::{Flow, NetworkEdge};

        // Structural network fixture: three operator islands, with slot edges
        // testing incidence independently of any physical tensor numerator.
        for directed in [false, true] {
            let (mut builder, root) =
                NetworkGraph::<i8>::head_builder(NetworkNode::Op(NetworkOp::Product));
            let product = builder.add_node(NetworkNode::Op(NetworkOp::Product));
            let product_child = builder.add_node(NetworkNode::Op(NetworkOp::Product));
            let sum = builder.add_node(NetworkNode::Op(NetworkOp::Sum));
            let sum_child = builder.add_node(NetworkNode::Op(NetworkOp::Sum));
            let inner_product = builder.add_node(NetworkNode::Op(NetworkOp::Product));
            let inner_child = builder.add_node(NetworkNode::Op(NetworkOp::Product));
            for (child, parent) in [
                (product, root),
                (product_child, product),
                (sum, root),
                (sum_child, sum),
                (inner_product, sum),
                (inner_child, inner_product),
            ] {
                builder.add_edge(child, parent, NetworkEdge::Head, directed);
            }
            for (index, parent) in [product_child, sum_child, inner_child]
                .into_iter()
                .enumerate()
            {
                let leaf = builder.add_node(NetworkNode::Leaf(NetworkLeaf::Scalar(index.into())));
                builder.add_edge(leaf, parent, NetworkEdge::Head, directed);
            }
            let slot = NetworkEdge::Slot(Minkowski {}.new_slot(4, 1).to_lib());
            builder.add_edge(product, product, slot, directed);
            builder.add_edge(sum_child, sum_child, slot, directed);
            builder.add_edge(product_child, inner_child, slot, directed);
            builder.add_edge(product, product_child, slot, directed);
            builder.add_external_edge(root, slot, directed, Flow::Sink);
            let mut graph: NetworkGraph<i8> = builder.into();
            graph.slot_order = (0..graph.graph.n_hedges()).map(|i| i as u8).collect();
            let mut expected = graph.clone();
            let mut removed: SuBitGraph = expected.graph.empty_subgraph();
            for (nodes, op) in [
                (vec![root, product, product_child], NetworkOp::Product),
                (vec![sum, sum_child], NetworkOp::Sum),
                (vec![inner_product, inner_child], NetworkOp::Product),
            ] {
                let (_, edges) = expected
                    .graph
                    .identify_nodes_without_self_edges::<SuBitGraph>(&nodes, NetworkNode::Op(op));
                removed.union_with(&edges);
            }
            expected.graph.compact();
            expected.delete(&removed);
            graph.merge_ops();
            graph.graph.check().unwrap();
            for _ in 0..2 {
                assert_eq!(
                    graph
                        .graph
                        .iter_nodes()
                        .map(|(node, _, _)| node)
                        .collect::<BTreeSet<_>>(),
                    expected
                        .graph
                        .iter_nodes()
                        .map(|(node, _, _)| node)
                        .collect::<BTreeSet<_>>(),
                );
                for (node, _, data) in graph.graph.iter_nodes() {
                    assert_eq!(data, &expected.graph[node]);
                    assert_eq!(graph.slots(node), expected.slots(node));
                    let actual_crown = graph.graph.iter_crown(node).collect::<BTreeSet<_>>();
                    let expected_crown = expected.graph.iter_crown(node).collect::<BTreeSet<_>>();
                    assert_eq!(actual_crown, expected_crown);
                }
                graph.merge_ops();
            }
        }
    }

    #[test]
    fn addition() {
        let one = NetworkGraph::<i8>::one();
        let zero = NetworkGraph::<i8>::zero();

        let s = NetworkGraph::<i8>::scalar(2);

        let t = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(1),
        );

        let t2 = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(2),
        );

        let t3 = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Lorentz {}.new_slot(1, 2).to_lib(),
                Euclidean {}.new_slot(2, 2).to_lib(),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(2),
        );

        let t3b = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Lorentz {}.dual().new_slot(1, 2).to_lib(),
                Euclidean {}.new_slot(2, 1).to_lib(),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(2),
        );
        let s2 = NetworkGraph::<i8>::scalar(3);

        let mut expr = t3b * (&t + &t2) * s2 * (&s + &zero) * (t3 * (t + t2) * s * (one + zero));

        // println!("{}", expr.dot());
        expr.merge_ops();
        assert_eq!(expr.slot_order.len(), expr.graph.n_hedges());
        println!("{}", expr.dot());

        // expr.extract_next_ready_op();
        if let Some((a, _)) = expr.extract_next_ready_op() {
            println!("{}", a.dot());
        }
    }

    #[test]
    fn cached_expr_children_match_traversal_tree_after_root_alignment() {
        let scalar = NetworkGraph::<i8>::scalar(2);
        let scalar_b = NetworkGraph::<i8>::scalar(3);
        let tensor_a = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(1),
        );
        let tensor_b = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(2),
        );

        let sum = tensor_a + tensor_b;
        let mut expr = (sum.clone() * scalar) + (sum * scalar_b);
        expr.merge_ops();

        expr.cache_expr_tree_roots();

        let tt = expr.expr_tree().cast::<ChildVecStore<()>>();
        let root_node = expr.graph.node_id(expr.head());
        for node in tt.iter_preorder_tree_nodes(&expr.graph, root_node) {
            let mut expected = tt.iter_children(node, &expr.graph).collect::<Vec<_>>();
            expected.sort();
            expected.dedup();

            assert_eq!(expr.cached_expr_children(node), expected);
        }
    }

    #[test]
    fn root_alignment_matches_preorder_on_shared_expression_cycles() {
        // A structural traversal fixture, not an evaluable numerator: a shared
        // child closes a diamond, with an additional head self-loop.
        let (mut builder, root) =
            NetworkGraph::<i8>::head_builder(NetworkNode::Op(NetworkOp::Product));
        let left = builder.add_node(NetworkNode::Op(NetworkOp::Sum));
        let right = builder.add_node(NetworkNode::Op(NetworkOp::Sum));
        let shared = builder.add_node(NetworkNode::Leaf(NetworkLeaf::Scalar(0.into())));
        for (child, parent) in [
            (left, root),
            (right, root),
            (shared, left),
            (shared, right),
            (shared, shared),
        ] {
            builder.add_edge(child, parent, super::NetworkEdge::Head, true);
        }
        let original: NetworkGraph<i8> = builder.into();
        let cycle_hedge = original
            .graph
            .iter_crown(shared)
            .find(|hedge| original.graph.node_id(original.graph.inv(*hedge)) == right)
            .unwrap();
        for hidden_hedges in [
            vec![],
            vec![cycle_hedge],
            vec![original.graph.inv(cycle_hedge)],
            vec![cycle_hedge, original.graph.inv(cycle_hedge)],
        ] {
            let mut graph = original.clone();
            let mut hidden: SuBitGraph = graph.graph.empty_subgraph();
            for hedge in hidden_hedges {
                hidden.add(hedge);
            }
            for _ in 0..2 {
                let mut oracle = graph.clone();
                oracle.anchor_in_preorder(&hidden);
                graph.cache_expr_tree_roots_ignoring(&hidden);
                assert_eq!(
                    graph
                        .graph
                        .iter_nodes()
                        .map(|(node, _, _)| node)
                        .collect::<BTreeSet<_>>(),
                    oracle
                        .graph
                        .iter_nodes()
                        .map(|(node, _, _)| node)
                        .collect::<BTreeSet<_>>(),
                );
                for (node, _, data) in graph.graph.iter_nodes() {
                    assert_eq!(data, &oracle.graph[node]);
                    assert_eq!(
                        graph
                            .cached_expr_children_ignoring(node, &hidden)
                            .into_iter()
                            .collect::<BTreeSet<_>>(),
                        oracle
                            .cached_expr_children_ignoring(node, &hidden)
                            .into_iter()
                            .collect::<BTreeSet<_>>(),
                    );
                }
                graph.graph.check().unwrap();
            }
        }
    }

    #[test]
    fn hidden_expression_edges_are_ignored_by_cached_children() {
        let scalar = NetworkGraph::<i8>::scalar(2);
        let scalar_b = NetworkGraph::<i8>::scalar(3);
        let tensor_a = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(1),
        );
        let tensor_b = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(2),
        );

        let sum = tensor_a + tensor_b;
        let mut expr = (sum.clone() * scalar) + (sum * scalar_b);
        expr.merge_ops();
        expr.cache_expr_tree_roots();

        let tt = expr.expr_tree().cast::<ChildVecStore<()>>();
        let root_node = expr.graph.node_id(expr.head());
        let (parent, child) = tt
            .iter_preorder_tree_nodes(&expr.graph, root_node)
            .find_map(|node| {
                tt.iter_children(node, &expr.graph)
                    .next()
                    .map(|child| (node, child))
            })
            .unwrap();
        let child_root = tt.root_hedge(child);
        let parent_side = expr.graph.inv(child_root);

        let mut hidden: SuBitGraph = expr.graph.empty_subgraph();
        hidden.add(child_root);
        hidden.add(parent_side);

        expr.cache_expr_tree_roots_ignoring(&hidden);

        let children = expr.cached_expr_children_ignoring(parent, &hidden);
        assert!(!children.contains(&child));
    }

    #[test]
    fn ready_operation_ref_describes_ready_leaf_subgraph_without_extracting() {
        let scalar = NetworkGraph::<i8>::scalar(2);
        let scalar_b = NetworkGraph::<i8>::scalar(3);
        let tensor_a = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(1),
        );
        let tensor_b = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(2),
        );

        let sum = tensor_a + tensor_b;
        let mut expr = (sum.clone() * scalar) + (sum * scalar_b);
        expr.merge_ops();
        expr.cache_expr_tree_roots();

        let node_count = expr.n_live();
        let hedge_count = expr.graph.n_hedges();
        let op_ref = expr.ready_operation_ref().unwrap();

        assert!(op_ref.leaf_count() > 0);
        assert!(
            op_ref
                .children()
                .iter()
                .all(|child| matches!(&expr.graph[*child], NetworkNode::Leaf(_)))
        );

        let expected = expr.operation_hedges(op_ref.op_node(), op_ref.children());
        assert_eq!(op_ref.hedges(), &expected);
        assert!(op_ref.hedges().len() >= op_ref.leaf_count());
        assert_eq!(op_ref.graph().n_live(), node_count);
        assert_eq!(expr.n_live(), node_count);
        assert_eq!(expr.graph.n_hedges(), hedge_count);
    }

    #[test]
    fn ready_operation_refs_batch_non_overlapping_leaf_operations() {
        let scalar = NetworkGraph::<i8>::scalar(2);
        let scalar_b = NetworkGraph::<i8>::scalar(3);
        let tensor_a = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(1),
        );
        let tensor_b = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(2),
        );

        let mut expr = (tensor_a + tensor_b) * (scalar + scalar_b);
        expr.merge_ops();
        expr.cache_expr_tree_roots();

        let ready = expr.ready_operation_refs();
        assert_eq!(ready.len(), 2);

        let mut used: SuBitGraph = expr.graph.empty_subgraph();
        for op_ref in &ready {
            assert!(matches!(op_ref.op(), NetworkOp::Sum));
            for &hedge in op_ref.hedges() {
                assert!(!used.includes(&hedge));
                used.add(hedge);
            }
            assert!(
                op_ref
                    .children()
                    .iter()
                    .all(|child| matches!(&expr.graph[*child], NetworkNode::Leaf(_)))
            );
        }
    }

    #[test]
    fn sparse_ready_batches_match_dense_conflict_filter_with_hidden_edges() {
        let tensor_a = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(1),
        );
        let tensor_b = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(2),
        );
        let mut expr = (tensor_a + tensor_b) * (NetworkGraph::scalar(2) + NetworkGraph::scalar(3));
        expr.merge_ops();
        expr.cache_expr_tree_roots();

        let tree = expr.expr_tree().cast::<ChildVecStore<()>>();
        let root = expr.graph.node_id(expr.head());
        let child = tree.iter_children(root, &expr.graph).next().unwrap();
        let expression_hedge = tree.root_hedge(child);
        let slot_hedge = expr
            .graph
            .iter_hedges()
            .map(|(hedge, _)| hedge)
            .find(|hedge| expr.graph[[hedge]].is_slot() && expr.graph.inv(*hedge) != *hedge)
            .unwrap();

        for hidden_hedges in [
            vec![],
            vec![expression_hedge],
            vec![expression_hedge, expr.graph.inv(expression_hedge)],
            vec![slot_hedge],
            vec![slot_hedge, expr.graph.inv(slot_hedge)],
        ] {
            let mut graph = expr.clone();
            let mut hidden: SuBitGraph = graph.graph.empty_subgraph();
            for hedge in hidden_hedges {
                hidden.add(hedge);
            }
            for _ in 0..2 {
                let mut preorder_oracle = graph.clone();
                preorder_oracle.anchor_in_preorder(&hidden);
                graph.cache_expr_tree_roots_ignoring(&hidden);
                assert_eq!(
                    graph
                        .graph
                        .iter_nodes()
                        .map(|(node, _, _)| node)
                        .collect::<BTreeSet<_>>(),
                    preorder_oracle
                        .graph
                        .iter_nodes()
                        .map(|(node, _, _)| node)
                        .collect::<BTreeSet<_>>(),
                );
                for (node, _, data) in graph.graph.iter_nodes() {
                    assert_eq!(data, &preorder_oracle.graph[node]);
                    assert_eq!(
                        graph
                            .cached_expr_children_ignoring(node, &hidden)
                            .into_iter()
                            .collect::<BTreeSet<_>>(),
                        preorder_oracle
                            .cached_expr_children_ignoring(node, &hidden)
                            .into_iter()
                            .collect::<BTreeSet<_>>(),
                    );
                }
            }

            // Retain the dense intersection/union admission rule as an oracle
            // for complete operation payloads, independently of traversal order.
            let mut used: SuBitGraph = graph.graph.empty_subgraph();
            let mut expected = Vec::new();
            for node in graph.cached_expr_preorder_nodes_ignoring(&hidden) {
                let Some((op, children)) = graph.ready_operation_parts_ignoring(node, &hidden)
                else {
                    continue;
                };
                let mut subgraph: SuBitGraph = graph.graph.empty_subgraph();
                for hedge in std::iter::once(node)
                    .chain(children.iter().copied())
                    .flat_map(|node| graph.graph.iter_crown(node))
                {
                    if !hidden.includes(&hedge) && !hidden.includes(&graph.graph.inv(hedge)) {
                        subgraph.add(hedge);
                    }
                }
                if !subgraph.empty_intersection(&used) {
                    continue;
                }
                used.union_with(&subgraph);
                expected.push((
                    node,
                    *op,
                    children,
                    subgraph.included_iter().collect::<Vec<_>>(),
                ));
            }
            assert!(!expected.is_empty());
            let expected = expected
                .into_iter()
                .map(|(node, op, children, hedges)| {
                    (
                        node,
                        (
                            op,
                            children.into_iter().collect::<BTreeSet<_>>(),
                            hedges.into_iter().collect::<BTreeSet<_>>(),
                        ),
                    )
                })
                .collect::<BTreeMap<_, _>>();

            for operations in [
                graph.ready_operations_from_tree_ignoring(&hidden),
                graph
                    .ready_operation_tree_refs_ignoring(&hidden)
                    .iter()
                    .map(super::NetworkOperation::from)
                    .collect(),
                graph
                    .ready_operation_refs_ignoring(&hidden)
                    .iter()
                    .map(super::NetworkOperation::from)
                    .collect(),
            ] {
                let actual = operations
                    .into_iter()
                    .map(|op| {
                        (
                            op.op_node(),
                            (
                                *op.op(),
                                op.children().iter().copied().collect::<BTreeSet<_>>(),
                                op.hedges().iter().copied().collect::<BTreeSet<_>>(),
                            ),
                        )
                    })
                    .collect::<BTreeMap<_, _>>();
                assert_eq!(actual, expected);
            }
        }
    }

    #[test]
    fn ready_batch_reports_complete_visible_incidence() {
        for count in [16, 4096] {
            let mut terms = (0..count)
                .map(|_| NetworkGraph::<i8>::scalar(2) * NetworkGraph::scalar(3))
                .collect::<Vec<_>>();
            while terms.len() > 1 {
                let mut pairs = terms.into_iter();
                terms =
                    std::iter::from_fn(|| pairs.next().map(|left| left + pairs.next().unwrap()))
                        .collect();
            }
            let mut graph = terms.pop().unwrap();
            graph.merge_ops();
            graph.cache_expr_tree_roots();
            let hidden: SuBitGraph = graph.graph.empty_subgraph();
            let operations = graph.ready_operations_from_tree_ignoring(&hidden);
            assert!(!operations.is_empty());
            assert!(
                operations
                    .iter()
                    .all(|op| matches!(op.op(), NetworkOp::Product))
            );
            for op in &operations {
                let expected = std::iter::once(op.op_node())
                    .chain(op.children().iter().copied())
                    .flat_map(|node| graph.graph.iter_crown(node))
                    .collect::<BTreeSet<_>>();
                assert_eq!(
                    op.hedges().iter().copied().collect::<BTreeSet<_>>(),
                    expected
                );
            }
        }
    }

    #[test]
    fn readiness_diagnostics_match_ready_extraction_boundary() {
        let scalar = NetworkGraph::<i8>::scalar(2);
        let scalar_b = NetworkGraph::<i8>::scalar(3);
        let tensor_a = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(1),
        );
        let tensor_b = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(2),
        );

        let mut expr = (tensor_a + tensor_b) * (scalar + scalar_b);
        expr.merge_ops();
        expr.cache_expr_tree_roots();

        let diagnostics = expr.operation_readiness_diagnostics();
        assert_eq!(
            diagnostics.cached_expression_node_count,
            expr.cached_expr_preorder_nodes().len()
        );
        assert_eq!(diagnostics.ready_operation_count, 2);
        assert_eq!(diagnostics.batched_operation_count, 2);
        assert!(diagnostics.batched_subgraph_hedge_count > 0);

        let op_ref = expr.ready_operation_ref().unwrap();
        let mut extracted_expr = expr.clone();
        let (extracted, op) = extracted_expr.extract_next_ready_op().unwrap();
        let extracted_leaf_count = extracted
            .graph
            .iter_nodes()
            .filter(|(_, _, node)| matches!(node, NetworkNode::Leaf(_)))
            .count();

        assert_eq!(op_ref.op(), &op);
        assert_eq!(op_ref.leaf_count(), extracted_leaf_count);
        assert_eq!(extracted.n_live(), op_ref.leaf_count() + 1);
    }

    #[test]
    fn ready_operation_batch_carries_parallel_scheduler_subgraph() {
        let scalar = NetworkGraph::<i8>::scalar(2);
        let scalar_b = NetworkGraph::<i8>::scalar(3);
        let tensor_a = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(1),
        );
        let tensor_b = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(2),
        );

        let mut expr = (tensor_a + tensor_b) * (scalar + scalar_b);
        expr.merge_ops();
        expr.cache_expr_tree_roots();

        let batch = expr.ready_operation_batch();
        assert_eq!(batch.len(), 2);
        assert!(!batch.is_empty());
        assert_eq!(batch.operations().len(), batch.len());

        let mut union: SuBitGraph = expr.graph.empty_subgraph();
        for op_ref in batch.iter() {
            for &hedge in op_ref.hedges() {
                assert!(!union.includes(&hedge));
                union.add(hedge);
            }
        }

        assert_eq!(batch.subgraph(), &union);
    }

    #[test]
    fn ready_ref_extraction_matches_legacy_ready_extraction_boundary() {
        let scalar = NetworkGraph::<i8>::scalar(2);
        let scalar_b = NetworkGraph::<i8>::scalar(3);
        let tensor_a = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(1),
        );
        let tensor_b = NetworkGraph::<i8>::tensor(
            &Canonicalized::<OrderedStructure>::from_iter([
                Minkowski {}.new_slot(1, 2),
                Minkowski {}.new_slot(2, 2),
            ])
            .into_canonical(),
            NetworkLeaf::LocalTensor(2),
        );

        let mut legacy_expr = (tensor_a + tensor_b) * (scalar + scalar_b);
        legacy_expr.merge_ops();
        let mut ref_expr = legacy_expr.clone();

        let (legacy_extracted, legacy_op) = legacy_expr.extract_next_ready_op().unwrap();
        let (ref_extracted, ref_op) = ref_expr.extract_next_ready_ref_op().unwrap();

        let legacy_leaf_count = legacy_extracted
            .graph
            .iter_nodes()
            .filter(|(_, _, node)| matches!(node, NetworkNode::Leaf(_)))
            .count();
        let ref_leaf_count = ref_extracted
            .graph
            .iter_nodes()
            .filter(|(_, _, node)| matches!(node, NetworkNode::Leaf(_)))
            .count();

        assert_eq!(legacy_op, ref_op);
        assert_eq!(legacy_leaf_count, ref_leaf_count);
        assert_eq!(legacy_extracted.n_live(), ref_extracted.n_live());
    }
}
