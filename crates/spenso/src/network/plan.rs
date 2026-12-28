//! Recorded execution plans for replaying network contractions.
//!
//! [`Network::execute_recorded`] executes a network like [`Network::execute`]
//! with [`Sequential`] scheduling and records each ready-operation batch
//! together with the tensor pairs that its contraction strategy chose inside
//! every product. [`Network::execute_with_plan`] then executes a structurally
//! identical network, such as a clone of the same template with different
//! library data or scalar values, without rescanning the graph or rescoring
//! pairs.
//!
//! [`Network::execute`]: super::Network::execute
//! [`Network::execute_recorded`]: super::Network::execute_recorded
//! [`Network::execute_with_plan`]: super::Network::execute_with_plan
//! [`Sequential`]: super::Sequential

use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::Hedge;

use super::graph::{NetworkEdge, NetworkGraph, NetworkNode, NetworkOp, NetworkOperation};

/// Identity of one operand of a product while it is contracted.
///
/// The children of a product are `0..n` in the order of its operation's
/// children; the `k`-th recorded pair result is `n + k`. Absorbing scalars into
/// an operand keeps the identity of the surviving operand, so identities stay
/// valid when replayed data changes which leaves are scalars. See
/// [`ExecutionPlan`] for an example.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct OperandId(pub(super) u32);

impl OperandId {
    /// The position of this identity in the sequence described above.
    pub fn index(self) -> u32 {
        self.0
    }

    /// This identity as an index into a table of identities.
    pub(super) fn as_index(self) -> usize {
        usize::try_from(self.0).expect("operand identities fit the address space")
    }
}

/// The pairs that one product contracted, by operand identity and in order.
///
/// A contraction strategy receives an optional `replay` slice and an optional
/// `record` output through [`ContractionStrategy::contract`]: it replays the
/// given pairs first without allocating a log unless `record` is `Some`. See
/// [`ExecutionPlan`] for an example.
///
/// [`ContractionStrategy::contract`]: super::ContractionStrategy::contract
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash)]
pub struct ProductPairs(pub(super) Vec<[OperandId; 2]>);

impl ProductPairs {
    /// The recorded pairs, `[left, right]` in contraction order.
    pub fn as_slice(&self) -> &[[OperandId; 2]] {
        &self.0
    }
}

/// One recorded operation and the pairs chosen if it is a product.
#[derive(Clone, Debug)]
pub(super) struct PlannedOperation<FK> {
    pub(super) operation: NetworkOperation<FK>,
    pub(super) pairs: ProductPairs,
}

impl<FK> PlannedOperation<FK> {
    /// An operation whose products choose their own pairs.
    pub(super) fn scanned(operation: NetworkOperation<FK>) -> Self {
        Self {
            operation,
            pairs: ProductPairs::default(),
        }
    }
}

/// Structural signature of a network graph after [`Network::begin_execution`]:
/// live nodes, their operation kind (ignoring leaf payloads), and for each live
/// node its incident half-edges together with their involution partners and
/// whether each edge is an expression (`Head`) edge.
///
/// [`Network::begin_execution`]: super::Network
#[derive(Clone, Debug)]
pub(super) struct GraphStructure<FK> {
    nodes: Vec<NodeStructure<FK>>,
}

#[derive(Clone, Debug)]
struct NodeStructure<FK> {
    node: NodeIndex,
    op: Option<NetworkOp<FK>>,
    crown: Vec<(Hedge, Hedge, bool)>,
}

impl<FK: Clone> GraphStructure<FK> {
    pub(super) fn of<K, Aind>(graph: &NetworkGraph<K, FK, Aind>) -> Self {
        let mut nodes = graph
            .graph
            .iter_nodes()
            .map(|(node, _, data)| {
                let op = match data {
                    NetworkNode::Op(op) => Some(op.clone()),
                    NetworkNode::Leaf(_) => None,
                };
                let mut crown = graph
                    .graph
                    .iter_crown(node)
                    .map(|hedge| {
                        let partner = graph.graph.inv(hedge);
                        let is_head = matches!(graph.graph[[&hedge]], NetworkEdge::Head);
                        (hedge, partner, is_head)
                    })
                    .collect::<Vec<_>>();
                crown.sort_unstable();
                NodeStructure { node, op, crown }
            })
            .collect::<Vec<_>>();
        nodes.sort_unstable_by_key(|entry| entry.node);
        Self { nodes }
    }

    pub(super) fn matches<K, Aind>(
        &self,
        graph: &NetworkGraph<K, FK, Aind>,
        same_op: fn(&NetworkOp<FK>, &NetworkOp<FK>) -> bool,
    ) -> bool {
        let other = Self::of(graph);
        self.nodes.len() == other.nodes.len()
            && self.nodes.iter().zip(&other.nodes).all(|(left, right)| {
                left.node == right.node
                    && left.crown == right.crown
                    && match (&left.op, &right.op) {
                        (Some(l), Some(r)) => same_op(l, r),
                        (None, None) => true,
                        _ => false,
                    }
            })
    }
}

/// The ready-operation batches and product pairs of one sequential execution.
///
/// Replaying a plan executes the same operations in the same order without
/// rescanning intermediate batches for ready operations or rescoring tensor
/// pairs. It is valid for every network with the same graph structure and slot
/// connectivity as the recorded one, whatever its tensor and scalar values or
/// slot labels: if those values make a recorded pair unavailable, or relabelled
/// ports make it fail the slot-label, graph-edge or reused-dummy checks of fresh
/// pair selection, the product contracts its remaining operands with its own
/// strategy. A network with a different graph
/// or slot connectivity is rejected with
/// [`TensorNetworkError::ExecutionPlanMismatch`].
///
/// [`TensorNetworkError::ExecutionPlanMismatch`]: super::TensorNetworkError::ExecutionPlanMismatch
///
/// # Example
///
/// Record the contraction of `A[i,j] B[j,k] c[k]` and replay it for other
/// values of `c`:
///
/// ```rust
/// use spenso::network::library::panicing::ErroringLibrary;
/// use spenso::network::library::{DummyKey, DummyLibrary, DummyLibraryTensor};
/// use spenso::network::store::NetworkStore;
/// use spenso::network::{ExecutionResult, MinResultRank, Network};
/// use spenso::structure::representation::{Euclidean, RepName};
/// use spenso::structure::{OrderedStructure, TensorStructure};
/// use spenso::tensors::data::DenseTensor;
///
/// type Structure = OrderedStructure<Euclidean>;
/// type Tensor = DenseTensor<f64, Structure>;
/// type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
/// type LibraryTensor = DummyLibraryTensor<Tensor>;
///
/// let rep = Euclidean {};
/// let tensor = |slots: &[usize], data: Vec<f64>| {
///     let slots = slots.iter().map(|&id| rep.new_slot(2, id)).collect();
///     let structure = OrderedStructure::new(slots).into_canonical();
///     Net::from_tensor(DenseTensor::from_storage_data(data, structure).unwrap())
/// };
/// let network = |c: Vec<f64>| {
///     tensor(&[0, 1], vec![1.0, 2.0, 3.0, 4.0])
///         * tensor(&[1, 2], vec![5.0, 6.0, 7.0, 8.0])
///         * tensor(&[2], c)
/// };
/// let tensors = DummyLibrary::new();
/// let functions = ErroringLibrary::new();
///
/// let mut recorded = network(vec![2.0, 3.0]);
/// let plan = recorded
///     .execute_recorded::<MinResultRank, LibraryTensor, _, _>(&tensors, &functions)
///     .unwrap();
///
/// let mut replayed = network(vec![1.0, 0.0]);
/// replayed
///     .execute_with_plan::<MinResultRank, LibraryTensor, _, _>(&plan, &tensors, &functions)
///     .unwrap();
/// let ExecutionResult::Val(result) =
///     replayed.result_tensor::<LibraryTensor, _>(&tensors).unwrap()
/// else {
///     panic!("a nonempty product must produce a concrete value");
/// };
/// assert_eq!(result.data, vec![19.0, 43.0]);
/// ```
#[derive(Clone, Debug)]
pub struct ExecutionPlan<FK> {
    pub(super) structure: GraphStructure<FK>,
    pub(super) batches: Vec<Vec<PlannedOperation<FK>>>,
}

impl<FK> ExecutionPlan<FK> {
    pub(super) fn new(structure: GraphStructure<FK>) -> Self {
        Self {
            structure,
            batches: Vec::new(),
        }
    }

    /// The number of recorded operations over all batches.
    pub fn operation_count(&self) -> usize {
        self.batches.iter().map(Vec::len).sum()
    }
}
