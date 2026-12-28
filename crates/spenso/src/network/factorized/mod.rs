//! Terminal factorized results of network execution.
//!
//! [`Network::execute_factorized`] evaluates every operation below a root
//! product and then contracts each connected slot component of that product
//! on its own. The disconnected factors are returned together with the
//! overall scalar factor and the slot layout of their exterior product,
//! instead of building that exterior product eagerly.
//! [`FactorizedResult::materialize`] builds it on request.

use std::fmt::{Debug, Display};
use std::ops::{AddAssign, MulAssign};

use eyre::eyre;
use linnet::half_edge::NodeIndex;
use linnet::half_edge::subgraph::SuBitGraph;
use linnet::permutation::Permutation;
use thiserror::Error;

use crate::algebra::ScalarMul;
use crate::contraction::{Contract, ContractionError};
use crate::structure::permuted::ApplyPendingIndexPermutation;
use crate::structure::representation::LibrarySlot;
use crate::structure::slot::{AbsInd, IsAbstractSlot};
use crate::structure::{
    CanonicalLayout, Canonicalized, HasStructure, ScalarTensor, StructureContract, StructureError,
    TensorStructure,
};

use super::contract::{
    ContractionStrategy, ProductFactors, max_lazy_tensor_sum_distributed_terms,
    structures_violate_merge_slot_invariants,
};
use super::graph::{
    NetworkGraph, NetworkLeaf, NetworkNode, NetworkOp, NetworkOperation, ScaledTensorRef,
};
use super::library::{FunctionLibrary, Library, LibraryTensor};
use super::profile::{self, Counter, Timer};
use super::store::{NetworkStoreAccess, TensorScalarStore};
use super::{
    ExecuteOp, ExecutionResult, ExecutionStrategy, FastTensorSum, FastTensorSumContractible,
    Network, Ref, Sequential, SequentialScope, TensorNetworkError, ensure_unbound_ports,
    execute_sequential, materialize_scaled_tensors, plan_ready_operation_batch,
};

#[cfg(all(test, feature = "symbolica"))]
mod tests;

/// Position of one axis within one factor of a [`FactorizedProduct`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct FactorAxis {
    /// Index of the factor in [`FactorizedProduct::factors`].
    pub factor: usize,
    /// Axis in the canonical structure of that factor.
    pub axis: usize,
}

/// Slot layout of the exterior product of a factorized result.
///
/// Canonical positions are the axes of the tensor that
/// [`FactorizedProduct::materialize`] returns. Every canonical position comes
/// from exactly one factor axis, and the two maps below are inverse to each
/// other.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FactorizedLayout<Aind> {
    canonical_slots: Vec<LibrarySlot<Aind>>,
    factor_axes: Vec<FactorAxis>,
    canonical_axes: Vec<Vec<usize>>,
    logical: Option<CanonicalLayout>,
}

impl<Aind: AbsInd> FactorizedLayout<Aind> {
    /// Merges the factor structures in the order of the canonical exterior
    /// product and records where each factor axis lands.
    fn from_factors<T>(
        factors: &[T],
        logical: Option<CanonicalLayout>,
    ) -> Result<Self, StructureError>
    where
        T: HasStructure,
        T::Structure: StructureContract + Clone,
        <T::Structure as TensorStructure>::Slot: IsAbstractSlot<Aind = Aind>,
    {
        let mut merged: Option<T::Structure> = None;
        for factor in factors {
            merged = Some(match merged {
                None => factor.structure().clone(),
                Some(merged) => {
                    if structures_violate_merge_slot_invariants(&merged, factor.structure()) {
                        return Err(StructureError::InvalidIndexPermutation(
                            "factors repeat a slot or share identical slots that do not match themselves"
                                .into(),
                        ));
                    }
                    merged.merge(factor.structure())?.0
                }
            });
        }
        let canonical_slots = merged
            .map(|merged| {
                merged
                    .external_structure_iter()
                    .map(|slot| slot.to_lib())
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default();

        let factor_slots = factors
            .iter()
            .map(|factor| {
                factor
                    .structure()
                    .external_structure_iter()
                    .map(|slot| slot.to_lib())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let mut canonical_axes = factor_slots
            .iter()
            .map(|slots| vec![None; slots.len()])
            .collect::<Vec<_>>();
        let mut factor_axes = Vec::with_capacity(canonical_slots.len());
        for (canonical, slot) in canonical_slots.iter().enumerate() {
            let factor_axis = factor_slots
                .iter()
                .enumerate()
                .flat_map(|(factor, slots)| {
                    slots
                        .iter()
                        .enumerate()
                        .map(move |(axis, candidate)| (FactorAxis { factor, axis }, candidate))
                })
                .find(|(factor_axis, candidate)| {
                    *candidate == slot
                        && canonical_axes[factor_axis.factor][factor_axis.axis].is_none()
                })
                .map(|(factor_axis, _)| factor_axis)
                .ok_or_else(|| {
                    StructureError::InvalidIndexPermutation(
                        "merged factor slot belongs to no factor axis".into(),
                    )
                })?;
            canonical_axes[factor_axis.factor][factor_axis.axis] = Some(canonical);
            factor_axes.push(factor_axis);
        }
        let canonical_axes = canonical_axes
            .into_iter()
            .map(|axes| axes.into_iter().collect::<Option<Vec<_>>>())
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| {
                StructureError::InvalidIndexPermutation(
                    "factor axis is contracted by another factor".into(),
                )
            })?;

        if let Some(logical) = &logical
            && logical.order() != canonical_slots.len()
        {
            return Err(StructureError::WrongNumberOfArguments(
                logical.order(),
                canonical_slots.len(),
            ));
        }

        Ok(Self {
            canonical_slots,
            factor_axes,
            canonical_axes,
            logical,
        })
    }

    /// Returns the number of open slots of the materialized tensor.
    pub fn order(&self) -> usize {
        self.canonical_slots.len()
    }

    /// Returns the slots of the materialized tensor in canonical order.
    pub fn canonical_slots(&self) -> &[LibrarySlot<Aind>] {
        &self.canonical_slots
    }

    /// Returns the factor axis behind every canonical position.
    pub fn factor_axes(&self) -> &[FactorAxis] {
        &self.factor_axes
    }

    /// Returns the factor axis behind one canonical position.
    ///
    /// # Panics
    ///
    /// Panics if `canonical >= self.order()`.
    pub fn factor_axis(&self, canonical: usize) -> FactorAxis {
        self.factor_axes[canonical]
    }

    /// Returns the canonical position of one factor axis.
    ///
    /// # Panics
    ///
    /// Panics if the factor or its axis does not exist.
    pub fn canonical_axis(&self, factor_axis: FactorAxis) -> usize {
        self.canonical_axes[factor_axis.factor][factor_axis.axis]
    }

    /// Returns the source logical layout of the result, when the graph
    /// established one.
    ///
    /// Only a result that is a single original graph leaf carries a logical
    /// layout; contracted results and factorized products have none. Apply
    /// [`CanonicalLayout::canonical_to_logical`] to [`Self::canonical_slots`]
    /// to list the slots in source order.
    pub fn logical(&self) -> Option<&CanonicalLayout> {
        self.logical.as_ref()
    }
}

/// A product of disconnected tensor factors and an overall scalar factor.
///
/// The factors are the contracted connected slot components of the result, in
/// the order of their first operand. The scale is the product of the scalar
/// operands, folded in operand order as ordinary contraction folds them,
/// followed by the scales of the factors in factor order; inside a product, a
/// component without open slots contributes its value to the scale instead of a
/// factor, whereas a standalone rank-zero tensor leaf is kept as a single
/// factor so its storage kind (such as sparse vs dense) is preserved.
///
/// A factor that ordinary execution keeps as a lazy tensor sum is an
/// exception: ordinary execution multiplies each term of such a sum by the
/// product's scale before adding the terms, which matters for exceptional
/// values such as `∞ · (0 + 1)`. Factorized execution does the same for the
/// first lazy sum, so its factor already carries the scale and
/// [`Self::scale`] is `None`.
#[derive(Debug, Clone)]
pub struct FactorizedProduct<T, Sc, Aind> {
    factors: Vec<T>,
    scale: Option<Sc>,
    layout: FactorizedLayout<Aind>,
}

impl<T, Sc, Aind> FactorizedProduct<T, Sc, Aind> {
    /// Returns the contracted tensor factors.
    pub fn factors(&self) -> &[T] {
        &self.factors
    }

    /// Returns the overall scalar factor, or `None` for an implicit one.
    pub fn scale(&self) -> Option<&Sc> {
        self.scale.as_ref()
    }

    /// Returns the slot layout of the exterior product of the factors.
    pub fn layout(&self) -> &FactorizedLayout<Aind> {
        &self.layout
    }

    /// Builds the exterior product of the factors and applies the scale.
    ///
    /// The factors are combined by a left fold in factor order,
    /// `((f0 ⊗ f1) ⊗ f2) ⊗ …`, and the scale is applied once to the result,
    /// as ordinary execution applies a product's accumulated scalar. Over
    /// exact scalars this is the tensor of ordinary execution. With
    /// floating-point entries, rounding, overflow and underflow follow this
    /// fold order, which can differ from the order in which a contraction
    /// strategy pairs factors for its exterior products; [`MinResultRank`],
    /// for example, first combines the pair with the smallest result rank.
    /// Callers that need a particular evaluation order combine
    /// [`Self::factors`] themselves.
    ///
    /// A product without tensor factors becomes a scalar tensor, and a factor
    /// with a zero-size dimension makes the result empty. The result has the
    /// canonical slot order of [`Self::layout`].
    ///
    /// # Errors
    ///
    /// Propagates exterior-product failures and reports a factor that does
    /// not support multiplication by the scale.
    ///
    /// [`MinResultRank`]: super::MinResultRank
    pub fn materialize(self) -> Result<T, FactorizedError>
    where
        T: Contract<LCM = T> + ScalarMul<Sc, Output = T> + ScalarTensor,
        Sc: Into<T::Scalar>,
    {
        let mut factors = self.factors.into_iter();
        let Some(mut product) = factors.next() else {
            let scale = self
                .scale
                .expect("a factorized product has a factor or a scale");
            return Ok(T::new_scalar(scale.into()));
        };
        for factor in factors {
            product = product.contract(&factor)?;
        }
        match self.scale {
            Some(scale) => product.scalar_mul(&scale).ok_or(FactorizedError::ScalarMul),
            None => Ok(product),
        }
    }
}

/// Opt-in terminal result of [`Network::execute_factorized`].
///
/// `One` and `Zero` have the meaning of [`ExecutionResult::One`] and
/// [`ExecutionResult::Zero`]. Every other result is a
/// [`FactorizedProduct`]; a scalar result has no factors and a non-product
/// result has at most one. See [`Network::execute_factorized`] for an example.
#[derive(Debug, Clone)]
pub enum FactorizedResult<T, Sc, Aind> {
    /// Multiplicative identity produced by an empty product.
    One,
    /// Additive identity produced by an empty sum.
    Zero,
    /// A product of disconnected factors and a scale.
    Product(FactorizedProduct<T, Sc, Aind>),
}

impl<T, Sc, Aind> FactorizedResult<T, Sc, Aind> {
    /// Builds the value that [`Network::execute`] followed by
    /// [`Network::result_tensor`] returns, up to the evaluation order
    /// described at [`FactorizedProduct::materialize`].
    ///
    /// # Errors
    ///
    /// Propagates the failures of [`FactorizedProduct::materialize`].
    pub fn materialize(self) -> Result<ExecutionResult<T>, FactorizedError>
    where
        T: Contract<LCM = T> + ScalarMul<Sc, Output = T> + ScalarTensor,
        Sc: Into<T::Scalar>,
    {
        match self {
            FactorizedResult::One => Ok(ExecutionResult::One),
            FactorizedResult::Zero => Ok(ExecutionResult::Zero),
            FactorizedResult::Product(product) => product.materialize().map(ExecutionResult::Val),
        }
    }

    /// Returns the factorized product, or `None` for `One` and `Zero`.
    pub fn product(&self) -> Option<&FactorizedProduct<T, Sc, Aind>> {
        match self {
            FactorizedResult::Product(product) => Some(product),
            FactorizedResult::One | FactorizedResult::Zero => None,
        }
    }
}

/// Failure to materialize a [`FactorizedResult`].
#[derive(Debug, Error)]
pub enum FactorizedError {
    /// The exterior product of two factors failed.
    #[error("exterior product of factors failed: {0}")]
    Contraction(#[from] ContractionError),
    /// A factor does not support multiplication by the overall scale.
    #[error("factor does not support multiplication by the overall scale")]
    ScalarMul,
}

impl<S, T, Sc, Store, K, FK, Aind: AbsInd> Network<Store, K, FK, Aind>
where
    Store: TensorScalarStore<Tensor = T, Scalar = Sc> + NetworkStoreAccess<Tensor = T, Scalar = Sc>,
    T: HasStructure<Structure = S>,
{
    /// Executes this network but keeps disconnected factors of a root product
    /// apart.
    ///
    /// Bound tensor ports are rejected before anything changes. The call then
    /// merges operations and traces self-loops as [`Self::execute`] does. If
    /// the root is a product, every operation below it (sums, functions,
    /// negations, powers and nested products) is evaluated with [`Sequential`]
    /// scheduling, and `C` contracts each connected slot component of the root
    /// product without exterior products between components. Components
    /// follow the slot edges of the graph, so separately sewn subproducts that
    /// reuse a dummy label stay apart. The root product itself stays
    /// unevaluated in the graph, so its children remain available, and the
    /// temporaries of the factorization are discarded: repeated calls return
    /// the same result without growing the store.
    ///
    /// Any other root, including a negated product, is executed as by
    /// [`Self::execute`] with [`Sequential`] scheduling and returned as at most
    /// one factor. The same happens when `C` does not implement
    /// [`ContractionStrategy::contract_factorized`], or when a conservative
    /// arithmetic fallback defers the root product to eager execution (for
    /// example, multi-factor products mixing sparse or `ParamOrConcrete::Concrete`
    /// factors with non-ordinary symbolic coefficients or non-proven-distributive
    /// payloads, or lazy sums with non-distributive terms). Only a single
    /// original leaf keeps a logical layout; see [`FactorizedLayout::logical`].
    ///
    /// Factorized execution has no sharing store, so [`MinDagWork`] estimates
    /// no shared definitions here and orders pairs product-count-first with its
    /// own tie-breaker order (which places result rank ahead of dense volume,
    /// unlike [`MinIntermediateCost`]).
    ///
    /// [`FactorizedResult::materialize`] reproduces the slots and storage kind
    /// of ordinary execution, and its component values over exact scalars;
    /// see [`FactorizedProduct::materialize`] for floating-point evaluation
    /// order. Symbolic components can differ in unexpanded form, since the
    /// exterior product is taken after each component's sums are materialized.
    ///
    /// # Example
    ///
    /// `u[i] v[i]` closes into the scale, while `a[j]` and `b[k]` stay
    /// separate factors of a rank-two result.
    ///
    /// ```rust
    /// use spenso::{
    ///     network::{
    ///         FactorizedResult, MinResultRank, Network,
    ///         library::{DummyKey, DummyLibrary, DummyLibraryTensor, panicing::ErroringLibrary},
    ///         store::NetworkStore,
    ///     },
    ///     structure::{
    ///         OrderedStructure, TensorStructure,
    ///         representation::{Euclidean, RepName},
    ///     },
    ///     tensors::data::DenseTensor,
    /// };
    ///
    /// type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    /// type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    ///
    /// let vector = |index: usize, data: Vec<f64>| {
    ///     let slot = Euclidean {}.new_slot(2, index);
    ///     let structure = OrderedStructure::new(vec![slot]).into_canonical();
    ///     Net::from_tensor(DenseTensor::from_storage_data(data, structure).unwrap())
    /// };
    /// let mut network = vector(0, vec![1.0, 2.0])
    ///     * vector(0, vec![3.0, 4.0])
    ///     * vector(1, vec![1.0, -1.0])
    ///     * vector(2, vec![2.0, 5.0])
    ///     * Net::from_scalar(0.5);
    ///
    /// let result = network
    ///     .execute_factorized::<MinResultRank, DummyLibraryTensor<Tensor>, _, _>(
    ///         &DummyLibrary::new(),
    ///         &ErroringLibrary::new(),
    ///     )
    ///     .unwrap();
    /// let FactorizedResult::Product(product) = result else {
    ///     panic!("a nonempty product");
    /// };
    /// assert_eq!(product.factors().len(), 2);
    /// // 0.5 * (1 * 3 + 2 * 4)
    /// assert_eq!(product.scale(), Some(&5.5));
    /// assert_eq!(product.layout().order(), 2);
    ///
    /// let exterior = product.materialize().unwrap();
    /// assert_eq!(exterior.data, vec![11.0, 27.5, -11.0, -27.5]);
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects bound tensor ports and otherwise has the same non-transactional
    /// failure behavior as [`Self::execute`].
    ///
    /// [`MinDagWork`]: super::MinDagWork
    /// [`MinIntermediateCost`]: super::MinIntermediateCost
    pub fn execute_factorized<C, LT, L, FL>(
        &mut self,
        lib: &L,
        fn_lib: &FL,
    ) -> Result<FactorizedResult<T, Sc, Aind>, TensorNetworkError<K, FK>>
    where
        C: ContractionStrategy<Store, L, K, FK, Aind>,
        K: Display + Clone + Debug,
        FK: Display + Clone + Debug,
        L: Library<S, Key = K, Value = Canonicalized<LT>>,
        FL: FunctionLibrary<T, Sc, Key = FK>,
        LT: LibraryTensor<WithIndices = T> + Clone,
        Store: ExecuteOp<FL, L, K, FK, Aind>,
        T: Clone
            + Ref
            + FastTensorSum
            + FastTensorSumContractible<Sc>
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>
            + ApplyPendingIndexPermutation<Output = T>,
        S: StructureContract + Clone,
        S: TensorStructure,
        S::Slot: IsAbstractSlot<Aind = Aind>,
        Sc: Clone + Ref + for<'a> MulAssign<Sc::Ref<'a>>,
    {
        ensure_unbound_ports(&self.graph)?;
        {
            let _span = profile::span(Timer::MergeOps);
            profile::bump(Counter::MergeOps, 1);
            self.graph.merge_ops();
        }
        if self.store.execute_self_loop_traces(&mut self.graph, lib)? {
            self.store.retain_graph_tensors(&mut self.graph);
        }

        let root = self.graph.graph.node_id(self.graph.head());
        let root_is_leaf = matches!(self.graph.graph[root], NetworkNode::Leaf(_));
        if matches!(self.graph.graph[root], NetworkNode::Op(NetworkOp::Product))
            && let Some(operation) = execute_below_root::<C, Store, FL, L, K, FK, Aind>(
                &mut self.store,
                &mut self.graph,
                lib,
                fn_lib,
            )?
        {
            // The graph keeps the root product, and the result owns its
            // values, so everything pushed from here on is a temporary.
            let scalars = self.store.n_scalars();
            let factorized = C::contract_factorized(&mut self.store, &self.graph, &operation, lib)
                .and_then(|factors| {
                    factors
                        .and_then(|factors| {
                            factorized_product(&mut self.store, factors).transpose()
                        })
                        .transpose()
                });
            self.store.truncate_scalars(scalars);
            self.store.retain_graph_tensors(&mut self.graph);
            if let Some(result) = factorized? {
                self.state = self.graph.state();
                return Ok(result);
            }
        }

        Sequential::execute_all::<C>(&mut self.store, &mut self.graph, lib, fn_lib)?;
        let result = terminal_result::<Store, LT, L, K, FK, Aind>(
            &mut self.store,
            &self.graph,
            lib,
            root_is_leaf,
        );
        self.store.retain_graph_tensors(&mut self.graph);
        self.state = self.graph.state();
        result
    }
}

/// The factorized result of a store's tensors and scalars.
type StoreFactorizedResult<E, Aind> =
    FactorizedResult<<E as NetworkStoreAccess>::Tensor, <E as NetworkStoreAccess>::Scalar, Aind>;

/// A tensor-valued leaf read out of the executor.
enum TensorValue<T> {
    /// A stored tensor.
    Tensor(T),
    /// The terms of a lazy sum, not yet added.
    Sum(Vec<ScaledTensorRef>),
}

/// A leaf value read out of the executor.
enum LeafValue<T, Sc> {
    Tensor {
        value: TensorValue<T>,
        scale: Option<Sc>,
    },
    Scalar(Sc),
}

/// Evaluates every ready operation except the root product with
/// [`Sequential`] scheduling, and returns the root product once it is ready.
/// Returns `None` when the root product never becomes ready, such as an empty
/// product.
fn execute_below_root<C, E, FL, L, K, FK, Aind>(
    executor: &mut E,
    graph: &mut NetworkGraph<K, FK, Aind>,
    lib: &L,
    fn_lib: &FL,
) -> Result<Option<NetworkOperation<FK>>, TensorNetworkError<K, FK>>
where
    C: ContractionStrategy<E, L, K, FK, Aind>,
    E: ExecuteOp<FL, L, K, FK, Aind>,
    K: Display + Clone + Debug,
    FK: Display + Clone + Debug,
    Aind: AbsInd,
{
    execute_sequential::<C, E, FL, L, K, FK, Aind>(
        executor,
        graph,
        lib,
        fn_lib,
        SequentialScope::BelowRoot,
    )?;
    let root = graph.graph.node_id(graph.head());
    let empty: SuBitGraph = graph.graph.empty_subgraph();
    Ok(plan_ready_operation_batch(graph, &empty)
        .into_iter()
        .find(|operation| operation.op_node() == root))
}

/// Reads the leaves of a factorized product contraction out of the executor.
///
/// Returns `Ok(None)` to defer to ordinary root-product execution when a
/// multi-factor product contains a lazy tensor sum alongside another factor or
/// multi-sum scale that could break distributivity (such as `lazy_sum([0], [1])
/// ⊗ [∞]`).
fn factorized_product<E, K, FK, Aind>(
    executor: &mut E,
    factors: ProductFactors<K, Aind>,
) -> Result<Option<StoreFactorizedResult<E, Aind>>, TensorNetworkError<K, FK>>
where
    E: NetworkStoreAccess,
    E::Tensor: HasStructure
        + Clone
        + Ref
        + FastTensorSum
        + FastTensorSumContractible<E::Scalar>
        + ScalarMul<E::Scalar, Output = E::Tensor>
        + for<'a> AddAssign<<E::Tensor as Ref>::Ref<'a>>,
    <E::Tensor as HasStructure>::Structure: StructureContract + Clone,
    <<E::Tensor as HasStructure>::Structure as TensorStructure>::Slot: IsAbstractSlot<Aind = Aind>,
    E::Scalar: Clone + Ref + for<'a> MulAssign<<E::Scalar as Ref>::Ref<'a>>,
    K: Display,
    FK: Display,
    Aind: AbsInd,
{
    let mut values = Vec::with_capacity(factors.factors.len());
    let mut scale = None;
    for leaf in factors.scalar.iter().chain(&factors.factors) {
        match leaf_value(executor, leaf)? {
            LeafValue::Tensor {
                value,
                scale: factor_scale,
            } => {
                values.push(value);
                if let Some(factor_scale) = factor_scale {
                    multiply_scale(&mut scale, factor_scale);
                }
            }
            LeafValue::Scalar(factor_scale) => multiply_scale(&mut scale, factor_scale),
        }
    }
    let sum_count = values
        .iter()
        .filter(|value| matches!(value, TensorValue::Sum(_)))
        .count();
    if values.len() > 1 {
        let has_sparse = values.iter().any(|value| match value {
            TensorValue::Tensor(tensor) => tensor.is_sparse_storage(),
            TensorValue::Sum(terms) => terms
                .iter()
                .any(|term| executor.tensor(term.tensor).is_sparse_storage()),
        });
        if has_sparse {
            let scale_safe = scale.as_ref().is_none_or(E::Tensor::scalar_is_factorizable);
            let all_safe = values.iter().all(|value| match value {
                TensorValue::Tensor(tensor) => tensor.is_factorizable_without_eager_fallback(),
                TensorValue::Sum(terms) => terms.iter().all(|term| {
                    term.scale.is_none_or(|scalar| {
                        E::Tensor::scalar_is_factorizable(executor.scalar_ref(scalar))
                    }) && executor
                        .tensor(term.tensor)
                        .is_factorizable_without_eager_fallback()
                }),
            });
            if !scale_safe || !all_safe {
                return Ok(None);
            }
        }
        if sum_count > 0 {
            let all_exact_distributive = values.iter().all(|value| match value {
                TensorValue::Tensor(tensor) => tensor.is_exact_distributive(),
                TensorValue::Sum(terms) => terms.iter().all(|term| {
                    term.scale.is_none() && executor.tensor(term.tensor).is_exact_distributive()
                }),
            });
            if !all_exact_distributive || (sum_count > 1 && scale.is_some()) {
                return Ok(None);
            }
        }
    }
    let multi_factor = values.len() > 1;
    let max_distributed_terms = max_lazy_tensor_sum_distributed_terms();
    let mut tensors = Vec::with_capacity(values.len());
    for value in values {
        tensors.push(match value {
            TensorValue::Tensor(tensor) => tensor,
            TensorValue::Sum(terms) => {
                let distribute_scale =
                    !multi_factor || terms.len() <= 1 || terms.len() <= max_distributed_terms;
                let term_scale = distribute_scale.then(|| scale.take()).flatten();
                add_terms::<E, K, Aind>(executor, &terms, term_scale)
            }
        });
    }
    factorized_result(tensors, scale, None).map(Some)
}

/// Reads the final leaf of an ordinarily executed graph.
fn terminal_result<E, LT, L, K, FK, Aind>(
    executor: &mut E,
    graph: &NetworkGraph<K, FK, Aind>,
    lib: &L,
    root_is_leaf: bool,
) -> Result<StoreFactorizedResult<E, Aind>, TensorNetworkError<K, FK>>
where
    E: NetworkStoreAccess,
    E::Tensor: HasStructure
        + Clone
        + Ref
        + FastTensorSum
        + ScalarMul<E::Scalar, Output = E::Tensor>
        + for<'a> AddAssign<<E::Tensor as Ref>::Ref<'a>>
        + ApplyPendingIndexPermutation<Output = E::Tensor>,
    <E::Tensor as HasStructure>::Structure: StructureContract + Clone,
    <<E::Tensor as HasStructure>::Structure as TensorStructure>::Slot: IsAbstractSlot<Aind = Aind>,
    E::Scalar: Clone + Ref + for<'a> MulAssign<<E::Scalar as Ref>::Ref<'a>>,
    LT: LibraryTensor<WithIndices = E::Tensor> + Clone,
    L: Library<<E::Tensor as HasStructure>::Structure, Key = K, Value = Canonicalized<LT>>,
    K: Display + Debug,
    FK: Display + Debug + Clone,
    Aind: AbsInd,
{
    let (node, root, _) = graph.result()?;
    let (tensor, scale) = match node {
        NetworkNode::Op(NetworkOp::Product) => return Ok(FactorizedResult::One),
        NetworkNode::Op(NetworkOp::Sum) => return Ok(FactorizedResult::Zero),
        NetworkNode::Op(op) => {
            return Err(TensorNetworkError::InvalidResultNode(NetworkNode::Op(
                op.clone(),
            )));
        }
        NetworkNode::Leaf(NetworkLeaf::LibraryKey { .. }) => {
            (Some(graph.get_lib_data(lib, root)?), None)
        }
        NetworkNode::Leaf(leaf) => match leaf_value(executor, leaf)? {
            LeafValue::Tensor {
                value: TensorValue::Tensor(tensor),
                scale,
            } => (Some(tensor), scale),
            LeafValue::Tensor {
                value: TensorValue::Sum(terms),
                scale,
            } => (Some(add_terms::<E, K, Aind>(executor, &terms, scale)), None),
            LeafValue::Scalar(scale) => (None, Some(scale)),
        },
    };
    // A computed result carries no logical witness; only an original leaf does.
    let logical = if root_is_leaf {
        let canonical = tensor
            .iter()
            .flat_map(|tensor| tensor.structure().external_structure_iter())
            .map(|slot| slot.to_lib())
            .collect::<Vec<_>>();
        leaf_logical_layout(graph, root, &canonical)
    } else {
        None
    };
    factorized_result(tensor.into_iter().collect(), scale, logical)
}

/// Maps the established logical slot order of a leaf onto the canonical axes
/// of its materialized tensor.
///
/// The axes are matched by slot, not by the graph's storage ordinals: a
/// library leaf is recanonicalized when it is materialized, so its canonical
/// axis order can differ from the order its graph ports record. Returns
/// `None` when the leaf has no established logical layout.
fn leaf_logical_layout<K: Debug, FK: Debug, Aind: AbsInd>(
    graph: &NetworkGraph<K, FK, Aind>,
    leaf: NodeIndex,
    canonical: &[LibrarySlot<Aind>],
) -> Option<CanonicalLayout> {
    let mut unmatched = canonical.iter().map(Some).collect::<Vec<_>>();
    let order = graph
        .logical_slots(leaf)
        .ok()?
        .iter()
        .map(|slot| {
            let axis = unmatched
                .iter()
                .position(|candidate| *candidate == Some(slot))?;
            unmatched[axis] = None;
            Some(axis)
        })
        .collect::<Option<Vec<_>>>()?;
    Some(CanonicalLayout::from_permutations(
        Permutation::id(order.len()),
        Permutation::from_map(order),
    ))
}

/// Copies one tensor-valued or scalar leaf out of the executor, keeping a
/// tensor's scale apart and the terms of a lazy sum unadded.
fn leaf_value<E, K, FK, Aind>(
    executor: &E,
    leaf: &NetworkLeaf<K, Aind>,
) -> Result<LeafValue<E::Tensor, E::Scalar>, TensorNetworkError<K, FK>>
where
    E: NetworkStoreAccess,
    E::Tensor: Clone,
    E::Scalar: Clone,
    K: Display,
    FK: Display,
{
    let (value, scale) = match leaf {
        NetworkLeaf::Scalar(scalar) => {
            return Ok(LeafValue::Scalar(executor.scalar_ref(*scalar).clone()));
        }
        NetworkLeaf::LocalTensor(index) => {
            (TensorValue::Tensor(executor.tensor(*index).clone()), None)
        }
        NetworkLeaf::ScaledTensor(term) => (
            TensorValue::Tensor(executor.tensor(term.tensor).clone()),
            term.scale.map(|scale| executor.scalar_ref(scale).clone()),
        ),
        NetworkLeaf::TensorSum(indices) if !indices.is_empty() => (
            TensorValue::Sum(
                indices
                    .iter()
                    .copied()
                    .map(ScaledTensorRef::tensor)
                    .collect(),
            ),
            None,
        ),
        NetworkLeaf::ScaledTensorSum(terms) if !terms.is_empty() => {
            (TensorValue::Sum(terms.clone()), None)
        }
        NetworkLeaf::TensorSum(_) | NetworkLeaf::ScaledTensorSum(_) => {
            return Err(TensorNetworkError::Other(eyre!(
                "factorized result contains an empty tensor sum"
            )));
        }
        NetworkLeaf::LibraryKey { .. } => {
            return Err(TensorNetworkError::Other(eyre!(
                "factorized product contains an unmaterialized library tensor"
            )));
        }
    };
    Ok(LeafValue::Tensor { value, scale })
}

/// Adds the terms of a lazy sum after multiplying each term by `scale`, as
/// ordinary execution distributes a product's scalar over a lazy sum.
fn add_terms<E, K, Aind>(
    executor: &mut E,
    terms: &[ScaledTensorRef],
    scale: Option<E::Scalar>,
) -> E::Tensor
where
    E: NetworkStoreAccess,
    E::Tensor: Clone
        + Ref
        + FastTensorSum
        + ScalarMul<E::Scalar, Output = E::Tensor>
        + for<'a> AddAssign<<E::Tensor as Ref>::Ref<'a>>,
    E::Scalar: Clone + Ref + for<'a> MulAssign<<E::Scalar as Ref>::Ref<'a>>,
{
    let scaled;
    let terms = match &scale {
        None => terms,
        Some(scale) => {
            scaled = terms
                .iter()
                .map(|term| {
                    let mut combined = scale.clone();
                    if let Some(term_scale) = term.scale {
                        combined *= executor.scalar_ref(term_scale).refer();
                    }
                    ScaledTensorRef::scaled(term.tensor, executor.push_scalar(combined))
                })
                .collect::<Vec<_>>();
            &scaled
        }
    };
    let NetworkLeaf::LocalTensor(index) =
        materialize_scaled_tensors::<K, Aind, E>(executor, terms, None)
    else {
        unreachable!("a materialized tensor sum is a local tensor")
    };
    executor.tensor(index).clone()
}

fn multiply_scale<Sc>(scale: &mut Option<Sc>, factor: Sc)
where
    Sc: Ref + for<'a> MulAssign<Sc::Ref<'a>>,
{
    match scale {
        Some(scale) => *scale *= factor.refer(),
        None => *scale = Some(factor),
    }
}

fn factorized_result<T, Sc, K, FK, Aind>(
    factors: Vec<T>,
    scale: Option<Sc>,
    logical: Option<CanonicalLayout>,
) -> Result<FactorizedResult<T, Sc, Aind>, TensorNetworkError<K, FK>>
where
    T: HasStructure,
    T::Structure: StructureContract + Clone,
    <T::Structure as TensorStructure>::Slot: IsAbstractSlot<Aind = Aind>,
    K: Display,
    FK: Display,
    Aind: AbsInd,
{
    if factors.is_empty() && scale.is_none() {
        return Ok(FactorizedResult::One);
    }
    let layout = FactorizedLayout::from_factors(&factors, logical)?;
    Ok(FactorizedResult::Product(FactorizedProduct {
        factors,
        scale,
        layout,
    }))
}
